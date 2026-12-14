"""Automatic Ensembl-only reference construction for non-core species."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING

import httpx

from glycornascout.autobuild import AutoBuildPlan, SourcePlanItem
from glycornascout.catalog import get_workflow, workflow_by_id
from glycornascout.errors import ReferenceError
from glycornascout.execution import (
    OutputDirectoryTransaction,
    normalize_absolute_path,
    require_regular_file,
    validate_utf8_source,
    write_text_atomic,
)
from glycornascout.runtime import (
    RuntimePaths,
    activated_runtime,
    public_native_label,
    public_reference_bundle,
)

if TYPE_CHECKING:
    from glycornascout.autobuild import SpeciesResolution

ENSEMBL_ONLY_WORKFLOWS = {
    "Surface-FISHseq",
    "MERR-HRP-seq",
    "AMOUR",
    "SCOOPS-seq",
    "GalNAz-ONT-glycoRNA-profiling",
}
ENSEMBL_SOURCE_ROLES = {"genome", "gtf", "cdna", "ncrna", "adapter"}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        message = public_native_label(str(error))
        raise ReferenceError(f"Could not read Ensembl source for checksum: {message}") from None
    return digest.hexdigest()


def _module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None:
        raise ReferenceError(f"Could not create a module loader for: {path}")
    module = importlib.util.module_from_spec(spec)
    if spec.loader is None:
        raise ReferenceError(f"Could not load native reference module: {path}")
    spec.loader.exec_module(module)
    return module


@dataclass(frozen=True)
class EnsemblGenome:
    """Official Ensembl identity used to construct source URLs."""

    slug: str
    scientific_name: str
    display_name: str
    assembly: str
    assembly_accession: str
    taxonomy_id: int
    release: int
    url_name: str

    @property
    def filename_prefix(self) -> str:
        return self.url_name.replace(" ", "_")


def resolve_genome(value: str, client: httpx.Client) -> EnsemblGenome:
    """Resolve a scientific name or Ensembl species slug through the official API."""
    slug = value.strip().casefold().replace(" ", "_").replace("-", "_")
    try:
        response = client.get(
            f"https://rest.ensembl.org/info/genomes/{slug}",
            params={"content-type": "application/json"},
        )
    except httpx.HTTPError as error:
        raise ReferenceError(f"Ensembl species resolution failed: {error}") from error
    if response.status_code in {400, 404}:
        raise ReferenceError(
            f"Ensembl does not list {value!r}. Supply a scientific name, an Ensembl "
            "species slug, or an explicit auto-build YAML."
        )
    try:
        response.raise_for_status()
        genome = response.json()
        software = client.get(
            "https://rest.ensembl.org/info/software",
            params={"content-type": "application/json"},
        )
        software.raise_for_status()
        return EnsemblGenome(
            slug=str(genome["name"]),
            scientific_name=str(genome["scientific_name"]),
            display_name=str(genome.get("display_name") or genome["scientific_name"]),
            assembly=str(genome["assembly_name"]),
            assembly_accession=str(genome["assembly_accession"]),
            taxonomy_id=int(genome["taxonomy_id"]),
            release=int(software.json()["release"]),
            url_name=str(genome.get("url_name") or genome["scientific_name"]),
        )
    except (KeyError, TypeError, ValueError, httpx.HTTPError) as error:
        raise ReferenceError(f"Ensembl returned incomplete genome metadata: {error}") from error


def _available_url(client: httpx.Client, candidates: list[str], role: str) -> str:
    for url in candidates:
        try:
            response = client.head(url, follow_redirects=True)
        except httpx.HTTPError as error:
            raise ReferenceError(f"Ensembl source check failed for {role}: {error}") from error
        if response.status_code == 200:
            return url
    raise ReferenceError(
        f"Ensembl source {role} was not found. Tried:\n- " + "\n- ".join(candidates)
    )


class EnsemblOnlyBuilder:
    """Plan and compile source bundles for workflows whose references are Ensembl-only."""

    def __init__(
        self,
        runtime: RuntimePaths,
        *,
        client: httpx.Client | None = None,
    ) -> None:
        self.runtime = runtime
        self.client = client

    def _client(self) -> httpx.Client:
        return self.client or httpx.Client(
            follow_redirects=True,
            timeout=httpx.Timeout(120.0),
            headers={"User-Agent": "GlycoRNAScout/0.3"},
        )

    def plan(
        self,
        workflow: str,
        species: str,
        output_dir: str | Path,
        *,
        allow_network: bool = True,
    ) -> AutoBuildPlan:
        """Resolve official Ensembl URLs for one supported workflow."""
        name = workflow
        workflow = get_workflow(name).id
        if workflow not in ENSEMBL_ONLY_WORKFLOWS:
            raise ReferenceError(
                f"{name} requires cross-database sources and an explicit auto-build YAML"
            )
        destination = normalize_absolute_path(
            output_dir,
            error_type=ReferenceError,
            context="Ensembl auto-build output directory",
        )
        if not allow_network:
            raise ReferenceError(
                "Offline Ensembl planning requires an explicit auto-build YAML. "
                f"Reuse {destination / 'auto-build.yml'} or pass --spec."
            )
        client = self._client()
        try:
            genome = resolve_genome(species, client)
            compiler_slug = _compiler_slug(genome.slug)
            roles = ["genome", "gtf"]
            if workflow in {"AMOUR", "SCOOPS-seq", "GalNAz-ONT-glycoRNA-profiling"}:
                roles.extend(["cdna", "ncrna"])
            release = f"https://ftp.ensembl.org/pub/release-{genome.release}/"
            fasta = f"{release}fasta/{genome.slug}"
            annotation = f"{release}gtf/{genome.slug}"
            filenames = {
                "genome": f"{genome.filename_prefix}.{genome.assembly}.dna.toplevel.fa.gz",
                "gtf": f"{genome.filename_prefix}.{genome.assembly}.{genome.release}.gtf.gz",
                "cdna": f"{genome.filename_prefix}.{genome.assembly}.cdna.all.fa.gz",
                "ncrna": f"{genome.filename_prefix}.{genome.assembly}.ncrna.fa.gz",
            }
            urls = {
                "genome": f"{fasta}/dna/{filenames['genome']}",
                "gtf": f"{annotation}/{filenames['gtf']}",
                "cdna": f"{fasta}/cdna/{filenames['cdna']}",
                "ncrna": f"{fasta}/ncrna/{filenames['ncrna']}",
            }
            sources: list[SourcePlanItem] = []
            for role in roles:
                candidates = [urls[role]]
                if role == "gtf":
                    candidates.insert(
                        0,
                        f"{annotation}/{genome.filename_prefix}.{genome.assembly}."
                        f"{genome.release}.chr_patch_hapl_scaff.gtf.gz",
                    )
                url = _available_url(client, candidates, role)
                filename = url.rsplit("/", 1)[-1]
                sources.append(
                    SourcePlanItem(
                        source_id=f"ensembl-{compiler_slug}-{role}",
                        role=f"source__ensembl-{compiler_slug}-{role}",
                        name=filename,
                        format="FASTA.GZ" if role != "gtf" else "GTF.GZ",
                        urls=[url],
                        destination=f"source/{filename}",
                        filenames=[filename],
                        database="Ensembl",
                        release=str(genome.release),
                        assembly=genome.assembly,
                        accession=genome.assembly_accession,
                        checksum_status="dynamic",
                    )
                )
            if workflow == "Surface-FISHseq":
                adapter = Path(__file__).with_name("resources") / "surface-seq-adapter.fa"
                sources.append(
                    SourcePlanItem(
                        source_id="adapter",
                        role="source__adapter",
                        name=adapter.name,
                        format="FASTA",
                        multiple=False,
                        destination=f"source/{adapter.name}",
                        filenames=[adapter.name],
                        provider="local",
                        local_source=str(adapter),
                        sha256=_sha256(adapter),
                        checksum_status="pinned",
                    )
                )
            return AutoBuildPlan(
                workflow=workflow,
                species=_species_resolution(species, genome, compiler_slug),
                assembly=genome.assembly,
                output_dir=destination,
                sources=sources,
                source_metadata={
                    "builder": "ensembl",
                    "provider": "Ensembl",
                    "ensembl_slug": genome.slug,
                    "scientific_name": genome.scientific_name,
                    "assembly_accession": genome.assembly_accession,
                    "release": genome.release,
                    "taxonomy_id": genome.taxonomy_id,
                    "integrity_policy": (
                        "Ensembl URLs are release-pinned; content is verified after first download"
                    ),
                },
            )
        finally:
            if self.client is None:
                client.close()

    def build(
        self,
        plan: AutoBuildPlan,
        sources: dict[str, Path | list[Path]],
    ) -> Path:
        """Compile downloaded Ensembl sources into a task-ready source-only ZIP."""
        if plan.workflow not in ENSEMBL_ONLY_WORKFLOWS:
            raise ReferenceError(
                f"{workflow_by_id(plan.workflow).name} requires a cross-database compiler"
            )
        stage = plan.output_dir / "ensembl-build"
        receipts = stage / "result/source-receipts"
        source_specs: dict[str, dict[str, object]] = {}
        source_receipts: dict[Path, str] = {}
        role_paths: dict[str, Path] = {}
        compiler_slug = _compiler_slug(plan.species.canonical)
        metadata = plan.source_metadata
        assembly_accession = str(metadata.get("assembly_accession") or "").strip()
        release = str(metadata.get("release") or "").strip()
        if not assembly_accession or not release:
            raise ReferenceError(
                "Ensembl auto-build requires assembly_accession and release in the "
                "auto-build specification"
            )
        try:
            taxonomy_id = int(str(metadata.get("taxonomy_id") or "0"))
        except (TypeError, ValueError) as error:
            raise ReferenceError("Ensembl auto-build taxonomy_id must be an integer") from error
        for item in plan.sources:
            role = _source_role(item)
            if item.role not in sources:
                raise ReferenceError(f"Ensembl source is missing from the download map: {role}")
            value = sources[item.role]
            path = normalize_absolute_path(
                value[0] if isinstance(value, list) else value,
                error_type=ReferenceError,
                context=f"Ensembl source {role}",
            )
            require_regular_file(
                path,
                error_type=ReferenceError,
                context=f"Ensembl source {role}",
            )
            validate_utf8_source(
                path,
                source_format=item.format,
                error_type=ReferenceError,
                context=f"Ensembl source {role}",
            )
            role_paths[role] = path
            if item.provider == "local":
                continue
            source_id = f"ensembl-{compiler_slug}-{role}"
            spec: dict[str, object] = {
                "role": role,
                "path": item.name,
                "format": item.format,
                "database": "Ensembl",
                "release": release,
            }
            if source_id in source_specs:
                raise ReferenceError(f"Duplicate Ensembl source role: {role}")
            source_specs[source_id] = spec
            source_receipts[receipts / f"{source_id}.json"] = (
                json.dumps(
                    {
                        "spec": spec,
                        "path": str(path.resolve()),
                        "sha256": _sha256(path),
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n"
            )
        compile_root = (
            self.runtime.glycoserver_root / "glycoserver/source_compiler/01-build-reference/script"
        )
        try:
            prepare = _module(
                "glycornascout_ensembl_prepare",
                compile_root / "prepare-ensembl.py",
            )
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            message = public_native_label(str(error))
            raise ReferenceError(f"Could not load the Ensembl compiler: {message}") from None
        slug = compiler_slug
        spec = {
            "species": slug,
            "assembly": plan.assembly,
            "assembly_accession": assembly_accession,
            "release": release,
            "provider": str(metadata.get("provider") or "Ensembl"),
            "taxid": taxonomy_id,
        }
        try:
            with OutputDirectoryTransaction(plan.output_dir, error_type=ReferenceError):
                receipts.mkdir(parents=True, exist_ok=True)
                for receipt, text in source_receipts.items():
                    write_text_atomic(
                        receipt,
                        text,
                        error_type=ReferenceError,
                        context=f"Ensembl source receipt {receipt.name}",
                    )
                with activated_runtime(self.runtime):
                    prepare.prepare(
                        spec,
                        stage,
                        source_specs,
                        annotation_only=plan.workflow in {"Surface-FISHseq", "MERR-HRP-seq"},
                    )
                common = stage / "result/common/ensembl/complete-v2" / slug
                role_files: dict[str, Path]
                if plan.workflow == "Surface-FISHseq":
                    role_files = {
                        "genome": common / "genome.fa",
                        "gtf": common / "annotation.gtf",
                        "adapter": role_paths["adapter"],
                    }
                elif plan.workflow == "MERR-HRP-seq":
                    role_files = {
                        "genome": common / "genome.fa",
                        "gtf": common / "annotation.gtf",
                    }
                elif plan.workflow in {"AMOUR", "SCOOPS-seq"}:
                    role_files = {
                        "transcripts": common / "transcripts.fa",
                        "tx2gene": common / "tx2gene.tsv",
                        "tx2type": common / "tx2type.tsv",
                    }
                elif plan.workflow == "GalNAz-ONT-glycoRNA-profiling":
                    role_files = {
                        "genome": common / "genome.fa",
                        "transcripts": common / "transcripts.fa",
                        "tx2gene": common / "tx2gene.tsv",
                    }
                else:  # pragma: no cover - guarded above
                    raise ReferenceError(f"Unsupported Ensembl-only workflow: {plan.workflow}")
                missing = [role for role, path in role_files.items() if not path.is_file()]
                if missing:
                    raise ReferenceError("Ensembl compilation omitted roles: " + ", ".join(missing))
                files: list[dict[str, object]] = []
                for role, path in role_files.items():
                    files.append(
                        {
                            "role": role,
                            "path": path.name,
                            "format": (
                                "FASTA" if path.suffix in {".fa", ".fasta", ".fna"} else "TSV"
                            ),
                            "required": True,
                            "sha256": _sha256(path),
                        }
                    )
                manifest: dict[str, object] = {
                    "contract_version": 3,
                    "workflow_id": plan.workflow,
                    "species": "custom",
                    "assembly": plan.assembly,
                    "reference_root": "reference",
                    "reference_snapshot": "auto-build-ensembl-v1",
                    "source_species": compiler_slug,
                    "files": files,
                }
                output = plan.output_dir / f"{plan.workflow}-custom-reference.zip"
                partial = output.with_suffix(".part")
                partial.unlink(missing_ok=True)
                try:
                    with zipfile.ZipFile(
                        partial,
                        "w",
                        compression=zipfile.ZIP_STORED,
                        allowZip64=True,
                    ) as archive:
                        archive.writestr(
                            "web-reference.json",
                            json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                        )
                        for path in role_files.values():
                            archive.write(path, f"{manifest['reference_root']}/{path.name}")
                    partial.replace(output)
                finally:
                    partial.unlink(missing_ok=True)
                return public_reference_bundle(output, plan.workflow)
        except ReferenceError:
            raise
        except (
            OSError,
            UnicodeError,
            KeyError,
            TypeError,
            ValueError,
            zipfile.BadZipFile,
        ) as error:
            message = public_native_label(str(error))
            raise ReferenceError(f"Ensembl reference build failed: {message}") from None


def _compiler_slug(value: str) -> str:
    """Return the lower-case hyphenated species token accepted by the native compiler."""
    slug = "-".join(part for part in value.strip().casefold().replace("_", "-").split("-") if part)
    if not re.fullmatch(r"[a-z0-9-]+", slug):
        raise ReferenceError(f"Unsafe Ensembl compiler species slug: {value!r}")
    return slug


def _source_role(item: SourcePlanItem) -> str:
    """Recover the provider source role from automatic or user-authored plans."""
    candidates = [item.source_id.rsplit("-", 1)[-1], item.role.removeprefix("source__")]
    for candidate in candidates:
        for role in ENSEMBL_SOURCE_ROLES:
            if candidate == role or candidate.endswith("-" + role):
                return role
    raise ReferenceError(f"Could not map auto-build source {item.source_id!r} to an Ensembl role")


def _species_resolution(
    value: str,
    genome: EnsemblGenome,
    compiler_slug: str,
) -> SpeciesResolution:
    """Avoid importing the public resolver's optional network client here."""
    from glycornascout.autobuild import SpeciesResolution

    return SpeciesResolution(
        requested=value,
        canonical=compiler_slug,
        scientific_name=genome.scientific_name,
        aliases=tuple(dict.fromkeys((value, genome.scientific_name, genome.slug, compiler_slug))),
        core=False,
    )
