"""Automatic Ensembl-only reference construction for non-core species."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import re
import shutil
import zipfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING

import httpx

from glycornascout.autobuild import AutoBuildPlan, SourcePlanItem
from glycornascout.catalog import GENERAL_PIPELINE, get_workflow, workflow_by_id
from glycornascout.errors import (
    MissingReferenceRolesError,
    ReferenceError,
    ReferenceProviderUnavailableError,
    SpeciesResolutionError,
)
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
    GENERAL_PIPELINE,
}
ENSEMBL_SOURCE_ROLES = {"genome", "gtf", "cdna", "ncrna", "adapter"}
ENSEMBL_TRANSCRIPT_WORKFLOWS = {
    "AMOUR",
    "SCOOPS-seq",
    "GalNAz-ONT-glycoRNA-profiling",
    GENERAL_PIPELINE,
}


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
        raise ReferenceProviderUnavailableError(
            f"Ensembl species resolution failed: {error}"
        ) from error
    if response.status_code in {400, 404}:
        raise SpeciesResolutionError(
            f"Ensembl does not list {value!r}. Supply a scientific name, an Ensembl "
            "species slug, or an explicit auto-build YAML."
        )
    if response.status_code >= 500 or response.status_code == 429:
        raise ReferenceProviderUnavailableError(
            f"Ensembl species resolution is unavailable (HTTP {response.status_code}). "
            "Retry later or supply an explicit auto-build YAML."
        )
    try:
        response.raise_for_status()
        genome = response.json()
    except (httpx.HTTPError, ValueError) as error:
        raise ReferenceProviderUnavailableError(
            f"Ensembl species resolution failed: {error}"
        ) from error
    try:
        software = client.get(
            "https://rest.ensembl.org/info/software",
            params={"content-type": "application/json"},
        )
    except httpx.HTTPError as error:
        raise ReferenceProviderUnavailableError(
            f"Ensembl release lookup failed: {error}"
        ) from error
    if software.status_code != 200:
        raise ReferenceProviderUnavailableError(
            f"Ensembl release lookup is unavailable (HTTP {software.status_code}). "
            "Retry later or supply an explicit auto-build YAML."
        )
    try:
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
            raise ReferenceProviderUnavailableError(
                f"Ensembl source check failed for {role}: {error}"
            ) from error
        if response.status_code == 429 or response.status_code >= 500:
            raise ReferenceProviderUnavailableError(
                f"Ensembl source check is unavailable for {role} "
                f"(HTTP {response.status_code}). Retry later or supply an explicit "
                "auto-build YAML."
            )
        if response.status_code == 200:
            return url
    raise MissingReferenceRolesError(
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
            if workflow in ENSEMBL_TRANSCRIPT_WORKFLOWS:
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
            if item.provider == "local" and role == "adapter":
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
                        "rna_coordinates": common / "rna_coordinates.tsv",
                    }
                elif plan.workflow == GENERAL_PIPELINE:
                    role_files = _general_reference_roles(
                        common,
                        stage / "result/common/general" / slug,
                    )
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
                if plan.workflow == GENERAL_PIPELINE:
                    normalized_release = str(metadata.get("release") or "").strip()
                    scientific_name = str(
                        metadata.get("scientific_name") or plan.species.scientific_name
                    ).strip()
                    manifest.update(
                        {
                            "pipeline_id": "general",
                            "scientific_name": scientific_name,
                            "species_label": scientific_name,
                            "provider": str(metadata.get("provider") or "Ensembl"),
                            "assembly_accession": assembly_accession,
                            "release": normalized_release,
                            "reference": "auto-build-ensembl",
                            "reference_source": "auto-build",
                            "reference_revision": f"ensembl-release-{normalized_release}",
                        }
                    )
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
                if plan.workflow == GENERAL_PIPELINE:
                    return output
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


def _general_reference_roles(common: Path, destination: Path) -> dict[str, Path]:
    """Convert one compiled Ensembl library into the five General source roles."""
    transcripts = common / "transcripts.fa"
    coordinates_path = common / "rna_coordinates.tsv"
    for path in (transcripts, coordinates_path):
        if not path.is_file():
            raise MissingReferenceRolesError(
                f"Ensembl compilation omitted General source: {path.name}"
            )
    sequences: dict[str, tuple[int, str]] = {}
    identity: str | None = None
    length = 0
    digest = hashlib.sha256()

    def finish() -> None:
        if identity is None:
            return
        if not length:
            raise ReferenceError(f"Ensembl transcript sequence is empty: {identity}")
        if identity in sequences:
            raise ReferenceError(f"Duplicate Ensembl transcript sequence: {identity}")
        sequences[identity] = (length, digest.hexdigest())

    with transcripts.open("r", encoding="utf-8") as handle:
        for raw in handle:
            if raw.startswith(">"):
                finish()
                header = raw[1:].strip()
                identity = header.split()[0] if header else ""
                if not identity:
                    raise ReferenceError("Ensembl transcript FASTA has an empty identifier")
                length = 0
                digest = hashlib.sha256()
            else:
                sequence = "".join(raw.split()).upper().replace("U", "T")
                if not sequence:
                    continue
                if identity is None or re.search("[^ACGTNRYKMSWBDHV]", sequence):
                    raise ReferenceError(
                        "Ensembl transcript FASTA contains an invalid sequence record"
                    )
                length += len(sequence)
                digest.update(sequence.encode("ascii"))
    finish()
    if not sequences:
        raise ReferenceError("Ensembl transcript FASTA contains no RNA records")

    with coordinates_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "reference_id",
            "reference_role",
            "reference_sha256",
            "gene_id",
            "rna_name",
            "rna_type",
            "sequence_length",
            "chrom",
            "start_0",
            "end_exclusive",
            "strand",
            "assembly",
            "location_kind",
            "location_scope",
            "source",
            "reason",
            "sequence_origin",
            "source_annotations",
        }
        missing = sorted(required - set(reader.fieldnames or ()))
        if missing:
            raise ReferenceError("Ensembl coordinate export lacks columns: " + ", ".join(missing))
        rows: dict[str, dict[str, str]] = {}
        for row in reader:
            transcript_id = (row.get("reference_id") or "").strip()
            if not transcript_id or transcript_id in rows:
                raise ReferenceError(
                    f"Duplicate or empty Ensembl coordinate identity: {transcript_id!r}"
                )
            if row.get("reference_role") != "transcripts":
                raise ReferenceError(
                    f"Unexpected reference role for Ensembl transcript: {transcript_id}"
                )
            rows[transcript_id] = row
    if set(rows) != set(sequences):
        missing_rows = sorted(set(sequences) - set(rows))
        missing_fasta = sorted(set(rows) - set(sequences))
        raise ReferenceError(
            "Ensembl transcript FASTA and coordinate export differ; "
            f"missing coordinates={missing_rows[:3]}, missing FASTA={missing_fasta[:3]}"
        )

    destination.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(transcripts, destination / "transcripts.fa")
    shutil.copyfile(coordinates_path, destination / "rna_coordinates.tsv")
    family_rows: list[dict[str, str]] = []
    metadata_rows: list[dict[str, object]] = []
    catalog_rows: list[dict[str, object]] = []
    for transcript_id, row in rows.items():
        observed_length, observed_digest = sequences[transcript_id]
        if (
            str(row.get("sequence_length") or "") != str(observed_length)
            or str(row.get("reference_sha256") or "").lower() != observed_digest
        ):
            raise ReferenceError(
                f"Ensembl coordinate sequence digest differs for transcript: {transcript_id}"
            )
        gene_id = str(row.get("gene_id") or "").strip()
        rna_name = str(row.get("rna_name") or "").strip()
        rna_type = str(row.get("rna_type") or "").strip()
        reason = str(row.get("reason") or "").strip()
        if not gene_id or not rna_name or not rna_type:
            raise ReferenceError(
                f"Ensembl annotation identity is incomplete for transcript: {transcript_id}"
            )
        location_kind = str(row.get("location_kind") or "").strip()
        if location_kind not in {"genomic", "rna_reference", "reference_sequence"}:
            raise ReferenceError(
                f"Ensembl transcript has an unknown coordinate system: {transcript_id}"
            )
        genomic = location_kind == "genomic"
        if not genomic and not reason:
            raise ReferenceError(
                f"Non-genomic Ensembl transcript lacks a specific reason: {transcript_id}"
            )
        family_rows.append({"transcript_id": transcript_id, "family": gene_id})
        metadata_rows.append(
            {
                "transcript_id": transcript_id,
                "gene_id": gene_id,
                "rna_name": rna_name,
                "rna_type": rna_type,
                "length": observed_length,
                "sequence_sha256": observed_digest,
                "assembly": row.get("assembly", ""),
                "location_kind": location_kind,
                "location_scope": row.get("location_scope", ""),
                "chrom": row.get("chrom", ""),
                "start_0": row.get("start_0", ""),
                "end_exclusive": row.get("end_exclusive", ""),
                "strand": row.get("strand", ""),
                "source": row.get("source", ""),
                "reason": reason,
                "sequence_origin": row.get("sequence_origin", ""),
                "source_annotations": row.get("source_annotations", ""),
            }
        )
        catalog_rows.append(
            {
                "reference_id": transcript_id,
                "rna_name": rna_name,
                "rna_type": rna_type,
                "sequence_length": observed_length,
                "sequence_sha256": observed_digest,
                "valid_genomic_occurrences": 1 if genomic else 0,
                "alignment_eligible": "True",
                "reason": "" if genomic else reason,
                "alternate_reference_ids": "[]",
            }
        )

    def write_table(
        name: str,
        columns: list[str],
        values: Sequence[Mapping[str, object]],
    ) -> Path:
        path = destination / name
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=columns,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(values)
        return path

    return {
        "transcripts": destination / "transcripts.fa",
        "transcript_family": write_table(
            "transcript_family.tsv", ["transcript_id", "family"], family_rows
        ),
        "rna_metadata": write_table(
            "rna_metadata.tsv",
            [
                "transcript_id",
                "gene_id",
                "rna_name",
                "rna_type",
                "length",
                "sequence_sha256",
                "assembly",
                "location_kind",
                "location_scope",
                "chrom",
                "start_0",
                "end_exclusive",
                "strand",
                "source",
                "reason",
                "sequence_origin",
                "source_annotations",
            ],
            metadata_rows,
        ),
        "rna_coordinates": destination / "rna_coordinates.tsv",
        "rna_catalog": write_table(
            "rna_catalog.tsv",
            [
                "reference_id",
                "rna_name",
                "rna_type",
                "sequence_length",
                "sequence_sha256",
                "valid_genomic_occurrences",
                "alignment_eligible",
                "reason",
                "alternate_reference_ids",
            ],
            catalog_rows,
        ),
    }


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
