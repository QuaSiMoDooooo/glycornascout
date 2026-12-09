"""Cross-database species resolution and reference source planning."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

import httpx
import yaml

from glycornascout.catalog import get_workflow, workflow_by_id
from glycornascout.errors import ConfigurationError, ReferenceError
from glycornascout.runtime import RuntimePaths, activated_runtime

SPECIES_ALIASES: dict[str, tuple[str, ...]] = {
    "human": (
        "human",
        "homo sapiens",
        "homo_sapiens",
        "hs",
        "hg38",
        "grch38",
    ),
    "mouse": ("mouse", "mus musculus", "mus_musculus", "mm", "mm10", "mm39", "grcm39"),
    "rat": ("rat", "rattus norvegicus", "rattus_norvegicus", "rn6", "grcr8"),
    "zebrafish": (
        "zebrafish",
        "danio rerio",
        "danio_rerio",
        "grc z11",
        "grcz11",
    ),
    "fruit-fly": (
        "fruit-fly",
        "fruit fly",
        "drosophila melanogaster",
        "drosophila_melanogaster",
        "dm6",
        "bdgp6",
    ),
    "yeast": ("yeast", "saccharomyces cerevisiae", "saccharomyces_cerevisiae", "r64"),
    "arabidopsis": (
        "arabidopsis",
        "arabidopsis thaliana",
        "arabidopsis_thaliana",
        "tair10",
    ),
}

COMBINED_SOURCES = {
    "source__rfam-family-fastas": "rfam.fa.gz",
    "source__rnacentral-metadata-pages": "rnacentral.json.gz",
}


def _verify_source(path: Path, item: SourcePlanItem) -> None:
    if not item.sha256:
        return
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != item.sha256.casefold():
        raise ReferenceError(f"SHA-256 mismatch for {item.source_id}: {path.name}")


def _source_filename(filename: str) -> str:
    if (
        not filename
        or filename in {".", ".."}
        or Path(filename).name != filename
        or "\\" in filename
    ):
        raise ReferenceError(f"Unsafe source filename: {filename!r}")
    return filename


def _metadata_page(page: Any, seen: set[str], total: int | None) -> int:
    if not isinstance(page, dict) or not isinstance(page.get("entries"), list):
        raise ReferenceError("RNAcentral returned an invalid metadata response")
    hits = page.get("hitCount")
    if type(hits) is not int or hits < 1 or (total is not None and total != hits):
        raise ReferenceError("RNAcentral returned an invalid or changing hit count")
    for entry in page["entries"]:
        name = entry.get("id") if isinstance(entry, dict) else None
        if not isinstance(name, str) or not name or name in seen:
            raise ReferenceError("RNAcentral metadata contains a missing or duplicate record ID")
        seen.add(name)
    return hits


@dataclass(frozen=True)
class SpeciesResolution:
    """Canonical and provider-facing species identity."""

    requested: str
    canonical: str
    scientific_name: str
    aliases: tuple[str, ...]
    core: bool

    def as_dict(self) -> dict[str, object]:
        """Return a serializable record."""
        return asdict(self)


@dataclass
class SourcePlanItem:
    """One upstream source required by an auto-build plan."""

    source_id: str
    role: str
    name: str
    format: str
    urls: list[str] = field(default_factory=list)
    sha256: str = ""
    multiple: bool = False
    destination: str = ""
    reason: str = ""
    filenames: list[str] = field(default_factory=list)
    provider: str = "url"
    local_source: str | None = None

    @property
    def resolvable(self) -> bool:
        """Return whether the source can be resolved without manual editing."""
        if self.provider == "local":
            return bool(self.local_source and Path(self.local_source).is_file())
        return bool(self.urls) and all(self.urls)


@dataclass
class AutoBuildPlan:
    """Resolved source list and whether it can be downloaded without user input."""

    workflow: str
    species: SpeciesResolution
    assembly: str
    output_dir: Path
    sources: list[SourcePlanItem]
    manual_required: list[str] = field(default_factory=list)
    source_metadata: dict[str, object] = field(default_factory=dict)

    @property
    def executable(self) -> bool:
        """Return whether every source has an explicit URL."""
        return bool(self.sources) and not self.manual_required

    def as_dict(self) -> dict[str, object]:
        """Return a serializable plan."""
        payload = asdict(self)
        payload["species"] = self.species.as_dict()
        payload["output_dir"] = str(self.output_dir)
        payload["executable"] = self.executable
        payload["workflow_name"] = workflow_by_id(self.workflow).name
        return payload


def normalize_name(value: str) -> str:
    """Normalize a scientific or common species name for alias matching."""
    return " ".join(value.strip().casefold().replace("_", " ").replace("-", " ").split())


def resolve_species(name: str, runtime: RuntimePaths | None = None) -> SpeciesResolution:
    """Resolve a common name, scientific name, assembly alias or core taxonomy."""
    normalized = normalize_name(name)
    for canonical, aliases in SPECIES_ALIASES.items():
        if normalized in {normalize_name(alias) for alias in aliases}:
            scientific = canonical.replace("-", " ").title()
            scientific = {
                "human": "Homo sapiens",
                "mouse": "Mus musculus",
                "rat": "Rattus norvegicus",
                "zebrafish": "Danio rerio",
                "fruit-fly": "Drosophila melanogaster",
                "yeast": "Saccharomyces cerevisiae",
                "arabidopsis": "Arabidopsis thaliana",
            }[canonical]
            return SpeciesResolution(name, canonical, scientific, aliases, True)
    if runtime is not None:
        with activated_runtime(runtime):
            from glycoserver.source_compiler import source_contract

            for row in source_contract.config("species.json"):
                values = {
                    normalize_name(row["species"]),
                    normalize_name(row.get("scientific_name", "")),
                }
                if normalized in values:
                    return SpeciesResolution(
                        name,
                        row["species"],
                        row.get("scientific_name", row["species"]),
                        tuple(filter(None, (row["species"], row.get("scientific_name", "")))),
                        bool(row.get("core")),
                    )
    slug = re_slug(name)
    return SpeciesResolution(name, slug, name.strip(), (name,), False)


def re_slug(value: str) -> str:
    """Create a conservative provider slug from a free-text species name."""
    text = normalize_name(value).replace(" ", "_")
    safe = "".join(character for character in text if character.isalnum() or character in "._-")
    return safe or "custom-species"


class SpeciesAliasResolver:
    """Resolve aliases and optionally query Ensembl for a scientific name."""

    def __init__(
        self,
        runtime: RuntimePaths | None = None,
        *,
        client: httpx.Client | None = None,
    ) -> None:
        self.runtime = runtime
        self.client = client

    def resolve(self, value: str) -> SpeciesResolution:
        """Resolve an alias using local sources first."""
        return resolve_species(value, self.runtime)

    def resolve_ensembl(self, value: str) -> SpeciesResolution:
        """Resolve a species through the official Ensembl REST endpoint."""
        local = self.resolve(value)
        if local.core:
            return local
        client = self.client or httpx.Client(
            timeout=httpx.Timeout(30.0),
            headers={"User-Agent": "GlycoRNAScout/0.1"},
        )
        try:
            response = client.get(
                "https://rest.ensembl.org/lookup/name/" + httpx.URL(value).path.rsplit("/", 1)[-1],
                params={"content-type": "application/json"},
            )
            if response.status_code == 404:
                raise ReferenceError(
                    f"Ensembl could not resolve species {value!r}. "
                    "Supply an explicit auto-build YAML."
                )
            response.raise_for_status()
            payload = response.json()
        except httpx.HTTPError as error:
            raise ReferenceError(f"Ensembl species resolution failed: {error}") from error
        finally:
            if self.client is None:
                client.close()
        scientific = payload.get("name") or payload.get("species") or value
        canonical = re_slug(payload.get("species") or scientific)
        return SpeciesResolution(value, canonical, scientific, (value, scientific), False)


class AutoBuildManager:
    """Build an explicit source plan and download declared original files."""

    def __init__(self, runtime: RuntimePaths) -> None:
        self.runtime = runtime

    def resolve(self, value: str) -> SpeciesResolution:
        """Resolve a species without network access."""
        return resolve_species(value)

    def plan(
        self,
        workflow_name: str,
        species_name: str,
        output_dir: str | Path,
        *,
        spec_file: str | Path | None = None,
    ) -> AutoBuildPlan:
        """Create a source plan from the frozen Web contract or explicit YAML."""
        workflow = get_workflow(workflow_name)
        species = self.resolve(species_name)
        destination = Path(output_dir).expanduser().resolve()
        if spec_file is not None:
            return self._explicit_plan(workflow.id, species, destination, Path(spec_file))
        if not species.core:
            from glycornascout.ensembl_autobuild import (
                ENSEMBL_ONLY_WORKFLOWS,
                EnsemblOnlyBuilder,
            )

            if workflow.id in ENSEMBL_ONLY_WORKFLOWS:
                return EnsemblOnlyBuilder(self.runtime).plan(
                    workflow.name,
                    species_name,
                    destination,
                )
            template = self.manual_template(
                workflow.name,
                species,
                "The species is outside the seven registered genomes. Fill provider URLs.",
            )
            return AutoBuildPlan(
                workflow=workflow.id,
                species=species,
                assembly="",
                output_dir=destination,
                sources=template,
                manual_required=[
                    item.source_id for item in template if item.reason and not item.urls
                ],
            )
        with activated_runtime(self.runtime):
            from glycoserver.source_compiler import source_contract

            spec = source_contract.species_spec(species.canonical)
            rows = source_contract.requirements(workflow.id, species.canonical)
            from glycoserver import rfam_sources

            rfam = rfam_sources.family_details(workflow.id, species.canonical)
        sources: list[SourcePlanItem] = []
        missing: list[str] = []
        for row in rows:
            urls: list[str] = []
            filenames: list[str] = []
            provider = "url"
            local_source = None
            if row["source_id"] == "rfam-family-fastas":
                provider = "rfam"
                filenames = [item["filename"] for item in rfam]
                urls = [rfam_sources.DIRECTORY_URL + filename for filename in filenames]
            elif row["source_id"] == "rnacentral-metadata-pages":
                provider = "rnacentral-pages"
                from glycoserver import rnacentral_sources

                urls = [rnacentral_sources.source_url(species.canonical)]
                filenames = ["RNAcentral-response-pages.json"]
            elif row.get("source_url"):
                urls = [row["source_url"]]
                filenames = [row["name"]]
            elif row["source_id"] == "adapter":
                from glycoserver.reference_contracts import prepared_sources

                local_source = str(prepared_sources(workflow.id, species.canonical)["adapter"])
                provider = "local"
                filenames = [row["name"]]
            item = SourcePlanItem(
                source_id=row["source_id"],
                role=row["role"],
                name=row["name"],
                format=row["format"],
                urls=urls,
                multiple=bool(row.get("multiple")),
                destination=f"source/{filenames[0] if filenames else row['name']}",
                reason=""
                if urls or local_source
                else "The frozen source contract has no direct URL.",
                filenames=filenames,
                provider=provider,
                local_source=local_source,
            )
            if not item.resolvable:
                missing.append(item.source_id)
            sources.append(item)
        return AutoBuildPlan(
            workflow=workflow.id,
            species=species,
            assembly=spec["assembly"],
            output_dir=destination,
            sources=sources,
            manual_required=missing,
        )

    def _explicit_plan(
        self,
        workflow: str,
        species: SpeciesResolution,
        output_dir: Path,
        spec_file: Path,
    ) -> AutoBuildPlan:
        if not spec_file.is_file():
            raise ConfigurationError(f"Auto-build specification does not exist: {spec_file}")
        try:
            payload = yaml.safe_load(spec_file.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, yaml.YAMLError) as error:
            raise ConfigurationError(f"Invalid auto-build specification: {error}") from error
        if not isinstance(payload, dict):
            raise ConfigurationError("Auto-build specification must be a YAML object")
        declared_workflow = payload.get("workflow")
        if not isinstance(declared_workflow, str) or get_workflow(declared_workflow).id != workflow:
            raise ConfigurationError("Auto-build workflow differs from the analysis workflow")
        declared_species = payload.get("species")
        if declared_species is not None and (
            not isinstance(declared_species, str)
            or self.resolve(declared_species).canonical != species.canonical
        ):
            raise ConfigurationError("Auto-build species differs from the analysis species")
        assembly = payload.get("assembly")
        if not isinstance(assembly, str) or not 1 <= len(assembly.strip()) <= 120:
            raise ConfigurationError("Explicit auto-build requires an assembly label")
        rows = payload.get("sources")
        if not isinstance(rows, list) or not rows:
            raise ConfigurationError("Auto-build specification requires a sources list")
        sources: list[SourcePlanItem] = []
        missing: list[str] = []
        for index, row in enumerate(rows, 1):
            if not isinstance(row, dict):
                raise ConfigurationError(f"auto-build sources[{index}] must be an object")
            urls = row.get("urls", [])
            if isinstance(urls, str):
                urls = [urls]
            if not isinstance(urls, list) or not all(isinstance(url, str) for url in urls):
                raise ConfigurationError(f"auto-build sources[{index}].urls must be strings")
            filenames = row.get("filenames", [])
            if isinstance(filenames, str):
                filenames = [filenames]
            if not isinstance(filenames, list) or not all(
                isinstance(filename, str) for filename in filenames
            ):
                raise ConfigurationError(f"auto-build sources[{index}].filenames must be strings")
            item = SourcePlanItem(
                source_id=str(row.get("source_id") or f"source-{index}"),
                role=str(row.get("role") or ""),
                name=str(row.get("name") or ""),
                format=str(row.get("format") or ""),
                urls=urls,
                sha256=str(row.get("sha256") or ""),
                multiple=bool(row.get("multiple")),
                destination=str(row.get("destination") or f"source/{row.get('name', index)}"),
                reason=str(row.get("reason") or ""),
                filenames=filenames,
                provider=str(row.get("provider") or "url"),
                local_source=row.get("local_source"),
            )
            if not item.resolvable:
                missing.append(item.source_id)
            sources.append(item)
        return AutoBuildPlan(
            workflow=workflow,
            species=species,
            assembly=assembly.strip(),
            output_dir=output_dir,
            sources=sources,
            manual_required=missing,
            source_metadata=_explicit_source_metadata(payload),
        )

    def manual_template(
        self,
        workflow_name: str,
        species: SpeciesResolution,
        reason: str,
    ) -> list[SourcePlanItem]:
        """Create unresolved source rows for user-edited YAML."""
        workflow_id = get_workflow(workflow_name).id
        from glycornascout.prepared_roles import (
            REQUIRED_ROLES,
            output_format,
            template_name,
        )

        return [
            SourcePlanItem(
                source_id=role,
                role=f"source__{role}",
                name=template_name(role),
                format=output_format(role),
                reason=reason,
            )
            for role in REQUIRED_ROLES[workflow_id]
        ]

    def write_spec(self, plan: AutoBuildPlan, path: str | Path) -> Path:
        """Write a user-editable auto-build YAML matching the plan."""
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        payload: dict[str, Any] = {
            "schema_version": 1,
            "workflow": workflow_by_id(plan.workflow).name,
            "species": plan.species.scientific_name,
            "assembly": plan.assembly or "custom-assembly",
            **plan.source_metadata,
            "sources": [
                {
                    "source_id": item.source_id,
                    "role": item.role,
                    "name": item.name,
                    "format": item.format,
                    "urls": item.urls,
                    "sha256": item.sha256,
                    "multiple": item.multiple,
                    "destination": item.destination,
                    "reason": item.reason,
                    "filenames": item.filenames,
                    "provider": item.provider,
                    "local_source": item.local_source,
                }
                for item in plan.sources
            ],
        }
        destination.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
        return destination

    def download(self, plan: AutoBuildPlan, *, overwrite: bool = False) -> list[Path]:
        """Download every resolved source and return the flattened file list."""
        mapping = self.download_plan(plan, overwrite=overwrite)
        return [
            path
            for value in mapping.values()
            for path in (value if isinstance(value, list) else [value])
        ]

    def download_plan(
        self,
        plan: AutoBuildPlan,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> dict[str, Path | list[Path]]:
        """Download sources and retain the role-to-file mapping for compilation."""
        if not plan.executable:
            raise ReferenceError(
                "Auto-build still needs explicit URLs for: "
                + ", ".join(plan.manual_required)
                + ". Generate and edit the YAML template."
            )
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        mapping: dict[str, Path | list[Path]] = {}
        with httpx.Client(
            follow_redirects=True,
            timeout=httpx.Timeout(120.0),
            headers={"User-Agent": "GlycoRNAScout/0.1"},
        ) as client:
            for item in plan.sources:
                if item.role in mapping:
                    raise ReferenceError(
                        f"Original source role is specified more than once: {item.role}"
                    )
                if item.sha256 and (
                    not re.fullmatch(r"[0-9a-fA-F]{64}", item.sha256)
                    or (item.provider != "local" and len(item.urls) != 1)
                    or item.provider == "rnacentral-pages"
                ):
                    raise ReferenceError(
                        f"{item.source_id}: sha256 requires one source file and 64 hex digits"
                    )
                if item.provider == "local":
                    if item.local_source is None:
                        raise ReferenceError(f"Local source is missing: {item.source_id}")
                    source = Path(item.local_source)
                    filename = item.filenames[0] if item.filenames else source.name
                    target = plan.output_dir / "source" / _source_filename(filename)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    if source.resolve() != target.resolve() and (not target.exists() or overwrite):
                        partial = target.with_suffix(target.suffix + ".part")
                        try:
                            shutil.copy2(source, partial)
                            _verify_source(partial, item)
                            partial.replace(target)
                        finally:
                            partial.unlink(missing_ok=True)
                    else:
                        _verify_source(target, item)
                    mapping[item.role] = target
                    continue
                if item.provider == "rnacentral-pages":
                    mapping[item.role] = self._download_rnacentral_pages(
                        client, item, plan.output_dir, overwrite, allow_network
                    )
                    continue
                files = self._download_urls(
                    client,
                    item,
                    plan.output_dir,
                    overwrite,
                    allow_network,
                )
                mapping[item.role] = files if item.multiple else files[0]
        receipt = plan.output_dir / "source-download.json"
        receipt.write_text(
            json.dumps(
                {
                    "workflow": plan.workflow,
                    "species": plan.species.as_dict(),
                    "assembly": plan.assembly,
                    "sources": {
                        role: (
                            [str(path) for path in value] if isinstance(value, list) else str(value)
                        )
                        for role, value in mapping.items()
                    },
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
        return mapping

    def _download_urls(
        self,
        client: httpx.Client,
        item: SourcePlanItem,
        output_dir: Path,
        overwrite: bool,
        allow_network: bool,
    ) -> list[Path]:
        if not item.urls:
            raise ReferenceError(f"No URL is declared for {item.source_id}")
        if not item.multiple and len(item.urls) != 1:
            raise ReferenceError(f"{item.source_id}: provide one URL for this source role")
        if len(item.filenames) not in {0, len(item.urls)}:
            raise ReferenceError(f"{item.source_id}: filename count differs from URL count")
        result: list[Path] = []
        for index, url in enumerate(item.urls):
            filename = item.filenames[index] if item.filenames else Path(urlsplit(url).path).name
            target = output_dir / "source" / _source_filename(filename)
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists() and not overwrite:
                _verify_source(target, item)
                result.append(target)
                continue
            if not allow_network:
                raise ReferenceError(
                    f"Network download is disabled and source is not cached: "
                    f"{item.source_id}/{filename}"
                )
            partial = target.with_suffix(target.suffix + ".part")
            try:
                with client.stream("GET", url) as response:
                    response.raise_for_status()
                    with partial.open("wb") as stream:
                        for chunk in response.iter_bytes(8 * 1024 * 1024):
                            stream.write(chunk)
                _verify_source(partial, item)
                partial.replace(target)
            except (httpx.HTTPError, OSError) as error:
                raise ReferenceError(f"Download failed for {item.source_id}: {error}") from error
            finally:
                partial.unlink(missing_ok=True)
            result.append(target)
        return result

    def _download_rnacentral_pages(
        self,
        client: httpx.Client,
        item: SourcePlanItem,
        output_dir: Path,
        overwrite: bool,
        allow_network: bool,
    ) -> list[Path]:
        if len(item.urls) != 1:
            raise ReferenceError("RNAcentral pagination requires exactly one query URL")
        directory = output_dir / "source"
        directory.mkdir(parents=True, exist_ok=True)
        split = urlsplit(item.urls[0])
        query = dict(parse_qsl(split.query, keep_blank_values=True))
        try:
            size = int(query.get("size", "1000"))
        except ValueError as error:
            raise ReferenceError("RNAcentral query size must be an integer") from error
        if not 1 <= size <= 1000:
            raise ReferenceError("RNAcentral query size must be between 1 and 1000")
        query.update(size=str(size), start="0")

        def page_url(offset: int) -> str:
            return urlunsplit(
                (
                    split.scheme,
                    split.netloc,
                    split.path,
                    urlencode(dict(query, start=str(offset))),
                    "",
                )
            )

        key = hashlib.sha256(page_url(0).encode("utf-8")).hexdigest()
        pointer = directory / f"rnacentral-pages-{key}.json"
        if pointer.is_file() and not overwrite:
            return self._cached_rnacentral_pages(pointer, key)
        if not allow_network:
            raise ReferenceError("RNAcentral metadata has no complete cache for this query")

        generation = Path(tempfile.mkdtemp(prefix="rnacentral-pages-", dir=directory))
        result: list[dict[str, str]] = []
        total = None
        seen: set[str] = set()
        offset = 0
        try:
            while total is None or offset < total:
                try:
                    page = client.get(page_url(offset)).raise_for_status().json()
                except (httpx.HTTPError, ValueError) as error:
                    raise ReferenceError(
                        f"RNAcentral page at offset {offset} could not be read"
                    ) from error
                total = _metadata_page(page, seen, total)
                if len(page["entries"]) != min(size, total - offset):
                    raise ReferenceError(f"RNAcentral page at offset {offset} is incomplete")
                target = generation / f"RNAcentral-response-pages-{len(result):04d}.json"
                raw = (json.dumps(page, ensure_ascii=False) + "\n").encode("utf-8")
                target.write_bytes(raw)
                result.append({"file": target.name, "sha256": hashlib.sha256(raw).hexdigest()})
                offset += size
            receipt = {
                "query_sha256": key,
                "directory": generation.name,
                "records": total,
                "pages": result,
            }
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as handle:
                pending = Path(handle.name)
                handle.write((json.dumps(receipt, indent=2) + "\n").encode("utf-8"))
            try:
                pending.replace(pointer)
            finally:
                pending.unlink(missing_ok=True)
        except Exception:
            shutil.rmtree(generation)
            raise
        return [generation / entry["file"] for entry in result]

    @staticmethod
    def _cached_rnacentral_pages(pointer: Path, key: str) -> list[Path]:
        try:
            cache = json.loads(pointer.read_text(encoding="utf-8"))
            if cache["query_sha256"] != key:
                raise ValueError("query key differs")
            folder = pointer.parent / _source_filename(cache["directory"])
            paths = []
            seen: set[str] = set()
            for item in cache["pages"]:
                path = folder / _source_filename(item["file"])
                raw = path.read_bytes()
                if hashlib.sha256(raw).hexdigest() != item["sha256"]:
                    raise ValueError(f"page checksum differs: {path.name}")
                _metadata_page(json.loads(raw), seen, cache["records"])
                paths.append(path)
            if not paths or len(seen) != cache["records"]:
                raise ValueError("record count differs")
            return paths
        except (OSError, ValueError, KeyError, TypeError, ReferenceError) as error:
            raise ReferenceError(
                f"Invalid RNAcentral metadata cache; re-download with overwrite: {error}"
            ) from error

    def build(
        self,
        plan: AutoBuildPlan,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> Path:
        """Download original sources and compile a task-ready native reference ZIP."""
        from glycornascout.prepared_roles import REQUIRED_ROLES, PreparedRoleBuilder

        builder = str(plan.source_metadata.get("builder") or "").casefold()
        provider = str(plan.source_metadata.get("provider") or "").casefold()
        role_set = {item.role.removeprefix("source__") for item in plan.sources}
        prepared_roles = role_set == set(REQUIRED_ROLES[plan.workflow])
        inferred_roles = (
            prepared_roles
            and not plan.species.core
            and provider not in {"ensembl", "prepared-role"}
            and builder != "ensembl"
        )
        if provider == "prepared-role" or builder == "prepared-role" or inferred_roles:
            sources = self.download_plan(
                plan,
                overwrite=overwrite,
                allow_network=allow_network,
            )
            return PreparedRoleBuilder().build(plan, sources)
        if not plan.species.core:
            from glycornascout.ensembl_autobuild import (
                ENSEMBL_ONLY_WORKFLOWS,
                EnsemblOnlyBuilder,
            )

            if plan.workflow in ENSEMBL_ONLY_WORKFLOWS:
                sources = self.download_plan(
                    plan,
                    overwrite=overwrite,
                    allow_network=allow_network,
                )
                return EnsemblOnlyBuilder(self.runtime).build(plan, sources)
            raise ReferenceError(
                f"{workflow_by_id(plan.workflow).name} requires cross-database sources "
                "for a non-core species. "
                "Supply an explicit auto-build YAML with complete provider links."
            )
        with activated_runtime(self.runtime):
            from glycoserver.source_compiler import source_contract

            expected = source_contract.species_spec(plan.species.canonical)["assembly"]
            roles = {
                row["role"]
                for row in source_contract.requirements(plan.workflow, plan.species.canonical)
            }
        if plan.assembly != expected:
            raise ReferenceError(
                f"Original database sources for {plan.species.canonical} require {expected}, "
                f"not {plan.assembly!r}"
            )
        actual = {item.role for item in plan.sources}
        if actual != roles:
            raise ReferenceError(
                f"Missing original files: {', '.join(sorted(roles - actual))}; "
                f"unexpected files: {', '.join(sorted(actual - roles))}"
            )
        sources = self.download_plan(
            plan,
            overwrite=overwrite,
            allow_network=allow_network,
        )
        return self._compile_core_sources(plan, sources)

    def _compile_core_sources(
        self, plan: AutoBuildPlan, sources: dict[str, Path | list[Path]]
    ) -> Path:
        with activated_runtime(self.runtime):
            from glycoserver.raw_references import normalize_direct
            from glycoserver.source_compiler.source_contract import MINIMAL_SCHEMA

            design = {
                "pipeline_id": plan.workflow,
                "species": plan.species.canonical,
                "assembly": plan.assembly,
                "reference_source": "custom",
                "reference_input_schema": MINIMAL_SCHEMA,
            }
            combined = _combined_inputs(sources)
            try:
                if not combined:
                    resolved = normalize_direct(plan.output_dir / "native-build", design, sources)
                    return Path(resolved["reference_bundle"])
                from glycoserver import rfam_sources, rnacentral_sources

                destination = plan.output_dir / "combined-native-build"
                destination.mkdir(exist_ok=True)
                with tempfile.TemporaryDirectory(prefix="compile-", dir=destination) as work:
                    folder = Path(work)
                    expanded = dict(sources)
                    for role, path in combined.items():
                        if role == "source__rfam-family-fastas":
                            families = [
                                row["filename"]
                                for row in rfam_sources.family_details(
                                    plan.workflow, plan.species.canonical
                                )
                            ]
                            expanded[role] = rfam_sources.split_families(
                                path, folder / "rfam", families
                            )
                        else:
                            expanded[role] = rnacentral_sources.expand(path, folder / "rnacentral")
                    try:
                        compiled = normalize_direct(folder, design, expanded)
                        return Path(compiled["reference_bundle"]).replace(
                            destination / "native-reference.zip"
                        )
                    finally:
                        log = folder / "original-file-conversion/compiled/compile.log"
                        if log.is_file():
                            shutil.copyfile(log, destination / "compile.log")
            except (ValueError, OSError) as error:
                raise ReferenceError(f"Reference source compilation failed: {error}") from error


def _combined_inputs(sources: dict[str, Path | list[Path]]) -> dict[str, Path]:
    selected = {}
    for role, filename in COMBINED_SOURCES.items():
        value = sources.get(role)
        paths = value if isinstance(value, list) else [value] if value else []
        combined = [path for path in paths if path.name.casefold() == filename]
        if combined:
            if len(paths) != 1:
                raise ReferenceError(f"Supply either {filename} or separate originals for {role}")
            selected[role] = combined[0]
    return selected


def _explicit_source_metadata(payload: dict[str, object]) -> dict[str, object]:
    """Preserve compiler identity fields from an explicit auto-build specification."""
    metadata: dict[str, object] = {}
    nested = payload.get("source_metadata")
    if nested is not None:
        if not isinstance(nested, dict):
            raise ConfigurationError("auto-build source_metadata must be an object")
        metadata.update(nested)
    for key in ("assembly_accession", "release", "taxonomy_id", "provider"):
        if key in payload:
            metadata[key] = payload[key]
    provider = str(metadata.get("provider") or "").casefold()
    metadata.setdefault(
        "builder",
        "prepared-role" if provider == "prepared-role" else "explicit",
    )
    return metadata
