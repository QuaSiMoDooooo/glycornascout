"""Cross-database species resolution and reference source planning."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import httpx
import yaml

from glycornascout.catalog import get_workflow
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

    @property
    def resolvable(self) -> bool:
        """Return whether every required URL is known."""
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
        return SpeciesAliasResolver(self.runtime).resolve(value)

    def plan(
        self,
        workflow_id: str,
        species_name: str,
        output_dir: str | Path,
        *,
        spec_file: str | Path | None = None,
    ) -> AutoBuildPlan:
        """Create a source plan from the frozen Web contract or explicit YAML."""
        workflow = get_workflow(workflow_id)
        species = self.resolve(species_name)
        destination = Path(output_dir).expanduser().resolve()
        if spec_file is not None:
            return self._explicit_plan(workflow.id, species, destination, Path(spec_file))
        if not species.core:
            template = self.manual_template(
                workflow.id,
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
        sources: list[SourcePlanItem] = []
        missing: list[str] = []
        for row in rows:
            urls = [row.get("source_url", "")] if row.get("source_url") else []
            item = SourcePlanItem(
                source_id=row["source_id"],
                role=row["role"],
                name=row["name"],
                format=row["format"],
                urls=urls,
                multiple=bool(row.get("multiple")),
                destination=f"source/{row['name']}",
                reason="" if urls else "The frozen source contract has no direct URL.",
            )
            if item.multiple or not item.resolvable:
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
        if payload.get("workflow") != workflow:
            raise ConfigurationError("Auto-build workflow differs from the analysis workflow")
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
            )
            if not item.urls:
                missing.append(item.source_id)
            sources.append(item)
        return AutoBuildPlan(
            workflow=workflow,
            species=species,
            assembly=str(payload.get("assembly") or ""),
            output_dir=output_dir,
            sources=sources,
            manual_required=missing,
        )

    def manual_template(
        self,
        workflow_id: str,
        species: SpeciesResolution,
        reason: str,
    ) -> list[SourcePlanItem]:
        """Create unresolved source rows for user-edited YAML."""
        get_workflow(workflow_id)
        return [
            SourcePlanItem(
                source_id="genome",
                role="source__genome",
                name="genome.fa.gz",
                format="FASTA.GZ",
                reason=reason,
            ),
            SourcePlanItem(
                source_id="annotation",
                role="source__annotation",
                name="annotation.gtf.gz",
                format="GTF.GZ",
                reason=reason,
            ),
        ]

    def write_spec(self, plan: AutoBuildPlan, path: str | Path) -> Path:
        """Write a user-editable auto-build YAML matching the plan."""
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        payload: dict[str, Any] = {
            "schema_version": 1,
            "workflow": plan.workflow,
            "species": plan.species.scientific_name,
            "assembly": plan.assembly or "custom-assembly",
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
                }
                for item in plan.sources
            ],
        }
        destination.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
        return destination

    def download(self, plan: AutoBuildPlan, *, overwrite: bool = False) -> list[Path]:
        """Download single-source URLs atomically; multi-source roles require a spec."""
        if not plan.executable:
            raise ReferenceError(
                "Auto-build still needs explicit URLs for: "
                + ", ".join(plan.manual_required)
                + ". Generate and edit the YAML template."
            )
        plan.output_dir.mkdir(parents=True, exist_ok=True)
        downloaded: list[Path] = []
        with httpx.Client(
            follow_redirects=True,
            timeout=httpx.Timeout(120.0),
            headers={"User-Agent": "GlycoRNAScout/0.1"},
        ) as client:
            for item in plan.sources:
                target = plan.output_dir / item.destination
                target.parent.mkdir(parents=True, exist_ok=True)
                if target.exists() and not overwrite:
                    downloaded.append(target)
                    continue
                url = item.urls[0]
                partial = target.with_suffix(target.suffix + ".part")
                try:
                    with client.stream("GET", url) as response:
                        response.raise_for_status()
                        with partial.open("wb") as stream:
                            for chunk in response.iter_bytes(8 * 1024 * 1024):
                                stream.write(chunk)
                    partial.replace(target)
                except (httpx.HTTPError, OSError) as error:
                    partial.unlink(missing_ok=True)
                    raise ReferenceError(
                        f"Download failed for {item.source_id}: {error}"
                    ) from error
                downloaded.append(target)
        return downloaded
