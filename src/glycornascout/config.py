"""Typed YAML configuration for analysis and reference auto-build."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Literal

import yaml
from pydantic import AliasChoices, BaseModel, ConfigDict, Field, field_validator, model_validator

from glycornascout.autobuild import normalize_name, resolve_species
from glycornascout.catalog import get_workflow
from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError

_SAFE_ID = re.compile(r"[A-Za-z0-9._-]{1,100}\Z")
DEFAULT_MOTIF_METHODS: tuple[Literal["ame", "fimo", "streme"], ...] = (
    "ame",
    "fimo",
    "streme",
)


class SampleConfig(BaseModel):
    """One sequencing library in a native workflow design."""

    model_config = ConfigDict(extra="forbid")

    sample_id: str
    condition: str | None = None
    group: str = Field(default="default", validation_alias=AliasChoices("group", "cohort"))
    replicate: str | None = None
    assay: str | None = None
    library_structure: Literal["linker", "illumina"] | None = None
    template_role: str | None = None
    fastq1: Path | list[Path]
    fastq2: Path | list[Path] | None = None
    metadata: dict[str, object] = Field(default_factory=dict)

    @property
    def cohort(self) -> str:
        """Return the Group under the legacy Python attribute name."""
        return self.group

    @field_validator("sample_id", "condition", "group", "replicate", "template_role")
    @classmethod
    def _safe_identifier(cls, value: str | None) -> str | None:
        if value is None:
            return None
        if not _SAFE_ID.fullmatch(value) or value in {".", ".."}:
            raise ValueError("must contain 1-100 letters, digits, periods, underscores or hyphens")
        return value

    @field_validator("fastq1", "fastq2")
    @classmethod
    def _nonempty_files(cls, value: Path | list[Path] | None) -> Path | list[Path] | None:
        if isinstance(value, list) and not value:
            raise ValueError("provide at least one FASTQ file or omit the field")
        return value

    @model_validator(mode="after")
    def _check_mates(self) -> SampleConfig:
        if self.fastq2_files and len(self.fastq1_files) != len(self.fastq2_files):
            raise ValueError("R1 and R2 file counts must match for each library")
        return self

    @property
    def fastq1_files(self) -> list[Path]:
        """Return R1 files as a list."""
        return self.fastq1 if isinstance(self.fastq1, list) else [self.fastq1]

    @property
    def fastq2_files(self) -> list[Path]:
        """Return R2 files as a list."""
        if self.fastq2 is None:
            return []
        return self.fastq2 if isinstance(self.fastq2, list) else [self.fastq2]


class AutoBuildOptions(BaseModel):
    """Controls source resolution, download and native reference compilation."""

    model_config = ConfigDict(extra="forbid")

    output_dir: Path
    spec_file: Path | None = None
    allow_network: bool = True
    execute: bool = False
    overwrite: bool = False


class MotifConfig(BaseModel):
    """Optional one-stop motif analysis after a site-level identification."""

    model_config = ConfigDict(extra="forbid")

    methods: list[Literal["ame", "fimo", "streme"]] = Field(
        default_factory=lambda: list(DEFAULT_MOTIF_METHODS)
    )
    cohort: str | None = None
    flank: int = Field(default=25, ge=10, le=100)
    max_per_label: int = Field(default=10_000, ge=5, le=10_000)
    reference_cache: Path | None = None
    resource_directory: Path | None = None

    @field_validator("methods")
    @classmethod
    def _unique_methods(
        cls,
        value: list[Literal["ame", "fimo", "streme"]],
    ) -> list[Literal["ame", "fimo", "streme"]]:
        if not value:
            raise ValueError("select at least one motif method")
        if len(value) != len(set(value)):
            raise ValueError("motif methods must be unique")
        return value


class ReferenceConfig(BaseModel):
    """Reference source selected for one analysis."""

    model_config = ConfigDict(extra="forbid")

    mode: Literal["prepared", "custom", "auto-build"]
    bundle: Path | None = None
    root: Path | None = None
    assembly: str | None = None
    auto_build: AutoBuildOptions | None = None

    @model_validator(mode="after")
    def _required_fields(self) -> ReferenceConfig:
        if self.mode == "custom" and self.bundle is None and self.root is None:
            raise ValueError("custom references require bundle or root")
        if self.mode == "auto-build" and self.auto_build is None:
            raise ValueError("auto-build references require an auto_build section")
        if self.mode == "prepared" and any((self.bundle, self.root, self.auto_build)):
            raise ValueError("prepared references do not accept custom/auto-build paths")
        return self


class RuntimeConfig(BaseModel):
    """Explicit native runtime paths, when environment discovery is not sufficient."""

    model_config = ConfigDict(extra="forbid")

    project_root: Path | None = None
    pipeline_root: Path | None = None
    unified_root: Path | None = None
    registry_directory: Path | None = None
    python_executable: Path | None = None


class AnalysisConfig(BaseModel):
    """Complete input schema for ``glycornascout identify`` and the Python API."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[1] = 1
    workflow: str
    mode: Literal["site", "rna"] | None = None
    species: str
    analysis_name: str = Field(default="", max_length=120)
    reference: ReferenceConfig
    samples: list[SampleConfig]
    parameters: dict[str, float | int | str] = Field(default_factory=dict)
    target_rna_types: list[str] | None = Field(default=None, min_length=1)
    motif: MotifConfig | None = None
    output_dir: Path
    threads: int = Field(default=32, ge=1, le=128)
    runtime: RuntimeConfig | None = None
    keep_intermediates: bool = False
    generate_report: bool = True
    validate_fastq: bool = True
    execute: bool = True

    @field_validator("species")
    @classmethod
    def _safe_species(cls, value: str) -> str:
        label = value.strip()
        if not re.fullmatch(r"[A-Za-z0-9._ -]{1,100}", label) or label in {".", ".."}:
            raise ValueError("species must be a safe identifier or scientific name")
        resolved = resolve_species(label)
        if resolved.core:
            accepted = {
                normalize_name(resolved.canonical),
                normalize_name(resolved.scientific_name),
            }
            if normalize_name(label) not in accepted:
                raise ValueError(
                    "use the species name and specify any assembly under reference.assembly"
                )
            return resolved.canonical
        return label if _SAFE_ID.fullmatch(label) else resolved.canonical

    @property
    def workflow_id(self) -> str:
        """Stable key used to bind the native workflow."""
        return get_workflow(self.workflow).id

    @model_validator(mode="after")
    def _workflow_contract(self) -> AnalysisConfig:
        workflow = get_workflow(self.workflow)
        if self.mode is not None and self.mode != workflow.route:
            raise ValueError(f"{workflow.name} uses route {workflow.route!r}, not {self.mode!r}")
        self.mode = workflow.route
        contract = workflow_contract(workflow.id)
        if self.reference.mode == "prepared" and self.species not in contract.species:
            raise ValueError(
                "prepared references are limited to the seven registered species; "
                "select custom or auto-build"
            )
        if self.target_rna_types is not None:
            if self.species not in contract.species:
                raise ValueError("target_rna_types requires a registered species")
            if any(not value.strip() for value in self.target_rna_types) or len(
                set(self.target_rna_types)
            ) != len(self.target_rna_types):
                raise ValueError("target_rna_types must contain distinct, nonempty RNA types")
        if not self.samples:
            raise ValueError("at least one sample library is required")
        seen: set[str] = set()
        for sample in self.samples:
            folded = sample.sample_id.casefold()
            if folded in seen:
                raise ValueError(f"duplicate sample_id: {sample.sample_id}")
            seen.add(folded)
            if sample.condition is None and workflow.id not in {"amour", "spcgrna", "tnorna"}:
                raise ValueError(f"{sample.sample_id}: condition is required")
        contract.check_sample_roles(self.samples)
        self.parameters = contract.effective_parameters(self.parameters, workflow_id=workflow.id)
        if self.motif is not None and workflow.route != "site":
            raise ValueError("one-stop motif analysis requires a site-level workflow")
        return self


def load_analysis_config(path: str | Path) -> AnalysisConfig:
    """Load and validate an analysis YAML or JSON file."""
    source = Path(path)
    if not source.is_file():
        raise ConfigurationError(f"Analysis configuration does not exist: {source}")
    try:
        text = source.read_text(encoding="utf-8")
        payload = json.loads(text) if source.suffix.lower() == ".json" else yaml.safe_load(text)
        return AnalysisConfig.model_validate(payload)
    except (OSError, UnicodeError, json.JSONDecodeError, yaml.YAMLError, ValueError) as error:
        raise ConfigurationError(f"Invalid analysis configuration {source}: {error}") from error


def dump_analysis_config(config: AnalysisConfig, path: str | Path) -> Path:
    """Write a normalized analysis configuration without losing absolute paths."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        yaml.safe_dump(config.model_dump(mode="json"), sort_keys=False), encoding="utf-8"
    )
    return destination
