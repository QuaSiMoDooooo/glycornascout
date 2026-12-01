"""Typed YAML configuration for analysis and reference auto-build."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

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
    condition: str
    cohort: str = "default"
    replicate: str = "1"
    assay: str | None = None
    template_role: str
    fastq1: Path | list[Path]
    fastq2: Path | list[Path] | None = None
    metadata: dict[str, object] = Field(default_factory=dict)

    @field_validator("sample_id", "condition", "cohort", "replicate", "template_role")
    @classmethod
    def _safe_identifier(cls, value: str) -> str:
        if not _SAFE_ID.fullmatch(value) or value in {".", ".."}:
            raise ValueError("must contain 1-100 letters, digits, periods, underscores or hyphens")
        return value

    @field_validator("fastq1", "fastq2")
    @classmethod
    def _nonempty_files(cls, value: Path | list[Path] | None) -> Path | list[Path] | None:
        if isinstance(value, list) and not value:
            raise ValueError("provide at least one FASTQ file or omit the field")
        return value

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
    reference: ReferenceConfig
    samples: list[SampleConfig]
    parameters: dict[str, float | int | str] = Field(default_factory=dict)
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
        if not _SAFE_ID.fullmatch(value) or value in {".", ".."}:
            raise ValueError("species must be a safe identifier")
        return value

    @model_validator(mode="after")
    def _workflow_contract(self) -> AnalysisConfig:
        workflow = get_workflow(self.workflow)
        if self.mode is not None and self.mode != workflow.route:
            raise ValueError(
                f"workflow {workflow.id!r} uses route {workflow.route!r}, not {self.mode!r}"
            )
        self.mode = workflow.route
        contract = workflow_contract(self.workflow)
        if self.reference.mode == "prepared" and self.species not in contract.species:
            raise ValueError(
                "prepared references are limited to the seven registered species; "
                "select custom or auto-build"
            )
        seen: set[str] = set()
        for sample in self.samples:
            folded = sample.sample_id.casefold()
            if folded in seen:
                raise ValueError(f"duplicate sample_id: {sample.sample_id}")
            seen.add(folded)
        contract.check_sample_roles(self.samples)
        self.parameters = contract.effective_parameters(self.parameters)
        _validate_design_rules(self.workflow, self.samples)
        if self.motif is not None and workflow.route != "site":
            raise ValueError("one-stop motif analysis requires a site-level workflow")
        return self


def _validate_design_rules(workflow_id: str, samples: list[SampleConfig]) -> None:
    if not samples:
        raise ValueError("at least one sample library is required")
    if workflow_id == "cell24":
        cohorts = {sample.cohort for sample in samples}
        for cohort in cohorts:
            rows = [sample for sample in samples if sample.cohort == cohort]
            inputs = [sample for sample in rows if sample.condition.casefold() == "input"]
            if len(inputs) != 1:
                raise ValueError(f"Cell24 cohort {cohort!r} requires exactly one Input library")
            if len(rows) < 2:
                raise ValueError(f"Cell24 cohort {cohort!r} requires at least one purified library")
    elif workflow_id == "cell21":
        groups: dict[tuple[str, str], set[str]] = {}
        for sample in samples:
            groups.setdefault((sample.cohort, sample.condition), set()).add(sample.replicate)
        missing = [
            f"{cohort}/{condition}"
            for (cohort, condition), replicates in groups.items()
            if len(replicates) < 2
        ]
        if missing:
            raise ValueError(
                "Cell21 requires at least two independent replicate labels per "
                "cohort/condition: " + ", ".join(missing)
            )
    elif workflow_id in {"ev", "vegf"}:
        if len({sample.cohort for sample in samples}) != 1:
            raise ValueError(f"{workflow_id} accepts one cohort per analysis")
        condition_counts: dict[str, int] = {}
        for sample in samples:
            condition_counts[sample.condition] = condition_counts.get(sample.condition, 0) + 1
        short = [condition for condition, count in condition_counts.items() if count < 2]
        if short:
            raise ValueError(
                f"{workflow_id} requires at least two libraries per condition: " + ", ".join(short)
            )
    elif workflow_id == "scoops":
        if len(samples) != 8 or len({sample.cohort for sample in samples}) != 1:
            raise ValueError(
                "SCOOPS requires one cohort with exactly eight libraries "
                "(four conditions, two replicates each)"
            )
        condition_counts = {}
        for sample in samples:
            condition_counts[sample.condition] = condition_counts.get(sample.condition, 0) + 1
        if len(condition_counts) != 4 or any(count != 2 for count in condition_counts.values()):
            raise ValueError("SCOOPS requires four conditions with two independent libraries each")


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
        yaml.safe_dump(config.model_dump(mode="json"), sort_keys=False),
        encoding="utf-8",
    )
    return destination
