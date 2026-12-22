"""Typed configuration and validation helpers for the General Pipeline."""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Mapping, Sequence
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from glycornascout.errors import ConfigurationError
from glycornascout.general_runtime import (
    QUANTIFICATION_MODES,
    READ_LAYOUTS,
    general_schema,
    resolve_parameters,
    resolve_preprocessing,
)


def _strict_int(value: object, label: str) -> int:
    if type(value) is not int:
        raise ValueError(f"{label} must be an integer")
    return value


def _optional_number(value: object, label: str) -> int | float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a finite number")
    if not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number")
    return value


class ReadLengthsConfig(BaseModel):
    """Optional per-read Cutadapt length settings."""

    model_config = ConfigDict(extra="forbid")

    read1: int | None = None
    read2: int | None = None

    @field_validator("read1", "read2", mode="before")
    @classmethod
    def _check_integer(cls, value: object) -> object:
        if value is not None:
            _strict_int(value, "read length")
        return value


class CutadaptUmiConfig(BaseModel):
    """UMI source and capture lengths accepted by General preprocessing."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["none", "r1_5prime", "r2_5prime", "r1_r2_5prime", "read_name"] = "none"
    read1_length: int | None = 0
    read2_length: int | None = 0
    separator: str = "_"

    @field_validator("read1_length", "read2_length", mode="before")
    @classmethod
    def _check_length(cls, value: object) -> object:
        if value is not None:
            _strict_int(value, "UMI read length")
        return value

    @field_validator("separator", mode="before")
    @classmethod
    def _check_separator(cls, value: object) -> object:
        if not isinstance(value, str):
            raise ValueError("separator must be a string")
        return value


class AdapterConfig(BaseModel):
    """One Cutadapt adapter declaration."""

    model_config = ConfigDict(extra="forbid")

    read: Literal["read1", "read2"]
    end: Literal["three_prime", "five_prime", "anywhere"]
    sequence: str
    anchored: bool = False

    @field_validator("sequence", mode="before")
    @classmethod
    def _check_sequence(cls, value: object) -> object:
        if not isinstance(value, str):
            raise ValueError("adapter sequence must be a string")
        return value

    @field_validator("anchored", mode="before")
    @classmethod
    def _check_anchored(cls, value: object) -> object:
        if type(value) is not bool:
            raise ValueError("anchored must be a boolean")
        return value


class CutadaptPassConfig(BaseModel):
    """One ordered Cutadapt preprocessing pass."""

    model_config = ConfigDict(extra="forbid")

    name: str = "Cutadapt"
    trim_5prime: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    trim_3prime: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    adapters: list[AdapterConfig] = Field(default_factory=list)
    error_rate: float | None = None
    minimum_overlap: int | None = None
    quality_5prime: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    quality_3prime: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    nextseq_trim: int | None = None
    poly_a: bool = False
    trim_n: bool = False
    minimum_length: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    maximum_length: ReadLengthsConfig = Field(default_factory=ReadLengthsConfig)
    max_n: int | float | None = None
    max_expected_errors: float | None = None
    discard_trimmed: bool = False
    discard_untrimmed: bool = False
    pair_filter: Literal["any", "both", "first"] = "any"

    @field_validator("error_rate", "max_n", "max_expected_errors", mode="before")
    @classmethod
    def _check_number(cls, value: object) -> object:
        return _optional_number(value, "numeric preprocessing option")

    @field_validator("minimum_overlap", "nextseq_trim", mode="before")
    @classmethod
    def _check_optional_int(cls, value: object) -> object:
        if value is not None:
            _strict_int(value, "integer preprocessing option")
        return value

    @field_validator("poly_a", "trim_n", "discard_trimmed", "discard_untrimmed", mode="before")
    @classmethod
    def _check_boolean(cls, value: object) -> object:
        if type(value) is not bool:
            raise ValueError("preprocessing flag must be a boolean")
        return value


class CutadaptConfig(BaseModel):
    """UMI handling and ordered Cutadapt passes."""

    model_config = ConfigDict(extra="forbid")

    umi: CutadaptUmiConfig = Field(default_factory=CutadaptUmiConfig)
    passes: list[CutadaptPassConfig] = Field(default_factory=list)


class GeneralPreprocessingConfig(BaseModel):
    """Typed General preprocessing contract saved in task configuration."""

    model_config = ConfigDict(extra="forbid")

    version: Literal[1] = 1
    cutadapt: CutadaptConfig = Field(default_factory=CutadaptConfig)

    def payload(self) -> dict[str, object]:
        """Return a JSON-compatible payload for the bundled scientific validator."""
        return dict(self.model_dump(mode="python"))


def infer_read_layout(samples: Sequence[Any]) -> Literal["single_end", "paired_end"]:
    """Infer one consistent read layout from the supplied sample libraries."""
    patterns: set[bool] = set()
    for sample in samples:
        patterns.add(bool(sample.fastq2_files))
        if len(sample.fastq1_files) != 1:
            raise ValueError(
                f"{sample.sample_id}: General Pipeline accepts one R1 FASTQ per biological library"
            )
        if sample.fastq2_files and len(sample.fastq2_files) != 1:
            raise ValueError(
                f"{sample.sample_id}: General Pipeline accepts one R2 FASTQ per biological library"
            )
    if len(patterns) > 1:
        raise ValueError(
            "read_layout: all samples must use the same single-end or paired-end layout"
        )
    return "paired_end" if patterns == {True} else "single_end"


def validate_samples(
    samples: Sequence[Any],
    *,
    mode: str,
    layout: str,
    parameters: Mapping[str, int | float | str],
) -> dict[str, list[str]]:
    """Validate RNA-level conditions, groups, biological identities and comparisons."""
    if mode not in QUANTIFICATION_MODES:
        raise ValueError(f"quantification_mode must be one of {list(QUANTIFICATION_MODES)}")
    if layout not in READ_LAYOUTS:
        raise ValueError(f"read_layout must be one of {list(READ_LAYOUTS)}")
    conditions = ("input", "enriched") if mode == "enrichment_comparison" else ("input",)
    groups: dict[str, list[Any]] = defaultdict(list)
    identities: set[tuple[str, str, str]] = set()
    normalized: dict[str, list[str]] = {}
    minimum_replicates = int(parameters.get("minimum_replicates", 1))
    for sample in samples:
        group = sample.group.strip()
        if not group:
            raise ValueError(f"{sample.sample_id}: group must be nonempty")
        condition = (sample.condition or "").strip().casefold()
        if condition not in conditions:
            expected = "input and enriched" if mode == "enrichment_comparison" else "input"
            raise ValueError(f"{sample.sample_id}: condition must be {expected} for {mode}")
        sample.condition = condition
        replicate = sample.replicate or sample.sample_id
        identity = (group, condition, replicate)
        if identity in identities:
            raise ValueError("Group, condition and replicate must identify one biological library")
        identities.add(identity)
        groups[group].append(sample)
        normalized.setdefault(group, []).append(condition)
    for group, members in groups.items():
        if mode == "enrichment_comparison":
            present = set(normalized[group])
            if "input" not in present or "enriched" not in present:
                raise ValueError(
                    f"{group}: enrichment comparison requires both input and enriched libraries"
                )
        else:
            input_count = sum(1 for item in members if item.condition == "input")
            if input_count < minimum_replicates:
                raise ValueError(
                    f"{group}/input: minimum_replicates exceeds the {input_count} supplied "
                    "biological libraries"
                )
    return {group: sorted(set(values)) for group, values in normalized.items()}


def validate_general_config(
    *,
    species: str,
    mode: str,
    layout: str,
    parameters: Mapping[str, object],
    samples: Sequence[Any],
    preprocessing_value: object | None,
    preprocessing_preset: Literal["none", "rpal-compatible", "custom"],
    target_rna_types: Sequence[str] | None,
) -> tuple[dict[str, int | float | str], dict[str, list[str]], dict[str, object]]:
    """Return canonical parameters, group conditions and validated preprocessing."""
    if mode not in QUANTIFICATION_MODES:
        raise ValueError(f"quantification_mode must be one of {list(QUANTIFICATION_MODES)}")
    resolved_parameters = resolve_parameters(mode, parameters)
    if target_rna_types is not None:
        if any(not value.strip() for value in target_rna_types):
            raise ValueError("target_rna_types must contain nonempty RNA types")
        if len(set(target_rna_types)) != len(target_rna_types):
            raise ValueError("target_rna_types must contain distinct RNA types")
    groups = validate_samples(samples, mode=mode, layout=layout, parameters=resolved_parameters)
    preprocessing = resolve_preprocessing(
        preprocessing_value,
        preset=preprocessing_preset,
        paired=layout == "paired_end",
    )
    schema = general_schema(species, mode, layout, allow_non_core=True)
    if not isinstance(schema.get("settings"), dict):
        raise ConfigurationError("General sample schema is unavailable")
    return resolved_parameters, groups, preprocessing
