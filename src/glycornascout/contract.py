"""Offline validation against the frozen unified twelve-workflow contract."""

from __future__ import annotations

import json
import math
from collections.abc import Sequence
from functools import lru_cache
from importlib.resources import files
from pathlib import Path
from typing import Literal, Protocol

from pydantic import BaseModel, ConfigDict, Field

from glycornascout.catalog import GENERAL_PIPELINE, workflow_by_id
from glycornascout.errors import ConfigurationError


class SampleRoleInput(Protocol):
    """Structural interface required from package sample configurations."""

    sample_id: str
    template_role: str | None
    condition: str | None
    group: str
    assay: str | None
    library_structure: Literal["linker", "illumina"] | None

    @property
    def fastq2_files(self) -> list[Path]:
        """Return mate-2 files."""
        raise NotImplementedError


SCOOPS_CONDITIONS = ("Input", "SCOOPS")
SCOOPS_LEGACY_CONDITIONS = frozenset({"Input_WT", "Input_KO", "SCOOPS_WT", "SCOOPS_KO"})


def public_scoops_condition(condition: str, group: str) -> tuple[str, str]:
    """Map original SCOOPS template roles to the current public cohort contract."""
    if condition in SCOOPS_LEGACY_CONDITIONS:
        assay, genotype = condition.rsplit("_", 1)
        return assay, genotype
    return condition, group


def validate_scoops_groups(samples: Sequence[SampleRoleInput]) -> None:
    """Require both Input and SCOOPS libraries in every independent SCOOPS group."""
    groups: dict[str, set[str]] = {}
    for sample in samples:
        if sample.condition is None:
            raise ConfigurationError(
                f"{sample.sample_id}: SCOOPS requires an Input or SCOOPS condition"
            )
        condition, group = public_scoops_condition(sample.condition, sample.group)
        if condition not in SCOOPS_CONDITIONS:
            raise ConfigurationError(
                f"{sample.sample_id}: SCOOPS requires Input or SCOOPS, or an original "
                "Input_WT/Input_KO/SCOOPS_WT/SCOOPS_KO template role"
            )
        if not group:
            raise ConfigurationError(f"{sample.sample_id}: SCOOPS group must be nonempty")
        groups.setdefault(group, set()).add(condition)
    for group, conditions in groups.items():
        missing = [name for name in SCOOPS_CONDITIONS if name not in conditions]
        if missing:
            raise ConfigurationError(
                f"{group}: SCOOPS group requires Input and SCOOPS libraries; "
                f"missing {', '.join(missing)}"
            )


class SampleRole(BaseModel):
    """One native sample role accepted by a workflow template."""

    model_config = ConfigDict(extra="forbid")

    template_role: str
    condition: str
    assay: str = ""
    library_structure: str = ""
    paired_end: bool


class ParameterHelp(BaseModel):
    """User-facing explanation retained from the Web parameter catalogue."""

    model_config = ConfigDict(extra="forbid")

    purpose: str = ""
    default_reason: str = ""
    adjustment: str = ""


class ParameterSpec(BaseModel):
    """Validation and help metadata for one native workflow parameter."""

    model_config = ConfigDict(extra="allow")

    label: str = ""
    kind: Literal["integer", "number", "choice"]
    default: int | float | str
    minimum: float | None = None
    maximum: float | None = None
    exclusive_min: bool = False
    exclusive_max: bool = False
    options: list[int | float | str] = Field(default_factory=list)
    formats: list[str] = Field(default_factory=list)
    group: str = ""
    help: ParameterHelp = Field(default_factory=ParameterHelp)

    def checked(self, name: str, value: int | float | str) -> int | float | str:
        """Return a validated parameter value or raise a specific configuration error."""
        if isinstance(value, bool):
            raise ConfigurationError(f"{name}: boolean values are not valid parameters")
        if self.kind == "choice":
            if value not in self.options or type(value) is not type(self.default):
                raise ConfigurationError(f"{name}: choose one of {self.options}")
            return value
        if self.kind == "integer":
            if not isinstance(value, int):
                raise ConfigurationError(f"{name}: integer value required")
        elif not isinstance(value, (int, float)) or not math.isfinite(float(value)):
            raise ConfigurationError(f"{name}: finite numeric value required")
        number = float(value)
        if self.minimum is not None:
            outside = number <= self.minimum if self.exclusive_min else number < self.minimum
            if outside:
                operator = ">" if self.exclusive_min else ">="
                raise ConfigurationError(f"{name}: value must be {operator} {self.minimum}")
        if self.maximum is not None:
            outside_upper = number >= self.maximum if self.exclusive_max else number > self.maximum
            if outside_upper:
                operator = "<" if self.exclusive_max else "<="
                raise ConfigurationError(f"{name}: value must be {operator} {self.maximum}")
        return value


class WorkflowContract(BaseModel):
    """Frozen template contract for one workflow."""

    model_config = ConfigDict(extra="forbid")

    name: str
    route: Literal["site", "rna"]
    example_species: str
    species: list[str]
    sample_roles: list[SampleRole]
    parameter_defaults: dict[str, int | float | str]
    parameters: dict[str, ParameterSpec]

    def role(self, template_role: str) -> SampleRole:
        """Return a native sample role by exact template key."""
        for role in self.sample_roles:
            if role.template_role == template_role:
                return role
        raise ConfigurationError(
            f"{template_role!r}: unknown template_role. Choose one of "
            + ", ".join(role.template_role for role in self.sample_roles)
        )

    def effective_parameters(
        self, given: dict[str, int | float | str]
    ) -> dict[str, int | float | str]:
        """Merge package overrides with the exact unified template defaults."""
        unknown = set(given) - set(self.parameters)
        if unknown:
            raise ConfigurationError("Unknown workflow parameters: " + ", ".join(sorted(unknown)))
        result = dict(self.parameter_defaults)
        for name, value in given.items():
            result[name] = self.parameters[name].checked(name, value)
        missing = set(self.parameter_defaults) - set(result)
        if missing:
            raise ConfigurationError(
                "Workflow contract is missing parameter defaults: " + ", ".join(sorted(missing))
            )
        return result

    def check_sample_roles(self, samples: Sequence[SampleRoleInput]) -> None:
        """Check early sample-role, condition, assay and layout compatibility."""
        for sample in samples:
            template_role = sample.template_role
            if template_role is None:
                continue
            role = self.role(template_role)
            condition = sample.condition
            if condition is not None and condition != role.condition:
                raise ConfigurationError(
                    f"{template_role}: condition {condition!r} differs from native "
                    f"condition {role.condition!r}"
                )
            assay = sample.assay
            if assay is not None and assay != role.assay:
                raise ConfigurationError(
                    f"{template_role}: assay must match the public assay ID {role.assay!r}"
                )
            structure = sample.library_structure
            if (
                structure is not None
                and role.library_structure
                and structure != role.library_structure
            ):
                raise ConfigurationError(
                    f"{template_role}: library_structure {structure!r} differs from native "
                    f"value {role.library_structure!r}"
                )
            fastq2 = sample.fastq2_files
            if bool(fastq2) != role.paired_end:
                layout = "paired-end" if role.paired_end else "single-end"
                raise ConfigurationError(
                    f"{template_role}: native role requires {layout} FASTQ input"
                )


class WorkflowContractDocument(BaseModel):
    """Versioned resource generated from one validated unified registry."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[1]
    reference_snapshot: str
    registry_sha256: str | None = None
    completion_sha256: str | None = None
    workflows: dict[str, WorkflowContract]


@lru_cache(maxsize=1)
def contract_document() -> WorkflowContractDocument:
    """Load and validate the package's frozen contract resource."""
    resource = files("glycornascout.resources").joinpath("workflow-contract.json")
    try:
        payload = json.loads(resource.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ConfigurationError(f"Package workflow contract is unavailable: {error}") from error
    return WorkflowContractDocument.model_validate(payload)


def workflow_contract(workflow_id: str) -> WorkflowContract:
    """Return the contract for a public workflow ID."""
    workflow = workflow_by_id(workflow_id)
    if workflow.public_id == GENERAL_PIPELINE:
        from glycornascout.general_contract import general_workflow_contract

        return general_workflow_contract()
    try:
        return contract_document().workflows[workflow.public_id]
    except KeyError as error:
        raise ConfigurationError(
            f"Workflow {workflow.public_id!r} is absent from the package contract"
        ) from error
