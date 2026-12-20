"""Plan a task without discovering or entering the native runtime."""

from __future__ import annotations

import json
import os
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, JsonValue

from glycornascout.adapter_contract import adapter_parameters, adapter_spec_for_public_id
from glycornascout.catalog import GENERAL_PIPELINE, Workflow, workflow_by_id
from glycornascout.config import AnalysisConfig, ReferenceConfig, public_species
from glycornascout.errors import WorkflowError
from glycornascout.paths import normalize_lexical_path, normalize_operation_payload

ANALYSIS_RUN_RECEIPT = "glycornascout-run.json"
ANALYSIS_RUN_STATE = ".glycornascout-run-state.json"
ANALYSIS_RUN_LOCK = ".glycornascout-run.lock"

_RECOVERABLE_RUN_STATUSES = frozenset({"failed", "staging"})
_RECOVERABLE_TOP_LEVEL_ENTRIES = frozenset(
    {
        "analysis",
        "config.yaml",
        "custom-reference",
        "native-samples.tsv",
        "native-template",
        "reference-build.json",
        "reference-source-binding.json",
        "reference-runtime",
        "task-binding.json",
        "workflow.log",
    }
)


class EffectiveConfig(BaseModel):
    """Resolved package settings, independent of reference materialization."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[1] = 1
    workflow: str
    species: str
    requested_species: str | None = None
    route: Literal["site", "rna"]
    execute: bool
    threads: int
    reference: ReferenceConfig
    parameters: dict[str, int | float | str]
    adapter_parameters: dict[str, int | float]
    replicate_mode: str
    target_rna_types: list[str] | None
    quantification_mode: Literal["enrichment_comparison", "abundance_detection"] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    read_layout: Literal["single_end", "paired_end"] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    execution_version: str | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    preprocessing_preset: Literal["none", "rpal-compatible", "custom"] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    preprocessing: dict[str, object] | None = Field(
        default=None,
        exclude_if=lambda value: value is None,
    )
    status: Literal["planned", "bound"] = "planned"
    assembly: str | None = None
    comparisons: list[dict[str, JsonValue]] | None = None


@dataclass(frozen=True)
class TaskPlan:
    config: AnalysisConfig
    workflow: Workflow
    output: Path
    effective: EffectiveConfig

    @classmethod
    def from_config(cls, config: AnalysisConfig) -> TaskPlan:
        """Snapshot validated settings without opening inputs or probing executables."""
        selected = AnalysisConfig.model_validate(config.model_dump(mode="python"))
        workflow = workflow_by_id(selected.workflow_id)
        adapter = (
            None
            if workflow.public_id == GENERAL_PIPELINE
            else adapter_spec_for_public_id(workflow.public_id)
        )
        # Lexical normalization must not follow symlinks during planning.
        output = normalize_lexical_path(selected.output_dir)
        selected.output_dir = output
        reference = selected.reference
        if reference.bundle is not None:
            reference.bundle = normalize_lexical_path(reference.bundle)
        if reference.root is not None:
            reference.root = normalize_lexical_path(reference.root)
        if reference.auto_build is not None:
            reference.auto_build.output_dir = normalize_lexical_path(
                reference.auto_build.output_dir
            )
            if reference.auto_build.spec_file is not None:
                reference.auto_build.spec_file = normalize_lexical_path(
                    reference.auto_build.spec_file
                )
        effective_species = public_species(selected.species)
        return cls(
            selected,
            workflow,
            output,
            EffectiveConfig(
                workflow=workflow.public_id,
                species=effective_species,
                requested_species=(
                    selected.species if selected.species != effective_species else None
                ),
                route=workflow.route,
                execute=selected.execute,
                threads=selected.threads,
                reference=reference,
                parameters=selected.parameters,
                adapter_parameters=(
                    {}
                    if adapter is None
                    else adapter_parameters(adapter.engine_key, selected.parameters)
                ),
                replicate_mode=(
                    "rna" if adapter is None else adapter.replicate_mode
                ),
                target_rna_types=selected.target_rna_types,
                quantification_mode=(
                    selected.quantification_mode if adapter is None else None
                ),
                read_layout=selected.read_layout if adapter is None else None,
                execution_version=(
                    selected.execution_version if adapter is None else None
                ),
                preprocessing_preset=(
                    selected.preprocessing_preset if adapter is None else None
                ),
                preprocessing=(
                    selected.preprocessing.model_dump(mode="python")
                    if adapter is None and selected.preprocessing is not None
                    else None
                ),
            ),
        )

    def materialize(self) -> Path:
        """Reserve a task without overwriting files, including dangling symlinks."""
        return _materialize_json_contract(
            self.output,
            self.config.model_dump(mode="json"),
            self.effective.model_dump(mode="json"),
            config=self.config,
        )


@dataclass(frozen=True)
class OperationPlan:
    """Pure plan for one non-identification CLI or Python API operation."""

    operation: Literal["reference", "export", "tool"]
    output: Path
    config: dict[str, object]
    effective: dict[str, object]

    @classmethod
    def build(
        cls,
        operation: Literal["reference", "export", "tool"],
        output_dir: str | Path,
        config: dict[str, object],
        effective: dict[str, object],
    ) -> OperationPlan:
        """Normalize paths without probing the runtime or opening operation inputs."""
        output = normalize_lexical_path(output_dir)
        return cls(
            operation=operation,
            output=output,
            config=normalize_operation_payload(
                {"schema_version": 1, "operation": operation, **config}
            ),
            effective=normalize_operation_payload(
                {
                    "schema_version": 1,
                    "operation": operation,
                    "status": "planned",
                    **effective,
                }
            ),
        )

    def materialize(self) -> Path:
        """Write only config.json and effective.json into the operation directory."""
        return _materialize_json_contract(self.output, self.config, self.effective)

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-safe operation summary."""
        summary: dict[str, object] = {
            "operation": self.operation,
            "execute": bool(self.effective.get("execute", False)),
            "plan_directory": str(self.output),
            "configuration": str(self.output / "config.json"),
            "effective_configuration": str(self.output / "effective.json"),
        }
        for field in ("workflow", "species", "mode"):
            value = self.effective.get(field)
            if value is not None:
                summary[field] = value
        return summary


def _materialize_json_contract(
    output: Path,
    config_payload: dict[str, object],
    effective_payload: dict[str, object],
    *,
    config: AnalysisConfig | None = None,
) -> Path:
    """Create or verify a task-local JSON contract without touching other files."""
    if output.is_symlink():
        raise WorkflowError(f"Output directory must not be a symlink: {output}")
    if output.exists() and not output.is_dir():
        raise WorkflowError(f"Output path must be a directory: {output}")
    output.mkdir(parents=True, exist_ok=True)
    configuration = output / "config.json"
    effective = output / "effective.json"
    existing = [path for path in (configuration, effective) if path.exists()]
    for path in existing:
        if path.is_symlink() or not path.is_file():
            raise WorkflowError(f"Plan path must be a regular file: {path}")
    if len(existing) == 1:
        raise WorkflowError(
            f"Existing plan is incomplete: {existing[0]}; "
            "both config.json and effective.json are required"
        )
    if not existing:
        allowed = {"config.json", "effective.json"}
        unexpected = sorted(path.name for path in output.iterdir() if path.name not in allowed)
        if unexpected:
            raise WorkflowError(
                "Output directory must be empty except for config.json and effective.json; "
                "it already contains files outside the plan contract: " + ", ".join(unexpected)
            )
        _write_new_plan(configuration, config_payload, effective, effective_payload)
        return configuration

    current_config = _read_plan_json(configuration)
    current_effective = _read_plan_json(effective)
    requested_execute = bool(effective_payload.get("execute", False))
    current_execute = bool(current_effective.get("execute", False))
    status = current_effective.get("status")
    if status not in {"planned", "bound"}:
        raise WorkflowError(f"Existing plan has unsupported status: {status!r}")
    lifecycle = _read_recovery_state(output)
    if lifecycle is not None:
        _validate_recovery_state(
            lifecycle,
            config_payload=config_payload,
            effective_payload=effective_payload,
            config=config,
            validate_contract=False,
        )
    allowed = {"config.json", "effective.json"}
    if lifecycle is not None:
        allowed.update({ANALYSIS_RUN_LOCK, ANALYSIS_RUN_STATE, *_RECOVERABLE_TOP_LEVEL_ENTRIES})
        if any(
            path.name.startswith((".config.json.", ".effective.json."))
            and path.name.endswith(".part")
            for path in output.iterdir()
        ):
            allowed.update(
                path.name
                for path in output.iterdir()
                if path.name.startswith((".config.json.", ".effective.json."))
                and path.name.endswith(".part")
            )
    unexpected = sorted(path.name for path in output.iterdir() if path.name not in allowed)
    if unexpected and status != "bound":
        raise WorkflowError(
            "Output directory contains files outside the resumable task lifecycle; "
            "it already contains files outside the plan contract: " + ", ".join(unexpected)
        )
    if status == "bound" and not requested_execute:
        raise WorkflowError(
            "A bound task cannot be downgraded to a dry-run plan; "
            "use a new output directory for planning"
        )
    if status == "planned" and current_execute and not requested_execute:
        raise WorkflowError(
            "An executable plan cannot be downgraded to a dry-run plan; "
            "use a new output directory for planning"
        )

    ignored_config = {"execute"}
    ignored_effective = (
        {"execute", "status", "assembly", "comparisons"} if status == "bound" else {"execute"}
    )
    current_config_comparable = _without_fields(current_config, ignored_config)
    requested_config_comparable = _without_fields(config_payload, ignored_config)
    current_effective_comparable = _without_fields(current_effective, ignored_effective)
    requested_effective_comparable = _without_fields(effective_payload, ignored_effective)
    if current_config.get("allow_network") is True and config_payload.get("allow_network") is False:
        current_config_comparable.pop("allow_network", None)
        requested_config_comparable.pop("allow_network", None)
    if (
        current_effective.get("allow_network") is True
        and effective_payload.get("allow_network") is False
    ):
        current_effective_comparable.pop("allow_network", None)
        requested_effective_comparable.pop("allow_network", None)
    differences = _json_differences(
        current_config_comparable,
        requested_config_comparable,
        "config",
    )
    differences.extend(
        _json_differences(
            current_effective_comparable,
            requested_effective_comparable,
            "effective",
        )
    )
    if differences:
        detail = "; ".join(differences[:8])
        raise WorkflowError(
            "Existing plan file differs from the requested contract: "
            f"{configuration}; differences: {detail}"
        )
    if lifecycle is not None:
        _validate_recovery_state(
            lifecycle,
            config_payload=config_payload,
            effective_payload=effective_payload,
            config=config,
        )

    if status == "bound":
        return configuration
    if current_config == config_payload and current_effective == effective_payload:
        return configuration
    _replace_plan_files(configuration, config_payload, effective, effective_payload)
    return configuration


def analysis_contract_sha256(
    config_payload: dict[str, object],
    effective_payload: dict[str, object],
) -> str:
    """Hash the stable scientific contract while excluding run-only metadata."""
    import hashlib

    def stable(payload: dict[str, object]) -> dict[str, object]:
        selected = deepcopy(payload)
        for field in ("status", "assembly", "comparisons", "allow_network"):
            selected.pop(field, None)
        return selected

    encoded = json.dumps(
        {
            "config": stable(config_payload),
            "effective": stable(effective_payload),
        },
        sort_keys=True,
        separators=(",", ":"),
        default=str,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def analysis_input_signatures(config: AnalysisConfig) -> list[dict[str, object]]:
    """Return non-content file identities used to bind a retry to its original inputs."""
    paths: list[Path] = []
    for sample in config.samples:
        paths.extend(sample.fastq1_files)
        paths.extend(sample.fastq2_files)
    if config.reference.bundle is not None:
        paths.append(config.reference.bundle)
    if (
        config.reference.auto_build is not None
        and config.reference.auto_build.spec_file is not None
    ):
        paths.append(config.reference.auto_build.spec_file)

    signatures: list[dict[str, object]] = []
    seen: set[str] = set()
    for path in paths:
        normalized = str(Path(os.path.abspath(path.expanduser())))  # noqa: PTH100
        if normalized in seen:
            continue
        seen.add(normalized)
        try:
            selected = Path(normalized)
            stat = selected.stat()
        except FileNotFoundError:
            signatures.append({"path": normalized, "exists": False})
            continue
        except (OSError, RuntimeError, ValueError) as error:
            raise WorkflowError(
                f"Cannot inspect task input for retry validation {normalized}: {error}"
            ) from error
        if not selected.is_file():
            raise WorkflowError(
                f"Task input for retry validation is not a regular file: {normalized}"
            )
        signatures.append(
            {
                "path": normalized,
                "exists": True,
                "size": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
        )
    return signatures


def _read_recovery_state(output: Path) -> dict[str, object] | None:
    path = output / ANALYSIS_RUN_STATE
    if path.is_symlink():
        raise WorkflowError(f"Analysis lifecycle state must not be a symlink: {path}")
    if not path.exists():
        return None
    if not path.is_file():
        raise WorkflowError(f"Analysis lifecycle state must be a regular file: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise WorkflowError(
            f"Cannot read existing analysis lifecycle state {path}: {error}"
        ) from error
    if not isinstance(payload, dict):
        raise WorkflowError(f"Analysis lifecycle state must contain a JSON object: {path}")
    schema_version = payload.get("schema_version")
    if schema_version not in {1, 2}:
        raise WorkflowError(
            f"Analysis lifecycle state has unsupported schema version: {schema_version!r}"
        )
    status = payload.get("status")
    if status not in {"staging", "failed", "committed"}:
        raise WorkflowError(f"Analysis lifecycle state has unsupported status: {status!r}")
    if not isinstance(payload.get("workflow"), str):
        raise WorkflowError("Analysis lifecycle state must contain a workflow string")
    if status == "failed" and payload.get("recoverable") is False:
        raise WorkflowError("Analysis lifecycle state is explicitly marked as not recoverable")
    contract_sha256 = payload.get("contract_sha256")
    if contract_sha256 is not None and not (
        isinstance(contract_sha256, str)
        and len(contract_sha256) == 64
        and all(character in "0123456789abcdef" for character in contract_sha256)
    ):
        raise WorkflowError("Analysis lifecycle state has an invalid contract checksum")
    inputs = payload.get("inputs")
    if inputs is not None and not isinstance(inputs, list):
        raise WorkflowError("Analysis lifecycle state inputs must be a list")
    return payload


def _validate_recovery_state(
    lifecycle: dict[str, object],
    *,
    config_payload: dict[str, object],
    effective_payload: dict[str, object],
    config: AnalysisConfig | None,
    validate_contract: bool = True,
) -> None:
    status = lifecycle.get("status")
    if status == "committed":
        raise WorkflowError(
            "Output directory already contains a committed GlycoRNAScout lifecycle; "
            "choose a new output directory"
        )
    if status not in _RECOVERABLE_RUN_STATUSES:
        raise WorkflowError(f"Analysis lifecycle state cannot be resumed from status {status!r}")
    requested_workflow = effective_payload.get("workflow")
    if lifecycle.get("workflow") != requested_workflow:
        raise WorkflowError(
            "Existing analysis lifecycle belongs to a different workflow: "
            f"{lifecycle.get('workflow')!r} != {requested_workflow!r}"
        )
    if not validate_contract:
        return
    recorded_sha256 = lifecycle.get("contract_sha256")
    if recorded_sha256 is not None:
        requested_sha256 = analysis_contract_sha256(config_payload, effective_payload)
        if recorded_sha256 != requested_sha256:
            raise WorkflowError(
                "Existing analysis lifecycle contract differs from the requested task; "
                "choose a new output directory"
            )
    recorded_inputs = lifecycle.get("inputs")
    if recorded_inputs is not None:
        if config is None:
            raise WorkflowError("Cannot validate task inputs without an AnalysisConfig")
        requested_inputs = analysis_input_signatures(config)
        if recorded_inputs != requested_inputs:
            raise WorkflowError(
                "Existing analysis lifecycle inputs differ from the requested task; "
                "choose a new output directory"
            )


def _read_plan_json(path: Path) -> dict[str, object]:
    if path.is_symlink() or not path.is_file():
        raise WorkflowError(f"Plan path must be a regular file: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise WorkflowError(f"Cannot read existing plan file {path}: {error}") from error
    if not isinstance(payload, dict):
        raise WorkflowError(f"Existing plan file must contain a JSON object: {path}")
    return payload


def _without_fields(payload: dict[str, object], fields: set[str]) -> dict[str, object]:
    return {key: value for key, value in payload.items() if key not in fields}


def _json_differences(current: object, requested: object, prefix: str) -> list[str]:
    if isinstance(current, dict) and isinstance(requested, dict):
        differences: list[str] = []
        keys = sorted(set(current) | set(requested))
        for key in keys:
            child = f"{prefix}.{key}" if prefix else str(key)
            if key not in current:
                differences.append(f"{child}: missing -> {requested[key]!r}")
            elif key not in requested:
                differences.append(f"{child}: {current[key]!r} -> missing")
            else:
                differences.extend(_json_differences(current[key], requested[key], child))
        return differences
    if isinstance(current, list) and isinstance(requested, list):
        if len(current) != len(requested):
            return [f"{prefix}: list length {len(current)} -> {len(requested)}"]
        differences = []
        for index, (left, right) in enumerate(zip(current, requested, strict=True)):
            differences.extend(_json_differences(left, right, f"{prefix}[{index}]"))
        return differences
    if current != requested:
        return [f"{prefix}: {current!r} -> {requested!r}"]
    return []


def _write_new_plan(
    configuration: Path,
    config_payload: dict[str, object],
    effective: Path,
    effective_payload: dict[str, object],
) -> None:
    created: list[Path] = []
    try:
        for path, payload in (
            (configuration, config_payload),
            (effective, effective_payload),
        ):
            if path.is_symlink():
                raise WorkflowError(f"Plan file must not be a symlink: {path}")
            with path.open("x", encoding="utf-8") as stream:
                created.append(path)
                stream.write(json.dumps(payload, indent=2, default=str) + "\n")
    except Exception:
        for path in created:
            path.unlink(missing_ok=True)
        raise


def _replace_plan_files(
    configuration: Path,
    config_payload: dict[str, object],
    effective: Path,
    effective_payload: dict[str, object],
) -> None:
    originals = {
        configuration: configuration.read_bytes(),
        effective: effective.read_bytes(),
    }
    try:
        _replace_json_atomic(configuration, config_payload)
        _replace_json_atomic(effective, effective_payload)
    except Exception:
        for path, data in originals.items():
            _replace_bytes_atomic(path, data)
        raise


def _replace_json_atomic(path: Path, payload: dict[str, object]) -> None:
    _replace_bytes_atomic(
        path,
        (json.dumps(payload, indent=2, default=str) + "\n").encode("utf-8"),
    )


def _replace_bytes_atomic(path: Path, data: bytes) -> None:
    temporary = path.with_name(f".{path.name}.{os.getpid()}.part")
    temporary.unlink(missing_ok=True)
    try:
        with temporary.open("xb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def read_effective(directory: Path) -> EffectiveConfig:
    """Read the versioned contract used by the native adapter."""
    return EffectiveConfig.model_validate_json(
        (directory / "effective.json").read_text(encoding="utf-8")
    )


def save_bound_effective(directory: Path, effective: EffectiveConfig) -> None:
    """Replace the package plan only after the native input bindings have succeeded."""
    temporary = directory / ".effective.json.part"
    with temporary.open("x", encoding="utf-8") as stream:
        try:
            stream.write(effective.model_dump_json(indent=2) + "\n")
            stream.flush()
            temporary.replace(directory / "effective.json")
        finally:
            temporary.unlink(missing_ok=True)
