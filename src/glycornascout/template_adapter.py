"""Compatibility boundary for externally maintained native templates."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import tempfile
import zipfile
from copy import deepcopy
from importlib.resources import files
from pathlib import Path, PurePosixPath
from typing import Any, Literal

import yaml

from glycornascout.adapter_contract import install_adapter_resources
from glycornascout.catalog import GENERAL_PIPELINE
from glycornascout.errors import (
    ConfigurationError,
    DependencyError,
    ReferenceError,
    TemplateCompatibilityError,
    WorkflowError,
)
from glycornascout.native_tools import verify_bound_native_tools
from glycornascout.runtime import RuntimePaths, engine_key, public_native_label
from glycornascout.uploaded_task import make_sealed_task

_BOUND_RECEIPT_STATUS = "task_configuration_bound_not_scientific_execution_accepted"


def materialize_native_template(
    output: Path,
    design: dict[str, Any],
    paths: dict[str, str],
    *,
    type_subset: bool,
    saved_design: dict[str, Any],
    runtime: RuntimePaths | None = None,
) -> Path:
    """Bind one registered adapter without editing source by textual anchors."""
    binding = deepcopy(design)
    verify_bound_task(output)
    effective_path = output / "effective.json"
    if effective_path.exists():
        effective = _read_json_mapping(effective_path, "effective plan")
        if effective.get("status") == "bound":
            if effective.get("workflow") == GENERAL_PIPELINE:
                raise WorkflowError("General Pipeline uses its package-owned binding path")
            config_path = _task_file(output, "config.yaml")
            config = _read_yaml_mapping(
                _read_regular_bytes(config_path, "bound task configuration"),
                config_path,
            )
            if config.get("web_design") != saved_design:
                raise WorkflowError("Bound native template differs from the requested task design")
            return config_path
    previous = set(output.iterdir())
    try:
        path = _make_task_config(
            output,
            binding,
            paths,
            type_subset=type_subset,
            runtime=runtime,
        )
        if path.resolve() != output.resolve() / "config.yaml" or path.is_symlink():
            raise WorkflowError("Native adapter returned a configuration outside the task")
        return _restore_public_design(path, saved_design, type_subset=type_subset)
    except (
        OSError,
        ValueError,
        KeyError,
        ImportError,
        WorkflowError,
        ReferenceError,
        DependencyError,
        yaml.YAMLError,
    ) as error:
        for path in set(output.iterdir()) - previous:
            if not path.is_symlink() and path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()
        message = public_native_label(str(error))
        if isinstance(error, ReferenceError):
            raise ReferenceError(message) from None
        raise TemplateCompatibilityError(
            f"Native template binding failed for {public_native_label(design['pipeline_id'])}: "
            f"{message}"
        ) from None


def _task_file(snapshot: Path, relative: str) -> Path:
    path = snapshot / relative
    if (
        snapshot.is_symlink()
        or path.is_symlink()
        or not path.resolve().is_relative_to(snapshot.resolve())
    ):
        raise WorkflowError(f"Native task binding requires a task-local file: {relative}")
    return path


def verify_bound_task(directory: Path) -> None:
    """Verify an already-bound task before any rerun may rewrite its files."""
    effective_path = directory / "effective.json"
    if not effective_path.exists():
        return
    effective = _read_json_mapping(effective_path, "effective plan")
    if effective.get("status") != "bound":
        return
    if effective.get("workflow") == GENERAL_PIPELINE:
        _verify_bound_general_task(directory, effective)
        return

    config_path = directory / "config.yaml"
    config_bytes = _read_regular_bytes(config_path, "bound task configuration")
    config = _read_yaml_mapping(config_bytes, config_path)
    receipt = _read_json_mapping(directory / "task-binding.json", "task-binding receipt")
    if receipt.get("status") != _BOUND_RECEIPT_STATUS:
        raise WorkflowError("Bound task receipt has an unsupported status")
    if receipt.get("config_sha256") != hashlib.sha256(config_bytes).hexdigest():
        raise WorkflowError(
            "Bound task configuration checksum changed; refusing to rewrite the task"
        )

    samples = _read_regular_bytes(directory / "native-samples.tsv", "bound sample table")
    if receipt.get("samples_sha256") != hashlib.sha256(samples).hexdigest():
        raise WorkflowError("Bound task sample table checksum changed")

    design = config.get("web_design")
    if not isinstance(design, dict):
        raise WorkflowError("Bound task configuration has no web_design object")
    if receipt.get("pipeline_id") != design.get("pipeline_id"):
        raise WorkflowError("Bound task receipt workflow differs from its configuration")
    if receipt.get("species") != design.get("species"):
        raise WorkflowError("Bound task receipt species differs from its configuration")
    expected_mode = "custom" if design.get("reference_source") == "custom" else "prepared"
    if receipt.get("mode") != expected_mode:
        raise WorkflowError("Bound task receipt reference mode differs from its configuration")

    provenance = config.get("web_provenance")
    if not isinstance(provenance, dict):
        raise WorkflowError("Bound task configuration has no web_provenance object")
    if receipt.get("task_changes") != provenance.get("task_changes"):
        raise WorkflowError("Bound task receipt changes differ from its configuration")
    if receipt.get("adapter_contract") != config.get("adapter_contract"):
        raise WorkflowError("Bound task receipt adapter contract differs from its configuration")
    if receipt.get("source_manifest_sha256") != provenance.get("source_manifest_sha256"):
        raise WorkflowError("Bound task receipt source manifest differs from its configuration")
    if receipt.get("source_binding") != config.get("web_source_binding"):
        raise WorkflowError("Bound task receipt source binding differs from its configuration")
    if receipt.get("source_runtime") != config.get("web_source_runtime"):
        raise WorkflowError("Bound task receipt source runtime differs from its configuration")
    try:
        verify_bound_native_tools(config, receipt.get("native_tools"))
    except DependencyError as error:
        raise WorkflowError(public_native_label(str(error))) from None

    _verify_task_payload(directory / "native-template", provenance.get("task_payload_sha256"))
    _verify_source_binding(directory, config, receipt, provenance)
    _verify_source_runtime(directory, config.get("web_source_runtime"))
    if expected_mode == "custom":
        _verify_custom_reference(directory, config)
        _verify_source_input(directory, receipt)


def _verify_bound_general_task(directory: Path, effective: dict[str, Any]) -> None:
    """Verify the package-owned General binding before a retry may rewrite files."""
    config_path = directory / "config.yaml"
    config_bytes = _read_regular_bytes(config_path, "bound General task configuration")
    config = _read_yaml_mapping(config_bytes, config_path)
    receipt = _read_json_mapping(directory / "task-binding.json", "task-binding receipt")
    if receipt.get("schema_version") != 1:
        raise WorkflowError("Bound General task receipt has an unsupported schema")
    if receipt.get("status") != _BOUND_RECEIPT_STATUS:
        raise WorkflowError("Bound General task receipt has an unsupported status")
    if receipt.get("workflow") != GENERAL_PIPELINE:
        raise WorkflowError("Bound General task receipt workflow differs")
    if receipt.get("config_sha256") != hashlib.sha256(config_bytes).hexdigest():
        raise WorkflowError(
            "Bound General task configuration checksum changed; refusing to rewrite the task"
        )
    design = config.get("web_design")
    if not isinstance(design, dict):
        raise WorkflowError("Bound General task configuration has no web_design object")
    if receipt.get("species") != design.get("species"):
        raise WorkflowError("Bound General task receipt species differs from its configuration")
    if receipt.get("assembly") != effective.get("assembly"):
        raise WorkflowError("Bound General task receipt assembly differs from the effective plan")
    reference = effective.get("reference")
    reference_mode = receipt.get("reference_mode")
    if (
        not isinstance(reference, dict)
        or reference_mode not in {"prepared", "custom", "auto-build"}
        or reference.get("mode") != reference_mode
    ):
        raise WorkflowError(
            "Bound General task receipt reference mode differs from the effective plan"
        )
    reference_files = config.get("reference_files")
    recorded = receipt.get("reference_files")
    if not isinstance(reference_files, dict) or not isinstance(recorded, dict):
        raise WorkflowError("Bound General task receipt has no reference file inventory")
    for role, row in sorted(recorded.items()):
        path_value = reference_files.get(role)
        if not isinstance(path_value, str) or not isinstance(row, dict):
            raise WorkflowError(f"Bound General task reference role is incomplete: {role}")
        reference_path = Path(path_value)
        if reference_path.is_symlink() or not reference_path.is_file():
            raise WorkflowError(
                f"Bound General task reference file is missing: {reference_path.name}"
            )
        if row.get("bytes") != reference_path.stat().st_size:
            raise WorkflowError(f"Bound General task reference file changed: {reference_path.name}")
        digest = hashlib.sha256()
        with reference_path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != row.get("sha256"):
            raise WorkflowError(f"Bound General task reference file changed: {reference_path.name}")
    _verify_bound_general_inputs(config, receipt)
    if reference_mode == "custom":
        _verify_bound_general_source(directory, reference, receipt)


def _verify_bound_general_inputs(config: dict[str, Any], receipt: dict[str, Any]) -> None:
    """Verify the immutable input FASTQ inventory before a General retry writes."""
    configured = config.get("files")
    recorded = receipt.get("input_files")
    if not isinstance(configured, dict) or not configured:
        raise WorkflowError("Bound General task configuration has no input FASTQ files")
    if not isinstance(recorded, dict) or set(recorded) != set(configured):
        raise WorkflowError("Bound General task receipt has no matching input FASTQ inventory")
    for key, row in sorted(recorded.items()):
        path_value = configured.get(key)
        if not isinstance(path_value, str) or not isinstance(row, dict):
            raise WorkflowError(f"Bound General task input FASTQ record is incomplete: {key}")
        if row.get("path") != path_value:
            raise WorkflowError(f"Bound General task input FASTQ path differs: {key}")
        path = Path(path_value)
        if not path.is_absolute() or path.is_symlink() or not path.is_file():
            raise WorkflowError(f"Bound General task input FASTQ is missing: {key}")
        expected_bytes = row.get("bytes")
        expected_sha = row.get("sha256")
        if (
            type(expected_bytes) is not int
            or expected_bytes < 0
            or not isinstance(expected_sha, str)
            or len(expected_sha) != 64
            or any(character not in "0123456789abcdef" for character in expected_sha)
        ):
            raise WorkflowError(f"Bound General task input FASTQ receipt is malformed: {key}")
        try:
            actual_bytes = path.stat().st_size
        except OSError as error:
            raise WorkflowError(
                f"Cannot inspect bound General input FASTQ {key}: {error}"
            ) from error
        if actual_bytes != expected_bytes or _sha256_file(path) != expected_sha:
            raise WorkflowError(f"Bound General task input FASTQ changed: {key}")


def _verify_bound_general_source(
    directory: Path,
    reference: dict[str, Any],
    receipt: dict[str, Any],
) -> None:
    """Verify the external custom reference before a bound General retry writes."""
    source_input = receipt.get("source_input")
    if not isinstance(source_input, dict):
        raise WorkflowError("Bound General custom task has no source input receipt")
    kind = source_input.get("kind")
    expected_key = {"root": "root", "bundle": "bundle"}.get(kind) if isinstance(kind, str) else None
    if expected_key is None:
        raise WorkflowError("Bound General custom source input receipt is malformed")
    configured = reference.get(expected_key)
    recorded_value = source_input.get("path")
    if not isinstance(configured, str) or not isinstance(recorded_value, str):
        raise WorkflowError("Bound General custom reference source path is missing")
    configured_path = Path(os.path.abspath(Path(configured).expanduser()))  # noqa: PTH100
    recorded_path = Path(os.path.abspath(Path(recorded_value).expanduser()))  # noqa: PTH100
    if configured_path != recorded_path:
        raise WorkflowError("Bound General custom reference source differs from the plan")
    _verify_source_input(directory, receipt)


def bound_reference_source_record(
    directory: Path,
    source: Path,
    *,
    kind: Literal["root", "bundle"],
    snapshot: Path | None = None,
) -> dict[str, object]:
    """Build the immutable source receipt for a bound custom reference."""
    source = Path(os.path.abspath(source.expanduser()))  # noqa: PTH100
    if kind == "root":
        if snapshot is None:
            raise WorkflowError("Root reference binding requires its task-local snapshot")
        inventory = _source_inventory(source)
        snapshot_relative = snapshot.relative_to(directory).as_posix()
        snapshot_path = _task_path(directory, snapshot_relative, "reference source snapshot")
        if not snapshot_path.is_file():
            raise WorkflowError("Root reference snapshot is missing")
        if _zip_inventory(snapshot_path) != inventory:
            raise WorkflowError("Root reference snapshot differs from the source input")
        source_input: dict[str, object] = {
            "kind": "root",
            "path": str(source),
            "files": inventory,
            "snapshot": snapshot_relative,
            "snapshot_sha256": _sha256_file(snapshot_path),
        }
    else:
        if snapshot is not None:
            raise WorkflowError("Bundle reference binding must not provide a root snapshot")
        if source.is_symlink() or not source.is_file():
            raise WorkflowError("Bundle reference input must be a regular file")
        source_input = {
            "kind": "bundle",
            "path": str(source),
            "sha256": _sha256_file(source),
        }
    return source_input


def record_bound_reference_source(
    directory: Path,
    source: Path,
    *,
    kind: Literal["root", "bundle"],
    snapshot: Path | None = None,
) -> None:
    """Record the exact source input used to create a bound custom reference."""
    receipt_path = directory / "task-binding.json"
    receipt = _read_json_mapping(receipt_path, "task-binding receipt")
    if receipt.get("status") != _BOUND_RECEIPT_STATUS:
        raise WorkflowError("Reference source can only be recorded for a bound task")
    source_input = bound_reference_source_record(
        directory,
        source,
        kind=kind,
        snapshot=snapshot,
    )
    receipt["source_input"] = source_input
    _write_json_atomic(receipt_path, receipt)


def _read_regular_bytes(path: Path, label: str) -> bytes:
    if path.is_symlink() or not path.is_file():
        raise WorkflowError(f"{label} must be a regular task-local file: {path}")
    try:
        return path.read_bytes()
    except OSError as error:
        raise WorkflowError(f"Cannot read {label}: {path}: {error}") from error


def _read_json_mapping(path: Path, label: str) -> dict[str, Any]:
    data = _read_regular_bytes(path, label)
    try:
        value = json.loads(data)
    except (UnicodeError, json.JSONDecodeError) as error:
        raise WorkflowError(f"{label} is not valid JSON: {path}: {error}") from error
    if not isinstance(value, dict):
        raise WorkflowError(f"{label} must contain a JSON object: {path}")
    return value


def _read_yaml_mapping(data: bytes, path: Path) -> dict[str, Any]:
    try:
        value = yaml.safe_load(data)
    except yaml.YAMLError as error:
        raise WorkflowError(
            f"Bound task configuration is not valid YAML: {path}: {error}"
        ) from error
    if not isinstance(value, dict):
        raise WorkflowError(f"Bound task configuration must be a YAML mapping: {path}")
    return value


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        raise WorkflowError(f"Cannot hash task-local file: {path}: {error}") from error
    return digest.hexdigest()


def _source_inventory(source: Path) -> dict[str, str]:
    if source.is_symlink() or not source.is_dir():
        raise WorkflowError("Custom reference source must be a regular directory")
    inventory: dict[str, str] = {}
    try:
        for path in source.rglob("*"):
            if path.is_symlink():
                raise WorkflowError(f"Custom reference source contains a symlink: {path}")
            if path.is_dir():
                continue
            if not path.is_file():
                raise WorkflowError(f"Custom reference source contains a non-regular entry: {path}")
            relative = path.relative_to(source).as_posix()
            _safe_relative_path(relative, "custom reference source")
            inventory[relative] = _sha256_file(path)
    except OSError as error:
        raise WorkflowError(f"Cannot inspect custom reference source: {source}: {error}") from error
    return inventory


def _zip_inventory(path: Path) -> dict[str, str]:
    inventory: dict[str, str] = {}
    try:
        with zipfile.ZipFile(path) as archive:
            for info in archive.infolist():
                if info.is_dir():
                    continue
                relative = PurePosixPath(info.filename)
                if (
                    relative.is_absolute()
                    or "\\" in info.filename
                    or any(part in {"", ".", ".."} for part in relative.parts)
                ):
                    raise WorkflowError(
                        f"Reference source snapshot contains an unsafe member: {info.filename!r}"
                    )
                normalized = relative.as_posix()
                if normalized in inventory:
                    raise WorkflowError(
                        f"Reference source snapshot contains a duplicate member: {normalized}"
                    )
                digest = hashlib.sha256()
                with archive.open(info) as stream:
                    for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                        digest.update(chunk)
                inventory[normalized] = digest.hexdigest()
    except (OSError, zipfile.BadZipFile) as error:
        raise WorkflowError(f"Cannot inspect reference source snapshot: {path}: {error}") from error
    return inventory


def _verify_source_input(directory: Path, receipt: dict[str, Any]) -> None:
    source_input = receipt.get("source_input")
    if not isinstance(source_input, dict):
        raise WorkflowError("Bound custom task has no source input receipt")
    kind = source_input.get("kind")
    path_value = source_input.get("path")
    if kind not in {"root", "bundle"} or not isinstance(path_value, str):
        raise WorkflowError("Bound custom task source input receipt is malformed")
    source = Path(path_value)
    if kind == "root":
        expected = source_input.get("files")
        if not isinstance(expected, dict) or not expected:
            raise WorkflowError("Bound root reference source inventory is missing")
        if _source_inventory(source) != expected:
            raise WorkflowError("Bound root reference source changed since task binding")
        snapshot_value = source_input.get("snapshot")
        snapshot_sha = source_input.get("snapshot_sha256")
        if not isinstance(snapshot_value, str) or not isinstance(snapshot_sha, str):
            raise WorkflowError("Bound root reference snapshot receipt is incomplete")
        snapshot = _task_path(directory, snapshot_value, "reference source snapshot")
        if _sha256_file(snapshot) != snapshot_sha:
            raise WorkflowError("Bound root reference source snapshot changed")
    else:
        expected_sha = source_input.get("sha256")
        if not isinstance(expected_sha, str) or source.is_symlink() or not source.is_file():
            raise WorkflowError("Bound bundle reference source is missing")
        if _sha256_file(source) != expected_sha:
            raise WorkflowError("Bound bundle reference source changed since task binding")


def _write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".part", dir=path.parent
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(json.dumps(payload, indent=2) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _verify_task_payload(root: Path, expected_hashes: object) -> None:
    if root.is_symlink() or not root.is_dir():
        raise WorkflowError("Bound task has no regular native-template directory")
    if not isinstance(expected_hashes, dict) or not expected_hashes:
        raise WorkflowError("Bound task has no native-template payload checksum map")
    expected: dict[str, str] = {}
    for relative, checksum in expected_hashes.items():
        if not isinstance(relative, str) or not isinstance(checksum, str):
            raise WorkflowError("Bound task native-template checksum map is malformed")
        _safe_relative_path(relative, "native-template")
        expected[relative] = checksum
    actual_files: set[str] = set()
    for path in root.rglob("*"):
        if path.is_symlink():
            raise WorkflowError(f"Bound task native-template contains a symlink: {path}")
        if path.is_dir():
            continue
        if not path.is_file():
            raise WorkflowError(f"Bound task native-template contains a non-regular entry: {path}")
        actual_files.add(path.relative_to(root).as_posix())
    if actual_files != set(expected):
        missing = sorted(set(expected) - actual_files)
        extra = sorted(actual_files - set(expected))
        detail = []
        if missing:
            detail.append("missing: " + ", ".join(missing[:5]))
        if extra:
            detail.append("extra: " + ", ".join(extra[:5]))
        raise WorkflowError("Bound task native-template inventory changed: " + "; ".join(detail))
    for relative, checksum in expected.items():
        path = _task_file(root, relative)
        if not path.is_file():
            raise WorkflowError(f"Bound task native-template file is missing: {relative}")
        if _sha256_file(path) != checksum:
            raise WorkflowError(f"Bound task native-template checksum changed: {relative}")


def _verify_source_binding(
    directory: Path,
    config: dict[str, Any],
    receipt: dict[str, Any],
    provenance: dict[str, Any],
) -> None:
    pointer = config.get("web_source_binding")
    if not isinstance(pointer, dict):
        raise WorkflowError("Bound task has no saved reference source binding")
    relative = pointer.get("path")
    checksum = pointer.get("sha256")
    if not isinstance(relative, str) or not isinstance(checksum, str):
        raise WorkflowError("Bound task reference source binding pointer is malformed")
    path = _task_path(directory, relative, "reference source binding")
    data = _read_regular_bytes(path, "reference source binding")
    if _sha256_file(path) != checksum:
        raise WorkflowError("Bound task reference source binding checksum changed")
    try:
        record = json.loads(data)
    except (UnicodeError, json.JSONDecodeError) as error:
        raise WorkflowError("Bound task reference source binding is not valid JSON") from error
    if not isinstance(record, dict):
        raise WorkflowError("Bound task reference source binding must be a JSON object")
    manifest = record.get("manifest")
    manifest_sha = record.get("manifest_sha256")
    if (
        not isinstance(manifest, dict)
        or not isinstance(manifest_sha, str)
        or _canonical_json_sha(manifest) != manifest_sha
        or pointer.get("manifest_sha256") != manifest_sha
        or provenance.get("source_manifest_sha256") != manifest_sha
        or receipt.get("source_manifest_sha256") != manifest_sha
    ):
        raise WorkflowError("Bound task reference source manifest checksum changed")
    design = config.get("web_design")
    if not isinstance(design, dict) or not isinstance(record.get("design"), dict):
        raise WorkflowError("Bound task reference source binding has no task design")
    for key in ("pipeline_id", "species", "assembly", "reference_source"):
        if record["design"].get(key) != design.get(key):
            raise WorkflowError(f"Bound task reference source design differs at {key}")
    upload = record.get("upload_archive")
    if upload is not None:
        if not isinstance(upload, dict):
            raise WorkflowError("Bound task uploaded archive record is malformed")
        archive_path = upload.get("path")
        archive_sha = upload.get("sha256")
        if not isinstance(archive_path, str) or not isinstance(archive_sha, str):
            raise WorkflowError("Bound task uploaded archive record is incomplete")
        archive = Path(archive_path)
        if archive.is_symlink() or not archive.is_file():
            raise WorkflowError("Bound task uploaded archive is missing")
        if _sha256_file(archive) != archive_sha:
            raise WorkflowError("Bound task uploaded archive checksum changed")


def _verify_source_runtime(directory: Path, runtime: object) -> None:
    if not isinstance(runtime, dict):
        raise WorkflowError("Bound task has no saved reference runtime")
    if (
        runtime.get("directory") != "reference-runtime"
        or not isinstance(runtime.get("entry"), str)
        or not isinstance(runtime.get("sha256"), dict)
        or not runtime["sha256"]
    ):
        raise WorkflowError("Bound task reference runtime contract is incomplete")
    root = directory / "reference-runtime"
    if root.is_symlink() or not root.is_dir():
        raise WorkflowError("Bound task reference runtime directory is missing")
    for relative, checksum in runtime["sha256"].items():
        if not isinstance(relative, str) or not isinstance(checksum, str):
            raise WorkflowError("Bound task reference runtime checksum map is malformed")
        path = _task_path(root, relative, "reference runtime")
        if path.is_symlink() or not path.is_file():
            raise WorkflowError(f"Bound task reference runtime file is missing: {relative}")
        if _sha256_file(path) != checksum:
            raise WorkflowError(f"Bound task reference runtime checksum changed: {relative}")


def _normalize_reference_manifest_identity(manifest: dict[str, Any]) -> dict[str, Any]:
    if "workflow_id" not in manifest:
        return manifest
    normalized = dict(manifest)
    public_id = normalized.pop("workflow_id")
    if not isinstance(public_id, str):
        raise WorkflowError("Custom bound task reference workflow identity is malformed")
    try:
        native_id = engine_key(public_id)
    except (ConfigurationError, KeyError, ValueError):
        raise WorkflowError("Custom bound task reference workflow is not registered") from None
    declared = normalized.get("pipeline_id")
    if declared is not None and declared not in (native_id, public_id):
        raise WorkflowError("Custom bound task reference workflow identities disagree")
    normalized["pipeline_id"] = native_id
    return normalized


def _verify_custom_reference(directory: Path, config: dict[str, Any]) -> None:
    profile = config.get("web_reference_profile")
    if not isinstance(profile, dict):
        raise WorkflowError("Custom bound task has no saved reference profile")
    root = directory / "custom-reference"
    if root.is_symlink() or not root.is_dir():
        raise WorkflowError("Custom bound task reference staging directory is missing")
    for path in root.rglob("*"):
        if path.is_symlink():
            raise WorkflowError(f"Custom bound task reference contains a symlink: {path}")
        if not path.is_dir() and not path.is_file():
            raise WorkflowError(f"Custom bound task reference contains a non-regular entry: {path}")
    manifest_path = root / "web-reference.json"
    manifest = _normalize_reference_manifest_identity(
        _read_json_mapping(manifest_path, "custom reference manifest")
    )
    if manifest != profile:
        raise WorkflowError("Custom bound task reference manifest differs from its saved profile")
    prefix = profile.get("reference_root")
    if not isinstance(prefix, str):
        raise WorkflowError("Custom bound task reference root is missing")
    _safe_relative_path(prefix, "custom reference root")
    reference_root = _task_path(root, prefix, "custom reference root")
    if reference_root.is_symlink() or not reference_root.is_dir():
        raise WorkflowError("Custom bound task reference payload directory is missing")
    files = profile.get("files")
    if not isinstance(files, list):
        raise WorkflowError("Custom bound task reference manifest has no file list")
    for row in files:
        if not isinstance(row, dict) or not isinstance(row.get("path"), str):
            raise WorkflowError("Custom bound task reference file entry is malformed")
        relative = f"{prefix}/{row['path']}"
        path = _task_path(root, relative, "custom reference payload")
        if path.is_symlink() or not path.is_file():
            raise WorkflowError(f"Custom bound task reference payload is missing: {row['path']}")
        checksum = row.get("sha256")
        if checksum is not None and (
            not isinstance(checksum, str) or _sha256_file(path) != checksum
        ):
            raise WorkflowError(f"Custom bound task reference payload changed: {row['path']}")


def _task_path(root: Path, relative: str, label: str) -> Path:
    _safe_relative_path(relative, label)
    return _task_file(root, relative)


def _safe_relative_path(relative: str, label: str) -> None:
    path = PurePosixPath(relative)
    if (
        not relative
        or path.is_absolute()
        or "\\" in relative
        or any(part in {"", ".", ".."} for part in path.parts)
    ):
        raise WorkflowError(f"{label} must be a safe relative path: {relative!r}")


def _canonical_json_sha(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _record_task_file(
    snapshot: Path, relative: str, data: bytes, provenance: dict[str, Any]
) -> dict[str, str | None]:
    _task_file(snapshot, relative).write_bytes(data)
    checksum = hashlib.sha256(data).hexdigest()
    previous = provenance["task_payload_sha256"][relative]
    provenance["task_payload_sha256"][relative] = checksum
    provenance["task_changes"][relative] = {
        "before": provenance["original_payload_sha256"].get(relative),
        "after": checksum,
    }
    return {"before": previous, "after": checksum}


def _install_uploaded_resolver(directory: Path, cfg: dict[str, Any]) -> None:
    _wrap_task_entry(
        directory,
        cfg,
        "workflow-runtime.py",
        "uploaded-native-runtime.py",
        "uploaded-reference-runtime.py.in",
    )


def _wrap_task_entry(
    directory: Path, cfg: dict[str, Any], entry: str, original_name: str, resource: str
) -> None:
    snapshot = directory / "native-template"
    provenance = cfg["web_provenance"]
    relative = f"main/src/{entry}"
    original = _task_file(snapshot, relative).read_bytes()
    checksum = hashlib.sha256(original).hexdigest()
    if provenance["task_payload_sha256"].get(relative) != checksum:
        raise WorkflowError(f"{entry} differs from its verified task copy")
    companion = f"main/src/{original_name}"
    with _task_file(snapshot, companion).open("xb") as stream:
        stream.write(original)
    provenance["task_payload_sha256"][companion] = checksum
    provenance["task_changes"][companion] = {"before": None, "after": checksum}
    adapter = files("glycornascout").joinpath("resources").joinpath(resource)
    _record_task_file(snapshot, relative, adapter.read_bytes(), provenance)


def _make_task_config(
    output: Path,
    design: dict[str, Any],
    paths: dict[str, str],
    *,
    type_subset: bool,
    runtime: RuntimePaths | None = None,
) -> Path:
    from glycoserver.workflow_selection import for_submission

    if design["reference_source"] == "custom":
        from glycoserver import compact_references, source_zip

        archive = paths["reference_bundle"]
        if source_zip.selected(design):
            archive = source_zip.normalize(archive, output, design)
        archive, _conversion = compact_references.normalize_archive(archive, output, design)
        paths = dict(paths, reference_bundle=archive)
    entry = for_submission(design)
    if entry is None:
        raise ReferenceError("RNA type selection requires the unified reference runtime")
    runtime_kwargs = {"runtime": runtime} if runtime is not None else {}
    config_path = make_sealed_task(entry, output, design, paths, **runtime_kwargs)
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if not isinstance(cfg, dict):
        raise WorkflowError("Native task configuration must be a mapping")
    submitted = design.get("adapter_parameters", design["analysis_parameters"])
    if not isinstance(submitted, dict):
        raise WorkflowError("Native adapter parameters must be an object")
    install_adapter_resources(
        output,
        cfg,
        engine_key=design["pipeline_id"],
        submitted_parameters=submitted,
    )
    if type_subset:
        cfg.setdefault("web_design", {})["target_rna_types"] = list(design["target_rna_types"])
        cfg["target_rna_types"] = list(design["target_rna_types"])
    config_path.write_text(
        yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8"
    )
    return config_path


def _restore_public_design(
    config_path: Path, design: dict[str, Any], *, type_subset: bool = False
) -> Path:
    """Keep user-facing fields in the saved task contract after native binding."""
    payload = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise WorkflowError(f"Native configuration is not a mapping: {config_path}")
    payload["web_design"] = deepcopy(design)
    directory = config_path.parent
    if "uploaded_reference" in payload:
        _install_uploaded_resolver(directory, payload)
    data = yaml.safe_dump(payload, sort_keys=False).encode("utf-8")
    config_path.write_bytes(data)
    receipt_path = directory / "task-binding.json"
    if receipt_path.is_file():
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        receipt["config_sha256"] = hashlib.sha256(data).hexdigest()
        provenance = payload["web_provenance"]
        receipt["task_changes"] = provenance["task_changes"]
        receipt["adapter_contract"] = payload["adapter_contract"]
        if type_subset:
            receipt["target_rna_types"] = design["target_rna_types"]
        receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return config_path
