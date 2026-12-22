"""Package-owned boundary for the bundled General Pipeline adapter."""

from __future__ import annotations

import hashlib
import importlib
import json
import re
import shutil
import stat
import sys
import tarfile
import threading
import zipfile
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from importlib.machinery import ModuleSpec
from importlib.resources import files
from pathlib import Path
from types import ModuleType
from typing import Literal

from glycornascout.catalog import CORE_SPECIES, GENERAL_PIPELINE
from glycornascout.errors import (
    MissingReferenceRolesError,
    ReferenceAssemblyConflictError,
    ReferenceError,
)

GENERAL_SPECIES: tuple[str, ...] = CORE_SPECIES
QUANTIFICATION_MODES: tuple[str, ...] = ("enrichment_comparison", "abundance_detection")
READ_LAYOUTS: tuple[str, ...] = ("single_end", "paired_end")
CURRENT_EXECUTION_VERSION = "cutadapt-em-v2"
LEGACY_EXECUTION_VERSIONS = frozenset({"cutadapt-em-v1", "legacy-primary-v1"})
GENERAL_WORKFLOW_NAME = "Unified General Pipeline"
REFERENCE_ROLES = ("rna_fasta", "metadata", "reference_catalog", "rna_coordinates")
SOURCE_ROLES = (
    "transcripts",
    "transcript_family",
    "rna_metadata",
    "rna_coordinates",
    "rna_catalog",
)
_WORKFLOW_FIELDS = frozenset({"pipeline_id", "workflow_id", "workflow", "source_workflow_id"})
_WORKFLOW_NAMES = frozenset({GENERAL_PIPELINE, GENERAL_WORKFLOW_NAME})
_BUNDLED_RUNTIME_PACKAGE = "_glycornascout_bundled_runtime"
_BUNDLED_RUNTIME_LOCK = threading.RLock()


def _bundled_runtime_root() -> Path:
    location = files("glycornascout.resources").joinpath("native-runtime", "web")
    return Path(str(location))


def _install_bundled_root() -> None:
    with _BUNDLED_RUNTIME_LOCK:
        if _BUNDLED_RUNTIME_PACKAGE in sys.modules:
            return
        root = _bundled_runtime_root()
        package = ModuleType(_BUNDLED_RUNTIME_PACKAGE)
        package.__file__ = str(root)
        package.__package__ = _BUNDLED_RUNTIME_PACKAGE
        package.__path__ = [str(root)]
        spec = ModuleSpec(_BUNDLED_RUNTIME_PACKAGE, loader=None, is_package=True)
        spec.submodule_search_locations = [str(root)]
        package.__spec__ = spec
        sys.modules[_BUNDLED_RUNTIME_PACKAGE] = package


@lru_cache(maxsize=2)
def bundled_general_module(
    name: Literal["general_pipeline", "general_preprocessing"],
) -> ModuleType:
    """Import a bundled planning module inside a private runtime package namespace."""
    _install_bundled_root()
    with _BUNDLED_RUNTIME_LOCK:
        return importlib.import_module(f"{_BUNDLED_RUNTIME_PACKAGE}.glycoserver.{name}")


def validate_execution_version(value: object) -> str:
    """Reject historical General executors for newly generated package tasks."""
    if value == CURRENT_EXECUTION_VERSION:
        return CURRENT_EXECUTION_VERSION
    if value in LEGACY_EXECUTION_VERSIONS:
        raise ValueError(
            "execution_version: cutadapt-em-v1 and legacy-primary-v1 are retained for "
            "saved-result reading only and their exact executors are unavailable; "
            "set execution_version: cutadapt-em-v2"
        )
    raise ValueError("execution_version: unknown value; use execution_version: cutadapt-em-v2")


def default_parameters(mode: str) -> dict[str, int | float | str]:
    """Return the current General defaults for one quantification mode."""
    if mode not in QUANTIFICATION_MODES:
        raise ValueError(f"quantification_mode must be one of {list(QUANTIFICATION_MODES)}")
    pipeline = bundled_general_module("general_pipeline")
    values = pipeline.defaults({"analysis_level": "rna", "quantification_mode": mode})
    return {str(key): value for key, value in values.items()}


def resolve_parameters(mode: str, given: Mapping[str, object]) -> dict[str, int | float | str]:
    """Validate and canonicalize General analysis parameters from the Web contract."""
    pipeline = bundled_general_module("general_pipeline")
    for name in ("minimum_length", "quality_phred", "quality_percent"):
        if name in given:
            raise ValueError(
                f"parameters.{name}: legacy filtering is unavailable for execution_version "
                f"{CURRENT_EXECUTION_VERSION}; use preprocessing.cutadapt.passes filters"
            )
    design: dict[str, object] = {
        "analysis_level": "rna",
        "quantification_mode": mode,
        "analysis_parameters": {str(key): value for key, value in given.items()},
    }
    try:
        result = pipeline.effective(design)
    except ValueError as error:
        raise ValueError(str(error).replace("analysis_parameters.", "parameters.")) from None
    return {str(key): value for key, value in result.items()}


def noop_preprocessing(paired: bool = False) -> dict[str, object]:
    """Return the explicit no-UMI, no-trimming configuration for ordinary tasks."""
    bundled_general_module("general_preprocessing")
    payload = {
        "version": 1,
        "cutadapt": {
            "umi": {
                "source": "none",
                "read1_length": 0,
                "read2_length": 0,
                "separator": "_",
            },
            "passes": [],
        },
    }
    return normalize_preprocessing(payload, paired)


def rpal_compatible_preprocessing(paired: bool = False) -> dict[str, object]:
    """Return the explicit rPAL-compatible preprocessing preset."""
    preprocessing = bundled_general_module("general_preprocessing")
    return normalize_preprocessing(preprocessing.preprocessing_defaults(paired), paired)


def normalize_preprocessing(value: object, paired: bool) -> dict[str, object]:
    """Apply the bundled General preprocessing contract without entering the runtime."""
    preprocessing = bundled_general_module("general_preprocessing")
    try:
        normalized = preprocessing.validate_preprocessing(value, paired)
    except ValueError as error:
        raise ValueError(str(error)) from None
    if not isinstance(normalized, dict):
        raise ValueError("preprocessing must normalize to an object")
    return normalized


def resolve_preprocessing(
    value: object | None,
    *,
    preset: Literal["none", "rpal-compatible", "custom"],
    paired: bool,
) -> dict[str, object]:
    """Resolve one explicit preprocessing configuration or named preset."""
    if preset == "custom":
        if value is None:
            raise ValueError("preprocessing_preset custom requires preprocessing")
        return normalize_preprocessing(value, paired)
    if preset == "rpal-compatible":
        expected = rpal_compatible_preprocessing(paired)
        if value is not None:
            normalized = normalize_preprocessing(value, paired)
            if normalized != expected:
                raise ValueError(
                    "preprocessing_preset rpal-compatible cannot be combined with "
                    "different preprocessing; omit preprocessing or use custom"
                )
        return expected
    if preset == "none":
        expected = noop_preprocessing(paired)
        if value is not None:
            normalized = normalize_preprocessing(value, paired)
            if normalized != expected:
                raise ValueError(
                    "preprocessing_preset none cannot be combined with non-default "
                    "preprocessing; use preprocessing_preset custom"
                )
        return expected
    raise ValueError("preprocessing_preset must be none, rpal-compatible or custom")


def general_schema(
    species: str,
    mode: str,
    layout: str,
    *,
    allow_non_core: bool = False,
) -> dict[str, object]:
    """Return the package-visible General sample schema from the bundled contract."""
    pipeline = bundled_general_module("general_pipeline")
    schema = pipeline.schema(
        species,
        "rna",
        mode,
        layout,
        allow_non_core=allow_non_core,
    )
    if not isinstance(schema, dict):
        raise ValueError("General sample schema must be an object")
    return dict(schema)


@dataclass(frozen=True)
class GeneralReferenceFiles:
    """Validated runtime and source roles for one General reference root."""

    species: str
    assembly: str
    files: dict[str, Path]
    source_files: dict[str, Path]
    manifest: dict[str, object]
    root: Path


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        raise ReferenceError(
            f"Could not read General reference file: {path.name}: {error}"
        ) from None
    return digest.hexdigest()


def _safe_member(path: str) -> Path:
    candidate = Path(path)
    if (
        not path
        or "\\" in path
        or candidate.is_absolute()
        or any(part in {"", ".", ".."} for part in candidate.parts)
    ):
        raise ReferenceError(f"General reference contains an unsafe relative path: {path!r}")
    return candidate


def _manifest_file_map(manifest: Mapping[str, object]) -> dict[str, dict[str, object]]:
    rows = manifest.get("files")
    if not isinstance(rows, list) or not rows:
        raise ReferenceError("General reference manifest must contain a files list")
    mapped: dict[str, dict[str, object]] = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ReferenceError("General reference manifest file entry must be an object")
        role = row.get("role")
        if not isinstance(role, str) or not role or role in mapped:
            raise ReferenceError("General reference manifest contains a missing or duplicate role")
        mapped[role] = dict(row)
    return mapped


def _species_identity(value: object) -> str:
    """Normalize provider and package species tokens without changing their display value."""
    if not isinstance(value, str) or not value.strip():
        return ""
    return re.sub(r"[\s_-]+", "-", value.strip().casefold())


def _reference_contract(
    manifest: Mapping[str, object],
    *,
    pipeline: ModuleType,
) -> dict[str, str]:
    """Validate one supported General reference identity and return its public tokens."""
    pipeline_id = manifest.get("pipeline_id")
    snapshot = manifest.get("reference_snapshot")
    revision = manifest.get("reference_revision")
    reference = manifest.get("reference")
    reference_source = manifest.get("reference_source")
    rpal_snapshot = getattr(pipeline, "RPAL_SNAPSHOT", "unified-2026-11-07-v1")
    rpal_revision = getattr(pipeline, "RPAL_REVISION", "source-supported-v2")
    rpal_reference = getattr(pipeline, "REFERENCE", "unified-rpal-source-supported-v2")
    if snapshot == rpal_snapshot:
        if revision != rpal_revision:
            raise ReferenceError("General reference revision differs from the package contract")
        if reference not in (None, rpal_reference):
            raise ReferenceError("General reference identity differs from the package contract")
        if reference_source not in (None, "unified"):
            raise ReferenceError("General reference source differs from the package contract")
        return {
            "kind": "rpal",
            "reference": rpal_reference,
            "reference_source": "unified",
            "reference_snapshot": rpal_snapshot,
            "reference_revision": rpal_revision,
        }
    if pipeline_id != "general" or snapshot != "auto-build-ensembl-v1":
        if pipeline_id != "general" or snapshot != "auto-build-prepared-role-v1":
            raise ReferenceError("General reference snapshot differs from the package contract")
    if snapshot == "auto-build-ensembl-v1":
        expected_reference = "auto-build-ensembl"
        if (
            not isinstance(revision, str)
            or re.fullmatch(r"ensembl-release-[0-9]+", revision) is None
        ):
            raise ReferenceError(
                "Ensembl General reference revision must be ensembl-release-<release>"
            )
        release = manifest.get("release")
        if release is not None and str(release).strip() != revision.removeprefix(
            "ensembl-release-"
        ):
            raise ReferenceError(
                "Ensembl General reference revision differs from its release metadata"
            )
        if not str(manifest.get("assembly_accession") or "").strip():
            raise ReferenceError("Ensembl General reference requires assembly_accession")
        kind = "ensembl"
    else:
        expected_reference = "auto-build-prepared-role"
        if revision != "prepared-role-v1":
            raise ReferenceError(
                "Prepared-role General reference revision must be prepared-role-v1"
            )
        kind = "prepared-role"
    if reference != expected_reference:
        raise ReferenceError(
            f"General reference identity must be {expected_reference!r} for {snapshot!r}"
        )
    if reference_source != "auto-build":
        raise ReferenceError(
            "Auto-built General reference_source must be 'auto-build'"
        )
    return {
        "kind": kind,
        "reference": expected_reference,
        "reference_source": "auto-build",
        "reference_snapshot": str(snapshot),
        "reference_revision": str(revision),
    }


def selection_from_root(
    root: str | Path,
    *,
    species: str,
    assembly: str | None = None,
) -> GeneralReferenceFiles:
    """Validate a source-only rPAL/General reference root and map its public roles."""
    source = Path(root).expanduser()
    if source.is_symlink() or not source.is_dir():
        raise ReferenceError("General custom reference root must be a regular directory")
    manifest_path = source / "web-reference.json"
    if manifest_path.is_symlink() or not manifest_path.is_file():
        raise ReferenceError("General reference root must contain web-reference.json")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ReferenceError(f"General reference manifest could not be read: {error}") from None
    if not isinstance(manifest, dict):
        raise ReferenceError("General reference manifest must be a JSON object")
    if manifest.get("contract_version") != 3:
        raise ReferenceError("General reference requires contract_version 3")
    if manifest.get("pipeline_id") not in {"rpal", "general"}:
        raise ReferenceError("General reference manifest has an unsupported pipeline identity")
    pipeline = bundled_general_module("general_pipeline")
    reference_contract = _reference_contract(manifest, pipeline=pipeline)
    bundle_species = manifest.get("species")
    if bundle_species not in {species, "custom"} and _species_identity(bundle_species) != (
        _species_identity(species)
    ):
        raise ReferenceError(
            f"General reference species {bundle_species!r} differs from requested {species!r}"
        )
    if reference_contract["kind"] != "rpal":
        source_species = manifest.get("source_species")
        if _species_identity(source_species) != _species_identity(species):
            raise ReferenceError(
                f"General reference source_species {source_species!r} differs from "
                f"requested {species!r}"
            )
        if manifest.get("pipeline_id") != "general":
            raise ReferenceError(
                "Auto-built General references require pipeline_id 'general'"
            )
    resolved_assembly = manifest.get("assembly")
    if not isinstance(resolved_assembly, str) or not resolved_assembly:
        raise ReferenceError("General reference manifest assembly is missing")
    if assembly is not None and assembly != resolved_assembly:
        raise ReferenceAssemblyConflictError(
            f"General reference assembly is {resolved_assembly!r}; expected {assembly!r}"
        )
    reference_root_value = manifest.get("reference_root", "reference")
    if not isinstance(reference_root_value, str):
        raise ReferenceError("General reference_root must be a relative directory")
    reference_root = _safe_member(reference_root_value)
    rows = _manifest_file_map(manifest)
    missing = [role for role in SOURCE_ROLES if role not in rows]
    if missing:
        raise MissingReferenceRolesError(
            "General reference source bundle is missing roles: " + ", ".join(missing)
        )
    source_files: dict[str, Path] = {}
    for role in SOURCE_ROLES:
        row = rows[role]
        relative = row.get("path")
        if not isinstance(relative, str):
            raise ReferenceError(f"General reference path is missing for role {role}")
        safe_relative = _safe_member(relative)
        path = source / reference_root / safe_relative
        if path.is_symlink() or not path.is_file():
            raise MissingReferenceRolesError(
                f"General reference file is missing for role {role}: {relative}"
            )
        resolved_path = path.resolve()
        if not resolved_path.is_relative_to(source.resolve()):
            raise ReferenceError(f"General reference path escapes its root: {relative}")
        expected = row.get("sha256")
        if not isinstance(expected, str) or _sha256(resolved_path) != expected.casefold():
            raise ReferenceError(f"General reference SHA-256 mismatch for role {role}")
        source_files[role] = resolved_path
    files = {
        "rna_fasta": source_files["transcripts"],
        "metadata": source_files["rna_metadata"],
        "reference_catalog": source_files["rna_catalog"],
        "rna_coordinates": source_files["rna_coordinates"],
    }
    return GeneralReferenceFiles(
        species=species,
        assembly=resolved_assembly,
        files=files,
        source_files=source_files,
        manifest=dict(manifest),
        root=source,
    )


def extract_general_bundle(source: str | Path, destination: str | Path) -> Path:
    """Safely extract a validated source-only General reference ZIP."""
    archive_path = Path(source).expanduser()
    target = Path(destination)
    if archive_path.is_symlink() or not archive_path.is_file():
        raise ReferenceError("General reference ZIP must be an existing regular file")
    if target.exists():
        if target.is_symlink() or not target.is_dir():
            raise ReferenceError("General reference extraction target must be a directory")
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=False)
    try:
        with zipfile.ZipFile(archive_path) as archive:
            if not archive.infolist():
                raise ReferenceError("General reference ZIP is empty")
            for info in archive.infolist():
                mode = (info.external_attr >> 16) & 0xFFFF
                if info.flag_bits & 0x1 or stat.S_ISLNK(mode):
                    raise ReferenceError(
                        f"General reference ZIP contains an unsafe entry: {info.filename}"
                    )
                relative = _safe_member(info.filename.rstrip("/"))
                output = target / relative
                resolved = output.resolve(strict=False)
                if not resolved.is_relative_to(target.resolve()):
                    raise ReferenceError(
                        f"General reference ZIP entry escapes the target: {info.filename}"
                    )
                if info.is_dir():
                    output.mkdir(parents=True, exist_ok=True)
                    continue
                output.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(info) as reader, output.open("wb") as writer:
                    shutil.copyfileobj(reader, writer, 4 * 1024 * 1024)
    except ReferenceError:
        shutil.rmtree(target, ignore_errors=True)
        raise
    except (OSError, zipfile.BadZipFile, ValueError) as error:
        shutil.rmtree(target, ignore_errors=True)
        raise ReferenceError(f"General reference ZIP could not be extracted: {error}") from None
    return target


def _publicize_value(value: object, *, field: str = "") -> object:
    if isinstance(value, dict):
        projected: dict[object, object] = {}
        for key, item in value.items():
            if key == "pipeline_id":
                projected["workflow_id"] = _publicize_value(item, field=str(key))
            elif key == "workflow_name" and item == GENERAL_WORKFLOW_NAME:
                projected[key] = GENERAL_PIPELINE
            else:
                projected[key] = _publicize_value(item, field=str(key))
        return projected
    if isinstance(value, list):
        return [_publicize_value(item, field=field) for item in value]
    if isinstance(value, str):
        if field in _WORKFLOW_FIELDS and value == "general":
            return GENERAL_PIPELINE
        if field in _WORKFLOW_FIELDS and value == GENERAL_WORKFLOW_NAME:
            return GENERAL_PIPELINE
        if field == "workflow_name" and value == GENERAL_WORKFLOW_NAME:
            return GENERAL_PIPELINE
        if field == "native_result" and value.lstrip().startswith("{"):
            try:
                payload = json.loads(value)
            except json.JSONDecodeError:
                return value
            return json.dumps(_publicize_value(payload), ensure_ascii=False)
    return value


def publicize_general_json(path: str | Path) -> bool:
    """Rewrite one General task JSON so internal machine labels stay at the boundary."""
    source = Path(path)
    if source.is_symlink() or not source.is_file():
        return False
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return False
    projected = _publicize_value(payload)
    encoded = json.dumps(projected, ensure_ascii=False, indent=2) + "\n"
    if encoded == source.read_text(encoding="utf-8"):
        return False
    temporary = source.with_name(f".{source.name}.part")
    try:
        temporary.write_text(encoded, encoding="utf-8")
        temporary.replace(source)
    finally:
        temporary.unlink(missing_ok=True)
    return True


def sanitize_general_outputs(output: str | Path) -> None:
    """Remove internal General labels from result/native JSON and rebuild the archive."""
    root = Path(output)
    changed = publicize_general_json(root / "configuration.json")
    for directory in (root / "analysis/result", root / "analysis/native"):
        if not directory.is_dir():
            continue
        for path in sorted(directory.rglob("*.json")):
            relative = path.relative_to(root)
            if relative.parts[:3] == ("analysis", "native", "general-reference"):
                continue
            changed = publicize_general_json(path) or changed
    archive_path = root / "analysis/result/native-results.tar.gz"
    native = root / "analysis/native"
    if changed and native.is_dir():
        temporary = archive_path.with_name(f".{archive_path.name}.part")
        try:
            with tarfile.open(temporary, "w:gz") as bundle:
                for path in sorted(native.rglob("*")):
                    if path.is_file() and not path.is_symlink():
                        bundle.add(path, arcname=path.relative_to(root))
            temporary.replace(archive_path)
        finally:
            temporary.unlink(missing_ok=True)
