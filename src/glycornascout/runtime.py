"""Discovery and activation of the validated GlycoRNA native runtime."""

from __future__ import annotations

import hashlib
import importlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import threading
import zipfile
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path, PurePosixPath
from typing import Any, Literal

from glycornascout.catalog import GENERAL_PIPELINE, WGA, Workflow, workflow_by_id
from glycornascout.errors import ConfigurationError, DependencyError


@dataclass(frozen=True)
class _WorkflowAdapter:
    engine_key: str
    native_assay: str


_WORKFLOW_ADAPTERS = {
    "GlycoRNA-RT-stop-mapping": _WorkflowAdapter("cell21", "glycorna-rtstop"),
    "Surface-FISHseq": _WorkflowAdapter("surface", "surface-fishseq"),
    "MERR-HRP-seq": _WorkflowAdapter("merr", "merr-hrp"),
    "SPCgRNA-N-glycoRNA": _WorkflowAdapter("spcgrna", "spcgrna"),
    "WGA-glycoRNA-profiling": _WorkflowAdapter("cell24", "cell24-small"),
    "GalNAz-ONT-glycoRNA-profiling": _WorkflowAdapter("ont", "ont"),
    "rPAL-seq": _WorkflowAdapter("rpal", "rpal"),
    "TnORNA-Tn-type-O-glycoRNA": _WorkflowAdapter("tnorna", "tnorna"),
    "SCOOPS-seq": _WorkflowAdapter("scoops", "scoops"),
    "AMOUR": _WorkflowAdapter("amour", "amour"),
    "Large-EV-glycoRNA-profiling": _WorkflowAdapter("ev", "ev"),
    "VEGF-A165-RNA-capture": _WorkflowAdapter("vegf", "vegf"),
}
_PUBLIC_IDS = {adapter.engine_key: public_id for public_id, adapter in _WORKFLOW_ADAPTERS.items()}
_NATIVE_ASSAYS = {
    adapter.native_assay: public_id for public_id, adapter in _WORKFLOW_ADAPTERS.items()
}
_AMBIGUOUS_ENGINE_KEYS = {"surface", "ont", "ev"}
_NATIVE_IDENTIFIER = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    + "|".join(
        map(
            re.escape,
            (*sorted(_PUBLIC_IDS.keys() - _AMBIGUOUS_ENGINE_KEYS), *_WORKFLOW_ADAPTERS),
        )
    )
    + r")(?![A-Za-z0-9])"
)
_ALL_NATIVE_IDENTIFIERS = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    + "|".join(map(re.escape, (*_PUBLIC_IDS, *_WORKFLOW_ADAPTERS)))
    + r")(?![A-Za-z0-9])"
)
_NATIVE_IDENTIFIER_KEY = re.compile(
    r"^(?:"
    + "|".join(map(re.escape, sorted(_PUBLIC_IDS, key=len, reverse=True)))
    + r")(?:$|[:|/]|-\d)"
)
_CONTEXTUAL_NATIVE_IDENTIFIER = re.compile(
    r"(?i)(\b(?:workflow|template|pipeline(?:_id)?|native(?:\s+workflow|\s+template)?)"
    r"\s*(?:is\s+|[:=]\s*))(surface|ont|ev)\b"
)
_CONTEXTUAL_NATIVE_ASSAY = re.compile(
    r"(?i)(\b(?:native[_ ]?)?assay(?:_id)?\s*(?:is\s+|[:=]\s*))"
    + "("
    + "|".join(map(re.escape, sorted(_NATIVE_ASSAYS, key=len, reverse=True)))
    + ")"
    + r"\b"
)
_WORKFLOW_FIELDS = {"pipeline_id", "workflow", "workflow_id", "engine_key"}
_WORKFLOW_METADATA_FIELDS = {
    "source_workflow",
    "workflow_name",
    "workflow_label",
    "template_root",
    "name_policy",
    "annotation_policy",
}
_NATIVE_METADATA_FIELDS = {
    "assay",
    "allowed_assays",
    "annotation_policy",
    "name_policy",
    "command",
    "file",
    "name",
    "path",
    "reference",
    "location",
    "description",
    "rna_name",
    "evidence",
    "reference_root",
    "source_workflow",
    "workflow_name",
    "workflow_label",
    "template_root",
    "local_source",
    "sample_key",
    "source_archive",
    "native_archive",
    "method",
    "version",
    "detail",
}
_IDENTIFIER_FIELDS = {
    "candidate_id",
    "rna_id",
    "site_id",
    "source_site_id",
    "sequence_id",
    "reference_id",
    "reference_ids",
    "alternate_reference_ids",
    "reference_source_ids",
    "query_id",
    "target_id",
}
_INTERNAL_FIELDS = {"engine_key", "native_assay"}


def engine_key(public_id: str) -> str:
    """Translate a registered public ID for a native call or manifest."""
    workflow = workflow_by_id(public_id)
    if workflow.public_id == GENERAL_PIPELINE:
        raise ConfigurationError(
            "General Pipeline uses its package-owned runtime adapter and has no native "
            "template engine key"
        )
    return _WORKFLOW_ADAPTERS[workflow.public_id].engine_key


def native_assay(public_id: str) -> str:
    """Resolve a public assay label only at the native sample-design boundary."""
    workflow = workflow_by_id(public_id)
    if workflow.public_id == GENERAL_PIPELINE:
        raise ConfigurationError("General Pipeline has no native template assay label")
    return _WORKFLOW_ADAPTERS[workflow.public_id].native_assay


def call_native_workflow(public_id: str, operation: Any, *args: Any, **kwargs: Any) -> Any:
    """Call a native registry function without exposing its engine key to callers."""
    selected = workflow_by_id(public_id)
    key = "general" if selected.public_id == GENERAL_PIPELINE else engine_key(selected.public_id)
    return operation(key, *args, **kwargs)


def native_design(public_id: str, **fields: Any) -> dict[str, Any]:
    """Create a native design at the runtime adapter boundary."""
    selected = workflow_by_id(public_id)
    key = "general" if selected.public_id == GENERAL_PIPELINE else engine_key(selected.public_id)
    return {**fields, "pipeline_id": key}


def native_workflow_for_design(design: Mapping[str, Any]) -> Workflow | None:
    """Resolve a native design's workflow without exposing its engine key."""
    value = design.get("pipeline_id")
    if value == "general":
        return workflow_by_id(GENERAL_PIPELINE)
    public_id = _PUBLIC_IDS.get(value) if isinstance(value, str) else None
    return workflow_by_id(public_id) if public_id else None


def native_workflow_matches(design: Mapping[str, Any], public_id: str) -> bool:
    """Check a native design against its public workflow identity."""
    workflow = native_workflow_for_design(design)
    return workflow is not None and workflow.public_id == workflow_by_id(public_id).public_id


def call_native_design_workflow(
    design: Mapping[str, Any], operation: Any, *args: Any, **kwargs: Any
) -> Any:
    """Call a native function keyed by a saved design without exposing its engine key."""
    workflow = native_workflow_for_design(design)
    if workflow is None:
        return None
    return call_native_workflow(workflow.public_id, operation, *args, **kwargs)


def workflow_reference_groups(public_id: str, rows: Any) -> Any:
    """Resolve native reference groups at the workflow adapter boundary."""
    if workflow_by_id(public_id).public_id != WGA:
        raise ConfigurationError("Reference groups are unavailable for this workflow")
    from glycoserver.cell24_results import reference_groups

    return reference_groups(rows)


def workflow_parent_sequence(
    public_id: str, root: Path, design: Mapping[str, Any], reference_id: str
) -> Any:
    """Resolve a complete representative sequence from the bound WGA reference."""
    if workflow_by_id(public_id).public_id != WGA:
        raise ConfigurationError("Reference sequences are unavailable for this workflow")
    from glycoserver.cell24_results import parent_sequence

    return parent_sequence(root, design, reference_id)


def public_reference_bundle(
    path: str | Path,
    public_id: str,
    destination: str | Path | None = None,
) -> Path:
    """Publish a public-manifest ZIP without modifying the sealed native compiler output."""
    source = Path(path)
    workflow = workflow_by_id(public_id)
    with zipfile.ZipFile(source) as archive:
        try:
            manifest_info = archive.getinfo("web-reference.json")
        except KeyError:
            return source
        if manifest_info.file_size > 65_536:
            raise DependencyError("Reference bundle manifest exceeds 64 KiB")
        manifest = json.loads(archive.read(manifest_info))
    if not isinstance(manifest, dict):
        raise DependencyError("Reference bundle manifest must be a JSON object")
    native_id = manifest.get("pipeline_id")
    if native_id is None:
        if manifest.get("workflow_id") != workflow.public_id:
            raise DependencyError(
                "Reference bundle does not declare the selected public workflow ID"
            )
        if destination is None:
            return source
        target = Path(destination)
        if target == source:
            return source
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(f".{target.name}.part")
        try:
            shutil.copyfile(source, temporary)
            temporary.replace(target)
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
        return target
    if native_id != engine_key(workflow.public_id):
        raise DependencyError("Reference bundle workflow does not match the selected workflow")
    manifest.pop("pipeline_id")
    manifest["workflow_id"] = workflow.public_id
    target = (
        Path(destination)
        if destination is not None
        else source.with_name(f"{source.stem}-public{source.suffix}")
    )
    return _rewrite_reference_manifest(source, manifest, destination=target)


def source_reference_bundle(path: str | Path, public_id: str) -> Path:
    """Validate a source-only ZIP that declares either public or registered native identity."""
    source = Path(path)
    workflow = workflow_by_id(public_id)
    expected_native = engine_key(workflow.public_id)
    with zipfile.ZipFile(source) as archive:
        try:
            manifest_info = archive.getinfo("web-reference.json")
        except KeyError:
            return source.resolve()
        if manifest_info.file_size > 65_536:
            raise ConfigurationError("Reference bundle manifest exceeds 64 KiB")
        manifest = json.loads(archive.read(manifest_info))
    if not isinstance(manifest, dict):
        raise ConfigurationError("Reference bundle manifest must be a JSON object")
    declared_public = manifest.get("workflow_id")
    declared_native = manifest.get("pipeline_id")
    if declared_public is None and declared_native is None:
        raise ConfigurationError("Reference bundle must declare a workflow identity")
    if declared_public is not None and declared_public != workflow.public_id:
        raise ConfigurationError(
            "Reference bundle public workflow ID does not match the selected workflow"
        )
    if declared_native is not None and declared_native != expected_native:
        raise ConfigurationError("Reference bundle workflow does not match the selected workflow")
    return source.resolve()


def native_reference_bundle(
    path: str | Path,
    public_id: str,
    destination: str | Path | None = None,
) -> Path:
    """Validate a public workflow-bound ZIP without copying its large payload."""
    source = Path(path)
    workflow = workflow_by_id(public_id)
    with zipfile.ZipFile(source) as archive:
        try:
            manifest_info = archive.getinfo("web-reference.json")
        except KeyError:
            return source
        if manifest_info.file_size > 65_536:
            raise ConfigurationError("Reference bundle manifest exceeds 64 KiB")
        manifest = json.loads(archive.read(manifest_info))
    if not isinstance(manifest, dict) or "pipeline_id" in manifest:
        raise ConfigurationError(
            "Reference bundles must use the public workflow_id field; "
            "internal pipeline_id is not accepted"
        )
    if manifest.get("workflow_id") != workflow.public_id:
        raise ConfigurationError(
            "Reference bundle workflow ID does not match the selected workflow"
        )
    return source.resolve()


def _rewrite_reference_manifest(
    source: Path, manifest: dict[str, Any], *, destination: Path | None = None
) -> Path:
    """Stream-copy a ZIP while replacing only its small workflow manifest."""
    target = destination or source
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=".reference-", suffix=".zip", dir=target.parent
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        with zipfile.ZipFile(source) as archive, zipfile.ZipFile(temporary, "w") as rewritten:
            for member in archive.infolist():
                with (
                    archive.open(member) as reader,
                    rewritten.open(member, "w", force_zip64=True) as writer,
                ):
                    if member.filename == "web-reference.json":
                        writer.write(
                            (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()
                        )
                    else:
                        shutil.copyfileobj(reader, writer, 8 * 1024 * 1024)
        temporary.replace(target)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return target


def workflow_from_engine(key: str) -> Workflow:
    """Resolve an identity read from a native task or template."""
    if key == "general":
        return workflow_by_id(GENERAL_PIPELINE)
    return workflow_by_id(_PUBLIC_IDS.get(key, ""))


def public_native_label(value: str) -> str:
    """Project unambiguous workflow aliases from prose and native diagnostics."""
    stripped = value.strip()
    if stripped == "general":
        start = value.index(stripped)
        return value[:start] + GENERAL_PIPELINE + value[start + len(stripped) :]
    exact_alias = _PUBLIC_IDS.get(stripped) or _NATIVE_ASSAYS.get(stripped)
    if exact_alias is not None:
        start = value.index(stripped)
        return value[:start] + exact_alias + value[start + len(stripped) :]
    projected = _CONTEXTUAL_NATIVE_IDENTIFIER.sub(
        lambda match: match[1] + _PUBLIC_IDS.get(match[2].lower(), match[2]), value
    )
    projected = _CONTEXTUAL_NATIVE_ASSAY.sub(
        lambda match: match[1] + _NATIVE_ASSAYS.get(match[2].lower(), match[2]), projected
    )
    projected = _NATIVE_IDENTIFIER.sub(lambda match: _PUBLIC_IDS.get(match[0], match[0]), projected)
    projected = re.sub(
        r"(?i)(\b(?:pipeline_id|workflow_id)\s*(?:is\s+|[:=]\s*)['\"]?)(general)\b",
        lambda match: match[1] + GENERAL_PIPELINE,
        projected,
    )
    return re.sub(
        r"\b(pipeline_id|engine_key|native_assay)\b",
        lambda match: "assay_id" if match[0] == "native_assay" else "workflow_id",
        projected,
    )


def public_native_identifier(value: str) -> str:
    """Project a native workflow alias embedded in an identifier or file path."""
    return _ALL_NATIVE_IDENTIFIERS.sub(lambda match: _PUBLIC_IDS.get(match[0], match[0]), value)


def public_field_name(value: str) -> str | None:
    """Project private native field names onto the public result schema."""
    if value in _INTERNAL_FIELDS:
        return None
    if value == "pipeline_id":
        return "workflow_id"
    return public_native_label(value)


def public_record_key(value: str) -> str | None:
    """Project dictionary keys that are workflow IDs or workflow-prefixed record IDs."""
    if value in _PUBLIC_IDS or value in _NATIVE_ASSAYS or _NATIVE_IDENTIFIER_KEY.match(value):
        return public_native_identifier(value)
    return public_field_name(value)


def public_native_record(value: Any, *, field: str = "") -> Any:
    """Project workflow fields and generated identifiers while preserving scientific text."""
    if isinstance(value, dict):
        projected = {}
        for key, item in value.items():
            output_key = public_record_key(key) if isinstance(key, str) else key
            if output_key is not None:
                projected[output_key] = public_native_record(item, field=key)
        return projected
    if isinstance(value, list):
        return [public_native_record(item, field=field) for item in value]
    if isinstance(value, str):
        if field in {"assay", "allowed_assays", "native_assay"}:
            return _NATIVE_ASSAYS.get(value, value)
        if field in _WORKFLOW_FIELDS:
            if value == "general" or value == "Unified General Pipeline":
                return GENERAL_PIPELINE
            return public_native_identifier(value)
        if field in _IDENTIFIER_FIELDS:
            return public_native_identifier(value)
        if field == "workflow_name" and value == "Unified General Pipeline":
            return GENERAL_PIPELINE
        if field in _WORKFLOW_METADATA_FIELDS or field in {
            "reference",
            "reference_root",
            "template_root",
            "sample_key",
            "source_archive",
            "native_archive",
            "command",
            "file",
            "path",
            "local_source",
        }:
            return public_native_identifier(value)
        if field in _NATIVE_METADATA_FIELDS or value.startswith("/"):
            return public_native_label(value)
        if field == "native_result" and value:
            try:
                return json.dumps(public_native_record(json.loads(value)), ensure_ascii=False)
            except json.JSONDecodeError:
                return value
    return value


_PROCESS_RUNTIME_LOCK = threading.RLock()
_RUNTIME_MARKER = ".glycornascout-runtime.json"
_RUNTIME_MATERIALIZATION_VERSION = 4
_SOURCE_LOCK_FILENAME = "source-lock.json"
_MOTIF_RESOURCES_ARCHIVE = "motif-resources.tar.gz"
_MOTIF_RESOURCES_MARKER = ".glycornascout-motif-resources.json"
_MOTIF_RESOURCES_MATERIALIZATION_VERSION = 1
_MOTIF_RESOURCES_MAX_BYTES = 128 * 1024 * 1024
_GLYCOSERVER_MODULE = "glycoserver"
_DEFAULT_TOOL_PREFIX = Path("~/.local/share/glycornascout")


def _import_module(name: str) -> object:
    """Import an optional runtime dependency through a testable boundary."""
    return importlib.import_module(name)


def default_tool_prefix() -> Path:
    """Return the persistent prefix used by the default bootstrap command."""
    configured = os.environ.get("GLYCORNASCOUT_TOOL_PREFIX")
    return Path(configured or _DEFAULT_TOOL_PREFIX).expanduser().resolve()


@dataclass(frozen=True)
class RuntimePaths:
    """Resolved locations for bundled or explicitly supplied native execution."""

    project_root: Path
    pipeline_root: Path
    webserver_root: Path
    unified_root: Path
    registry_directory: Path | None
    python_executable: Path
    environment_prefix: Path
    source: str = "external"
    manifest_sha256: str | None = None
    tool_prefix: Path | None = None

    @property
    def glycoserver_root(self) -> Path:
        """Return the import root containing the ``glycoserver`` package."""
        return self.webserver_root

    @property
    def active_selection_file(self) -> Path:
        """Return the persisted unified-reference selection."""
        return self.webserver_root / "workflow/active-unified-reference.json"

    @property
    def runtime_directory(self) -> Path:
        """Return the Web server runtime directory."""
        return self.webserver_root / "runtime"

    @property
    def motif_resources(self) -> Path:
        """Return verified motif resources, materializing the bundled archive once."""
        archive = self.runtime_directory / _MOTIF_RESOURCES_ARCHIVE
        if not archive.is_file():
            return self.runtime_directory / "motif-resources"
        destination = self.project_root / "motif-resources"
        _materialize_motif_resources(archive, destination)
        return destination

    def binary(self, name: str) -> Path | None:
        """Resolve an executable from the runtime's explicit tool prefix first."""
        prefixes = (self.tool_prefix, self.environment_prefix)
        for prefix in dict.fromkeys(prefix for prefix in prefixes if prefix is not None):
            candidate = prefix / "bin" / name
            try:
                if candidate.is_file() and os.access(candidate, os.X_OK):
                    return candidate
            except (OSError, RuntimeError, ValueError):
                continue
        located = shutil.which(name)
        return Path(located) if located else None

    def validate(self) -> None:
        """Validate all paths required for native workflow execution."""
        required = {
            "glycoserver package": self.webserver_root / "glycoserver",
            "native workflow module": self.webserver_root / "glycoserver/literature.py",
            "unified Pipeline": self.unified_root,
            "unified Web entry": self.unified_root
            / "03-workflow-templates/main/src/unified-web-entry.py",
        }
        missing = [f"{label}: {path}" for label, path in required.items() if not path.exists()]
        if self.registry_directory is None:
            missing.append("unified workflow registry: not configured")
        elif not (self.registry_directory / "registry.json").is_file():
            missing.append(
                f"unified workflow registry: {self.registry_directory / 'registry.json'}"
            )
        if missing:
            raise DependencyError(
                "GlycoRNAScout native runtime is incomplete:\n- " + "\n- ".join(missing)
            )

    def metadata(self) -> dict[str, object]:
        """Return non-secret runtime paths and registry identity for provenance."""
        result: dict[str, object] = {
            "source": self.source,
            "project_root": str(self.project_root),
            "pipeline_root": str(self.pipeline_root),
            "unified_root": str(self.unified_root),
            "python_executable": str(self.python_executable),
            "tool_prefix": str(self.tool_prefix or self.environment_prefix),
        }
        if self.manifest_sha256 is not None:
            result["manifest_sha256"] = self.manifest_sha256
        if self.active_selection_file.is_file():
            selection = json.loads(self.active_selection_file.read_text(encoding="utf-8"))
            if isinstance(selection, dict) and self.source == "bundled":
                selection = dict(selection)
                if "unified_root" in selection:
                    selection["source_unified_root"] = selection["unified_root"]
                    selection["unified_root"] = str(self.unified_root)
                if "registry_directory" in selection:
                    selection["source_registry_directory"] = selection["registry_directory"]
                    registry_directory = (
                        str(self.registry_directory)
                        if self.registry_directory is not None
                        else None
                    )
                    selection["registry_directory"] = registry_directory
            result["selection"] = selection
        return result


def _registry_from_file(path: Path) -> Path | None:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return None
    value = payload.get("registry_directory")
    return Path(value) if isinstance(value, str) and value else None


def _python_from_prefix(value: str | Path) -> Path:
    candidate = Path(value).expanduser()
    return candidate if candidate.name.startswith("python") else candidate / "bin/python"


def _select_python_executable(
    configured: str | Path | None,
    *,
    tool_prefix: Path | None,
    fallback_prefix: str | Path | None = None,
) -> Path:
    """Bind one executable Python to the selected native tool prefix."""
    if configured is not None:
        candidate = _python_from_prefix(configured)
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
        raise DependencyError(
            "Explicit GlycoRNAScout Python runtime does not exist or is not executable: "
            + str(candidate)
        )
    candidates: list[Path] = []
    if tool_prefix is not None:
        candidates.append(tool_prefix / "bin/python")
    if fallback_prefix is not None:
        candidates.append(_python_from_prefix(fallback_prefix))
    candidates.append(Path(sys.executable))
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
    return Path(sys.executable).resolve()


def _environment_prefix_for_python(executable: Path, tool_prefix: Path | None) -> Path:
    """Keep the logical native prefix when its Python is a symlink."""
    if tool_prefix is not None:
        candidate = tool_prefix / "bin/python"
        try:
            if candidate.is_file() and candidate.resolve() == executable:
                return tool_prefix.resolve()
        except (OSError, RuntimeError, ValueError):
            pass
    return executable.parent.parent


def discover_runtime(
    project_root: str | Path | None = None,
    *,
    pipeline_root: str | Path | None = None,
    unified_root: str | Path | None = None,
    registry_directory: str | Path | None = None,
    python_executable: str | Path | None = None,
) -> RuntimePaths:
    """Use the bundled runtime unless a complete explicit development runtime is supplied."""
    explicit_root = (
        project_root
        or os.environ.get("GLYCORNASCOUT_RUNTIME")
        or os.environ.get("GLYCOSERVER_ROOT")
    )
    external_fields = {
        "project_root": explicit_root,
        "pipeline_root": pipeline_root or os.environ.get("GLYCO_PIPELINE_ROOT"),
        "unified_root": unified_root or os.environ.get("GLYCO_UNIFIED_ROOT"),
        "registry_directory": registry_directory or os.environ.get("GLYCO_UNIFIED_REGISTRY"),
    }
    if explicit_root is None:
        supplied = [name for name, value in external_fields.items() if value is not None]
        if supplied:
            raise DependencyError(
                "An explicit native runtime requires project_root together with any runtime "
                "overrides. Missing: project_root. Supplied without it: " + ", ".join(supplied)
            )
        return _bundled_runtime(python_executable=python_executable)

    candidate = Path(explicit_root).expanduser().resolve()
    if (candidate / "main/webserver/glycoserver").is_dir():
        selected = candidate
    elif candidate.name == "webserver" and (candidate / "glycoserver").is_dir():
        selected = candidate.parent.parent
    else:
        raise DependencyError(
            "Explicit GlycoRNA native runtime is invalid: "
            f"{candidate}. Expected main/webserver/glycoserver."
        )

    webserver = selected / "main/webserver"
    adjacent = external_fields["pipeline_root"]
    if adjacent is None:
        raise DependencyError(
            "An explicit development runtime requires pipeline_root or GLYCO_PIPELINE_ROOT."
        )
    pipeline = Path(adjacent).expanduser().resolve()
    unified = Path(
        unified_root
        or os.environ.get("GLYCO_UNIFIED_ROOT")
        or pipeline / "test/multi-species-pipeline-unified-version"
    ).resolve()
    registry_value = registry_directory or os.environ.get("GLYCO_UNIFIED_REGISTRY")
    registry = (
        Path(registry_value).resolve()
        if registry_value
        else _registry_from_file(webserver / "workflow/active-unified-reference.json")
    )
    configured_python = python_executable or os.environ.get("GLYCORNASCOUT_PYTHON")
    tool_prefix_value = os.environ.get("GLYCORNASCOUT_TOOL_PREFIX")
    selected_tool_prefix = (
        Path(tool_prefix_value).expanduser().resolve() if tool_prefix_value else None
    )
    executable = _select_python_executable(
        configured_python,
        tool_prefix=selected_tool_prefix,
        fallback_prefix=(os.environ.get("CONDA_PREFIX") or "").strip() or None,
    )
    environment_prefix = _environment_prefix_for_python(executable, selected_tool_prefix)
    if selected_tool_prefix is None:
        selected_tool_prefix = environment_prefix
    runtime = RuntimePaths(
        project_root=selected,
        pipeline_root=pipeline,
        webserver_root=webserver,
        unified_root=unified,
        registry_directory=registry,
        python_executable=executable,
        environment_prefix=environment_prefix,
        source="external",
        tool_prefix=selected_tool_prefix,
    )
    runtime.validate()
    return runtime


def _bundled_runtime(*, python_executable: str | Path | None) -> RuntimePaths:
    """Materialize the package-owned runtime and return its isolated paths."""
    try:
        package_resources = files("glycornascout.resources")
        resource = package_resources.joinpath("native-runtime")
        manifest_bytes = resource.joinpath("manifest.json").read_bytes()
        manifest = json.loads(manifest_bytes)
        source_lock_bytes = package_resources.joinpath(_SOURCE_LOCK_FILENAME).read_bytes()
    except (OSError, UnicodeError, json.JSONDecodeError, AttributeError) as error:
        raise DependencyError(
            "The installed GlycoRNAScout wheel is missing its bundled native runtime "
            "or immutable source lock."
        ) from error
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise DependencyError("Bundled native runtime manifest is invalid")
    files_map = manifest.get("files")
    if not isinstance(files_map, dict) or not files_map:
        raise DependencyError("Bundled native runtime has no file inventory")
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    source_lock_sha = hashlib.sha256(source_lock_bytes).hexdigest()
    root = _runtime_cache_root() / "native" / manifest_sha
    _materialize_runtime(
        resource,
        root,
        manifest=manifest,
        manifest_sha=manifest_sha,
        source_lock_bytes=source_lock_bytes,
        source_lock_sha256=source_lock_sha,
    )

    tool_prefix_value = os.environ.get("GLYCORNASCOUT_TOOL_PREFIX")
    default_prefix = default_tool_prefix()
    selected_tool_prefix = (
        Path(tool_prefix_value).expanduser().resolve()
        if tool_prefix_value
        else (default_prefix if (default_prefix / "conda-meta").is_dir() else None)
    )
    configured_python = python_executable or os.environ.get("GLYCORNASCOUT_PYTHON")
    executable = _select_python_executable(
        configured_python,
        tool_prefix=selected_tool_prefix,
    )
    environment_prefix = _environment_prefix_for_python(executable, selected_tool_prefix)
    if selected_tool_prefix is None:
        selected_tool_prefix = environment_prefix
    runtime = RuntimePaths(
        project_root=root,
        pipeline_root=root,
        webserver_root=root / "web",
        unified_root=root / "unified",
        registry_directory=root / "registry",
        python_executable=executable,
        environment_prefix=environment_prefix,
        source="bundled",
        manifest_sha256=manifest_sha,
        tool_prefix=selected_tool_prefix,
    )
    runtime.validate()
    return runtime


def _runtime_cache_root() -> Path:
    configured = os.environ.get("GLYCORNASCOUT_HOME")
    if configured:
        return Path(configured).expanduser().resolve()
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg:
        return Path(xdg).expanduser().resolve() / "glycornascout"
    return Path.home() / ".cache" / "glycornascout"


def _materialize_runtime(
    source: Any,
    destination: Path,
    *,
    manifest: Mapping[str, Any],
    manifest_sha: str,
    source_lock_bytes: bytes | None = None,
    source_lock_sha256: str | None = None,
) -> None:
    """Copy and verify a packaged runtime once, serialized across processes."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    with _runtime_materialization_lock(destination):
        _materialize_runtime_locked(
            source,
            destination,
            manifest=manifest,
            manifest_sha=manifest_sha,
            source_lock_bytes=source_lock_bytes,
            source_lock_sha256=source_lock_sha256,
        )


@contextmanager
def _runtime_materialization_lock(destination: Path) -> Iterator[None]:
    """Serialize cache replacement so readers never observe a half-swapped tree."""
    lock_path = destination.with_name(f".{destination.name}.lock")
    with lock_path.open("a+b") as handle:
        if os.name != "posix":
            yield
            return
        import fcntl

        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _materialize_runtime_locked(
    source: Any,
    destination: Path,
    *,
    manifest: Mapping[str, Any],
    manifest_sha: str,
    source_lock_bytes: bytes | None,
    source_lock_sha256: str | None,
) -> None:
    """Perform the verified runtime copy while holding the cross-process lock."""
    marker = destination / _RUNTIME_MARKER
    try:
        existing = json.loads(marker.read_text(encoding="utf-8"))
        if (
            existing.get("schema_version") != _RUNTIME_MATERIALIZATION_VERSION
            or existing.get("manifest_sha256") != manifest_sha
            or existing.get("source_lock_sha256") != source_lock_sha256
        ):
            raise ValueError("runtime marker differs")
        _verify_runtime_inventory(destination, manifest)
        _verify_materialized_source_lock(
            destination / _SOURCE_LOCK_FILENAME,
            expected_sha256=source_lock_sha256,
        )
        if existing.get("registry_sha256") != _verify_registry_contract(destination / "registry"):
            raise ValueError("runtime registry differs")
        return
    except FileNotFoundError:
        pass
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError):
        shutil.rmtree(destination, ignore_errors=True)

    temporary = Path(tempfile.mkdtemp(prefix=f".{destination.name}.", dir=destination.parent))
    try:
        for name in ("web", "unified", "registry"):
            _copy_resource_tree(source.joinpath(name), temporary / name)
        registry_sha = _materialize_registry_contract(
            temporary / "registry",
            temporary / "unified",
            published_unified_root=destination / "unified",
            source_roots=manifest.get("source_roots"),
        )
        _restore_runtime_executable_modes(temporary)
        _verify_runtime_inventory(temporary, manifest)
        if source_lock_bytes is not None:
            (temporary / _SOURCE_LOCK_FILENAME).write_bytes(source_lock_bytes)
        _verify_materialized_source_lock(
            temporary / _SOURCE_LOCK_FILENAME,
            expected_sha256=source_lock_sha256,
        )
        (temporary / _RUNTIME_MARKER).write_text(
            json.dumps(
                {
                    "schema_version": _RUNTIME_MATERIALIZATION_VERSION,
                    "manifest_sha256": manifest_sha,
                    "source_lock_sha256": source_lock_sha256,
                    "registry_sha256": registry_sha,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        if destination.exists():
            shutil.rmtree(destination)
        temporary.replace(destination)
    except Exception:
        shutil.rmtree(temporary, ignore_errors=True)
        raise


def _verify_materialized_source_lock(
    path: Path,
    *,
    expected_sha256: str | None,
) -> None:
    """Verify that the runtime cache contains the exact packaged source lock."""
    if expected_sha256 is None:
        if path.exists():
            raise ValueError("runtime source lock is present without a pinned digest")
        return
    try:
        payload = path.read_bytes()
    except OSError as error:
        raise ValueError("runtime source lock is missing or unreadable") from error
    if hashlib.sha256(payload).hexdigest() != expected_sha256:
        raise ValueError("runtime source lock digest differs")


def _sha256_path(path: Path) -> str:
    """Hash a file without loading it into memory."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _motif_resources_tree_sha256(root: Path) -> str:
    """Hash the extracted motif resource names and bytes deterministically."""
    digest = hashlib.sha256()
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root).as_posix()
        if relative == _MOTIF_RESOURCES_MARKER:
            continue
        if path.is_symlink():
            raise ValueError(f"motif resource is a symbolic link: {relative}")
        if path.is_dir():
            digest.update(b"directory\0")
            digest.update(relative.encode("utf-8"))
            digest.update(b"\0")
            continue
        if not path.is_file():
            raise ValueError(f"motif resource is not a regular file: {relative}")
        digest.update(b"file\0")
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        with path.open("rb") as stream:
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
        digest.update(b"\0")
    return digest.hexdigest()


def _motif_resources_ready(destination: Path, archive_sha256: str) -> bool:
    """Check that an existing extraction matches its archive and content receipt."""
    marker_path = destination / _MOTIF_RESOURCES_MARKER
    try:
        marker = json.loads(marker_path.read_text(encoding="utf-8"))
        if (
            not isinstance(marker, dict)
            or marker.get("schema_version") != _MOTIF_RESOURCES_MATERIALIZATION_VERSION
            or marker.get("archive_sha256") != archive_sha256
            or not (destination / "catalog.json").is_file()
            or not (destination / "libraries").is_dir()
        ):
            return False
        expected = marker.get("content_sha256")
        return isinstance(expected, str) and expected == _motif_resources_tree_sha256(destination)
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError):
        return False


def _motif_archive_member(member: tarfile.TarInfo) -> PurePosixPath:
    """Validate one archive member before creating any extracted path."""
    if not member.isfile():
        raise ValueError(f"motif archive contains a non-regular member: {member.name}")
    if "\\" in member.name or "\x00" in member.name:
        raise ValueError(f"motif archive contains an unsafe path: {member.name}")
    relative = PurePosixPath(member.name)
    if (
        relative.is_absolute()
        or not relative.parts
        or any(part in {"", ".", ".."} for part in relative.parts)
    ):
        raise ValueError(f"motif archive contains an unsafe path: {member.name}")
    if relative.as_posix() != "catalog.json" and (
        len(relative.parts) < 2 or relative.parts[0] != "libraries"
    ):
        raise ValueError(f"motif archive contains an unexpected member: {member.name}")
    return relative


def _materialize_motif_resources(archive: Path, destination: Path) -> None:
    """Safely extract the deterministic motif archive with corruption recovery."""
    try:
        with _PROCESS_RUNTIME_LOCK:
            archive_sha256 = _sha256_path(archive)
            if _motif_resources_ready(destination, archive_sha256):
                return

            destination.parent.mkdir(parents=True, exist_ok=True)
            temporary = Path(
                tempfile.mkdtemp(
                    prefix=f".{destination.name}.",
                    dir=destination.parent,
                )
            )
            try:
                seen: set[PurePosixPath] = set()
                library_files = 0
                expanded_bytes = 0
                with tarfile.open(archive, mode="r:gz") as bundle:
                    for member in bundle:
                        relative = _motif_archive_member(member)
                        if relative in seen:
                            raise ValueError(
                                f"motif archive contains a duplicate member: {relative}"
                            )
                        seen.add(relative)
                        expanded_bytes += member.size
                        if expanded_bytes > _MOTIF_RESOURCES_MAX_BYTES:
                            raise ValueError("motif archive exceeds the extraction size limit")
                        source = bundle.extractfile(member)
                        if source is None:
                            raise ValueError(f"motif archive member cannot be read: {relative}")
                        target = temporary.joinpath(*relative.parts)
                        target.parent.mkdir(parents=True, exist_ok=True)
                        with source, target.open("xb") as output:
                            shutil.copyfileobj(source, output, 1024 * 1024)
                        if relative.parts[0] == "libraries":
                            library_files += 1
                if not (temporary / "catalog.json").is_file() or library_files == 0:
                    raise ValueError(
                        "motif archive requires catalog.json and at least one library file"
                    )
                content_sha256 = _motif_resources_tree_sha256(temporary)
                (temporary / _MOTIF_RESOURCES_MARKER).write_text(
                    json.dumps(
                        {
                            "schema_version": _MOTIF_RESOURCES_MATERIALIZATION_VERSION,
                            "archive_sha256": archive_sha256,
                            "content_sha256": content_sha256,
                        },
                        indent=2,
                        sort_keys=True,
                    )
                    + "\n",
                    encoding="utf-8",
                )
                if destination.is_symlink() or destination.is_file():
                    destination.unlink()
                elif destination.exists():
                    shutil.rmtree(destination)
                temporary.replace(destination)
            except Exception:
                shutil.rmtree(temporary, ignore_errors=True)
                raise
    except DependencyError:
        raise
    except (
        OSError,
        tarfile.TarError,
        UnicodeError,
        json.JSONDecodeError,
        ValueError,
    ) as error:
        raise DependencyError(
            "Bundled motif resources could not be materialized: " + public_native_label(str(error))
        ) from None


def _copy_resource_tree(source: Any, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    for child in source.iterdir():
        target = destination / child.name
        if child.is_dir():
            _copy_resource_tree(child, target)
        elif child.is_file():
            target.write_bytes(child.read_bytes())
        else:
            raise DependencyError(f"Bundled runtime contains a non-regular entry: {child.name}")


def _restore_runtime_executable_modes(root: Path) -> None:
    """Restore template executable flags lost when wheel resources are copied."""
    for provenance_path in root.rglob("snapshot-provenance.json"):
        try:
            provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise DependencyError(
                f"Bundled runtime has an invalid template provenance: {provenance_path}"
            ) from error
        rows = provenance.get("payload") if isinstance(provenance, dict) else None
        if rows is None:
            continue
        if not isinstance(rows, list):
            raise DependencyError(
                f"Bundled runtime has malformed template provenance: {provenance_path}"
            )
        for row in rows:
            if (
                not isinstance(row, dict)
                or not isinstance(row.get("path"), str)
                or not isinstance(row.get("executable"), bool)
            ):
                raise DependencyError(
                    f"Bundled runtime has malformed template payload: {provenance_path}"
                )
            relative = Path(row["path"])
            if (
                relative.is_absolute()
                or "\\" in row["path"]
                or any(part in {"", ".", ".."} for part in relative.parts)
            ):
                raise DependencyError(
                    f"Bundled runtime has an unsafe template payload: {row['path']}"
                )
            target = provenance_path.parent / relative
            if target.is_symlink() or not target.is_file():
                raise DependencyError(f"Bundled runtime template payload is missing: {target}")
            mode = stat.S_IMODE(target.stat().st_mode)
            executable = stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH
            target.chmod(mode | executable if row["executable"] else mode & ~executable)


def _verify_runtime_inventory(root: Path, manifest: Mapping[str, Any]) -> None:
    expected = manifest.get("files")
    if not isinstance(expected, dict):
        raise ValueError("runtime inventory is missing")
    for relative, checksum in expected.items():
        if not isinstance(relative, str) or not isinstance(checksum, str):
            raise ValueError("runtime inventory is malformed")
        path = root / relative
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"runtime file is missing: {relative}")
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
            actual = digest.hexdigest()
        if actual != checksum:
            raise ValueError(f"runtime file changed: {relative}")


def _materialize_registry_contract(
    registry_root: Path,
    staged_unified_root: Path,
    *,
    published_unified_root: Path,
    source_roots: object,
) -> str:
    """Bind registry input keys to the immutable cache path without changing payloads."""
    registry_path = registry_root / "registry.json"
    complete_path = registry_root / "complete.json"
    registry = json.loads(registry_path.read_text(encoding="utf-8"))
    complete = json.loads(complete_path.read_text(encoding="utf-8"))
    if not isinstance(registry, dict) or not isinstance(complete, dict):
        raise DependencyError("Bundled registry contract is malformed")
    if not isinstance(source_roots, dict):
        raise DependencyError("Bundled runtime has no source root mapping")
    original_unified = source_roots.get("unified_root")
    if not isinstance(original_unified, str):
        raise DependencyError("Bundled runtime has no original unified root")
    inputs = registry.get("inputs")
    if not isinstance(inputs, dict):
        raise DependencyError("Bundled registry has no input checksum map")
    rewritten: dict[str, str] = {}
    prefix = original_unified.rstrip("/") + "/"
    for key, value in inputs.items():
        if not isinstance(key, str) or not isinstance(value, str):
            raise DependencyError("Bundled registry input checksum map is malformed")
        if key.startswith(prefix):
            relative = key[len(prefix) :]
        else:
            marker = "/03-workflow-templates/"
            offset = key.find(marker)
            if offset < 0:
                raise DependencyError(
                    f"Bundled registry input is outside the unified runtime: {key}"
                )
            relative = key[offset + 1 :]
        staged = staged_unified_root / relative
        if staged.is_symlink() or not staged.is_file():
            # Historical registry rows may describe source-run inputs that are intentionally
            # absent from the wheel. Only packaged files receive a cache-relative seal.
            continue
        published_key = str((published_unified_root / relative).resolve())
        previous = rewritten.get(published_key)
        if previous is not None and previous != value:
            raise DependencyError(f"Bundled registry input has conflicting checksums: {relative}")
        rewritten[published_key] = value
    if not rewritten:
        raise DependencyError("Bundled registry input checksum map is empty")
    registry["inputs"] = rewritten
    payload = (json.dumps(registry, indent=2, sort_keys=True) + "\n").encode("utf-8")
    registry_path.write_bytes(payload)
    registry_sha = hashlib.sha256(payload).hexdigest()
    complete["registry_sha256"] = registry_sha
    complete_path.write_text(
        json.dumps(complete, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return registry_sha


def _verify_registry_contract(registry_root: Path) -> str:
    registry_path = registry_root / "registry.json"
    complete_path = registry_root / "complete.json"
    registry_bytes = registry_path.read_bytes()
    registry_sha = hashlib.sha256(registry_bytes).hexdigest()
    complete = json.loads(complete_path.read_text(encoding="utf-8"))
    if not isinstance(complete, dict) or complete.get("registry_sha256") != registry_sha:
        raise ValueError("runtime registry completion checksum differs")
    return registry_sha


@contextmanager
def native_python(runtime: RuntimePaths) -> Iterator[None]:
    """Temporarily expose the native environment through ``sys.executable``."""
    with _PROCESS_RUNTIME_LOCK:
        previous = sys.executable
        sys.executable = str(runtime.python_executable)
        try:
            yield
        finally:
            sys.executable = previous


@contextmanager
def activated_runtime(runtime: RuntimePaths) -> Iterator[RuntimePaths]:
    """Temporarily bind imports, tools and receipts to one runtime."""
    # sys.path, os.environ and sys.modules are process-global. Serialize
    # package-owned activation and isolate same-named native modules.
    with _PROCESS_RUNTIME_LOCK:
        saved_modules = {
            name: module
            for name, module in sys.modules.items()
            if name == _GLYCOSERVER_MODULE or name.startswith(f"{_GLYCOSERVER_MODULE}.")
        }
        for name in saved_modules:
            del sys.modules[name]
        previous = {
            "GLYCO_PIPELINE_ROOT": os.environ.get("GLYCO_PIPELINE_ROOT"),
            "GLYCO_UNIFIED_ROOT": os.environ.get("GLYCO_UNIFIED_ROOT"),
            "GLYCO_UNIFIED_REGISTRY": os.environ.get("GLYCO_UNIFIED_REGISTRY"),
            "GLYCORNASCOUT_RUNTIME_SOURCE": os.environ.get("GLYCORNASCOUT_RUNTIME_SOURCE"),
            "GLYCORNASCOUT_RUNTIME_MANIFEST_SHA256": os.environ.get(
                "GLYCORNASCOUT_RUNTIME_MANIFEST_SHA256"
            ),
            "GLYCORNASCOUT_TOOL_PREFIX": os.environ.get("GLYCORNASCOUT_TOOL_PREFIX"),
            "GLYCO_BOWTIE2": os.environ.get("GLYCO_BOWTIE2"),
            "GLYCO_BOWTIE2_BUILD": os.environ.get("GLYCO_BOWTIE2_BUILD"),
            "GLYCO_CUTADAPT": os.environ.get("GLYCO_CUTADAPT"),
            "PYTHONDONTWRITEBYTECODE": os.environ.get("PYTHONDONTWRITEBYTECODE"),
            "PYTHONPATH": os.environ.get("PYTHONPATH"),
            "PATH": os.environ.get("PATH"),
        }
        previous_dont_write_bytecode = sys.dont_write_bytecode
        os.environ["GLYCO_PIPELINE_ROOT"] = str(runtime.pipeline_root)
        os.environ["GLYCO_UNIFIED_ROOT"] = str(runtime.unified_root)
        if runtime.registry_directory is None:
            os.environ.pop("GLYCO_UNIFIED_REGISTRY", None)
        else:
            os.environ["GLYCO_UNIFIED_REGISTRY"] = str(runtime.registry_directory)
        os.environ["GLYCORNASCOUT_RUNTIME_SOURCE"] = runtime.source
        if runtime.manifest_sha256 is None:
            os.environ.pop("GLYCORNASCOUT_RUNTIME_MANIFEST_SHA256", None)
        else:
            os.environ["GLYCORNASCOUT_RUNTIME_MANIFEST_SHA256"] = runtime.manifest_sha256
        os.environ["GLYCORNASCOUT_TOOL_PREFIX"] = str(
            runtime.tool_prefix or runtime.environment_prefix
        )
        os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
        sys.dont_write_bytecode = True
        os.environ["PYTHONPATH"] = str(runtime.glycoserver_root) + (
            os.pathsep + os.environ["PYTHONPATH"] if os.environ.get("PYTHONPATH") else ""
        )
        from glycornascout.native_tools import native_tool_environment_paths

        tool_paths = [
            str(prefix / "bin")
            for prefix in (
                *native_tool_environment_paths(runtime.tool_prefix or runtime.environment_prefix),
                runtime.environment_prefix,
            )
        ]
        inherited_path = os.environ.get("PATH", "")
        active_paths = [path for path in dict.fromkeys(tool_paths) if path]
        if inherited_path:
            active_paths.append(inherited_path)
        os.environ["PATH"] = os.pathsep.join(active_paths)
        for variable, executable in (
            ("GLYCO_BOWTIE2", "bowtie2"),
            ("GLYCO_BOWTIE2_BUILD", "bowtie2-build"),
            ("GLYCO_CUTADAPT", "cutadapt"),
        ):
            if variable in os.environ:
                continue
            selected = runtime.binary(executable)
            if selected is not None:
                os.environ[variable] = str(selected)
        sys.path.insert(0, str(runtime.glycoserver_root))
        try:
            yield runtime
        finally:
            sys.path.remove(str(runtime.glycoserver_root))
            sys.dont_write_bytecode = previous_dont_write_bytecode
            for name in [
                name
                for name in sys.modules
                if name == _GLYCOSERVER_MODULE or name.startswith(f"{_GLYCOSERVER_MODULE}.")
            ]:
                del sys.modules[name]
            sys.modules.update(saved_modules)
            for key, value in previous.items():
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value


def doctor(runtime: RuntimePaths) -> list[dict[str, object]]:
    """Return a machine-readable environment check."""
    checks: list[dict[str, object]] = []

    def add(
        name: str,
        status: Literal["ok", "missing", "invalid"],
        detail: str,
        remediation: str,
    ) -> None:
        checks.append(
            {
                "name": name,
                "status": status,
                "detail": detail,
                "remediation": remediation,
            }
        )

    add(
        "python_runtime",
        "ok"
        if runtime.python_executable.is_file() and os.access(runtime.python_executable, os.X_OK)
        else "missing",
        str(runtime.python_executable),
        "Set GLYCORNASCOUT_PYTHON to an executable Python 3.11-3.13 interpreter.",
    )
    module_errors: list[str] = []
    imported: list[str] = []
    for module_name in (
        "glycornascout",
        "Bio",
        "flask",
        "numpy",
        "pandas",
        "pysam",
        "scipy",
        "statsmodels",
    ):
        try:
            _import_module(module_name)
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            module_errors.append(f"{module_name}: {public_native_label(str(error))}")
        else:
            imported.append(module_name)
    add(
        "python_imports",
        "ok" if not module_errors else "missing",
        ", ".join(imported) if not module_errors else "; ".join(module_errors),
        (
            "Reinstall the wheel with its declared dependencies: "
            "pip install --force-reinstall glycornascout."
        ),
    )
    native_import_code = "import RNA; print(RNA.__version__)"
    try:
        native_import = subprocess.run(
            [str(runtime.python_executable), "-c", native_import_code],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        add(
            "native_python_imports",
            "missing",
            public_native_label(str(error)),
            (
                "Run `glycornascout bootstrap --execute`, or set "
                "GLYCORNASCOUT_PYTHON and GLYCORNASCOUT_TOOL_PREFIX to one prepared "
                "native environment."
            ),
        )
    else:
        native_output = (native_import.stdout or native_import.stderr).strip()
        if native_import.returncode == 0 and native_output:
            add(
                "native_python_imports",
                "ok",
                f"RNA {native_output} ({runtime.python_executable})",
                "",
            )
        else:
            add(
                "native_python_imports",
                "missing",
                public_native_label(
                    native_output or f"native Python exited with status {native_import.returncode}"
                ),
                (
                    "Run `glycornascout bootstrap --execute`, or set "
                    "GLYCORNASCOUT_PYTHON and GLYCORNASCOUT_TOOL_PREFIX to one prepared "
                    "native environment."
                ),
            )
    try:
        runtime.validate()
    except DependencyError as error:
        add(
            "native_runtime",
            "invalid",
            public_native_label(str(error)),
            "Reinstall the wheel or pass a complete GLYCORNASCOUT_RUNTIME development runtime.",
        )
    else:
        add(
            "native_runtime",
            "ok",
            f"{runtime.source}: {runtime.manifest_sha256 or runtime.project_root}",
            "",
        )
    try:
        motif_resources = runtime.motif_resources
        motif_ready = (motif_resources / "catalog.json").is_file() and (
            motif_resources / "libraries"
        ).is_dir()
    except (DependencyError, OSError, RuntimeError, ValueError) as error:
        add(
            "motif_resources",
            "invalid",
            public_native_label(str(error)),
            "Reinstall the wheel to restore its bundled Motif resources.",
        )
    else:
        add(
            "motif_resources",
            "ok" if motif_ready else "missing",
            str(motif_resources),
            (
                ""
                if motif_ready
                else (
                    "Reinstall the wheel, or provide a complete motif-resources directory "
                    "in the explicit development runtime."
                )
            ),
        )
    tool_prefix = runtime.tool_prefix or runtime.environment_prefix
    tool_prefix_ok = tool_prefix.is_dir()
    add(
        "tool_prefix",
        "ok" if tool_prefix_ok else "missing",
        str(tool_prefix),
        "Run `glycornascout bootstrap --execute` or set GLYCORNASCOUT_TOOL_PREFIX.",
    )
    selection = runtime.active_selection_file
    try:
        selection_payload = json.loads(selection.read_text(encoding="utf-8"))
    except FileNotFoundError:
        add(
            "reference_selection",
            "missing",
            str(selection),
            "Prepare or select a versioned reference with `glycornascout reference --help`.",
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        add(
            "reference_selection",
            "invalid",
            public_native_label(str(error)),
            "Restore the bundled selection or regenerate it with `glycornascout reference`.",
        )
    else:
        valid_selection = (
            isinstance(selection_payload, dict)
            and selection_payload.get("schema_version") == 1
            and isinstance(selection_payload.get("unified_root"), str)
            and bool(selection_payload["unified_root"])
            and isinstance(selection_payload.get("registry_directory"), str)
            and bool(selection_payload["registry_directory"])
            and isinstance(selection_payload.get("registry_sha256"), str)
            and re.fullmatch(r"[0-9a-f]{64}", selection_payload["registry_sha256"]) is not None
        )
        add(
            "reference_selection",
            "ok" if valid_selection else "invalid",
            (
                f"{selection}; registry_sha256={selection_payload.get('registry_sha256')}"
                if valid_selection
                else str(selection)
            ),
            (
                ""
                if valid_selection
                else "Restore the bundled selection or regenerate it from the native registry."
            ),
        )
    from glycornascout.bootstrap import validate_bootstrap_receipt

    try:
        receipt = validate_bootstrap_receipt(tool_prefix)
    except DependencyError as error:
        add(
            "bootstrap_receipt",
            "missing" if "is missing" in str(error) else "invalid",
            public_native_label(str(error)),
            "Run `glycornascout bootstrap --execute`, then repeat `glycornascout doctor`.",
        )
    else:
        add(
            "bootstrap_receipt",
            "ok",
            (
                f"{receipt['status']}; {receipt['completed_at']}; "
                f"{receipt['solver'] or 'offline-reuse'}"
            ),
            "",
        )
    from glycornascout.native_tools import doctor_native_tool_checks

    checks.extend(doctor_native_tool_checks(runtime))
    return checks
