"""Resolve, bind and verify package-owned and bootstrap native tools."""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import re
import subprocess
import tempfile
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING, Any, Literal

from glycornascout.errors import DependencyError
from glycornascout.runtime import public_native_label, tool_lifecycle_directory

if TYPE_CHECKING:
    from glycornascout.runtime import RuntimePaths


_MANIFEST_RESOURCE = "native-tools/manifest.json"
_TOOL_MODES = {"package", "bootstrap"}


@dataclass(frozen=True)
class ResolvedNativeTool:
    """One tool executable with enough identity for task receipts."""

    name: str
    mode: Literal["package", "bootstrap"]
    environment: str | None
    environment_prefix: Path | None
    executable: str
    path: Path
    sha256: str
    version: str | None
    version_output: str | None
    definition_sha256: str

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-safe task receipt record."""
        return {
            "mode": self.mode,
            "environment": self.environment,
            "environment_prefix": (
                str(self.environment_prefix) if self.environment_prefix is not None else None
            ),
            "executable": self.executable,
            "path": str(self.path),
            "sha256": self.sha256,
            "version": self.version,
            "version_output": self.version_output,
            "definition_sha256": self.definition_sha256,
        }


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    try:
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
            return digest.hexdigest()
    except OSError as error:
        raise DependencyError(
            f"Cannot read native tool {path}: {public_native_label(str(error))}"
        ) from None


def _tool_definition_sha256(record: Mapping[str, Any]) -> str:
    """Return a stable identity for the selected manifest definition."""
    payload = json.dumps(record, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _mapping(value: object, label: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise DependencyError(f"{label} must be a JSON object")
    return value


def _safe_resource_relative(value: object, label: str) -> str:
    if not isinstance(value, str) or not value or "\\" in value:
        raise DependencyError(f"{label} must be a POSIX relative path")
    path = PurePosixPath(value)
    if path.is_absolute() or any(part in {"", ".", ".."} for part in path.parts):
        raise DependencyError(f"{label} is unsafe: {value!r}")
    return path.as_posix()


def _safe_environment_prefix(value: object, label: str) -> str:
    if value == ".":
        return "."
    return _safe_resource_relative(value, label)


@lru_cache(maxsize=1)
def native_tool_manifest() -> tuple[dict[str, Any], str]:
    """Load and validate the single native-tool identity manifest."""
    resource = files("glycornascout.resources").joinpath(_MANIFEST_RESOURCE)
    try:
        data = resource.read_bytes()
        payload = json.loads(data)
    except (OSError, UnicodeError, json.JSONDecodeError, AttributeError) as error:
        raise DependencyError(
            "The installed GlycoRNAScout wheel is missing its native-tool manifest."
        ) from error
    manifest = _mapping(payload, "Native-tool manifest")
    if manifest.get("schema_version") != 2:
        raise DependencyError("Native-tool manifest schema_version must be 2")
    environments = _mapping(manifest.get("environments"), "Native tool environments")
    package_tools = _mapping(manifest.get("package_tools"), "Native package tools")
    external_tools = _mapping(manifest.get("external_tools"), "Native bootstrap tools")
    bindings = _mapping(manifest.get("bindings"), "Native tool config bindings")
    if not environments or not package_tools or not external_tools or not bindings:
        raise DependencyError("Native-tool manifest has an incomplete inventory")
    primary = _mapping(environments.get("primary"), "Primary native tool environment")
    if primary.get("relative_prefix") != ".":
        raise DependencyError("Primary native tool environment must use relative_prefix '.'")
    for name, value in environments.items():
        record = _mapping(value, f"Native tool environment {name}")
        _safe_environment_prefix(
            record.get("relative_prefix"),
            f"Native tool environment prefix {name}",
        )
        _safe_resource_relative(
            record.get("recipe"),
            f"Native tool environment recipe {name}",
        )
    for name, value in package_tools.items():
        record = _mapping(value, f"Packaged tool {name}")
        if record.get("mode") != "package":
            raise DependencyError(f"Packaged tool mode is invalid: {name}")
        _safe_resource_relative(record.get("resource"), f"Packaged tool resource {name}")
        digest = record.get("sha256")
        if not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None:
            raise DependencyError(f"Packaged tool checksum is invalid: {name}")
        runtime_path = record.get("runtime_path")
        if runtime_path is not None:
            _safe_resource_relative(runtime_path, f"Packaged tool runtime path {name}")
    for name, value in external_tools.items():
        record = _mapping(value, f"Bootstrap tool {name}")
        if record.get("mode") != "bootstrap":
            raise DependencyError(f"Bootstrap tool mode is invalid: {name}")
        environment = record.get("environment")
        if not isinstance(environment, str) or environment not in environments:
            raise DependencyError(f"Bootstrap tool environment is invalid: {name}")
        executable = record.get("executable")
        relative = record.get("relative_executable")
        if not isinstance(executable, str) and not isinstance(relative, str):
            raise DependencyError(f"Bootstrap tool has no executable: {name}")
        if isinstance(relative, str):
            _safe_resource_relative(relative, f"Bootstrap tool path {name}")
        _validate_prefix_requirement(record, name)
    for key, value in bindings.items():
        if not isinstance(key, str) or not isinstance(value, str):
            raise DependencyError("Native tool config bindings must map strings to strings")
        if value not in package_tools and value not in external_tools:
            raise DependencyError(f"Native tool config binding is unknown: {key} -> {value}")
    return manifest, hashlib.sha256(data).hexdigest()


def packaged_runtime_tool_records() -> tuple[dict[str, str], ...]:
    """Return packaged tools that must also be staged inside a bundled runtime."""
    manifest, _manifest_sha = native_tool_manifest()
    package_tools = _mapping(manifest["package_tools"], "Native package tools")
    records: list[dict[str, str]] = []
    for name, value in package_tools.items():
        record = _mapping(value, f"Packaged tool {name}")
        runtime_path = record.get("runtime_path")
        if runtime_path is None:
            continue
        records.append(
            {
                "name": str(name),
                "resource": str(record["resource"]),
                "sha256": str(record["sha256"]),
                "runtime_path": _safe_resource_relative(
                    runtime_path, f"Packaged tool runtime path {name}"
                ),
            }
        )
    return tuple(records)


def native_tool_environments() -> dict[str, dict[str, Any]]:
    """Return validated named tool environments from the identity manifest."""
    manifest, _manifest_sha = native_tool_manifest()
    raw = _mapping(manifest["environments"], "Native tool environments")
    return {
        name: _mapping(record, f"Native tool environment {name}")
        for name, record in raw.items()
        if isinstance(name, str)
    }


def native_tool_environment_prefix(tool_root: Path, name: str) -> Path:
    """Resolve one named environment prefix below the bootstrap root."""
    environments = native_tool_environments()
    record = environments.get(name)
    if record is None:
        raise DependencyError(f"Native tool environment is not registered: {name}")
    relative = _safe_environment_prefix(
        record["relative_prefix"],
        f"Native tool environment prefix {name}",
    )
    return tool_root if relative == "." else tool_root.joinpath(*PurePosixPath(relative).parts)


def native_tool_environment_paths(tool_root: Path) -> tuple[Path, ...]:
    """Return every registered native environment prefix in manifest order."""
    return tuple(
        native_tool_environment_prefix(tool_root, name) for name in native_tool_environments()
    )


def _record_environment(record: Mapping[str, Any], name: str) -> str:
    environment = record.get("environment")
    if not isinstance(environment, str):
        raise DependencyError(f"Bootstrap tool environment is missing: {name}")
    return environment


def _tool_record(name: str) -> tuple[dict[str, Any], str]:
    manifest, manifest_sha = native_tool_manifest()
    for collection in ("package_tools", "external_tools"):
        value = manifest[collection].get(name)
        if isinstance(value, dict):
            return value, manifest_sha
    raise DependencyError(f"Native tool is not registered: {name}")


def migrate_legacy_package_tool_cache(prefix: str | Path) -> Path | None:
    """Move a legacy in-prefix package-tool cache beside the Conda prefix."""
    selected = Path(prefix).expanduser()
    legacy_root = selected / "native-package"
    destination_root = tool_lifecycle_directory(selected) / "native-package"
    if not legacy_root.exists() and not legacy_root.is_symlink():
        return destination_root if destination_root.exists() else None
    try:
        if legacy_root.is_symlink() or not legacy_root.is_dir():
            raise DependencyError(
                f"Legacy packaged native tool cache must be a regular directory: {legacy_root}"
            )
        entries = sorted(
            legacy_root.rglob("*"),
            key=lambda path: path.relative_to(legacy_root).parts,
        )
        for entry in entries:
            if entry.is_symlink() or not (entry.is_dir() or entry.is_file()):
                raise DependencyError(
                    f"Legacy packaged native tool cache contains an invalid entry: {entry}"
                )
        destination_root.mkdir(parents=True, exist_ok=True)
        for entry in entries:
            relative = entry.relative_to(legacy_root)
            target = destination_root / relative
            if entry.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                if not target.is_file() or _sha256_file(target) != _sha256_file(entry):
                    raise DependencyError(
                        f"Legacy packaged native tool cache conflicts with {target}"
                    )
                entry.unlink()
            else:
                entry.replace(target)
        directories = [legacy_root, *(entry for entry in entries if entry.is_dir())]
        for directory in sorted(directories, key=lambda path: len(path.parts), reverse=True):
            directory.rmdir()
        with contextlib.suppress(OSError):
            selected.rmdir()
    except DependencyError:
        raise
    except OSError as error:
        raise DependencyError(
            f"Cannot migrate legacy packaged native tool cache: {public_native_label(str(error))}"
        ) from None
    return destination_root


def _package_tool_path(runtime: RuntimePaths, record: Mapping[str, Any]) -> Path:
    relative = _safe_resource_relative(record["resource"], "Packaged tool resource")
    source = files("glycornascout.resources").joinpath(relative)
    try:
        data = source.read_bytes()
    except (OSError, UnicodeError, AttributeError) as error:
        raise DependencyError(
            f"Packaged native tool is missing: {relative}: {public_native_label(str(error))}"
        ) from None
    expected = str(record["sha256"])
    if _sha256_bytes(data) != expected:
        raise DependencyError(f"Packaged native tool checksum failed: {relative}")
    filename = PurePosixPath(relative).name
    prefix = runtime.tool_prefix or runtime.environment_prefix
    migrate_legacy_package_tool_cache(prefix)
    destination = tool_lifecycle_directory(prefix) / "native-package" / expected / filename
    try:
        if destination.is_file() and _sha256_file(destination) == expected:
            if not os.access(destination, os.X_OK):
                destination.chmod(0o755)
            return destination.resolve()
        destination.parent.mkdir(parents=True, exist_ok=True)
        descriptor, temporary_name = tempfile.mkstemp(
            prefix=f".{filename}.", suffix=".part", dir=destination.parent
        )
        temporary = Path(temporary_name)
        try:
            with os.fdopen(descriptor, "wb") as stream:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
            temporary.chmod(0o755)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    except OSError as error:
        raise DependencyError(
            f"Cannot materialize packaged native tool {relative}: {public_native_label(str(error))}"
        ) from None
    return destination.resolve()


def _bootstrap_tool_path(runtime: RuntimePaths, record: Mapping[str, Any]) -> Path | None:
    root = runtime.tool_prefix or runtime.environment_prefix
    environment = _record_environment(record, str(record.get("executable") or "unknown"))
    prefix = native_tool_environment_prefix(root, environment)
    if not _prefix_requirement_is_valid(prefix, record):
        return None
    relative = record.get("relative_executable")
    if isinstance(relative, str):
        candidate = prefix.joinpath(*PurePosixPath(relative).parts)
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
        return None
    executable = record.get("executable")
    if not isinstance(executable, str):
        return None
    candidate = prefix / "bin" / executable
    return candidate.resolve() if candidate.is_file() and os.access(candidate, os.X_OK) else None


def _validate_prefix_requirement(record: Mapping[str, Any], name: object) -> None:
    requirement = record.get("required_prefix_file")
    if requirement is None:
        return
    if not isinstance(requirement, dict):
        raise DependencyError(f"Bootstrap prefix requirement is invalid: {name}")
    path = requirement.get("path")
    schema = requirement.get("schema")
    tool = requirement.get("tool")
    if not isinstance(path, str):
        raise DependencyError(f"Bootstrap prefix requirement path is invalid: {name}")
    _safe_resource_relative(path, f"Bootstrap prefix requirement path {name}")
    if not isinstance(schema, str) or not schema:
        raise DependencyError(f"Bootstrap prefix requirement schema is invalid: {name}")
    if not isinstance(tool, str) or not tool:
        raise DependencyError(f"Bootstrap prefix requirement tool is invalid: {name}")


def _prefix_requirement_is_valid(prefix: Path, record: Mapping[str, Any]) -> bool:
    requirement = record.get("required_prefix_file")
    if requirement is None:
        return True
    if not isinstance(requirement, dict):
        return False
    relative = requirement.get("path")
    schema = requirement.get("schema")
    tool = requirement.get("tool")
    if not isinstance(relative, str) or not isinstance(schema, str) or not isinstance(tool, str):
        return False
    marker = prefix.joinpath(*PurePosixPath(relative).parts)
    try:
        payload = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return False
    return (
        isinstance(payload, dict)
        and payload.get("schema") == schema
        and payload.get("tool") == tool
    )


def _prefix_requirement_description(record: Mapping[str, Any]) -> str:
    requirement = record.get("required_prefix_file")
    if not isinstance(requirement, dict) or not isinstance(requirement.get("path"), str):
        return ""
    return str(requirement["path"])


def _tool_environment(runtime: RuntimePaths) -> dict[str, str]:
    environment = os.environ.copy()
    root = runtime.tool_prefix or runtime.environment_prefix
    prefixes = native_tool_environment_paths(root)
    paths = [str(prefix / "bin") for prefix in dict.fromkeys(prefixes)]
    inherited = environment.get("PATH")
    if inherited:
        paths.append(inherited)
    environment["PATH"] = os.pathsep.join(paths)
    environment["GLYCORNASCOUT_TOOL_PREFIX"] = str(root)
    return environment


def _probe_version(
    runtime: RuntimePaths,
    path: Path,
    record: Mapping[str, Any],
) -> tuple[str | None, str | None]:
    arguments = record.get("version_args")
    if arguments is None:
        return None, None
    if not isinstance(arguments, list) or any(not isinstance(item, str) for item in arguments):
        raise DependencyError(f"Native tool version arguments are invalid: {path.name}")
    try:
        completed = subprocess.run(
            [str(path), *arguments],
            check=False,
            capture_output=True,
            text=True,
            timeout=15,
            env=_tool_environment(runtime),
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        raise DependencyError(
            f"Cannot run {path.name} for version validation: {public_native_label(str(error))}"
        ) from None
    output = "\n".join(
        value.strip() for value in (completed.stdout, completed.stderr) if value.strip()
    )
    expected_pattern = record.get("version_regex")
    expected = record.get("version")
    if isinstance(expected_pattern, str):
        match = re.search(expected_pattern, output, flags=re.MULTILINE)
        if match is None:
            raise DependencyError(
                f"{path.name} version does not match the required {expected!r}: "
                f"{public_native_label(output[:300])}"
            )
        version = match.group(1) if match.lastindex else match.group(0)
    elif isinstance(expected, str):
        if expected not in output:
            raise DependencyError(
                f"{path.name} version does not contain {expected!r}: "
                f"{public_native_label(output[:300])}"
            )
        version = expected
    else:
        first_line = next((line.strip() for line in output.splitlines() if line.strip()), "")
        version = first_line or None
    return version, public_native_label("\n".join(output.splitlines()[:4]))


def resolve_native_tool(runtime: RuntimePaths, name: str) -> ResolvedNativeTool:
    """Resolve one executable and verify its package/bootstrap identity."""
    record, _manifest_sha = _tool_record(name)
    mode = record.get("mode")
    if mode not in _TOOL_MODES:
        raise DependencyError(f"Native tool mode is invalid: {name}")
    if mode == "package":
        path = _package_tool_path(runtime, record)
        environment_name = None
        environment_prefix = None
    else:
        located = _bootstrap_tool_path(runtime, record)
        if located is None:
            executable = record.get("relative_executable") or record.get("executable")
            requirement = _prefix_requirement_description(record)
            if requirement:
                raise DependencyError(
                    f"Native tool {name!r} is missing: {executable}; verified prefix marker "
                    f"{requirement!r} is missing or invalid. "
                    "Run `glycornascout bootstrap --execute`."
                )
            raise DependencyError(
                f"Native tool {name!r} is missing: {executable} "
                f"(environment {record.get('environment')!r}). "
                "Run `glycornascout bootstrap --execute`."
            )
        path = located
        environment_name = _record_environment(record, name)
        environment_prefix = native_tool_environment_prefix(
            runtime.tool_prefix or runtime.environment_prefix,
            environment_name,
        )
    version, version_output = _probe_version(runtime, path, record)
    return ResolvedNativeTool(
        name=name,
        mode=mode,
        environment=environment_name,
        environment_prefix=environment_prefix,
        executable=str(
            record.get("executable") or PurePosixPath(str(record["relative_executable"])).name
        ),
        path=path,
        sha256=_sha256_file(path),
        version=version,
        version_output=version_output,
        definition_sha256=_tool_definition_sha256(record),
    )


def _looks_like_path(value: object) -> bool:
    return isinstance(value, str) and (
        value.startswith(("/", "~")) or re.match(r"^[A-Za-z]:[\\/]", value) is not None
    )


def _clear_template_development_paths(config: dict[str, Any]) -> None:
    parameters = config.get("parameters")
    if isinstance(parameters, dict):
        raw_root = parameters.get("raw_root")
        if _looks_like_path(raw_root):
            parameters.pop("raw_root", None)
    reproducibility = config.get("reproducibility")
    if isinstance(reproducibility, dict):
        receipt = reproducibility.get("salmon_serial_build_receipt")
        if _looks_like_path(receipt):
            reproducibility.pop("salmon_serial_build_receipt", None)


def bind_native_tools(
    config: dict[str, Any],
    runtime: RuntimePaths,
    *,
    task_root: Path,
) -> dict[str, Any]:
    """Rebind template tool placeholders and return the immutable task receipt."""
    manifest, manifest_sha = native_tool_manifest()
    bindings = _mapping(manifest["bindings"], "Native tool config bindings")
    tools = config.get("tools")
    if not isinstance(tools, dict) or not tools:
        raise DependencyError("Native template configuration has no tool mapping")
    resolved: dict[str, dict[str, object]] = {}
    for key, value in list(tools.items()):
        tool_name = bindings.get(key)
        if tool_name is None:
            if _looks_like_path(value):
                raise DependencyError(
                    f"Native template tool {key!r} has no registered runtime binding"
                )
            continue
        tool = resolve_native_tool(runtime, tool_name)
        tools[key] = str(tool.path)
        resolved[key] = tool.as_dict()
    _clear_template_development_paths(config)
    config["project_root"] = str(task_root)
    config["environment_prefix"] = str(runtime.tool_prefix or runtime.environment_prefix)
    receipt = {
        "schema_version": 2,
        "manifest_sha256": manifest_sha,
        "tool_prefix": str(runtime.tool_prefix or runtime.environment_prefix),
        "tools": resolved,
    }
    config["web_native_tools"] = receipt
    return receipt


def verify_bound_native_tools(config: Mapping[str, Any], receipt: object) -> None:
    """Verify the saved tool inventory before a bound task is reused."""
    saved = config.get("web_native_tools")
    if not isinstance(saved, dict) or not isinstance(receipt, dict):
        raise DependencyError("Bound task has no native-tool receipt")
    if saved != receipt:
        raise DependencyError("Bound task native-tool receipt differs from its configuration")
    if saved.get("schema_version") != 2:
        raise DependencyError("Bound task native-tool receipt has an unsupported schema")
    manifest, _current_manifest_sha = native_tool_manifest()
    bindings = _mapping(manifest["bindings"], "Native tool config bindings")
    tools = saved.get("tools")
    if not isinstance(tools, dict) or not tools:
        raise DependencyError("Bound task native-tool receipt has no executables")
    for name, value in tools.items():
        if not isinstance(name, str) or not isinstance(value, dict):
            raise DependencyError("Bound task native-tool receipt is malformed")
        tool_name = bindings.get(name)
        if not isinstance(tool_name, str):
            raise DependencyError(f"Bound task native tool binding is no longer registered: {name}")
        record, _manifest_sha = _tool_record(tool_name)
        definition_sha = value.get("definition_sha256")
        if definition_sha is not None and definition_sha != _tool_definition_sha256(record):
            raise DependencyError(f"Bound task native tool definition changed: {name}")
        expected_executable = record.get("executable")
        if expected_executable is None:
            relative_executable = record.get("relative_executable")
            expected_executable = (
                PurePosixPath(str(relative_executable)).name
                if isinstance(relative_executable, str)
                else None
            )
        expected_fields = {
            "mode": record.get("mode"),
            "environment": record.get("environment"),
            "executable": expected_executable,
        }
        for field, expected in expected_fields.items():
            if value.get(field) != expected:
                raise DependencyError(f"Bound task native tool binding changed: {name}")
        path_value = value.get("path")
        checksum = value.get("sha256")
        if not isinstance(path_value, str) or not isinstance(checksum, str):
            raise DependencyError(f"Bound task native tool is incomplete: {name}")
        path = Path(path_value)
        if path.is_symlink() or not path.is_file() or not os.access(path, os.X_OK):
            raise DependencyError(f"Bound task native tool is missing or not executable: {name}")
        if _sha256_file(path) != checksum:
            raise DependencyError(f"Bound task native tool checksum changed: {name}")


def doctor_native_tool_checks(runtime: RuntimePaths) -> list[dict[str, object]]:
    """Return package and bootstrap tool checks derived from the shared manifest."""
    manifest, _manifest_sha = native_tool_manifest()
    checks: list[dict[str, object]] = []
    for collection in ("package_tools", "external_tools"):
        records = _mapping(manifest[collection], f"Native tool collection {collection}")
        for name in records:
            try:
                tool = resolve_native_tool(runtime, name)
            except DependencyError as error:
                status: Literal["missing", "invalid"] = (
                    "missing" if " is missing:" in str(error) else "invalid"
                )
                checks.append(
                    {
                        "name": f"native_tool:{name}",
                        "status": status,
                        "detail": public_native_label(str(error)),
                        "remediation": (
                            "Run `glycornascout bootstrap --execute`, then repeat "
                            "`glycornascout doctor`."
                        ),
                    }
                )
            else:
                checks.append(
                    {
                        "name": f"native_tool:{name}",
                        "status": "ok",
                        "detail": (
                            f"{tool.version or 'checksum-verified'}; {tool.mode}; {tool.path}"
                        ),
                        "remediation": "",
                    }
                )
    return checks
