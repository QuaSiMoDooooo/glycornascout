"""Reproducible preparation of external native tools."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import UTC, datetime
from importlib.resources import as_file, files
from pathlib import Path
from typing import Any, Literal

from glycornascout.distribution import ensure_supported_platform
from glycornascout.errors import DependencyError
from glycornascout.execution import (
    OutputDirectoryLock,
    normalize_absolute_path,
    write_text_atomic,
)
from glycornascout.runtime import public_native_label, tool_lifecycle_directory

Solver = Literal["micromamba", "mamba", "conda"]
_BOOTSTRAP_RECEIPT = "bootstrap-receipt.json"
_BOOTSTRAP_LOCK = ".glycornascout-bootstrap.lock"
_MIR_DEEP_SENTINEL = "install_successful"
_MIR_DEEP_SENTINEL_SCHEMA = "glycornascout-prefix-install/v1"
_BOOTSTRAP_RECEIPT_SCHEMA = 2
_PRIMARY_ENVIRONMENT_LOCK = "environment-linux-64.lock"


@dataclass(frozen=True)
class BootstrapEnvironmentOperation:
    """One named Conda prefix and its optional solver command."""

    name: str
    prefix: Path
    environment_file: Path
    command: tuple[str, ...]


@dataclass(frozen=True)
class BootstrapPlan:
    """A reproducible set of native-environment operations."""

    solver: Solver | None
    prefix: Path
    action: Literal["create", "update", "reuse"]
    environment_file: Path
    operations: tuple[BootstrapEnvironmentOperation, ...]
    offline: bool

    def _operation(self, name: str) -> BootstrapEnvironmentOperation:
        for operation in self.operations:
            if operation.name == name:
                return operation
        raise DependencyError(f"Bootstrap plan has no {name!r} environment")

    @property
    def command(self) -> tuple[str, ...]:
        """Return the primary environment command for compatibility."""
        return self._operation("primary").command

    @property
    def additional_commands(self) -> tuple[tuple[str, ...], ...]:
        """Return non-primary commands for compatibility."""
        return tuple(operation.command for operation in self.operations[1:] if operation.command)

    @property
    def secondary_environment_file(self) -> Path:
        """Return the isolated RT-stop Bowtie2 recipe."""
        return self._operation("rt_stop_bowtie2").environment_file

    @property
    def rt_stop_prefix(self) -> Path:
        """Return the isolated RT-stop Bowtie2 prefix."""
        return self._operation("rt_stop_bowtie2").prefix

    @property
    def salmon_environment_file(self) -> Path:
        """Return the isolated Salmon recipe."""
        return self._operation("salmon").environment_file

    @property
    def salmon_prefix(self) -> Path:
        """Return the isolated Salmon prefix."""
        return self._operation("salmon").prefix

    def as_dict(self) -> dict[str, object]:
        """Return a serializable operation record."""
        return {
            "solver": self.solver,
            "prefix": str(self.prefix),
            "action": self.action,
            "command": list(self.command),
            "environment_file": str(self.environment_file),
            "rt_stop_prefix": str(self.rt_stop_prefix),
            "secondary_environment_file": str(self.secondary_environment_file),
            "salmon_prefix": str(self.salmon_prefix),
            "salmon_environment_file": str(self.salmon_environment_file),
            "offline": self.offline,
            "environments": [
                {
                    "name": operation.name,
                    "prefix": str(operation.prefix),
                    "environment_file": str(operation.environment_file),
                    "command": list(operation.command),
                }
                for operation in self.operations
            ],
            "steps": [
                {
                    "name": operation.name,
                    "prefix": str(operation.prefix),
                    "command": list(operation.command),
                }
                for operation in self.operations
                if operation.command
            ],
        }


def _solver(value: Solver | None) -> Solver:
    if value is not None:
        if shutil.which(value) is None:
            raise DependencyError(f"Requested bootstrap solver is not executable: {value}")
        return value
    for candidate in ("micromamba", "mamba", "conda"):
        if shutil.which(candidate) is not None:
            return candidate
    raise DependencyError(
        "No conda-compatible bootstrap solver was found. Install micromamba, mamba or "
        "conda, then rerun `glycornascout bootstrap --execute`."
    )


def _command(
    solver: Solver,
    prefix: Path,
    environment_file: Path,
    *,
    offline: bool,
) -> tuple[str, ...]:
    action = "update" if (prefix / "conda-meta").is_dir() else "create"
    offline_argument = ("--offline",) if offline else ()
    if _is_explicit_environment(environment_file):
        operation = "install" if action == "update" else "create"
        return (
            solver,
            operation,
            "--yes",
            *offline_argument,
            "--prefix",
            str(prefix),
            "--file",
            str(environment_file),
        )
    if solver == "micromamba":
        return (
            solver,
            action,
            "--yes",
            *offline_argument,
            "--prefix",
            str(prefix),
            "--file",
            str(environment_file),
        )
    return (
        solver,
        "env",
        action,
        "--yes",
        *offline_argument,
        "--prefix",
        str(prefix),
        "--file",
        str(environment_file),
    )


def _resource_file(relative: str) -> Path:
    resource = files("glycornascout.resources").joinpath("bootstrap").joinpath(relative)
    try:
        candidate = Path(str(resource)).expanduser().resolve()
    except (OSError, RuntimeError, ValueError) as error:
        raise DependencyError(
            f"Could not locate the packaged bootstrap recipe: {relative}"
        ) from error
    if not candidate.is_file():
        raise DependencyError(f"The installed GlycoRNAScout wheel is missing bootstrap/{relative}")
    return candidate


def _is_explicit_environment(path: Path) -> bool:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as error:
        raise DependencyError(
            f"Could not inspect bootstrap environment file {path}: "
            f"{public_native_label(str(error))}"
        ) from None
    return any(line.strip() == "@EXPLICIT" for line in lines)


def _stage_environment_resource(relative: str, destination: Path) -> Path:
    resource = files("glycornascout.resources").joinpath("bootstrap").joinpath(relative)
    try:
        destination.write_bytes(resource.read_bytes())
    except (OSError, UnicodeError, ValueError) as error:
        raise DependencyError(
            f"Could not stage bootstrap environment recipe {relative}: "
            f"{public_native_label(str(error))}"
        ) from None
    return destination


def _environment_inventory(
    prefix: Path,
    *,
    environment_file: str | Path | None,
    working_directory: str | Path | None,
) -> dict[str, tuple[Path, Path]]:
    from glycornascout.native_tools import (
        native_tool_environment_prefix,
        native_tool_environments,
    )

    directory = (
        normalize_absolute_path(
            working_directory,
            error_type=DependencyError,
            context="bootstrap working directory",
        )
        if working_directory is not None
        else None
    )
    selected_environment: Path | None = None
    if environment_file is not None:
        selected_environment = normalize_absolute_path(
            environment_file,
            error_type=DependencyError,
            context="bootstrap environment file",
        )
        if not selected_environment.is_file():
            raise DependencyError(
                f"Bootstrap environment file does not exist: {selected_environment}"
            )
    inventory: dict[str, tuple[Path, Path]] = {}
    for name, record in native_tool_environments().items():
        recipe = str(record["recipe"])
        if name == "primary" and selected_environment is not None:
            selected_recipe = selected_environment
        elif name == "primary":
            selected_recipe = _resource_file(_PRIMARY_ENVIRONMENT_LOCK)
        elif directory is not None:
            selected_recipe = _stage_environment_resource(recipe, directory / recipe)
        else:
            selected_recipe = _resource_file(recipe)
        inventory[name] = (
            native_tool_environment_prefix(prefix, name),
            selected_recipe,
        )
    if "primary" not in inventory:
        raise DependencyError("Native-tool manifest does not declare a primary environment")
    return inventory


def _reusable_offline(inventory: dict[str, tuple[Path, Path]]) -> bool:
    return all((prefix / "conda-meta").is_dir() for prefix, _recipe in inventory.values())


def _operation_commands(
    inventory: dict[str, tuple[Path, Path]],
    *,
    solver: Solver | None,
    offline: bool,
) -> tuple[BootstrapEnvironmentOperation, ...]:
    return tuple(
        BootstrapEnvironmentOperation(
            name=name,
            prefix=prefix,
            environment_file=recipe,
            command=(() if solver is None else _command(solver, prefix, recipe, offline=offline)),
        )
        for name, (prefix, recipe) in inventory.items()
    )


def plan_bootstrap(
    prefix: str | Path,
    *,
    solver: Solver | None = None,
    environment_file: str | Path | None = None,
    working_directory: str | Path | None = None,
    offline: bool = False,
) -> BootstrapPlan:
    """Resolve the external-tool bootstrap command without changing the filesystem."""
    selected_prefix = normalize_absolute_path(
        prefix,
        error_type=DependencyError,
        context="bootstrap prefix",
    )
    inventory = _environment_inventory(
        selected_prefix,
        environment_file=environment_file,
        working_directory=working_directory,
    )
    can_reuse = offline and _reusable_offline(inventory)
    selected_solver = None if can_reuse else _solver(solver)
    operations = _operation_commands(
        inventory,
        solver=selected_solver,
        offline=offline,
    )
    primary = operations[0]
    if can_reuse:
        action: Literal["create", "update", "reuse"] = "reuse"
    elif (primary.prefix / "conda-meta").is_dir():
        action = "update"
    else:
        action = "create"
    return BootstrapPlan(
        solver=selected_solver,
        prefix=selected_prefix,
        action=action,
        environment_file=primary.environment_file,
        operations=operations,
        offline=offline,
    )


def write_bootstrap_script(plan: BootstrapPlan, path: str | Path) -> Path:
    """Write a shell entry point that preserves the core bootstrap lifecycle."""
    destination = Path(path)
    bootstrap_command = [
        "glycornascout",
        "bootstrap",
        "--prefix",
        str(plan.prefix),
        "--environment-file",
        str(plan.environment_file),
        "--execute",
        "--json",
    ]
    if plan.solver is not None:
        bootstrap_command.extend(("--solver", plan.solver))
    if plan.offline:
        bootstrap_command.append("--offline")
    command = " ".join(_shell_quote(value) for value in bootstrap_command)
    text = (
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        f"export GLYCORNASCOUT_TOOL_PREFIX={_shell_quote(str(plan.prefix))}\n"
        f"{command}\n"
        "glycornascout doctor\n"
    )
    return write_text_atomic(
        destination,
        text,
        error_type=DependencyError,
        context="bootstrap script",
    )


def execute_bootstrap(plan: BootstrapPlan) -> subprocess.CompletedProcess[str]:
    """Execute bootstrap commands and atomically publish a persistent receipt."""
    ensure_supported_platform()
    receipt_path = bootstrap_receipt_path(plan.prefix)
    with OutputDirectoryLock(
        receipt_path.parent / _BOOTSTRAP_LOCK,
        error_type=DependencyError,
        context="GlycoRNAScout bootstrap prefix",
    ):
        started_at = _utc_now()
        receipt = _base_receipt(plan, started_at=started_at, status="in_progress")
        _write_bootstrap_receipt(receipt_path, receipt)
        environment = os.environ.copy()
        environment["GLYCORNASCOUT_TOOL_PREFIX"] = str(plan.prefix)
        prefixes = tuple(dict.fromkeys(operation.prefix for operation in plan.operations))
        environment["PATH"] = os.pathsep.join(
            (
                *(str(prefix / "bin") for prefix in prefixes),
                environment.get("PATH", ""),
            )
        )
        commands = tuple(
            command for command in (plan.command, *plan.additional_commands) if command
        )
        stdout: list[str] = []
        stderr: list[str] = []
        try:
            from glycornascout.native_tools import migrate_legacy_package_tool_cache

            migrate_legacy_package_tool_cache(plan.prefix)
            if not commands:
                stdout.append(f"Reused verified bootstrap prefix: {plan.prefix}")
            for command in commands:
                completed = subprocess.run(
                    command,
                    check=True,
                    text=True,
                    capture_output=True,
                    env=environment,
                )
                if completed.stdout:
                    stdout.append(completed.stdout.rstrip())
                if completed.stderr:
                    stderr.append(completed.stderr.rstrip())
            _write_mirdeep2_sentinel(plan.prefix, completed_at=_utc_now())
            tools, manifest_sha = _verify_bootstrap_tools(plan.prefix)
        except (OSError, subprocess.CalledProcessError, DependencyError) as error:
            detail = getattr(error, "stderr", None) or str(error)
            failed = {
                **receipt,
                "status": "failed",
                "completed_at": _utc_now(),
                "error": public_native_label(str(detail)),
                "stdout": "\n".join(stdout),
                "stderr": "\n".join(stderr),
            }
            _write_bootstrap_receipt(receipt_path, failed)
            raise DependencyError(
                f"Native bootstrap failed: {public_native_label(str(detail))}"
            ) from None
        succeeded = {
            **receipt,
            "status": "succeeded",
            "completed_at": _utc_now(),
            "native_tool_manifest_sha256": manifest_sha,
            "tools": tools,
            "stdout": "\n".join(stdout),
            "stderr": "\n".join(stderr),
        }
        _write_bootstrap_receipt(receipt_path, succeeded)
        return subprocess.CompletedProcess(
            args=[" ".join(_shell_quote(part) for part in command) for command in commands],
            returncode=0,
            stdout="\n".join(stdout) + ("\n" if stdout else ""),
            stderr="\n".join(stderr) + ("\n" if stderr else ""),
        )


def bootstrap_receipt_path(prefix: str | Path) -> Path:
    """Return the canonical receipt location for one bootstrap prefix."""
    selected_prefix = normalize_absolute_path(
        prefix,
        error_type=DependencyError,
        context="bootstrap prefix",
    )
    # Conda owns the prefix root. Keeping lifecycle metadata beside it avoids
    # making a clean create look like a non-Conda directory to libmamba.
    state_directory = tool_lifecycle_directory(selected_prefix)
    return state_directory / _BOOTSTRAP_RECEIPT


def read_bootstrap_receipt(prefix: str | Path) -> dict[str, Any]:
    """Read and structurally validate one bootstrap receipt."""
    path = bootstrap_receipt_path(prefix)
    legacy_path = (
        normalize_absolute_path(
            prefix,
            error_type=DependencyError,
            context="bootstrap prefix",
        )
        / _BOOTSTRAP_RECEIPT
    )
    if not path.is_file() and legacy_path.is_file():
        path = legacy_path
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise DependencyError(
            f"Bootstrap receipt is missing: {path}. Run `glycornascout bootstrap --execute`."
        ) from None
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise DependencyError(
            f"Bootstrap receipt cannot be read: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict):
        raise DependencyError("Bootstrap receipt must be a JSON object")
    if payload.get("schema_version") != _BOOTSTRAP_RECEIPT_SCHEMA:
        raise DependencyError("Bootstrap receipt has an unsupported schema")
    if payload.get("prefix") != str(
        normalize_absolute_path(
            prefix,
            error_type=DependencyError,
            context="bootstrap prefix",
        )
    ):
        raise DependencyError("Bootstrap receipt prefix does not match its install prefix")
    return payload


def validate_bootstrap_receipt(prefix: str | Path) -> dict[str, Any]:
    """Validate a successful receipt and the files it still claims to protect."""
    selected_prefix = Path(prefix).expanduser().resolve()
    receipt = read_bootstrap_receipt(selected_prefix)
    if receipt.get("status") != "succeeded":
        detail = receipt.get("error") or receipt.get("status") or "unknown state"
        raise DependencyError(
            f"Bootstrap receipt is not successful: {public_native_label(str(detail))}"
        )
    environments = receipt.get("environments")
    if not isinstance(environments, dict):
        raise DependencyError("Bootstrap receipt has no environment inventory")
    for name, raw_record in environments.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DependencyError("Bootstrap receipt environment inventory is malformed")
        value = raw_record.get("prefix")
        if not isinstance(value, str) or not (Path(value) / "conda-meta").is_dir():
            raise DependencyError(f"Bootstrap environment is incomplete: {name}")
    recipes = receipt.get("environment_recipes")
    if not isinstance(recipes, dict) or not recipes:
        raise DependencyError("Bootstrap receipt has no environment recipe inventory")
    for name, raw_record in recipes.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DependencyError("Bootstrap receipt recipe inventory is malformed")
        path_value = raw_record.get("path")
        checksum = raw_record.get("sha256")
        if not isinstance(path_value, str) or not isinstance(checksum, str):
            raise DependencyError(f"Bootstrap recipe receipt is incomplete: {name}")
        path = Path(path_value)
        if not path.is_file() or _sha256_file(path) != checksum:
            raise DependencyError(f"Bootstrap environment recipe changed: {name}")
    from glycornascout.native_tools import (
        native_tool_environment_prefix,
        native_tool_environments,
        native_tool_manifest,
    )

    _manifest, manifest_sha = native_tool_manifest()
    if receipt.get("native_tool_manifest_sha256") != manifest_sha:
        raise DependencyError("Bootstrap receipt was created for a different native-tool manifest")
    expected_environments = {
        name: native_tool_environment_prefix(selected_prefix, name)
        for name in native_tool_environments()
    }
    if set(environments) != set(expected_environments):
        raise DependencyError("Bootstrap receipt environment inventory differs from the manifest")
    for name, expected_prefix in expected_environments.items():
        record = environments[name]
        if Path(str(record.get("prefix"))).resolve() != expected_prefix.resolve():
            raise DependencyError(f"Bootstrap environment prefix differs from the manifest: {name}")
    tools = receipt.get("tools")
    if not isinstance(tools, dict) or not tools:
        raise DependencyError("Bootstrap receipt has no verified native tools")
    for name, raw_record in tools.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DependencyError("Bootstrap tool receipt is malformed")
        path_value = raw_record.get("path")
        checksum = raw_record.get("sha256")
        if not isinstance(path_value, str) or not isinstance(checksum, str):
            raise DependencyError(f"Bootstrap tool receipt is incomplete: {name}")
        path = Path(path_value)
        if path.is_symlink() or not path.is_file() or not os.access(path, os.X_OK):
            raise DependencyError(f"Bootstrap native tool is missing: {name}")
        if _sha256_file(path) != checksum:
            raise DependencyError(f"Bootstrap native tool changed: {name}")
    sentinel = selected_prefix / _MIR_DEEP_SENTINEL
    try:
        sentinel_payload = json.loads(sentinel.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise DependencyError(
            f"miRDeep2 bootstrap sentinel is missing or invalid: {public_native_label(str(error))}"
        ) from None
    if (
        not isinstance(sentinel_payload, dict)
        or sentinel_payload.get("schema") != _MIR_DEEP_SENTINEL_SCHEMA
        or sentinel_payload.get("tool") != "mirdeep2"
    ):
        raise DependencyError("miRDeep2 bootstrap sentinel has an invalid identity")
    return receipt


def _base_receipt(
    plan: BootstrapPlan,
    *,
    started_at: str,
    status: Literal["in_progress", "failed", "succeeded"],
) -> dict[str, Any]:
    commands = [
        {
            "name": operation.name,
            "prefix": str(operation.prefix),
            "command": list(operation.command),
        }
        for operation in plan.operations
        if operation.command
    ]
    return {
        "schema_version": _BOOTSTRAP_RECEIPT_SCHEMA,
        "status": status,
        "started_at": started_at,
        "completed_at": None,
        "prefix": str(plan.prefix),
        "solver": plan.solver,
        "action": plan.action,
        "offline": plan.offline,
        "commands": commands,
        "environment_recipes": {
            operation.name: _recipe_record(operation.environment_file)
            for operation in plan.operations
        },
        "environments": {
            operation.name: {"prefix": str(operation.prefix)} for operation in plan.operations
        },
    }


def _recipe_record(path: Path) -> dict[str, str]:
    return {"path": str(path), "sha256": _sha256_file(path)}


def _sha256_file(path: Path) -> str:
    try:
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
            return digest.hexdigest()
    except OSError as error:
        raise DependencyError(
            f"Cannot read bootstrap file {path}: {public_native_label(str(error))}"
        ) from None


def _verify_bootstrap_tools(prefix: Path) -> tuple[dict[str, dict[str, object]], str]:
    from glycornascout.native_tools import native_tool_manifest, resolve_native_tool
    from glycornascout.runtime import RuntimePaths

    manifest, manifest_sha = native_tool_manifest()
    external_tools = manifest["external_tools"]
    if not isinstance(external_tools, dict):
        raise DependencyError("Native-tool manifest has no bootstrap tool inventory")
    runtime = RuntimePaths(
        project_root=prefix,
        pipeline_root=prefix,
        webserver_root=prefix,
        unified_root=prefix,
        registry_directory=None,
        python_executable=Path(sys.executable),
        environment_prefix=prefix,
        source="bootstrap-validation",
        tool_prefix=prefix,
    )
    records = {
        name: resolve_native_tool(runtime, name).as_dict()
        for name in external_tools
        if isinstance(name, str)
    }
    if set(records) != set(external_tools):
        raise DependencyError("Native-tool manifest contains an invalid bootstrap tool name")
    return records, manifest_sha


def _write_mirdeep2_sentinel(prefix: Path, *, completed_at: str) -> None:
    executable = prefix / "bin/quantifier.pl"
    if not executable.is_file():
        return
    payload = {
        "schema": _MIR_DEEP_SENTINEL_SCHEMA,
        "tool": "mirdeep2",
        "version": "2.0.1.3",
        "completed_at": completed_at,
    }
    write_text_atomic(
        prefix / _MIR_DEEP_SENTINEL,
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        error_type=DependencyError,
        context="miRDeep2 bootstrap sentinel",
    )


def _write_bootstrap_receipt(path: Path, payload: dict[str, Any]) -> None:
    write_text_atomic(
        path,
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        error_type=DependencyError,
        context="bootstrap receipt",
    )


def _utc_now() -> str:
    return datetime.now(UTC).isoformat()


def _shell_quote(value: str) -> str:
    return "'" + value.replace("'", "'\"'\"'") + "'"


@contextmanager
def packaged_environment_file() -> Iterator[Path]:
    """Expose the editable environment template to external installers."""
    resource = files("glycornascout.resources").joinpath("bootstrap/environment.yml")
    with as_file(resource) as path:
        yield path
