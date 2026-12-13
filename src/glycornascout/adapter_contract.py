# Purpose: Validate and install package-owned native workflow adapter overlays
# Created: 2026-12-10
# Creator: Quasimodo
# Last modified: 2026-12-10
"""Declarative compatibility boundary for externally maintained native templates."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from pathlib import Path, PurePosixPath
from typing import Any

from glycornascout.errors import TemplateCompatibilityError

_CONTRACT_RESOURCE = "adapter-contract.json"
_SAFE_NAME = frozenset("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")


@dataclass(frozen=True)
class AdapterResource:
    """One package-owned file installed into a verified native template."""

    source: str
    target: str
    sha256: str
    template_sha256: str | None


@dataclass(frozen=True)
class AdapterSpec:
    """Versioned adapter contract for one native workflow engine key."""

    engine_key: str
    public_id: str
    display_name: str
    template_revision: str
    template_provenance_sha256: str
    replicate_mode: str
    defaults: dict[str, int | float]
    resources: tuple[AdapterResource, ...]


@dataclass(frozen=True)
class AdapterRegistry:
    """Validated package adapter registry."""

    schema_version: int
    contract_version: str
    common_resources: tuple[AdapterResource, ...]
    workflows: dict[str, AdapterSpec]


def _resource_root() -> Any:
    return files("glycornascout").joinpath("resources")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _safe_relative(value: object, *, field: str) -> str:
    if not isinstance(value, str) or not value or "\\" in value:
        raise TemplateCompatibilityError(f"Adapter {field} must be a POSIX relative path")
    path = PurePosixPath(value)
    if path.is_absolute() or any(part in {"", ".", ".."} for part in path.parts):
        raise TemplateCompatibilityError(f"Adapter {field} is not task-safe: {value!r}")
    if any(character not in _SAFE_NAME for character in path.name):
        raise TemplateCompatibilityError(f"Adapter {field} contains unsafe characters: {value!r}")
    return path.as_posix()


def _digest(value: object, *, field: str, optional: bool = False) -> str | None:
    if value is None and optional:
        return None
    if (
        not isinstance(value, str)
        or len(value) != 64
        or any(character not in "0123456789abcdef" for character in value)
    ):
        raise TemplateCompatibilityError(f"Adapter {field} must be a lowercase SHA-256 digest")
    return value


def _identity_text(value: object, *, engine_key: str) -> str:
    if not isinstance(value, str) or not value:
        raise TemplateCompatibilityError(f"Adapter identity fields are incomplete: {engine_key}")
    return value


@lru_cache(maxsize=1)
def _public_workflows() -> dict[str, dict[str, Any]]:
    """Load the public workflow defaults used to validate the adapter contract."""
    try:
        text = _resource_root().joinpath("workflow-contract.json").read_text(encoding="utf-8")
        payload = json.loads(text)
        workflows = payload.get("workflows")
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise TemplateCompatibilityError(
            f"Cannot read the public workflow contract: {error}"
        ) from None
    if not isinstance(workflows, dict):
        raise TemplateCompatibilityError("Public workflow contract is missing workflows")
    return workflows


def _resource(value: object, *, source_root: str) -> AdapterResource:
    if not isinstance(value, dict):
        raise TemplateCompatibilityError("Adapter resource entries must be JSON objects")
    relative = _safe_relative(value.get("source"), field="resource source")
    source = f"{source_root}/{relative}"
    return AdapterResource(
        source=source,
        target=_safe_relative(value.get("target"), field="resource target"),
        sha256=str(_digest(value.get("sha256"), field="resource sha256")),
        template_sha256=_digest(
            value.get("template_sha256"),
            field="resource template_sha256",
            optional=True,
        ),
    )


def _defaults(value: object) -> dict[str, int | float]:
    if not isinstance(value, dict):
        raise TemplateCompatibilityError("Adapter parameter defaults must be an object")
    result: dict[str, int | float] = {}
    for name, item in value.items():
        if not isinstance(name, str) or not name:
            raise TemplateCompatibilityError("Adapter parameter names must be nonempty strings")
        if type(item) not in {int, float}:
            raise TemplateCompatibilityError(f"Adapter default for {name} must be numeric")
        if not math.isfinite(float(item)):
            raise TemplateCompatibilityError(f"Adapter default for {name} must be finite")
        result[name] = item
    return result


def _load_registry(payload: object) -> AdapterRegistry:
    if not isinstance(payload, dict):
        raise TemplateCompatibilityError("Adapter contract must be a JSON object")
    if payload.get("schema_version") != 1:
        raise TemplateCompatibilityError("Adapter contract schema_version must be 1")
    contract_version = payload.get("contract_version")
    if not isinstance(contract_version, str) or not contract_version:
        raise TemplateCompatibilityError("Adapter contract_version is missing")
    common_payload = payload.get("common_resources", [])
    if not isinstance(common_payload, list):
        raise TemplateCompatibilityError("Adapter common_resources must be a list")
    common = tuple(_resource(item, source_root="adapters/common") for item in common_payload)
    workflows_payload = payload.get("workflows")
    if not isinstance(workflows_payload, dict) or len(workflows_payload) != 12:
        raise TemplateCompatibilityError("Adapter contract must declare exactly 12 workflows")
    workflows: dict[str, AdapterSpec] = {}
    public_ids: set[str] = set()
    for engine_key, value in workflows_payload.items():
        if not isinstance(engine_key, str) or not isinstance(value, dict):
            raise TemplateCompatibilityError("Adapter workflow entries must be named objects")
        public_id = _identity_text(value.get("public_id"), engine_key=engine_key)
        display_name = _identity_text(value.get("display_name"), engine_key=engine_key)
        revision = _identity_text(value.get("template_revision"), engine_key=engine_key)
        replicate_mode = _identity_text(value.get("replicate_mode"), engine_key=engine_key)
        if public_id in public_ids:
            raise TemplateCompatibilityError(f"Duplicate adapter public_id: {public_id}")
        public_ids.add(public_id)
        resources_payload = value.get("resources")
        if not isinstance(resources_payload, list):
            raise TemplateCompatibilityError(f"Adapter resources must be a list: {engine_key}")
        resources = tuple(
            _resource(item, source_root=f"adapters/{engine_key}") for item in resources_payload
        )
        defaults = _defaults(value.get("defaults"))
        public = _public_workflows().get(public_id)
        if not isinstance(public, dict):
            raise TemplateCompatibilityError(
                f"Adapter public workflow is not registered: {public_id}"
            )
        expected_defaults = {
            name: parameter["default"] for name, parameter in public.get("parameters", {}).items()
        }
        if defaults != expected_defaults:
            raise TemplateCompatibilityError(
                f"Adapter defaults differ from the public workflow contract: {engine_key}"
            )
        if display_name != public.get("name"):
            raise TemplateCompatibilityError(
                f"Adapter display name differs from the public workflow contract: {engine_key}"
            )
        destinations = [item.target for item in (*common, *resources)]
        if len(destinations) != len(set(destinations)):
            raise TemplateCompatibilityError(f"Duplicate adapter destination: {engine_key}")
        workflows[engine_key] = AdapterSpec(
            engine_key=engine_key,
            public_id=public_id,
            display_name=display_name,
            template_revision=revision,
            template_provenance_sha256=str(
                _digest(
                    value.get("template_provenance_sha256"),
                    field="template_provenance_sha256",
                )
            ),
            replicate_mode=replicate_mode,
            defaults=defaults,
            resources=resources,
        )
    return AdapterRegistry(
        schema_version=1,
        contract_version=contract_version,
        common_resources=common,
        workflows=workflows,
    )


@lru_cache(maxsize=1)
def adapter_registry() -> AdapterRegistry:
    """Load the package contract once and reject malformed declarations."""
    try:
        text = _resource_root().joinpath(_CONTRACT_RESOURCE).read_text(encoding="utf-8")
        payload = json.loads(text)
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise TemplateCompatibilityError(f"Cannot read the adapter contract: {error}") from None
    return _load_registry(payload)


def adapter_spec(engine_key: str) -> AdapterSpec:
    """Return the adapter declaration for one native engine key."""
    try:
        return adapter_registry().workflows[engine_key]
    except KeyError:
        raise TemplateCompatibilityError(
            f"No package adapter is registered for {engine_key}"
        ) from None


def adapter_spec_for_public_id(public_id: str) -> AdapterSpec:
    """Return the adapter declaration for one public workflow ID."""
    for spec in adapter_registry().workflows.values():
        if spec.public_id == public_id:
            return spec
    raise TemplateCompatibilityError(f"No package adapter is registered for {public_id}")


def adapter_parameters(engine_key: str, submitted: dict[str, Any]) -> dict[str, int | float]:
    """Merge submitted public parameters with package-owned native defaults."""
    spec = adapter_spec(engine_key)
    values = dict(spec.defaults)
    unknown = set(submitted) - set(values)
    if unknown:
        raise TemplateCompatibilityError(
            f"Unknown adapter parameters for {engine_key}: {', '.join(sorted(unknown))}"
        )
    for name, value in submitted.items():
        if type(value) not in {int, float}:
            raise TemplateCompatibilityError(
                f"Adapter parameter {name} must be numeric for {engine_key}"
            )
        if not math.isfinite(float(value)):
            raise TemplateCompatibilityError(
                f"Adapter parameter {name} must be finite for {engine_key}"
            )
        values[name] = value
    return values


def _task_path(snapshot: Path, relative: str) -> Path:
    target = snapshot / relative
    if snapshot.is_symlink() or target.is_symlink():
        raise TemplateCompatibilityError(f"Adapter destination must be task-local: {relative}")
    resolved_parent = target.parent.resolve()
    if not resolved_parent.is_relative_to(snapshot.resolve()):
        raise TemplateCompatibilityError(f"Adapter destination leaves the sealed task: {relative}")
    return target


def _prepare_resource(
    package_root: Path,
    snapshot: Path,
    resource: AdapterResource,
) -> tuple[Path, bytes, bytes | None, str | None]:
    """Validate one resource without changing the sealed task."""
    target = _task_path(snapshot, resource.target)
    before_hash = None
    original = None
    if target.exists():
        original = target.read_bytes()
        before_hash = _sha256_bytes(original)
        if resource.template_sha256 is not None and before_hash != resource.template_sha256:
            raise TemplateCompatibilityError(
                f"Native template file differs from its adapter contract: {resource.target}"
            )
    elif resource.template_sha256 is not None:
        raise TemplateCompatibilityError(f"Native template file is missing: {resource.target}")
    source = package_root.joinpath(*resource.source.split("/"))
    try:
        data = source.read_bytes()
    except OSError as error:
        raise TemplateCompatibilityError(
            f"Package adapter resource is missing: {resource.source}: {error}"
        ) from None
    after = _sha256_bytes(data)
    if after != resource.sha256:
        raise TemplateCompatibilityError(
            f"Package adapter resource failed validation: {resource.source}"
        )
    return target, data, original, before_hash


def _install_resource(
    package_root: Path,
    snapshot: Path,
    resource: AdapterResource,
) -> tuple[str | None, str]:
    """Replace one verified template file and return its before/after digests."""
    target, data, _original, before_hash = _prepare_resource(
        package_root,
        snapshot,
        resource,
    )
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    return before_hash, _sha256_bytes(data)


def install_adapter_resources(
    task_root: Path,
    cfg: dict[str, Any],
    *,
    engine_key: str,
    submitted_parameters: dict[str, Any],
) -> dict[str, int | float]:
    """Validate the sealed template, then install complete package-owned files."""
    spec = adapter_spec(engine_key)
    provenance = cfg.get("web_provenance")
    if not isinstance(provenance, dict):
        raise TemplateCompatibilityError(f"Native task provenance is missing: {engine_key}")
    template = provenance.get("template")
    if not isinstance(template, dict):
        raise TemplateCompatibilityError(f"Native template receipt is missing: {engine_key}")
    if (
        template.get("revision") != spec.template_revision
        or template.get("provenance_sha256") != spec.template_provenance_sha256
    ):
        raise TemplateCompatibilityError(
            f"Native template differs from the registered adapter version: {engine_key}"
        )
    snapshot = task_root / "native-template"
    if not snapshot.is_dir() or snapshot.is_symlink():
        raise TemplateCompatibilityError(f"Native template directory is missing: {engine_key}")
    # Validate submitted values before touching the sealed template.
    values = adapter_parameters(engine_key, submitted_parameters)
    payload_hashes = provenance.setdefault("task_payload_sha256", {})
    changes = provenance.setdefault("task_changes", {})
    if not isinstance(payload_hashes, dict) or not isinstance(changes, dict):
        raise TemplateCompatibilityError(
            f"Native task provenance has invalid payload maps: {engine_key}"
        )
    resources = (*adapter_registry().common_resources, *spec.resources)
    package_root = _resource_root()
    prepared = [
        (resource, *_prepare_resource(package_root, snapshot, resource)) for resource in resources
    ]
    written: list[tuple[Path, bytes | None]] = []
    try:
        for resource, target, data, original, before_hash in prepared:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            written.append((target, original))
            after = _sha256_bytes(data)
            payload_hashes[resource.target] = after
            changes[resource.target] = {
                "before": before_hash,
                "after": after,
            }
    except OSError as error:
        for target, original in reversed(written):
            if original is None:
                target.unlink(missing_ok=True)
            else:
                target.write_bytes(original)
        raise TemplateCompatibilityError(
            f"Could not install the complete adapter package for {engine_key}: {error}"
        ) from None
    cfg["adapter_parameters"] = values
    cfg["adapter_contract"] = {
        "schema_version": adapter_registry().schema_version,
        "contract_version": adapter_registry().contract_version,
        "engine_key": engine_key,
        "public_id": spec.public_id,
        "replicate_mode": spec.replicate_mode,
    }
    return values
