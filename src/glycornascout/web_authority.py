"""Compare a versioned Web authority contract with the packaged snapshot."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from typing import Any

_SHA256 = re.compile(r"[0-9a-f]{64}")


@dataclass(frozen=True)
class WebAuthorityDifference:
    """One field-level discrepancy between Web authority and package contracts."""

    path: str
    web_value: object
    package_value: object

    def message(self) -> str:
        """Return an actionable review message."""
        return (
            f"{self.path}: Web authority={self.web_value!r}; "
            f"package snapshot={self.package_value!r}"
        )


@dataclass(frozen=True)
class PackageOnlyAdaptation:
    """A reviewed package-only change to one bundled native source file."""

    difference_id: str
    web_sha256: str
    package_sha256: str


def scientific_equivalence_digest(receipt: dict[str, Any]) -> str:
    """Return a stable digest over scientific evidence, excluding run-local metadata."""
    stable = dict(receipt)
    stable.pop("created_at", None)
    package = stable.get("package")
    if isinstance(package, dict):
        package_contract = dict(package)
        package_contract.pop("source_commit", None)
        package_contract.pop("wheel_filename", None)
        stable["package"] = package_contract
    cases = stable.get("cases")
    if cases is not None:
        if not isinstance(cases, list):
            raise ValueError("Equivalence receipt cases must be an array")
        normalized_cases: list[dict[str, Any]] = []
        for index, raw_case in enumerate(cases):
            if not isinstance(raw_case, dict):
                raise ValueError(f"Equivalence receipt cases[{index}] must be an object")
            case = dict(raw_case)
            case.pop("execution", None)
            normalized_cases.append(case)
        stable["cases"] = normalized_cases
    encoded = json.dumps(
        stable,
        ensure_ascii=True,
        separators=(",", ":"),
        sort_keys=True,
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _record(
    differences: list[WebAuthorityDifference],
    path: str,
    web_value: object,
    package_value: object,
) -> None:
    differences.append(WebAuthorityDifference(path, web_value, package_value))


def _mapping(
    value: object,
    *,
    path: str,
    differences: list[WebAuthorityDifference],
) -> dict[str, Any]:
    if isinstance(value, dict):
        return {str(key): item for key, item in value.items()}
    _record(differences, path, value, "object")
    return {}


def _items(
    value: object,
    *,
    path: str,
    differences: list[WebAuthorityDifference],
) -> list[Any]:
    if isinstance(value, list):
        return value
    _record(differences, path, value, "array")
    return []


def _compare_value(
    web_value: object,
    package_value: object,
    *,
    path: str,
    differences: list[WebAuthorityDifference],
) -> None:
    if isinstance(web_value, dict) and isinstance(package_value, dict):
        web = {str(key): item for key, item in web_value.items()}
        package = {str(key): item for key, item in package_value.items()}
        for key in sorted(set(web) | set(package)):
            child = f"{path}.{key}" if path else key
            if key not in web:
                _record(differences, child, "<missing>", package[key])
            elif key not in package:
                _record(differences, child, web[key], "<missing>")
            else:
                _compare_value(
                    web[key],
                    package[key],
                    path=child,
                    differences=differences,
                )
        return
    if isinstance(web_value, list) and isinstance(package_value, list):
        if len(web_value) != len(package_value):
            _record(differences, f"{path}.length", len(web_value), len(package_value))
        for index, (web_item, package_item) in enumerate(
            zip(web_value, package_value, strict=False)
        ):
            _compare_value(
                web_item,
                package_item,
                path=f"{path}[{index}]",
                differences=differences,
            )
        return
    if web_value != package_value:
        _record(differences, path, web_value, package_value)


def _snapshot_workflows(
    snapshot: dict[str, Any],
    differences: list[WebAuthorityDifference],
) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for index, item in enumerate(
        _items(snapshot.get("workflows"), path="workflows", differences=differences)
    ):
        record = _mapping(
            item,
            path=f"workflows[{index}]",
            differences=differences,
        )
        public_id = record.get("public_id")
        if not isinstance(public_id, str) or not public_id:
            _record(
                differences,
                f"workflows[{index}].public_id",
                public_id,
                "<non-empty string>",
            )
            continue
        if public_id in result:
            _record(
                differences,
                f"workflows.{public_id}",
                "duplicate workflow",
                public_id,
            )
            continue
        result[public_id] = record
    return result


def _source_map(
    record: dict[str, Any],
    *,
    path: str,
    differences: list[WebAuthorityDifference],
) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for index, item in enumerate(_items(record.get("sources"), path=path, differences=differences)):
        source = _mapping(item, path=f"{path}[{index}]", differences=differences)
        source_id = source.get("source_id")
        if not isinstance(source_id, str) or not source_id:
            _record(
                differences,
                f"{path}[{index}].source_id",
                source_id,
                "<non-empty string>",
            )
            continue
        if source_id in result:
            _record(
                differences,
                f"{path}.{source_id}",
                "duplicate source",
                source_id,
            )
            continue
        result[source_id] = source
    return result


def _compare_sources(
    web_reference: dict[str, Any],
    package_plan: dict[str, Any],
    *,
    public_id: str,
    species: str,
    differences: list[WebAuthorityDifference],
) -> None:
    source_path = f"workflows.{public_id}.reference_matrix.{species}.sources"
    web_sources = _source_map(
        web_reference,
        path=source_path,
        differences=differences,
    )
    package_sources = _source_map(
        package_plan,
        path=source_path,
        differences=differences,
    )
    expected_ids = set(web_sources)
    actual_ids = set(package_sources)
    # The adapter is materialized through the package-owned overlay contract.
    expected_ids.discard("adapter")
    actual_ids.discard("adapter")
    for source_id in sorted(expected_ids - actual_ids):
        _record(
            differences,
            f"{source_path}.{source_id}",
            web_sources[source_id],
            "<missing>",
        )
    for source_id in sorted(actual_ids - expected_ids):
        _record(
            differences,
            f"{source_path}.{source_id}",
            "<missing>",
            package_sources[source_id],
        )
    fields = (
        "role",
        "format",
        "provider",
        "database",
        "release",
        "assembly",
        "accession",
        "snapshot",
        "checksum_status",
    )
    for source_id in sorted(expected_ids & actual_ids):
        for field in fields:
            _compare_value(
                web_sources[source_id].get(field, ""),
                package_sources[source_id].get(field, ""),
                path=f"{source_path}.{source_id}.{field}",
                differences=differences,
            )
        if source_id == "rfam-family-fastas":
            for field in ("member_source_count", "member_source_ids_sha256"):
                _compare_value(
                    web_sources[source_id].get(field),
                    package_sources[source_id].get(field),
                    path=f"{source_path}.{source_id}.{field}",
                    differences=differences,
                )


def _compare_references(
    web_workflow: dict[str, Any],
    package_workflow: dict[str, Any],
    *,
    public_id: str,
    differences: list[WebAuthorityDifference],
) -> None:
    web_references = _mapping(
        web_workflow.get("reference_matrix"),
        path=f"workflows.{public_id}.reference_matrix",
        differences=differences,
    )
    package_plans = _mapping(
        package_workflow.get("source_plans"),
        path=f"workflows.{public_id}.source_plans",
        differences=differences,
    )
    for species in sorted(set(web_references) | set(package_plans)):
        path = f"workflows.{public_id}.reference_matrix.{species}"
        if species not in web_references:
            _record(differences, path, "<missing>", package_plans[species])
            continue
        if species not in package_plans:
            _record(differences, path, web_references[species], "<missing>")
            continue
        web_reference = _mapping(
            web_references[species],
            path=path,
            differences=differences,
        )
        package_plan = _mapping(
            package_plans[species],
            path=path,
            differences=differences,
        )
        for field in ("assembly", "assembly_accession", "reference_snapshot"):
            _compare_value(
                web_reference.get(field, ""),
                package_plan.get(field, ""),
                path=f"{path}.{field}",
                differences=differences,
            )
        _compare_sources(
            web_reference,
            package_plan,
            public_id=public_id,
            species=species,
            differences=differences,
        )


def _compare_native_sources(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
    *,
    package_only_adaptations: dict[str, PackageOnlyAdaptation],
    differences: list[WebAuthorityDifference],
) -> None:
    web_sources = _mapping(
        authority.get("native_sources"),
        path="native_sources",
        differences=differences,
    )
    package_sources = _mapping(
        snapshot.get("native_source_hashes"),
        path="native_source_hashes",
        differences=differences,
    )
    for relative in sorted(set(web_sources) | set(package_sources)):
        path = f"native_sources.{relative}"
        if relative not in web_sources:
            _record(differences, path, "<missing>", package_sources[relative])
            continue
        if relative not in package_sources:
            _record(differences, path, web_sources[relative], "<missing>")
            continue
        record = _mapping(
            web_sources[relative],
            path=path,
            differences=differences,
        )
        package_sha = package_sources[relative]
        adaptation = package_only_adaptations.get(relative)
        if adaptation is not None:
            _compare_value(
                record.get("web_sha256"),
                adaptation.web_sha256,
                path=f"{path}.web_sha256",
                differences=differences,
            )
            _compare_value(
                package_sha,
                adaptation.package_sha256,
                path=f"{path}.package_sha256",
                differences=differences,
            )
            declared_id = record.get("intentional_difference_id")
            if declared_id is not None:
                _compare_value(
                    declared_id,
                    adaptation.difference_id,
                    path=f"{path}.intentional_difference_id",
                    differences=differences,
                )
            continue
        _compare_value(
            record.get("package_sha256"),
            package_sha,
            path=f"{path}.package_sha256",
            differences=differences,
        )
        if record.get("intentional_difference_id") is None:
            _compare_value(
                record.get("web_sha256"),
                package_sha,
                path=f"{path}.web_sha256",
                differences=differences,
            )
    for relative in sorted(set(package_only_adaptations) - set(web_sources) - set(package_sources)):
        _record(
            differences,
            f"native_sources.{relative}",
            "<missing>",
            package_only_adaptations[relative].difference_id,
        )


def _difference_records(
    value: object,
    *,
    path: str,
    differences: list[WebAuthorityDifference],
) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for index, item in enumerate(_items(value, path=path, differences=differences)):
        record = _mapping(item, path=f"{path}[{index}]", differences=differences)
        difference_id = record.get("id")
        if not isinstance(difference_id, str) or not difference_id:
            _record(
                differences,
                f"{path}[{index}].id",
                difference_id,
                "<non-empty string>",
            )
            continue
        result[difference_id] = record
    return result


def _package_only_native_adaptations(
    snapshot: dict[str, Any],
    differences: list[WebAuthorityDifference],
) -> dict[str, PackageOnlyAdaptation]:
    records = _difference_records(
        snapshot.get("intentional_differences"),
        path="intentional_differences",
        differences=differences,
    )
    result: dict[str, PackageOnlyAdaptation] = {}
    for difference_id, record in records.items():
        if record.get("package_only") is not True:
            continue
        prefix = f"intentional_differences.{difference_id}"
        raw_paths = _items(
            record.get("paths"),
            path=f"{prefix}.paths",
            differences=differences,
        )
        paths = [item for item in raw_paths if isinstance(item, str) and item]
        if len(paths) != len(raw_paths) or not paths:
            _record(
                differences,
                f"{prefix}.paths",
                raw_paths,
                "<non-empty string array>",
            )
            continue
        if len(set(paths)) != len(paths):
            _record(differences, f"{prefix}.paths", paths, "unique paths")
            continue
        web_hashes = _mapping(
            record.get("web_sha256"),
            path=f"{prefix}.web_sha256",
            differences=differences,
        )
        package_hashes = _mapping(
            record.get("package_sha256"),
            path=f"{prefix}.package_sha256",
            differences=differences,
        )
        if set(web_hashes) != set(paths):
            _record(
                differences,
                f"{prefix}.web_sha256",
                sorted(web_hashes),
                sorted(paths),
            )
        if set(package_hashes) != set(paths):
            _record(
                differences,
                f"{prefix}.package_sha256",
                sorted(package_hashes),
                sorted(paths),
            )
        for relative in paths:
            web_sha = web_hashes.get(relative)
            package_sha = package_hashes.get(relative)
            if not isinstance(web_sha, str) or _SHA256.fullmatch(web_sha) is None:
                _record(
                    differences,
                    f"{prefix}.web_sha256.{relative}",
                    web_sha,
                    "<64-character lowercase SHA-256>",
                )
                continue
            if not isinstance(package_sha, str) or _SHA256.fullmatch(package_sha) is None:
                _record(
                    differences,
                    f"{prefix}.package_sha256.{relative}",
                    package_sha,
                    "<64-character lowercase SHA-256>",
                )
                continue
            if relative in result:
                _record(
                    differences,
                    f"{prefix}.paths.{relative}",
                    result[relative].difference_id,
                    difference_id,
                )
                continue
            result[relative] = PackageOnlyAdaptation(
                difference_id=difference_id,
                web_sha256=web_sha,
                package_sha256=package_sha,
            )
    return result


def _compare_intentional_differences(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
    differences: list[WebAuthorityDifference],
) -> None:
    web = _difference_records(
        authority.get("intentional_differences"),
        path="intentional_differences",
        differences=differences,
    )
    package = _difference_records(
        snapshot.get("intentional_differences"),
        path="intentional_differences",
        differences=differences,
    )
    for difference_id in sorted(set(web) - set(package)):
        _record(
            differences,
            f"intentional_differences.{difference_id}",
            web[difference_id],
            "<missing>",
        )
    for difference_id in sorted(set(package) - set(web)):
        if package[difference_id].get("package_only") is not True:
            _record(
                differences,
                f"intentional_differences.{difference_id}",
                "<missing>",
                package[difference_id],
            )
    for difference_id in sorted(set(web) & set(package)):
        for field in ("scope", "reason"):
            _compare_value(
                web[difference_id].get(field),
                package[difference_id].get(field),
                path=f"intentional_differences.{difference_id}.{field}",
                differences=differences,
            )


def compare_web_authority(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
) -> list[WebAuthorityDifference]:
    """Return every field-level difference from the reviewed Web contract."""
    differences: list[WebAuthorityDifference] = []
    _compare_value(
        authority.get("schema_version"),
        snapshot.get("schema_version"),
        path="schema_version",
        differences=differences,
    )
    package_only_adaptations = _package_only_native_adaptations(snapshot, differences)
    web_workflows = _mapping(
        authority.get("workflows"),
        path="workflows",
        differences=differences,
    )
    package_workflows = _snapshot_workflows(snapshot, differences)
    package_parameters = _mapping(
        snapshot.get("parameter_contracts"),
        path="parameter_contracts",
        differences=differences,
    )
    for public_id in sorted(set(web_workflows) | set(package_workflows)):
        path = f"workflows.{public_id}"
        if public_id not in web_workflows:
            _record(differences, path, "<missing>", package_workflows[public_id])
            continue
        if public_id not in package_workflows:
            _record(differences, path, web_workflows[public_id], "<missing>")
            continue
        web_workflow = _mapping(
            web_workflows[public_id],
            path=path,
            differences=differences,
        )
        package_workflow = package_workflows[public_id]
        for field in ("pipeline_id", "route"):
            _compare_value(
                web_workflow.get(field),
                package_workflow.get(field),
                path=f"{path}.{field}",
                differences=differences,
            )
        parameter_contract = _mapping(
            package_parameters.get(public_id, {}),
            path=f"parameter_contracts.{public_id}",
            differences=differences,
        )
        web_parameters = _mapping(
            web_workflow.get("parameters", {}),
            path=f"{path}.parameters",
            differences=differences,
        )
        package_parameter_specs = _mapping(
            parameter_contract.get("parameters", {}),
            path=f"parameter_contracts.{public_id}.parameters",
            differences=differences,
        )
        for parameter in sorted(set(web_parameters) | set(package_parameter_specs)):
            parameter_path = f"{path}.parameters.{parameter}"
            if parameter not in web_parameters:
                _record(
                    differences,
                    parameter_path,
                    "<missing>",
                    package_parameter_specs[parameter],
                )
                continue
            if parameter not in package_parameter_specs:
                _record(
                    differences,
                    parameter_path,
                    web_parameters[parameter],
                    "<missing>",
                )
                continue
            web_spec = _mapping(
                web_parameters[parameter],
                path=parameter_path,
                differences=differences,
            )
            package_spec = _mapping(
                package_parameter_specs[parameter],
                path=f"parameter_contracts.{public_id}.parameters.{parameter}",
                differences=differences,
            )
            for field in (
                "default",
                "kind",
                "minimum",
                "maximum",
                "exclusive_min",
                "exclusive_max",
                "options",
                "formats",
            ):
                if field in web_spec:
                    _compare_value(
                        web_spec[field],
                        package_spec.get(field),
                        path=f"{parameter_path}.{field}",
                        differences=differences,
                    )
        _compare_value(
            web_workflow.get("parameter_defaults", {}),
            parameter_contract.get("parameter_defaults", {}),
            path=f"{path}.parameter_defaults",
            differences=differences,
        )
        _compare_references(
            web_workflow,
            package_workflow,
            public_id=public_id,
            differences=differences,
        )
    for name in ("result_contract", "downstream_tools"):
        _compare_value(
            authority.get(name),
            snapshot.get(name),
            path=name,
            differences=differences,
        )
    if "general_pipeline" in authority or "general_pipeline" in snapshot:
        _compare_value(
            authority.get("general_pipeline"),
            snapshot.get("general_pipeline"),
            path="general_pipeline",
            differences=differences,
        )
    _compare_native_sources(
        authority,
        snapshot,
        package_only_adaptations=package_only_adaptations,
        differences=differences,
    )
    _compare_intentional_differences(authority, snapshot, differences)
    metadata = _mapping(
        authority.get("authority"),
        path="authority",
        differences=differences,
    )
    _compare_value(
        metadata.get("production_cutover"),
        False,
        path="authority.production_cutover",
        differences=differences,
    )
    _compare_value(
        metadata.get("production_equivalence_verified"),
        snapshot.get("web_production_equivalence_verified"),
        path="authority.production_equivalence_verified",
        differences=differences,
    )
    _compare_value(
        authority.get("equivalence_evidence"),
        snapshot.get("web_equivalence_evidence"),
        path="equivalence_evidence",
        differences=differences,
    )
    _compare_value(
        authority.get("comparison_cases"),
        snapshot.get("web_comparison_cases"),
        path="comparison_cases",
        differences=differences,
    )
    return differences
