#!/usr/bin/env python3
# Purpose: Freeze package-visible Web workflow and reference contracts for drift checks
# Created: 2026-12-12
# Creator: Quasimodo
# Last modified: 2026-12-20
"""Generate or verify the internal Web-contract compatibility snapshot."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import tempfile
from importlib.resources import files
from pathlib import Path
from types import ModuleType
from typing import Any

from glycornascout.adapter_contract import AdapterSpec, adapter_registry
from glycornascout.autobuild import AutoBuildManager, SourcePlanItem
from glycornascout.catalog import CORE_SPECIES, NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.general_contract import general_public_contract
from glycornascout.general_runtime import bundled_general_module
from glycornascout.prepared_roles import REQUIRED_ROLES
from glycornascout.runtime import discover_runtime, engine_key, native_assay

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"
DEFAULT_AUTHORITY_CONTRACT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
SOURCE_COMPILER_ADAPTATIONS = Path(
    "native-runtime/web/glycoserver/source_compiler/source-adaptations.json"
)
NATIVE_SOURCE_PATHS = (
    "glycoserver/cell21_statistics.py",
    "glycoserver/cell21-site-statistics.R",
    "glycoserver/comparison_status.py",
    "glycoserver/general_alignment_records.py",
    "glycoserver/general_em.py",
    "glycoserver/general_pipeline.py",
    "glycoserver/general_preprocessing.py",
    "glycoserver/general_reference.py",
    "glycoserver/general_tools.py",
    "glycoserver/literature.py",
    "glycoserver/motif_analysis.py",
    "glycoserver/parameter_contract.py",
    "glycoserver/parameters.py",
    "glycoserver/public_results.py",
    "glycoserver/probability.R",
    "glycoserver/result_alignment.py",
    "glycoserver/result_annotations.py",
    "glycoserver/result_distributions.py",
    "glycoserver/sample_schema.py",
    "glycoserver/workflow.py",
    "glycoserver/source_compiler/source_contract.py",
)
PACKAGE_ONLY_NATIVE_ADAPTATIONS = (
    {
        "id": "autobuild-general-reference-support",
        "scope": "general_pipeline.py and general_reference.py",
        "reason": (
            "The package extends General Pipeline to carry validated non-core species "
            "and selected reference identity for Auto-build while preserving the "
            "reviewed Web baseline."
        ),
        "paths": [
            "glycoserver/general_pipeline.py",
            "glycoserver/general_reference.py",
        ],
    },
)


def _canonical_bytes(payload: object) -> bytes:
    return json.dumps(
        payload,
        ensure_ascii=True,
        separators=(",", ":"),
        sort_keys=True,
    ).encode("utf-8")


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _resource_bytes(relative: str) -> bytes:
    return files("glycornascout").joinpath("resources", *relative.split("/")).read_bytes()


def _resource_json(relative: str) -> dict[str, Any]:
    payload = json.loads(_resource_bytes(relative))
    if not isinstance(payload, dict):
        raise ValueError(f"Packaged resource must be a JSON object: {relative}")
    return payload


def _authority_contract(path: Path) -> tuple[dict[str, Any], str]:
    payload_bytes = path.read_bytes()
    payload = json.loads(payload_bytes)
    if not isinstance(payload, dict):
        raise ValueError("Web authority contract must be a JSON object")
    return payload, _sha256_bytes(payload_bytes)


def _adapter_record(spec: AdapterSpec) -> dict[str, object]:
    resources = [
        {
            "source": resource.source,
            "target": resource.target,
            "sha256": resource.sha256,
            "template_sha256": resource.template_sha256,
        }
        for resource in spec.resources
    ]
    return {
        "engine_key": spec.engine_key,
        "template_revision": spec.template_revision,
        "template_provenance_sha256": spec.template_provenance_sha256,
        "replicate_mode": spec.replicate_mode,
        "defaults": spec.defaults,
        "resource_count": len(resources),
        "resource_contract_sha256": _sha256_bytes(_canonical_bytes(resources)),
    }


def _source_record(item: SourcePlanItem) -> dict[str, object]:
    artifacts: list[dict[str, str]] = []
    if item.sha256_by_filename:
        artifacts.extend(
            {"filename": filename, "sha256": item.sha256_by_filename[filename]}
            for filename in sorted(item.sha256_by_filename)
        )
    elif item.sha256_by_index:
        artifacts.extend(
            {"index": str(index), "sha256": checksum}
            for index, checksum in enumerate(item.sha256_by_index)
        )
    elif item.sha256:
        artifacts.append({"sha256": item.sha256})
    record: dict[str, object] = {
        "source_id": item.source_id,
        "role": item.role,
        "format": item.format,
        "provider": item.provider,
        "database": item.database,
        "release": item.release,
        "assembly": item.assembly,
        "accession": item.accession,
        "snapshot": item.snapshot,
        "checksum_status": item.checksum_status,
        "artifact_count": len(artifacts),
        "artifact_contract_sha256": _sha256_bytes(_canonical_bytes(artifacts)),
    }
    if item.source_id == "rfam-family-fastas":
        family_ids = sorted(
            str(artifact["filename"]).removesuffix(".fa.gz")
            for artifact in artifacts
            if "filename" in artifact
        )
        if len(family_ids) != len(artifacts) or not family_ids:
            raise ValueError("Rfam family source plan has no complete filename inventory")
        record.update(
            member_source_count=len(family_ids),
            member_source_ids_sha256=_sha256_bytes(_canonical_bytes(family_ids)),
        )
    return record


def _reference_record(reference: dict[str, Any]) -> dict[str, object]:
    raw_files = reference.get("files")
    if not isinstance(raw_files, list):
        raise ValueError("Native reference files must be a list")
    reference_files = []
    for row in raw_files:
        if not isinstance(row, dict):
            raise ValueError("Native reference file records must be objects")
        reference_files.append(
            {
                "role": str(row.get("role") or ""),
                "format": str(row.get("format") or ""),
                "required": bool(row.get("required", False)),
                "sha256": str(row.get("sha256") or ""),
            }
        )
    return {
        "assembly": str(reference.get("assembly") or ""),
        "reference_snapshot": str(reference.get("reference_snapshot") or ""),
        "reference_revision": reference.get("reference_revision"),
        "native_manifest_sha256": str(reference.get("native_manifest_sha256") or ""),
        "source_manifest_sha256": str(reference.get("source_manifest_sha256") or ""),
        "bundle_complete_sha256": str(reference.get("bundle_complete_sha256") or ""),
        "files": sorted(reference_files, key=lambda item: str(item["role"])),
    }


def _parameter_contracts() -> dict[str, object]:
    contract = _resource_json("workflow-contract.json")
    workflows = contract.get("workflows")
    if not isinstance(workflows, dict):
        raise ValueError("Packaged workflow contract has no workflows object")
    result: dict[str, object] = {}
    for public_id, raw in workflows.items():
        if not isinstance(raw, dict) or not isinstance(raw.get("parameters"), dict):
            raise ValueError(f"Packaged workflow contract has no parameters: {public_id}")
        result[str(public_id)] = {
            "parameters": raw["parameters"],
            "parameter_defaults": raw.get("parameter_defaults", {}),
        }
    return result


def _species_records() -> dict[str, dict[str, Any]]:
    payload = json.loads(
        _resource_bytes("native-runtime/web/glycoserver/source_compiler/config/species.json")
    )
    records: dict[str, dict[str, Any]] = {}
    rows = payload if isinstance(payload, list) else [payload]
    for row in rows:
        if isinstance(row, dict) and row.get("core") is True and row.get("species"):
            records[str(row["species"])] = row
    return records


def _motif_module(runtime: Any) -> ModuleType:
    path = runtime.webserver_root / "glycoserver/motif_analysis.py"
    specification = importlib.util.spec_from_file_location(
        "glycornascout_contract_motif_analysis",
        path,
    )
    if specification is None or specification.loader is None:
        raise ValueError(f"Could not load bundled motif contract: {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def _module_constant(module: ModuleType, name: str) -> object:
    if not hasattr(module, name):
        raise ValueError(f"Bundled motif contract has no {name} constant")
    return getattr(module, name)


def _downstream_tool_contracts(runtime: Any) -> dict[str, object]:
    motif = _motif_module(runtime)
    parameters = _module_constant(motif, "PARAMETERS")
    methods = _module_constant(motif, "METHODS")
    if not isinstance(parameters, dict):
        raise ValueError("Bundled motif contract has no parameter object")
    if not isinstance(methods, list | tuple):
        raise ValueError("Bundled motif contract has no method list")
    return {
        "motif": {
            "web_modes": ["site"],
            "methods": list(methods),
            "max_bytes": int(str(_module_constant(motif, "MAX_BYTES"))),
            "max_sites": int(str(_module_constant(motif, "MAX_SITES"))),
            "parameters": parameters,
            "package_extensions": {
                "motif_rna_mode": {
                    "inputs": [
                        "positive_fasta",
                        "control_fasta",
                        "motif_annotations",
                    ],
                    "intentional_difference_id": "motif-rna-level-extension",
                }
            },
        }
    }


def _general_contract() -> dict[str, object]:
    pipeline = bundled_general_module("general_pipeline")
    preprocessing = bundled_general_module("general_preprocessing")
    return general_public_contract(pipeline, preprocessing)


def _native_source_hashes(runtime: Any) -> dict[str, str]:
    result: dict[str, str] = {}
    for relative in NATIVE_SOURCE_PATHS:
        path = runtime.webserver_root / relative
        result[relative] = _sha256_bytes(path.read_bytes())
    return result


def _package_only_adaptation_records(
    authority: dict[str, Any],
    native_source_hashes: dict[str, str],
) -> list[dict[str, object]]:
    authority_sources = authority.get("native_sources")
    if not isinstance(authority_sources, dict):
        raise ValueError("Web authority contract has no native source inventory")
    records: list[dict[str, object]] = []
    for definition in PACKAGE_ONLY_NATIVE_ADAPTATIONS:
        raw_paths = definition["paths"]
        if not isinstance(raw_paths, list) or not all(isinstance(item, str) for item in raw_paths):
            raise ValueError("Package-only native adaptation paths must be strings")
        paths = [str(item) for item in raw_paths]
        web_hashes: dict[str, str] = {}
        package_hashes: dict[str, str] = {}
        for relative in paths:
            source = authority_sources.get(relative)
            if not isinstance(source, dict) or not isinstance(source.get("web_sha256"), str):
                raise ValueError(f"Web authority contract has no native source hash: {relative}")
            if relative not in native_source_hashes:
                raise ValueError(f"Packaged native source inventory has no file: {relative}")
            web_hashes[relative] = source["web_sha256"]
            package_hashes[relative] = native_source_hashes[relative]
        record = dict(definition)
        record["package_only"] = True
        record["web_sha256"] = web_hashes
        record["package_sha256"] = package_hashes
        records.append(record)
    return records


def build_snapshot(
    authority_contract: Path = DEFAULT_AUTHORITY_CONTRACT,
) -> dict[str, object]:
    """Build a deterministic snapshot from the package's bundled contracts."""
    runtime = discover_runtime()
    authority, authority_sha256 = _authority_contract(authority_contract)
    authority_metadata = authority.get("authority")
    equivalence = authority.get("equivalence_evidence")
    comparison_cases = authority.get("comparison_cases")
    if not isinstance(authority_metadata, dict):
        raise ValueError("Web authority metadata must be an object")
    if authority_metadata.get("production_cutover") is not False:
        raise ValueError("Web authority contract must not claim production cutover")
    if not isinstance(equivalence, dict) or not isinstance(comparison_cases, list):
        raise ValueError("Web authority contract has no cross-runtime equivalence evidence")
    if equivalence.get("production_equivalence_verified") is not True:
        raise ValueError("Web authority equivalence evidence has not passed")
    registry_bytes = _resource_bytes("native-runtime/registry/registry.json")
    registry = _resource_json("native-runtime/registry/registry.json")
    species_records = _species_records()
    native_source_hashes = _native_source_hashes(runtime)
    package_only_adaptations = _package_only_adaptation_records(
        authority,
        native_source_hashes,
    )
    adapter = adapter_registry()
    native_by_pipeline = {
        str(item["pipeline_id"]): item
        for item in registry.get("workflows", [])
        if isinstance(item, dict) and item.get("pipeline_id")
    }
    if len(native_by_pipeline) != len(NATIVE_TEMPLATE_WORKFLOWS):
        raise ValueError("Bundled native registry must contain twelve native template workflows")

    manager = AutoBuildManager(runtime)
    workflows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="glycornascout-web-contract-") as temporary:
        root = Path(temporary)
        for workflow in NATIVE_TEMPLATE_WORKFLOWS:
            native_key = engine_key(workflow.public_id)
            spec = adapter.workflows[native_key]
            native = native_by_pipeline[native_key]
            references = native.get("references")
            if not isinstance(references, dict):
                raise ValueError(f"Native workflow has no reference matrix: {native_key}")
            reference_matrix = {
                species: _reference_record(references[species]) for species in CORE_SPECIES
            }
            source_plans: dict[str, object] = {}
            for species in CORE_SPECIES:
                plan = manager.plan(
                    workflow.public_id,
                    species,
                    root / workflow.public_id / species,
                    allow_network=False,
                )
                if not plan.executable or plan.manual_required:
                    raise ValueError(
                        f"Core plan is not self-contained: {workflow.public_id}/{species}"
                    )
                integrity = plan.integrity
                if integrity["unpinned_count"] != 0:
                    raise ValueError(
                        f"Core plan contains unpinned sources: {workflow.public_id}/{species}"
                    )
                source_plans[species] = {
                    "assembly": plan.assembly,
                    "assembly_accession": species_records[species].get("assembly_accession"),
                    "reference_snapshot": species_records[species].get("snapshot"),
                    "source_count": integrity["source_count"],
                    "static_pinned_count": integrity["static_pinned_count"],
                    "dynamic_snapshot_count": integrity["dynamic_snapshot_count"],
                    "dynamic_observed_count": integrity["dynamic_observed_count"],
                    "unpinned_count": integrity["unpinned_count"],
                    "sources": [
                        _source_record(item)
                        for item in sorted(plan.sources, key=lambda row: row.role)
                    ],
                }
            workflows.append(
                {
                    "public_id": workflow.public_id,
                    "display_name": workflow.display_name,
                    "native_assay": native_assay(workflow.public_id),
                    "route": workflow.route,
                    "pipeline_id": native_key,
                    "adapter": _adapter_record(spec),
                    "native_template": {
                        "delivery_revision": native.get("delivery_template", {}).get("revision"),
                        "delivery_provenance_sha256": native.get("delivery_template", {}).get(
                            "provenance_sha256"
                        ),
                        "execution_revision": native.get("execution_template", {}).get("revision"),
                        "execution_provenance_sha256": native.get("execution_template", {}).get(
                            "provenance_sha256"
                        ),
                    },
                    "reference_matrix": reference_matrix,
                    "source_plans": source_plans,
                }
            )

    adaptations = _resource_json(SOURCE_COMPILER_ADAPTATIONS.as_posix())
    return {
        "schema_version": 2,
        "snapshot_kind": "package-visible-web-science-contract",
        "native_registry": {
            "schema_version": registry.get("schema_version"),
            "status": registry.get("status"),
            "production_cutover": registry.get("production_cutover"),
            "profiles": registry.get("profiles"),
            "reference_snapshot": registry.get("reference_snapshot"),
            "source_artifact_validation": registry.get("source_artifact_validation"),
            "registry_sha256": _sha256_bytes(registry_bytes),
        },
        "workflow_contract_sha256": _sha256_bytes(_resource_bytes("workflow-contract.json")),
        "adapter_contract": {
            "contract_version": adapter.contract_version,
            "contract_sha256": _sha256_bytes(_resource_bytes("adapter-contract.json")),
        },
        "source_lock_sha256": _sha256_bytes(_resource_bytes("source-lock.json")),
        "parameter_contracts": _parameter_contracts(),
        "result_contract": _resource_json("result-contract.json"),
        "downstream_tools": _downstream_tool_contracts(runtime),
        "general_pipeline": _general_contract(),
        "native_source_hashes": native_source_hashes,
        "native_runtime_manifest_sha256": _sha256_bytes(
            _resource_bytes("native-runtime/manifest.json")
        ),
        "web_authority_contract_sha256": authority_sha256,
        "web_production_equivalence_verified": authority_metadata[
            "production_equivalence_verified"
        ],
        "web_equivalence_evidence": equivalence,
        "web_comparison_cases": comparison_cases,
        "intentional_differences": [
            {
                "id": "public-identity-redaction",
                "scope": "all workflows",
                "reason": (
                    "CLI, API, reports and errors expose public_id/display_name; "
                    "pipeline_id remains internal."
                ),
            },
            {
                "id": "package-owned-adapter-overlays",
                "scope": "adapter contract",
                "reason": (
                    "The wheel replaces only declared task-local files after template "
                    "provenance checks."
                ),
            },
            {
                "id": "offline-source-compiler-adaptations",
                "scope": "source compiler",
                "reason": (
                    "The declared offline adaptations are hash-locked and scoped to "
                    "source preparation."
                ),
                "paths": [
                    str(item.get("path"))
                    for item in adaptations.get("adaptations", [])
                    if isinstance(item, dict)
                ],
            },
            {
                "id": "cell21-optional-prepared-roles",
                "scope": "GlycoRNA-RT-stop-mapping",
                "reason": (
                    "Prepared-role authoring requires the seven core roles; bundled Web references "
                    "may additionally supply reference_catalog and rna_fasta."
                ),
                "package_required_roles": list(REQUIRED_ROLES["GlycoRNA-RT-stop-mapping"]),
                "optional_extra_roles": ["reference_catalog", "rna_fasta"],
            },
            {
                "id": "motif-rna-level-extension",
                "scope": "Motif tool",
                "reason": (
                    "The package retains the validated site-window analysis and adds "
                    "complete-RNA positive/control analysis through the same native module."
                ),
            },
            {
                "id": "package-general-runtime-boundary",
                "scope": "parameters.py, sample_schema.py and workflow.py",
                "reason": (
                    "General Pipeline dispatch is owned by package engine.py and "
                    "general_runtime.py; bundled shared Web modules retain their "
                    "literature-workflow dispatch."
                ),
            },
            {
                "id": "package-configuration-validation-boundary",
                "scope": "literature.py",
                "reason": (
                    "Public group validation is owned by package config.py for its "
                    "distribution contract; bundled literature.py preserves the native "
                    "twelve-workflow runtime implementation."
                ),
            },
            {
                "id": "rpal-immutable-page-snapshot",
                "scope": "rPAL RNAcentral metadata",
                "reason": (
                    "The package consumes the fixed ebi-2026-11-07-v1 page archive and "
                    "validates every page instead of relying on mutable online pagination."
                ),
            },
            {
                "id": "rfam-family-package-materialization",
                "scope": "SPCgRNA-N-glycoRNA and TnORNA-Tn-type-O-glycoRNA",
                "reason": (
                    "The package preserves the validated Rfam 15.1 family set as one "
                    "hash-locked multi-file source plan instead of repeated per-family "
                    "source records."
                ),
            },
            *package_only_adaptations,
        ],
        "workflows": workflows,
    }


def _atomic_json(path: Path, payload: object) -> None:
    encoded = json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(encoded)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--authority",
        type=Path,
        default=DEFAULT_AUTHORITY_CONTRACT,
        help="Reviewed Web authority contract to bind into the snapshot.",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Fail if the checked-in snapshot differs from the package contracts.",
    )
    args = parser.parse_args(argv)
    expected = build_snapshot(args.authority.resolve())
    if args.check:
        if not args.output.is_file():
            print(f"Web contract snapshot is missing: {args.output}")
            return 1
        current = json.loads(args.output.read_text(encoding="utf-8"))
        if current != expected:
            print(
                "Web contract snapshot drift detected. Run "
                f"`python {Path(__file__).as_posix()} --output {args.output.as_posix()}`."
            )
            return 1
        print(f"verified Web contract snapshot: {args.output}")
        return 0
    _atomic_json(args.output, expected)
    workflows = expected["workflows"]
    if not isinstance(workflows, list):
        raise ValueError("Generated Web contract snapshot has no workflow list")
    print(
        f"wrote {len(workflows)} workflows and "
        f"{len(workflows) * len(CORE_SPECIES)} core source plans to {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
