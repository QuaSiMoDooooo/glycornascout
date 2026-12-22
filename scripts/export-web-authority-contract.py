#!/usr/bin/env python3
# Purpose: Capture a versioned public science contract from the GlycoRNA Web checkout
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-20
"""Capture a versioned public science contract from the GlycoRNA Web checkout."""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import os
import re
import subprocess
import sys
import tempfile
import types
from datetime import datetime
from pathlib import Path
from types import ModuleType
from typing import Any
from zoneinfo import ZoneInfo

from glycornascout.adapter_contract import adapter_registry
from glycornascout.catalog import CORE_SPECIES, NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.general_contract import general_public_contract
from glycornascout.runtime import discover_runtime
from glycornascout.web_authority import scientific_equivalence_digest

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
DEFAULT_RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"
EQUIVALENCE_CASE_METADATA = {
    "rna-level-wga-native-counts": {
        "kind": "rna-workflow",
        "public_id": "WGA-glycoRNA-profiling",
        "pipeline_id": "cell24",
        "species": "mouse",
    },
    "site-level-rt-stop-replicated-and-exact": {
        "kind": "site-workflow",
        "public_id": "GlycoRNA-RT-stop-mapping",
        "pipeline_id": "cell21",
        "species": "human",
    },
    "downstream-motif-full-meme-suite": {
        "kind": "downstream-tool",
        "tool": "motif",
        "species": "synthetic-equivalence",
    },
}
WEB_SOURCE_FILES = (
    "main/webserver/glycoserver/cell21_statistics.py",
    "main/webserver/glycoserver/cell21-site-statistics.R",
    "main/webserver/glycoserver/comparison_status.py",
    "main/webserver/glycoserver/general_alignment_records.py",
    "main/webserver/glycoserver/general_em.py",
    "main/webserver/glycoserver/general_pipeline.py",
    "main/webserver/glycoserver/general_preprocessing.py",
    "main/webserver/glycoserver/general_reference.py",
    "main/webserver/glycoserver/general_tools.py",
    "main/webserver/glycoserver/literature.py",
    "main/webserver/glycoserver/motif_analysis.py",
    "main/webserver/glycoserver/motif_api.py",
    "main/webserver/glycoserver/parameter_contract.py",
    "main/webserver/glycoserver/parameters.py",
    "main/webserver/glycoserver/public_results.py",
    "main/webserver/glycoserver/probability.R",
    "main/webserver/glycoserver/reference_contracts.py",
    "main/webserver/glycoserver/result_alignment.py",
    "main/webserver/glycoserver/result_annotations.py",
    "main/webserver/glycoserver/result_distributions.py",
    "main/webserver/glycoserver/sample_schema.py",
    "main/webserver/glycoserver/workflow.py",
    "main/webserver/glycoserver/source_compiler/source_contract.py",
    "main/webserver/glycoserver/source_compiler/config/cell21-repeat-filter-policy.json",
    "main/webserver/glycoserver/source_compiler/config/cell24-precursor-sources.json",
    "main/webserver/glycoserver/source_compiler/config/ncbi-gene-sources.json",
    "main/webserver/glycoserver/source_compiler/config/rfam-required-families.json",
    "main/webserver/glycoserver/source_compiler/config/rfam-sources.json",
    "main/webserver/glycoserver/source_compiler/config/sources.json",
    "main/webserver/glycoserver/source_compiler/config/species.json",
)
NATIVE_SOURCE_FILES = (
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
    "glycoserver/parameters.py",
    "glycoserver/parameter_contract.py",
    "glycoserver/public_results.py",
    "glycoserver/probability.R",
    "glycoserver/result_alignment.py",
    "glycoserver/result_annotations.py",
    "glycoserver/result_distributions.py",
    "glycoserver/sample_schema.py",
    "glycoserver/workflow.py",
    "glycoserver/source_compiler/source_contract.py",
)
RPAL_SNAPSHOT = "ebi-2026-11-07-v1"
RFAM_FAMILY_SOURCE = re.compile(r"rfam-(RF\d{5})")
PARAMETER_FIELDS = (
    "label",
    "kind",
    "default",
    "minimum",
    "maximum",
    "exclusive_min",
    "exclusive_max",
    "options",
    "formats",
    "group",
)


def _sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _canonical_sha256(payload: object) -> str:
    encoded = json.dumps(
        payload,
        ensure_ascii=True,
        separators=(",", ":"),
        sort_keys=True,
    ).encode("ascii")
    return _sha256(encoded)


def _run(*arguments: str, cwd: Path) -> str:
    completed = subprocess.run(
        arguments,
        cwd=cwd,
        check=True,
        text=True,
        capture_output=True,
    )
    return completed.stdout.strip()


def _git_blob(web_root: Path, commit: str, relative: str) -> bytes | None:
    completed = subprocess.run(
        ("git", "show", f"{commit}:{relative}"),
        cwd=web_root,
        check=False,
        capture_output=True,
    )
    return completed.stdout if completed.returncode == 0 else None


def _verify_authority_tree(web_root: Path, source_root: Path, commit: str) -> None:
    actual = _run("git", "rev-parse", "HEAD", cwd=web_root)
    if actual != commit:
        raise ValueError(f"Web HEAD is {actual}, expected {commit}")
    if source_root != web_root:
        raise ValueError(
            "The Web authority contract must be imported from the exact Web checkout; "
            "--source-root must equal --web-root"
        )
    missing = [relative for relative in WEB_SOURCE_FILES if not (web_root / relative).is_file()]
    if missing:
        raise ValueError("Web authority source file is missing: " + ", ".join(missing))


def _module(web_root: Path, name: str) -> ModuleType:
    import_root = web_root / "main/webserver"
    value = str(import_root)
    if value not in sys.path:
        sys.path.insert(0, value)
    package = sys.modules.get("glycoserver")
    package_path = Path(str(getattr(package, "__path__", [""])[0])).resolve()
    expected = (import_root / "glycoserver").resolve()
    if package is None or package_path != expected:
        isolated = types.ModuleType("glycoserver")
        isolated.__path__ = [str(expected)]
        isolated.__package__ = "glycoserver"
        isolated.__file__ = str(expected / "__init__.py")
        sys.modules["glycoserver"] = isolated
    return importlib.import_module(name)


def _parameter_contract(raw: dict[str, Any]) -> dict[str, object]:
    return {field: raw[field] for field in PARAMETER_FIELDS if field in raw}


def _source_record(
    identifier: str,
    *,
    pid: str,
    species: str,
    species_record: dict[str, Any],
    specifications: dict[str, dict[str, Any]],
) -> dict[str, object]:
    if identifier == "adapter":
        return {
            "source_id": identifier,
            "role": "source__adapter",
            "format": "FASTA",
            "provider": "local",
            "database": "",
            "release": "",
            "assembly": "",
            "accession": "",
            "snapshot": "",
            "checksum_status": "unpinned",
        }
    if identifier == "rnacentral-metadata-pages":
        return {
            "source_id": identifier,
            "role": "source__rnacentral-metadata-pages",
            "format": "json",
            "provider": "rnacentral-pages",
            "database": "RNAcentral EBI Search",
            "release": RPAL_SNAPSHOT,
            "assembly": "",
            "accession": "",
            "snapshot": RPAL_SNAPSHOT,
            "checksum_status": "snapshot",
        }
    source = specifications[identifier]
    return {
        "source_id": identifier,
        "role": f"source__{identifier}",
        "format": str(source.get("format") or ""),
        "provider": "url" if source.get("url") else "local",
        "database": str(source.get("database") or ""),
        "release": str(source.get("release") or ""),
        "assembly": str(source.get("assembly") or ""),
        "accession": str(source.get("accession") or ""),
        "snapshot": str(source.get("snapshot") or ""),
        "checksum_status": "pinned",
    }


def _rfam_aggregate_source(
    identifiers: list[str],
    specifications: dict[str, dict[str, Any]],
) -> dict[str, object]:
    family_ids = sorted(
        match.group(1)
        for identifier in identifiers
        if (match := RFAM_FAMILY_SOURCE.fullmatch(identifier))
    )
    representation = specifications[identifiers[0]]
    return {
        "source_id": "rfam-family-fastas",
        "role": "source__rfam-family-fastas",
        "format": "FASTA.GZ",
        "provider": "rfam",
        "database": str(representation.get("database") or "Rfam"),
        "release": str(representation.get("release") or "15.1"),
        "assembly": "",
        "accession": "",
        "snapshot": f"rfam-{representation.get('release') or '15.1'}",
        "checksum_status": "pinned",
        "member_source_count": len(family_ids),
        "member_source_ids_sha256": _canonical_sha256(family_ids),
    }


def _reference_contract(
    source_contract: ModuleType,
    *,
    pid: str,
    species: str,
) -> dict[str, object]:
    species_record = source_contract.species_spec(species)
    specifications = source_contract.specifications()
    identifiers = [
        identifier
        for values in source_contract.input_groups(pid, species).values()
        for identifier in values
    ]
    family_ids = [
        identifier for identifier in identifiers if RFAM_FAMILY_SOURCE.fullmatch(identifier)
    ]
    sources = [
        _source_record(
            identifier,
            pid=pid,
            species=species,
            species_record=species_record,
            specifications=specifications,
        )
        for identifier in identifiers
        if not RFAM_FAMILY_SOURCE.fullmatch(identifier)
    ]
    if family_ids:
        sources.append(_rfam_aggregate_source(family_ids, specifications))
    return {
        "assembly": str(species_record["assembly"]),
        "assembly_accession": str(species_record.get("assembly_accession") or ""),
        "reference_snapshot": str(species_record["snapshot"]),
        "sources": sorted(sources, key=lambda row: str(row["source_id"])),
    }


def _result_contract(result_distributions: ModuleType) -> dict[str, object]:
    public_by_engine = {
        spec.engine_key: spec.public_id for spec in adapter_registry().workflows.values()
    }
    units = {
        public_by_engine[pid]: unit
        for pid, (unit, _title) in result_distributions.METRICS.items()
        if pid in public_by_engine
    }
    return {
        "annotation_key_fields": ["candidate_id"],
        "candidate_join_fields": ["candidate_id", "rna_id"],
        "candidate_namespace": {
            "field": "candidate_id",
            "pattern": "^Candidate-\\d{6}$",
            "start": 1,
            "width": 6,
        },
        "contract_kind": "public-result-v1",
        "coordinate_contract": {
            "genomic_fields": ["chromosome", "start", "end", "strand"],
            "strand_values": ["+", "-", "."],
            "system": "0-based half-open",
        },
        "distribution_contract": {
            "unit_field": "aligned_read_unit",
            "range_field": "aligned_read_range",
            "left_series": "rna_category_counts",
            "right_series": "rna_category_counts",
        },
        "evidence_join_fields": ["candidate_id", "rna_id"],
        "measure_units": units,
        "schema_version": 1,
    }


def _motif_contract(motif_analysis: ModuleType) -> dict[str, object]:
    return {
        "motif": {
            "web_modes": ["site"],
            "methods": list(motif_analysis.METHODS),
            "max_bytes": int(motif_analysis.MAX_BYTES),
            "max_sites": int(motif_analysis.MAX_SITES),
            "parameters": motif_analysis.PARAMETERS,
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


def _worktree_patch_digest(
    web_root: Path,
    records: list[dict[str, object]],
) -> str:
    completed = subprocess.run(
        ("git", "diff", "--binary", "HEAD", "--", *WEB_SOURCE_FILES),
        cwd=web_root,
        check=True,
        capture_output=True,
    )
    untracked = _run(
        "git",
        "ls-files",
        "--others",
        "--exclude-standard",
        "--",
        *WEB_SOURCE_FILES,
        cwd=web_root,
    )
    untracked_records = [
        {
            "path": relative,
            "sha256": next(
                str(record["worktree_sha256"]) for record in records if record["path"] == relative
            ),
        }
        for relative in untracked.splitlines()
        if relative
    ]
    auxiliary = json.dumps(
        untracked_records,
        ensure_ascii=True,
        separators=(",", ":"),
        sort_keys=True,
    ).encode("ascii")
    return _sha256(completed.stdout + b"\0" + auxiliary)


def _source_files(
    web_root: Path,
    commit: str,
) -> tuple[list[dict[str, object]], dict[str, bytes], str, list[str]]:
    records: list[dict[str, object]] = []
    payloads: dict[str, bytes] = {}
    for relative in WEB_SOURCE_FILES:
        committed = _git_blob(web_root, commit, relative)
        worktree = (web_root / relative).read_bytes()
        payloads[relative] = worktree
        records.append(
            {
                "path": relative,
                "committed_sha256": _sha256(committed) if committed is not None else None,
                "committed_state": "present" if committed is not None else "untracked",
                "worktree_sha256": _sha256(worktree),
                "worktree_modified": committed != worktree,
            }
        )
    status = _run(
        "git",
        "status",
        "--porcelain=v1",
        "--untracked-files=all",
        "--",
        *WEB_SOURCE_FILES,
        cwd=web_root,
    )
    return (
        records,
        payloads,
        _worktree_patch_digest(web_root, records),
        status.splitlines(),
    )


def _native_sources(payloads: dict[str, bytes]) -> dict[str, dict[str, str]]:
    pipeline_root = os.environ.pop("GLYCO_PIPELINE_ROOT", None)
    try:
        runtime = discover_runtime()
    finally:
        if pipeline_root is not None:
            os.environ["GLYCO_PIPELINE_ROOT"] = pipeline_root
    result: dict[str, dict[str, str]] = {}
    intentional_differences = {
        "glycoserver/source_compiler/source_contract.py": ("offline-source-compiler-adaptations"),
        "glycoserver/result_annotations.py": "public-identity-redaction",
        "glycoserver/literature.py": "package-configuration-validation-boundary",
        "glycoserver/parameters.py": "package-general-runtime-boundary",
        "glycoserver/sample_schema.py": "package-general-runtime-boundary",
        "glycoserver/workflow.py": "package-general-runtime-boundary",
        "glycoserver/general_pipeline.py": "autobuild-general-reference-support",
        "glycoserver/general_reference.py": "autobuild-general-reference-support",
    }
    for relative in NATIVE_SOURCE_FILES:
        web_relative = f"main/webserver/{relative}"
        web_sha256 = _sha256(payloads[web_relative])
        package_sha256 = _sha256((runtime.webserver_root / relative).read_bytes())
        record = {
            "web_sha256": web_sha256,
            "package_sha256": package_sha256,
        }
        difference_id = intentional_differences.get(relative)
        if difference_id is not None:
            record["intentional_difference_id"] = difference_id
        elif package_sha256 != web_sha256:
            raise ValueError(
                f"Unexpected package source mismatch: {relative}; "
                f"Web={web_sha256}; package={package_sha256}"
            )
        result[relative] = record
    return result


def _equivalence_receipt(receipt_path: Path) -> dict[str, Any]:
    payload = json.loads(receipt_path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Cross-runtime equivalence receipt must be an object")
    if (
        payload.get("status") != "passed"
        or payload.get("production_cutover") is not False
        or payload.get("production_equivalence_verified") is not True
    ):
        raise ValueError("Cross-runtime equivalence receipt has not passed its status gate")
    return payload


def _case_result_summary(case_id: str, scientific: dict[str, Any]) -> dict[str, object]:
    if case_id == "rna-level-wga-native-counts":
        matrix = scientific.get("matrix")
        mapped_reads = matrix.get("mapped_reads") if isinstance(matrix, dict) else None
        evidence = scientific.get("evidence")
        return {
            "matrix_rows": matrix.get("rows") if isinstance(matrix, dict) else None,
            "evidence_rows": len(evidence) if isinstance(evidence, list) else None,
            "candidate_count": scientific.get("candidate_count"),
            "mapped_reads": mapped_reads,
        }
    if case_id == "site-level-rt-stop-replicated-and-exact":
        candidates = scientific.get("candidates")
        audit = scientific.get("audit")
        return {
            "candidate_count": len(candidates) if isinstance(candidates, list) else None,
            "audit_rows": audit.get("rows") if isinstance(audit, dict) else None,
            "method_counts": audit.get("method_counts") if isinstance(audit, dict) else None,
        }
    provenance = scientific.get("provenance")
    software = provenance.get("software") if isinstance(provenance, dict) else None
    return {
        "hit_total": scientific.get("hit_total"),
        "methods": scientific.get("methods"),
        "software": software,
    }


def _comparison_cases(receipt: dict[str, Any]) -> list[dict[str, object]]:
    raw_cases = receipt.get("cases")
    if not isinstance(raw_cases, list):
        raise ValueError("Cross-runtime equivalence receipt has no cases")
    result: list[dict[str, object]] = []
    seen: set[str] = set()
    for index, raw_case in enumerate(raw_cases):
        if not isinstance(raw_case, dict):
            raise ValueError(f"Cross-runtime equivalence cases[{index}] must be an object")
        case_id = str(raw_case.get("case_id") or "")
        metadata = EQUIVALENCE_CASE_METADATA.get(case_id)
        if metadata is None or case_id in seen:
            raise ValueError(f"Unexpected or duplicate equivalence case: {case_id}")
        seen.add(case_id)
        comparison = raw_case.get("comparison")
        scientific = raw_case.get("scientific_receipt")
        if not isinstance(comparison, dict) or not isinstance(scientific, dict):
            raise ValueError(f"Equivalence case {case_id} is incomplete")
        if raw_case.get("status") != "passed" or comparison.get("passed") is not True:
            raise ValueError(f"Equivalence case {case_id} has not passed")
        result.append(
            {
                "id": case_id,
                **metadata,
                "status": "passed",
                "execution_scope": "isolated Web source vs installed-wheel native source",
                "comparison_rule": raw_case.get("comparison_rule"),
                "parameters": scientific.get("parameters"),
                "inputs": scientific.get("inputs"),
                "reference": scientific.get("reference"),
                "unit": scientific.get("unit"),
                "result_summary": _case_result_summary(case_id, scientific),
                "measured_differences": comparison.get("tolerated_differences", []),
                "numeric_absolute_tolerance": comparison.get("numeric_absolute_tolerance"),
                "numeric_relative_tolerance": comparison.get("numeric_relative_tolerance"),
                "worker_receipt_sha256": comparison.get("worker_receipt_sha256"),
                "scientific_receipt_sha256": _canonical_sha256(scientific),
            }
        )
    if seen != set(EQUIVALENCE_CASE_METADATA):
        raise ValueError("Cross-runtime equivalence receipt does not contain all three cases")
    return result


def _equivalence_evidence(
    receipt_path: Path,
    receipt: dict[str, Any],
    commit: str,
) -> dict[str, object]:
    authority = receipt.get("authority")
    package = receipt.get("package")
    if not isinstance(authority, dict) or not isinstance(package, dict):
        raise ValueError("Cross-runtime equivalence receipt is missing authority or package")
    if authority.get("commit") != commit:
        raise ValueError(
            "Cross-runtime receipt Web commit differs from the authority contract commit"
        )
    raw_cases = receipt.get("cases")
    if not isinstance(raw_cases, list):
        raise ValueError("Cross-runtime equivalence receipt has no cases")
    case_hashes: dict[str, str] = {}
    for raw_case in raw_cases:
        if not isinstance(raw_case, dict):
            raise ValueError("Cross-runtime equivalence case must be an object")
        case_id = str(raw_case.get("case_id") or "")
        comparison = raw_case.get("comparison")
        if not isinstance(comparison, dict):
            raise ValueError(f"Equivalence case {case_id} has no comparison")
        case_hashes[case_id] = str(comparison.get("worker_receipt_sha256") or "")
    try:
        relative_receipt = receipt_path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError as error:
        raise ValueError(
            "Equivalence receipt must be stored inside the package repository"
        ) from error
    return {
        "receipt_path": relative_receipt,
        "receipt_file_sha256": _sha256(receipt_path.read_bytes()),
        "scientific_receipt_sha256": scientific_equivalence_digest(receipt),
        "status": receipt.get("status"),
        "production_cutover": receipt.get("production_cutover"),
        "production_equivalence_verified": receipt.get("production_equivalence_verified"),
        "web_commit": authority.get("commit"),
        "pipeline_revision": authority.get("pipeline_revision"),
        "package_version": package.get("version"),
        "package_scientific_payload_sha256": package.get("scientific_payload_sha256"),
        "numeric_absolute_tolerance": 1e-15,
        "numeric_relative_tolerance": 1e-12,
        "case_receipt_sha256": case_hashes,
        "verification_scope": receipt.get("verification_scope"),
        "limitations": receipt.get("limitations"),
    }


def build_contract(
    web_root: Path,
    source_root: Path,
    commit: str,
    *,
    receipt_path: Path | None = None,
    captured_at: str | None = None,
) -> dict[str, object]:
    """Build the authority contract from the exact Web source checkout."""
    web_root = web_root.resolve()
    source_root = source_root.resolve()
    _verify_authority_tree(web_root, source_root, commit)
    selected_receipt = (receipt_path or DEFAULT_RECEIPT).resolve()
    receipt = _equivalence_receipt(selected_receipt)
    equivalence_evidence = _equivalence_evidence(selected_receipt, receipt, commit)
    comparison_cases = _comparison_cases(receipt)
    literature = _module(source_root, "glycoserver.literature")
    parameter_contract = _module(source_root, "glycoserver.parameter_contract")
    result_distributions = _module(source_root, "glycoserver.result_distributions")
    motif_analysis = _module(source_root, "glycoserver.motif_analysis")
    general_pipeline = _module(source_root, "glycoserver.general_pipeline")
    general_preprocessing = _module(source_root, "glycoserver.general_preprocessing")
    source_contract = _module(
        source_root,
        "glycoserver.source_compiler.source_contract",
    )
    public_by_engine = {
        spec.engine_key: spec.public_id for spec in adapter_registry().workflows.values()
    }
    if len(public_by_engine) != len(NATIVE_TEMPLATE_WORKFLOWS):
        raise ValueError("Adapter registry must contain twelve native template workflows")
    source_files, payloads, worktree_patch_sha256, worktree_status = _source_files(
        web_root,
        commit,
    )
    workflows: dict[str, object] = {}
    public_parameters = parameter_contract.parameter_specs(literature.PARAMETERS)
    for pid in literature.PARAMETERS:
        parameters = public_parameters[pid]
        public_id = public_by_engine[pid]
        workflows[public_id] = {
            "pipeline_id": pid,
            "web_label": literature.workflow_name(pid),
            "route": "site" if pid == "cell21" else "rna",
            "parameters": {
                name: _parameter_contract(spec) for name, spec in sorted(parameters.items())
            },
            "parameter_defaults": {
                name: spec["default"] for name, spec in sorted(parameters.items())
            },
            "reference_matrix": {
                species: _reference_contract(
                    source_contract,
                    pid=pid,
                    species=species,
                )
                for species in CORE_SPECIES
            },
        }
    general_contract = general_public_contract(general_pipeline, general_preprocessing)
    captured = captured_at or datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(timespec="seconds")
    return {
        "schema_version": 2,
        "contract_kind": "web-authority-public-science-contract",
        "authority": {
            "repository": "GlycoRNA_webserver",
            "commit": commit,
            "captured_at": captured,
            "worktree_state": (
                "modified"
                if any(record["worktree_modified"] is True for record in source_files)
                or worktree_status
                else "clean"
            ),
            "worktree_patch_sha256": worktree_patch_sha256,
            "worktree_patch_scope": list(WEB_SOURCE_FILES),
            "worktree_status": worktree_status,
            "source_files": source_files,
            "production_cutover": False,
            "production_equivalence_verified": equivalence_evidence[
                "production_equivalence_verified"
            ],
            "production_activation_note": (
                "This contract records a reviewed Web source baseline. It does not assert "
                "production Web cutover. Representative scientific equivalence is recorded "
                "separately by three isolated cross-runtime cases."
            ),
        },
        "equivalence_evidence": equivalence_evidence,
        "workflows": workflows,
        "general_pipeline": general_contract,
        "result_contract": _result_contract(result_distributions),
        "downstream_tools": _motif_contract(motif_analysis),
        "native_sources": _native_sources(payloads),
        "comparison_cases": comparison_cases,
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
            },
            {
                "id": "cell21-optional-prepared-roles",
                "scope": "GlycoRNA-RT-stop-mapping",
                "reason": (
                    "Prepared-role authoring requires the seven core roles; bundled Web "
                    "references may additionally supply reference_catalog and rna_fasta."
                ),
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
            {
                "id": "autobuild-general-reference-support",
                "scope": "general_pipeline.py and general_reference.py",
                "reason": (
                    "The package extends General Pipeline to carry validated non-core species "
                    "and selected reference identity for Auto-build while preserving the "
                    "reviewed Web baseline."
                ),
                "package_only": True,
            },
        ],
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
    parser.add_argument("--web-root", type=Path, required=True)
    parser.add_argument(
        "--source-root",
        type=Path,
        help="Optional verification path; must equal --web-root.",
    )
    parser.add_argument("--web-commit", required=True)
    parser.add_argument("--receipt", type=Path, default=DEFAULT_RECEIPT)
    parser.add_argument(
        "--captured-at",
        help="ISO-8601 capture time with timezone; defaults to the current +08:00 time.",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    source_root = args.source_root or args.web_root
    contract = build_contract(
        args.web_root,
        source_root,
        args.web_commit,
        receipt_path=args.receipt,
        captured_at=args.captured_at,
    )
    _atomic_json(args.output, contract)
    workflows = contract["workflows"]
    if not isinstance(workflows, dict):
        raise ValueError("Generated authority contract has no workflow object")
    print(
        f"wrote Web authority {args.web_commit} with {len(workflows)} workflows "
        f"and {len(workflows) * len(CORE_SPECIES)} reference contracts plus General Pipeline "
        f"to {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
