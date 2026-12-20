#!/usr/bin/env python3
# Purpose: Validate representative Web-to-wheel scientific equivalence evidence
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-20
"""Validate a checked-in cross-runtime scientific equivalence receipt."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import Any

from glycornascout.web_authority import scientific_equivalence_digest

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"
DEFAULT_AUTHORITY = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
EXPECTED_WEB_COMMIT = "beb0b43d9ac92e8a34d321a958dc37c40a82afe5"
EXPECTED_CASES = {
    "rna-level-wga-native-counts": "rna-workflow",
    "site-level-rt-stop-replicated-and-exact": "site-workflow",
    "downstream-motif-full-meme-suite": "downstream-tool",
}
REQUIRED_SOURCE_KEYS = {
    "general_alignment_records",
    "general_em",
    "general_pipeline",
    "general_preprocessing",
    "general_reference",
    "general_tools",
    "motif_analysis",
    "probability",
    "rt_stop_r_model",
    "rt_stop_statistics",
    "wga_analysis",
    "wga_annotations",
}


def _canonical_sha256(payload: object) -> str:
    encoded = json.dumps(
        payload,
        ensure_ascii=True,
        separators=(",", ":"),
        sort_keys=True,
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _object(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"Receipt must be a JSON object: {path}")
    return payload


def _mapping(value: object, path: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ValueError(f"{path} must be an object")
    return {str(key): item for key, item in value.items()}


def _records(value: object, path: str) -> list[dict[str, Any]]:
    if not isinstance(value, list):
        raise ValueError(f"{path} must be an array")
    result = []
    for index, item in enumerate(value):
        result.append(_mapping(item, f"{path}[{index}]"))
    return result


def _sensitive_paths(value: object, path: str = "$") -> list[str]:
    findings: list[str] = []
    if isinstance(value, dict):
        for key, item in value.items():
            findings.extend(_sensitive_paths(item, f"{path}.{key}"))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            findings.extend(_sensitive_paths(item, f"{path}[{index}]"))
    elif isinstance(value, str) and (
        value.startswith("/mnt/")
        or value.startswith("/home/")
        or value.startswith("/tmp/")
        or re.match(r"^[A-Za-z]:\\\\", value)
    ):
        findings.append(f"{path}: absolute path leaked into public receipt")
    return findings


def _validate_case(case: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    case_id = case.get("case_id")
    expected_kind = EXPECTED_CASES.get(str(case_id))
    if expected_kind is None:
        return [f"unexpected case id: {case_id}"]
    if case.get("kind") != expected_kind:
        errors.append(f"{case_id}: kind must be {expected_kind}")
    if case.get("status") != "passed":
        errors.append(f"{case_id}: status must be passed")
    comparison = _mapping(case.get("comparison"), f"cases.{case_id}.comparison")
    if comparison.get("passed") is not True or comparison.get("differences") != []:
        errors.append(f"{case_id}: comparison must pass with no differences")
    if comparison.get("numeric_absolute_tolerance") != 1e-15:
        errors.append(f"{case_id}: numeric absolute tolerance must be 1e-15")
    if comparison.get("numeric_relative_tolerance") != 1e-12:
        errors.append(f"{case_id}: numeric relative tolerance must be 1e-12")
    tolerated = _records(
        comparison.get("tolerated_differences"),
        f"cases.{case_id}.comparison.tolerated_differences",
    )
    for index, difference in enumerate(tolerated):
        path = f"cases.{case_id}.comparison.tolerated_differences[{index}]"
        if not difference.get("path"):
            errors.append(f"{path}: path is missing")
        absolute = difference.get("absolute_difference")
        relative = difference.get("relative_difference")
        if not isinstance(absolute, (int, float)) or absolute < 0 or absolute > 1e-15:
            errors.append(f"{path}: absolute difference exceeds the accepted tolerance")
        if not isinstance(relative, (int, float)) or relative < 0 or relative > 1e-12:
            errors.append(f"{path}: relative difference exceeds the accepted tolerance")
    scientific = _mapping(
        case.get("scientific_receipt"),
        f"cases.{case_id}.scientific_receipt",
    )
    if comparison.get("worker_receipt_sha256") != _canonical_sha256(scientific):
        errors.append(f"{case_id}: worker receipt hash mismatch")
    execution = _mapping(case.get("execution"), f"cases.{case_id}.execution")
    if execution.get("isolation") != "separate Python processes with empty PYTHONPATH":
        errors.append(f"{case_id}: worker isolation contract mismatch")
    for runtime in ("web", "wheel"):
        record = _mapping(execution.get(runtime), f"cases.{case_id}.execution.{runtime}")
        if record.get("exit_code") != 0:
            errors.append(f"{case_id}: {runtime} worker exit code must be zero")
        if not record.get("command"):
            errors.append(f"{case_id}: {runtime} worker command is missing")
    if case_id == "rna-level-wga-native-counts":
        if scientific.get("candidate_count") != 6:
            errors.append("RNA case must recover six candidates")
        matrix = _mapping(scientific.get("matrix"), "rna.matrix")
        if matrix.get("rows") != 1302 or len(scientific.get("evidence", [])) != 14:
            errors.append("RNA case must execute the complete 1,302/14 native count universe")
        if scientific.get("candidate_set_matches_sealed_native_result") is not True:
            errors.append("RNA case candidate set must match the sealed native result")
    elif case_id == "site-level-rt-stop-replicated-and-exact":
        audit = _mapping(scientific.get("audit"), "rt-stop.audit")
        methods = _mapping(audit.get("method_counts"), "rt-stop.audit.method_counts")
        if methods.get("edgeR quasi-likelihood", 0) < 1:
            errors.append("RT-stop case did not execute edgeR")
        if methods.get("Exact RT-stop rate test", 0) < 1:
            errors.append("RT-stop case did not execute the exact test")
        candidates = _records(scientific.get("candidates"), "rt-stop.candidates")
        if len(candidates) != 2 or any(
            row.get("coordinate_system") != "0-based half-open" for row in candidates
        ):
            errors.append("RT-stop candidate coordinates are incomplete")
    else:
        if not scientific.get("fimo"):
            errors.append("Motif case has no FIMO scientific output")
        if int(scientific.get("hit_total", 0)) < 1:
            errors.append("Motif case has no motif hits")
        tools = _mapping(scientific.get("provenance"), "motif.provenance")
        software = _mapping(tools.get("software"), "motif.provenance.software")
        if not {"ame", "fimo", "streme"}.issubset(software):
            errors.append("Motif case omitted external software versions")
    return errors


def validate_receipt(
    receipt: dict[str, Any],
    *,
    expected_web_commit: str = EXPECTED_WEB_COMMIT,
) -> list[str]:
    """Return every contract or evidence error in one equivalence receipt."""
    errors: list[str] = []
    if receipt.get("schema_version") != 1:
        errors.append("schema_version must be 1")
    if receipt.get("receipt_kind") != "web-wheel-representative-scientific-equivalence":
        errors.append("receipt_kind is invalid")
    if receipt.get("status") != "passed":
        errors.append("receipt status must be passed")
    if receipt.get("production_cutover") is not False:
        errors.append("receipt must not claim production cutover")
    if receipt.get("production_equivalence_verified") is not True:
        errors.append("receipt must verify representative scientific equivalence")
    authority = _mapping(receipt.get("authority"), "authority")
    if authority.get("commit") != expected_web_commit:
        errors.append(f"authority.commit must be {expected_web_commit}")
    if not authority.get("pipeline_revision"):
        errors.append("authority.pipeline_revision is missing")
    package = _mapping(receipt.get("package"), "package")
    if package.get("distribution") != "glycornascout" or package.get("version") != "0.1.0":
        errors.append("package identity must be glycornascout 0.1.0")
    source_hashes = _mapping(authority.get("source_hashes"), "authority.source_hashes")
    missing_sources = sorted(REQUIRED_SOURCE_KEYS - set(source_hashes))
    if missing_sources:
        errors.append(
            "source_hashes is missing scientific source files: " + ", ".join(missing_sources)
        )
    payload_hashes: dict[str, object] = {}
    for name, raw in source_hashes.items():
        record = _mapping(raw, f"authority.source_hashes.{name}")
        if record.get("web") != record.get("wheel"):
            errors.append(f"source_hashes.{name}: Web and wheel hashes differ")
        payload_hashes[name] = record.get("wheel")
    if package.get("scientific_payload_sha256") != _canonical_sha256(payload_hashes):
        errors.append("package.scientific_payload_sha256 does not match source_hashes")
    cases = _records(receipt.get("cases"), "cases")
    by_id: dict[str, dict[str, Any]] = {}
    for case in cases:
        case_id = str(case.get("case_id"))
        if case_id in by_id:
            errors.append(f"duplicate case: {case_id}")
        by_id[case_id] = case
        errors.extend(_validate_case(case))
    if set(by_id) != set(EXPECTED_CASES):
        errors.append(
            f"case inventory differs: expected={sorted(EXPECTED_CASES)}; actual={sorted(by_id)}"
        )
    limitations = receipt.get("limitations")
    if (
        not isinstance(limitations, list)
        or not limitations
        or any(not isinstance(item, str) or not item.strip() for item in limitations)
    ):
        errors.append("limitations must be explicit")
    errors.extend(_sensitive_paths(receipt))
    return errors


def validate_contract_link(
    receipt: dict[str, Any],
    authority: dict[str, Any],
    *,
    receipt_path: Path,
) -> list[str]:
    """Validate that a receipt is the same scientific evidence frozen in the contract."""
    errors: list[str] = []
    metadata = _mapping(authority.get("authority"), "authority")
    evidence = _mapping(authority.get("equivalence_evidence"), "equivalence_evidence")
    package = _mapping(receipt.get("package"), "package")
    if metadata.get("production_cutover") is not False:
        errors.append("authority contract must not claim production cutover")
    if metadata.get("production_equivalence_verified") is not True:
        errors.append("authority contract must record representative equivalence")
    try:
        digest = scientific_equivalence_digest(receipt)
    except ValueError as failure:
        return [*errors, str(failure)]
    if evidence.get("scientific_receipt_sha256") != digest:
        errors.append("authority evidence digest differs from the cross-runtime receipt")
    if evidence.get("package_scientific_payload_sha256") != package.get(
        "scientific_payload_sha256"
    ):
        errors.append("authority evidence and receipt package payload hashes differ")
    receipt_cases = {
        str(case.get("case_id")): _mapping(
            case.get("comparison"),
            f"cases.{case.get('case_id')}.comparison",
        ).get("worker_receipt_sha256")
        for case in _records(receipt.get("cases"), "cases")
    }
    if evidence.get("case_receipt_sha256") != receipt_cases:
        errors.append("authority case hashes differ from the cross-runtime receipt")
    contract_cases = _records(authority.get("comparison_cases"), "comparison_cases")
    contract_hashes = {
        str(case.get("id")): case.get("worker_receipt_sha256") for case in contract_cases
    }
    if contract_hashes != receipt_cases:
        errors.append("authority comparison cases differ from the cross-runtime receipt")
    if receipt_path.resolve() == DEFAULT_RECEIPT.resolve():
        actual_sha256 = hashlib.sha256(receipt_path.read_bytes()).hexdigest()
        if evidence.get("receipt_file_sha256") != actual_sha256:
            errors.append("checked-in receipt file SHA-256 differs from the authority contract")
    return errors


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=DEFAULT_RECEIPT)
    parser.add_argument("--authority", type=Path, default=DEFAULT_AUTHORITY)
    parser.add_argument("--expected-web-commit", default=EXPECTED_WEB_COMMIT)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        receipt = _object(args.receipt.resolve())
        authority = _object(args.authority.resolve())
        errors = validate_receipt(
            receipt,
            expected_web_commit=args.expected_web_commit,
        )
        errors.extend(
            validate_contract_link(
                receipt,
                authority,
                receipt_path=args.receipt.resolve(),
            )
        )
    except (OSError, ValueError, json.JSONDecodeError) as failure:
        print(f"Cross-runtime receipt validation failed: {failure}")
        return 2
    if errors:
        for message in errors:
            print(message)
        print(f"Invalid cross-runtime equivalence receipt: {args.receipt}")
        return 1
    print(
        f"verified cross-runtime receipt: {args.receipt}; "
        f"cases={len(receipt['cases'])}; production_cutover=false"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
