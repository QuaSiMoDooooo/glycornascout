"""Validate frozen Web-to-wheel scientific equivalence evidence."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

from glycornascout.web_authority import scientific_equivalence_digest

ROOT = Path(__file__).resolve().parents[1]
AUTHORITY = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"


def _script(name: str) -> ModuleType:
    path = ROOT / "scripts" / name
    module_name = f"glycornascout_cross_runtime_{name.replace('-', '_').removesuffix('.py')}"
    specification = importlib.util.spec_from_file_location(module_name, path)
    assert specification is not None and specification.loader is not None
    module = importlib.util.module_from_spec(specification)
    sys.modules[module_name] = module
    specification.loader.exec_module(module)
    return module


def _load(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
    return payload


def test_checked_in_cross_runtime_receipt_and_contract_pass() -> None:
    validator = _script("validate-cross-runtime-receipt.py")
    receipt = _load(RECEIPT)
    authority = _load(AUTHORITY)
    assert validator.validate_receipt(receipt) == []
    assert (
        validator.validate_contract_link(
            receipt,
            authority,
            receipt_path=RECEIPT,
        )
        == []
    )
    evidence = authority["equivalence_evidence"]
    assert evidence["receipt_file_sha256"] == hashlib.sha256(RECEIPT.read_bytes()).hexdigest()
    assert evidence["scientific_receipt_sha256"] == scientific_equivalence_digest(receipt)
    assert authority["authority"]["production_cutover"] is False
    assert authority["authority"]["production_equivalence_verified"] is True


def test_scientific_digest_ignores_run_metadata_but_detects_science_changes() -> None:
    receipt = _load(RECEIPT)
    expected = scientific_equivalence_digest(receipt)
    volatile = copy.deepcopy(receipt)
    volatile["created_at"] = "2030-01-01T00:00:00+08:00"
    volatile["package"]["source_commit"] = "0" * 40
    volatile["package"]["wheel_filename"] = "different-name.whl"
    volatile["cases"][0]["execution"]["stdout_sha256"] = "1" * 64
    assert scientific_equivalence_digest(volatile) == expected

    changed = copy.deepcopy(receipt)
    changed["cases"][0]["scientific_receipt"]["candidate_count"] += 1
    assert scientific_equivalence_digest(changed) != expected


def test_numeric_tolerance_records_only_bounded_differences() -> None:
    comparator = _script("compare-web-wheel-equivalence.py")
    tolerated: list[dict[str, object]] = []
    assert (
        comparator._diff(
            {"p_value": "1.0000000000000002"},
            {"p_value": "1.0"},
            tolerated=tolerated,
        )
        == []
    )
    assert len(tolerated) == 1
    assert tolerated[0]["path"] == "$.p_value"
    assert tolerated[0]["absolute_difference"] <= 1e-15
    assert tolerated[0]["relative_difference"] <= 1e-12
    assert comparator._diff({"p_value": "1.0001"}, {"p_value": "1.0"})


def test_runtime_redactions_cover_isolated_wheel_source(
    tmp_path: Path,
) -> None:
    comparator = _script("compare-web-wheel-equivalence.py")
    wheel_runtime = tmp_path / "tmp-venv/lib/python3.11/site-packages/glycornascout/native-runtime"
    command = [
        str(tmp_path / "tmp-venv/bin/python"),
        "--source-root",
        str(wheel_runtime / "web/glycoserver"),
    ]
    replacements = comparator._redaction_map(
        web_root=tmp_path / "web",
        pipeline_root=tmp_path / "pipeline",
        package_root=ROOT,
        input_root=tmp_path / "input",
        tool_prefix=tmp_path / "tools",
        rscript=tmp_path / "Rscript",
        web_python=tmp_path / "web-python",
        wheel_python=tmp_path / "tmp-venv/bin/python",
        wheel_runtime=wheel_runtime,
        work_root=tmp_path / "work",
    )
    assert comparator._redact_payload(command, replacements) == [
        "<wheel-python>",
        "--source-root",
        "<wheel-runtime>/web/glycoserver",
    ]


def test_validator_rejects_overclaim_missing_case_and_path_leak() -> None:
    validator = _script("validate-cross-runtime-receipt.py")
    receipt = _load(RECEIPT)
    overclaimed = copy.deepcopy(receipt)
    overclaimed["production_cutover"] = True
    assert any("production cutover" in error for error in validator.validate_receipt(overclaimed))

    missing_case = copy.deepcopy(receipt)
    missing_case["cases"].pop()
    assert any("inventory" in error for error in validator.validate_receipt(missing_case))

    leaked = copy.deepcopy(receipt)
    leaked["verification_scope"] = "/mnt/private/web/source"
    assert any("absolute path" in error for error in validator.validate_receipt(leaked))

    missing_general_source = copy.deepcopy(receipt)
    missing_general_source["authority"]["source_hashes"].pop("general_em")
    assert any(
        "general_em" in error for error in validator.validate_receipt(missing_general_source)
    )


def test_contract_link_rejects_changed_scientific_output() -> None:
    validator = _script("validate-cross-runtime-receipt.py")
    receipt = _load(RECEIPT)
    authority = _load(AUTHORITY)
    changed = copy.deepcopy(receipt)
    changed["cases"][0]["scientific_receipt"]["candidate_count"] += 1
    errors = validator.validate_contract_link(
        changed,
        authority,
        receipt_path=RECEIPT,
    )
    assert any("digest" in error for error in errors)
