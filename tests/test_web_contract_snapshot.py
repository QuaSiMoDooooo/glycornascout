"""Gate the public product against drift from its bundled Web science contract."""

from __future__ import annotations

import hashlib
import json
import runpy
from collections.abc import Callable
from pathlib import Path
from typing import Any, cast

import pytest

from glycornascout.catalog import CORE_SPECIES, NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.web_authority import scientific_equivalence_digest

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"
AUTHORITY = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"
EXPORTER = ROOT / "scripts/export-web-contract-snapshot.py"
SOURCE_LOCK_SHA256 = "afc769e4dddd686c4cfe54cf55cc9fa0412738dbaa4d3031c02e310fc83659b8"


def _builder() -> Callable[[], dict[str, Any]]:
    namespace = runpy.run_path(str(EXPORTER), run_name="glycornascout_web_contract_snapshot")
    return cast(Callable[[], dict[str, Any]], namespace["build_snapshot"])


@pytest.fixture(scope="module")
def generated_snapshot() -> dict[str, Any]:
    return _builder()()


def test_checked_in_snapshot_matches_the_packaged_contract(
    generated_snapshot: dict[str, Any],
) -> None:
    checked_in = json.loads(SNAPSHOT.read_text(encoding="utf-8"))
    assert checked_in == generated_snapshot


def test_snapshot_covers_all_public_workflows_and_core_plans(
    generated_snapshot: dict[str, Any],
) -> None:
    records = generated_snapshot["workflows"]
    assert isinstance(records, list)
    assert len(records) == len(NATIVE_TEMPLATE_WORKFLOWS) == 12

    public_ids = [record["public_id"] for record in records]
    pipeline_ids = [record["pipeline_id"] for record in records]
    assert len(set(public_ids)) == len(public_ids) == 12
    assert len(set(pipeline_ids)) == len(pipeline_ids) == 12
    assert set(public_ids) == {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}

    for record in records:
        source_plans = record["source_plans"]
        assert set(source_plans) == set(CORE_SPECIES)
        assert len(source_plans) == 7
        for plan in source_plans.values():
            assert plan["unpinned_count"] == 0
            assert plan["source_count"] == (
                plan["static_pinned_count"]
                + plan["dynamic_snapshot_count"]
                + plan["dynamic_observed_count"]
            )


def test_snapshot_pins_contract_hashes_and_representative_equivalence(
    generated_snapshot: dict[str, Any],
) -> None:
    assert generated_snapshot["source_lock_sha256"] == SOURCE_LOCK_SHA256
    assert generated_snapshot["web_production_equivalence_verified"] is True
    assert generated_snapshot["native_registry"]["production_cutover"] is False

    for name in (
        "web_authority_contract_sha256",
        "workflow_contract_sha256",
        "source_lock_sha256",
        "native_runtime_manifest_sha256",
    ):
        assert len(generated_snapshot[name]) == 64
    assert len(generated_snapshot["adapter_contract"]["contract_sha256"]) == 64
    assert len(generated_snapshot["native_registry"]["registry_sha256"]) == 64


def test_snapshot_binds_the_cross_runtime_receipt_evidence(
    generated_snapshot: dict[str, Any],
) -> None:
    receipt = json.loads(RECEIPT.read_text(encoding="utf-8"))
    authority = json.loads(AUTHORITY.read_text(encoding="utf-8"))
    evidence = generated_snapshot["web_equivalence_evidence"]
    assert evidence == authority["equivalence_evidence"]
    assert evidence["scientific_receipt_sha256"] == scientific_equivalence_digest(receipt)
    assert evidence["receipt_file_sha256"] == hashlib.sha256(RECEIPT.read_bytes()).hexdigest()
    assert generated_snapshot["web_comparison_cases"] == authority["comparison_cases"]
    assert len(generated_snapshot["web_comparison_cases"]) == 3


def test_snapshot_projects_the_general_pipeline_contract(
    generated_snapshot: dict[str, Any],
) -> None:
    authority = json.loads(AUTHORITY.read_text(encoding="utf-8"))
    assert generated_snapshot["schema_version"] == 2
    assert generated_snapshot["general_pipeline"] == authority["general_pipeline"]
    assert generated_snapshot["general_pipeline"]["execution_version"]["current"] == (
        "cutadapt-em-v2"
    )


def test_snapshot_declares_every_reviewed_web_adaptation(
    generated_snapshot: dict[str, Any],
) -> None:
    differences = generated_snapshot["intentional_differences"]
    assert isinstance(differences, list)
    assert [item["id"] for item in differences] == [
        "public-identity-redaction",
        "package-owned-adapter-overlays",
        "offline-source-compiler-adaptations",
        "cell21-optional-prepared-roles",
        "motif-rna-level-extension",
        "package-general-runtime-boundary",
        "package-configuration-validation-boundary",
        "rpal-immutable-page-snapshot",
        "rfam-family-package-materialization",
        "autobuild-general-reference-support",
    ]
    offline = next(
        item for item in differences if item["id"] == "offline-source-compiler-adaptations"
    )
    assert offline["paths"] == [
        "01-build-reference/script/augment-ev-sequence-sources.py",
        "01-build-reference/script/fetch-rpal-metadata.py",
        "01-build-reference/script/prepare-rfam-library.py",
    ]
    authority = json.loads(AUTHORITY.read_text(encoding="utf-8"))
    adaptation = next(
        item for item in differences if item["id"] == "autobuild-general-reference-support"
    )
    assert adaptation["package_only"] is True
    assert adaptation["paths"] == [
        "glycoserver/general_pipeline.py",
        "glycoserver/general_reference.py",
    ]
    assert adaptation["package_sha256"] == {
        path: generated_snapshot["native_source_hashes"][path] for path in adaptation["paths"]
    }
    assert adaptation["web_sha256"] == {
        path: authority["native_sources"][path]["web_sha256"] for path in adaptation["paths"]
    }
