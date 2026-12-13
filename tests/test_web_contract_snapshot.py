"""Gate the public product against drift from its bundled Web science contract."""

from __future__ import annotations

import json
import runpy
from collections.abc import Callable
from pathlib import Path
from typing import Any, cast

import pytest

from glycornascout.catalog import CORE_SPECIES, WORKFLOWS

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"
EXPORTER = ROOT / "scripts/export-web-contract-snapshot.py"
SOURCE_LOCK_SHA256 = "19aa051d6986b53c9c1aa075a7a5cf1410abb19904d2c322fd335fec71cc13d8"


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
    assert len(records) == len(WORKFLOWS) == 12

    public_ids = [record["public_id"] for record in records]
    pipeline_ids = [record["pipeline_id"] for record in records]
    assert len(set(public_ids)) == len(public_ids) == 12
    assert len(set(pipeline_ids)) == len(pipeline_ids) == 12
    assert set(public_ids) == {workflow.public_id for workflow in WORKFLOWS}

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


def test_snapshot_pins_contract_hashes_without_claiming_production_equivalence(
    generated_snapshot: dict[str, Any],
) -> None:
    assert generated_snapshot["source_lock_sha256"] == SOURCE_LOCK_SHA256
    assert generated_snapshot["web_production_equivalence_verified"] is False
    assert generated_snapshot["native_registry"]["production_cutover"] is False

    for name in (
        "workflow_contract_sha256",
        "source_lock_sha256",
        "native_runtime_manifest_sha256",
    ):
        assert len(generated_snapshot[name]) == 64
    assert len(generated_snapshot["adapter_contract"]["contract_sha256"]) == 64
    assert len(generated_snapshot["native_registry"]["registry_sha256"]) == 64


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
        "rpal-immutable-page-snapshot",
        "rfam-family-package-materialization",
    ]
    offline = next(
        item for item in differences if item["id"] == "offline-source-compiler-adaptations"
    )
    assert offline["paths"] == [
        "01-build-reference/script/augment-ev-sequence-sources.py",
        "01-build-reference/script/fetch-rpal-metadata.py",
        "01-build-reference/script/prepare-rfam-library.py",
    ]
