"""Gate cross-repository Web authority drift field by field."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

from glycornascout.catalog import CORE_SPECIES, WORKFLOWS
from glycornascout.web_authority import compare_web_authority

ROOT = Path(__file__).resolve().parents[1]
AUTHORITY = ROOT / "contracts/web-authority/2026-12-13/f1a17d4e/contract.json"
SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"


def _load(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
    return payload


@pytest.fixture(scope="module")
def authority() -> dict[str, Any]:
    return _load(AUTHORITY)


@pytest.fixture(scope="module")
def snapshot() -> dict[str, Any]:
    return _load(SNAPSHOT)


def test_web_authority_matches_every_checked_in_package_contract(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
) -> None:
    assert compare_web_authority(authority, snapshot) == []


def test_web_authority_is_versioned_and_does_not_overclaim_production(
    authority: dict[str, Any],
) -> None:
    metadata = authority["authority"]
    assert metadata["commit"] == "f1a17d4e858e4bb3eb7cfc7e24b42adeabcaadc9"
    assert metadata["worktree_state"] == "modified"
    assert len(metadata["worktree_patch_sha256"]) == 64
    assert metadata["worktree_status"]
    assert metadata["production_cutover"] is False
    assert metadata["production_equivalence_verified"] is False
    assert len(metadata["source_files"]) >= 10
    assert all(
        (record["committed_sha256"] is None or len(record["committed_sha256"]) == 64)
        and len(record["worktree_sha256"]) == 64
        for record in metadata["source_files"]
    )
    assert any(record["worktree_modified"] for record in metadata["source_files"])
    assert any(record["committed_state"] == "untracked" for record in metadata["source_files"])


def test_web_authority_covers_all_workflows_and_all_84_reference_contracts(
    authority: dict[str, Any],
) -> None:
    workflows = authority["workflows"]
    assert set(workflows) == {workflow.public_id for workflow in WORKFLOWS}
    assert len(workflows) == 12
    assert sum(len(record["reference_matrix"]) for record in workflows.values()) == 84
    for record in workflows.values():
        assert set(record["reference_matrix"]) == set(CORE_SPECIES)
        for reference in record["reference_matrix"].values():
            assert reference["assembly"]
            assert reference["reference_snapshot"] == "unified-2026-11-07-v1"
            assert reference["sources"]


def test_web_authority_records_three_representative_comparison_cases(
    authority: dict[str, Any],
) -> None:
    cases = authority["comparison_cases"]
    assert {case["kind"] for case in cases} == {
        "rna-workflow",
        "site-workflow",
        "downstream-tool",
    }
    assert all(case["inputs"] for case in cases)
    by_kind = {case["kind"]: case for case in cases}
    assert by_kind["rna-workflow"]["public_id"] == "WGA-glycoRNA-profiling"
    assert by_kind["site-workflow"]["public_id"] == "GlycoRNA-RT-stop-mapping"
    assert by_kind["downstream-tool"]["tool"] == "motif"


@pytest.mark.parametrize(
    ("mutate", "expected_path"),
    [
        (
            lambda value: value["workflows"]["WGA-glycoRNA-profiling"]["parameters"][
                "fdr"
            ].__setitem__("default", 0.01),
            "workflows.WGA-glycoRNA-profiling.parameters.fdr.default",
        ),
        (
            lambda value: value["workflows"]["WGA-glycoRNA-profiling"]["reference_matrix"]["mouse"][
                "sources"
            ][0].__setitem__("release", "changed-release"),
            ("workflows.WGA-glycoRNA-profiling.reference_matrix.mouse.sources."),
        ),
        (
            lambda value: value["result_contract"]["candidate_join_fields"].append(
                "native_candidate_key"
            ),
            "result_contract",
        ),
        (
            lambda value: value["result_contract"]["measure_units"].__setitem__(
                "WGA-glycoRNA-profiling", "raw_counts"
            ),
            "result_contract",
        ),
    ],
)
def test_mutated_web_baselines_fail_with_an_actionable_path(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
    mutate: Any,
    expected_path: str,
) -> None:
    changed = copy.deepcopy(authority)
    mutate(changed)
    differences = compare_web_authority(changed, snapshot)
    messages = [difference.path for difference in differences]
    assert any(path.startswith(expected_path) for path in messages), messages


def test_web_authority_declares_every_exception_from_the_web_baseline(
    authority: dict[str, Any],
) -> None:
    differences = authority["intentional_differences"]
    assert [record["id"] for record in differences] == [
        "public-identity-redaction",
        "package-owned-adapter-overlays",
        "offline-source-compiler-adaptations",
        "cell21-optional-prepared-roles",
        "motif-rna-level-extension",
        "rpal-immutable-page-snapshot",
        "rfam-family-package-materialization",
    ]


def test_web_authority_records_the_online_rpal_snapshot_contract(
    authority: dict[str, Any],
) -> None:
    workflow = authority["workflows"]["rPAL-seq"]
    rpal = next(
        source
        for source in workflow["reference_matrix"]["fruit-fly"]["sources"]
        if source["source_id"] == "rnacentral-metadata-pages"
    )
    assert rpal["release"] == "ebi-2026-11-07-v1"
    assert rpal["snapshot"] == "ebi-2026-11-07-v1"
    assert rpal["checksum_status"] == "snapshot"


def test_web_authority_uses_public_parameter_projection_and_rfam_contract(
    authority: dict[str, Any],
) -> None:
    scoops = authority["workflows"]["SCOOPS-seq"]["parameters"]
    assert set(scoops) == {"log2fc", "replicate_count"}
    surface = authority["workflows"]["Surface-FISHseq"]["parameters"]
    assert set(surface) == {"pbmc_alpha", "pbmc_log2fc", "trim_window_quality"}
    rfam = next(
        source
        for source in authority["workflows"]["SPCgRNA-N-glycoRNA"]["reference_matrix"][
            "arabidopsis"
        ]["sources"]
        if source["source_id"] == "rfam-family-fastas"
    )
    assert rfam["member_source_count"] == 118
    assert len(rfam["member_source_ids_sha256"]) == 64
