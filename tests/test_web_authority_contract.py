"""Gate cross-repository Web authority drift field by field."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import sys
from datetime import datetime, timedelta
from pathlib import Path
from types import ModuleType, SimpleNamespace
from typing import Any

import pytest

from glycornascout.catalog import CORE_SPECIES, NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.web_authority import (
    compare_web_authority,
    scientific_equivalence_digest,
)

ROOT = Path(__file__).resolve().parents[1]
AUTHORITY = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"
SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"


def _script(name: str) -> ModuleType:
    path = ROOT / "scripts" / name
    module_name = f"glycornascout_test_{name.replace('-', '_').removesuffix('.py')}"
    spec = importlib.util.spec_from_file_location(module_name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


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


@pytest.mark.parametrize(
    ("change", "expected_path"),
    [
        (
            "parameter-default",
            "workflows.WGA-glycoRNA-profiling.parameters.fdr.default",
        ),
        (
            "reference-release",
            "workflows.WGA-glycoRNA-profiling.reference_matrix.mouse.sources.",
        ),
        ("result-field", "result_contract"),
        ("measure-unit", "result_contract"),
    ],
)
def test_current_web_source_gate_reports_independent_contract_changes(
    authority: dict[str, Any],
    monkeypatch: pytest.MonkeyPatch,
    change: str,
    expected_path: str,
) -> None:
    module = _script("verify-current-web-authority.py")
    changed = copy.deepcopy(authority)
    if change == "parameter-default":
        changed["workflows"]["WGA-glycoRNA-profiling"]["parameters"]["fdr"]["default"] = 0.01
    elif change == "reference-release":
        changed["workflows"]["WGA-glycoRNA-profiling"]["reference_matrix"]["mouse"]["sources"][0][
            "release"
        ] = "changed-release"
    elif change == "result-field":
        changed["result_contract"]["candidate_join_fields"].append("native_candidate_key")
    else:
        changed["result_contract"]["measure_units"]["WGA-glycoRNA-profiling"] = "raw_counts"
    monkeypatch.setattr(
        module,
        "_export_module",
        lambda: SimpleNamespace(build_contract=lambda root, source, commit, **kwargs: changed),
    )
    messages = module.verify(
        root=ROOT,
        commit="test-commit",
        authority_path=AUTHORITY,
        receipt_path=RECEIPT,
        snapshot_path=SNAPSHOT,
    )
    assert any(expected_path in message for message in messages), messages


def test_reviewed_web_authority_contract_has_a_bounded_freshness_gate(
    authority: dict[str, Any],
) -> None:
    module = _script("check-web-authority-contract.py")
    captured = datetime.fromisoformat(authority["authority"]["captured_at"])
    assert (
        module._freshness_errors(
            authority,
            max_age_hours=168,
            now=captured + timedelta(hours=1),
        )
        == []
    )
    stale = module._freshness_errors(
        authority,
        max_age_hours=168,
        now=captured + timedelta(hours=169),
    )
    assert any("stale" in error for error in stale)


def test_web_authority_is_versioned_and_does_not_overclaim_production(
    authority: dict[str, Any],
) -> None:
    metadata = authority["authority"]
    assert authority["schema_version"] == 2
    assert metadata["commit"] == "beb0b43d9ac92e8a34d321a958dc37c40a82afe5"
    assert metadata["worktree_state"] == "modified"
    assert len(metadata["worktree_patch_sha256"]) == 64
    assert metadata["worktree_status"]
    assert metadata["production_cutover"] is False
    assert metadata["production_equivalence_verified"] is True
    assert len(metadata["source_files"]) >= 10
    assert all(
        (record["committed_sha256"] is None or len(record["committed_sha256"]) == 64)
        and len(record["worktree_sha256"]) == 64
        for record in metadata["source_files"]
    )
    assert any(record["worktree_modified"] for record in metadata["source_files"])
    assert {record["committed_state"] for record in metadata["source_files"]} <= {
        "present",
        "untracked",
    }


def test_web_authority_covers_all_workflows_and_all_84_reference_contracts(
    authority: dict[str, Any],
) -> None:
    workflows = authority["workflows"]
    assert set(workflows) == {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}
    assert len(workflows) == 12
    assert sum(len(record["reference_matrix"]) for record in workflows.values()) == 84
    for record in workflows.values():
        assert set(record["reference_matrix"]) == set(CORE_SPECIES)
        for reference in record["reference_matrix"].values():
            assert reference["assembly"]
            assert reference["reference_snapshot"] == "unified-2026-11-07-v1"
            assert reference["sources"]


def test_web_authority_covers_the_general_pipeline_public_contract(
    authority: dict[str, Any],
) -> None:
    general = authority["general_pipeline"]
    assert general["public_id"] == "General Pipeline"
    assert general["route"] == "rna"
    assert general["analysis_levels"] == ["rna"]
    assert general["quantification_modes"] == [
        "enrichment_comparison",
        "abundance_detection",
    ]
    assert general["read_layouts"] == ["single_end", "paired_end"]
    assert general["conditions"] == ["input", "enriched"]
    assert general["execution_version"] == {
        "current": "cutadapt-em-v2",
        "legacy_saved_result_only": ["cutadapt-em-v1", "legacy-primary-v1"],
        "new_task_legacy_versions_allowed": False,
    }
    preprocessing = general["preprocessing"]
    assert preprocessing["default_preset"] == "none"
    assert preprocessing["presets"]["none"]["cutadapt"] == {
        "umi": {
            "source": "none",
            "read1_length": 0,
            "read2_length": 0,
            "separator": "_",
        },
        "passes": [],
    }
    rpal = preprocessing["presets"]["rpal-compatible"]
    assert rpal["cutadapt"]["umi"]["source"] == "r1_5prime"
    assert rpal["cutadapt"]["umi"]["read1_length"] == 12
    assert len(rpal["cutadapt"]["passes"]) == 2
    tolerance = general["parameters"]["em_tolerance"]
    assert tolerance["minimum"] == 0.0
    assert tolerance["maximum"] == 1.0
    assert tolerance["exclusive_min"] is True
    assert tolerance["exclusive_max"] is True
    assert general["parameter_defaults"]["enrichment_comparison"]["em_max_iterations"] == 30
    assert general["parameter_defaults"]["abundance_detection"]["minimum_tpm"] == 0.0
    assert general["reference"]["snapshot"] == "unified-2026-11-07-v1"
    assert general["reference"]["revision"] == "source-supported-v2"
    assert general["result_contract"]["units"]["count"] == (
        "fractional estimated molecules from EM candidate allocation"
    )


def test_web_authority_records_three_representative_comparison_cases(
    authority: dict[str, Any],
) -> None:
    cases = authority["comparison_cases"]
    assert {case["id"] for case in cases} == {
        "rna-level-wga-native-counts",
        "site-level-rt-stop-replicated-and-exact",
        "downstream-motif-full-meme-suite",
    }
    assert {case["kind"] for case in cases} == {
        "rna-workflow",
        "site-workflow",
        "downstream-tool",
    }
    assert all(case["inputs"] for case in cases)
    assert all(case["status"] == "passed" for case in cases)
    assert all(len(case["worker_receipt_sha256"]) == 64 for case in cases)
    by_kind = {case["kind"]: case for case in cases}
    assert by_kind["rna-workflow"]["public_id"] == "WGA-glycoRNA-profiling"
    assert by_kind["site-workflow"]["public_id"] == "GlycoRNA-RT-stop-mapping"
    assert by_kind["downstream-tool"]["tool"] == "motif"


def test_web_authority_freezes_and_links_the_equivalence_receipt(
    authority: dict[str, Any],
) -> None:
    receipt = _load(RECEIPT)
    evidence = authority["equivalence_evidence"]
    assert evidence["receipt_path"].endswith("equivalence-receipt.json")
    assert evidence["receipt_file_sha256"] == hashlib.sha256(RECEIPT.read_bytes()).hexdigest()
    assert evidence["scientific_receipt_sha256"] == scientific_equivalence_digest(receipt)
    assert evidence["production_cutover"] is False
    assert evidence["production_equivalence_verified"] is True
    receipt_case_hashes = {
        case["case_id"]: case["comparison"]["worker_receipt_sha256"] for case in receipt["cases"]
    }
    assert evidence["case_receipt_sha256"] == receipt_case_hashes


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


def test_comparator_detects_exclusive_bound_and_general_parameter_drift(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
) -> None:
    changed = copy.deepcopy(authority)
    changed["general_pipeline"]["parameters"]["em_tolerance"]["exclusive_max"] = False
    paths = [issue.path for issue in compare_web_authority(changed, snapshot)]
    assert any(path.endswith("em_tolerance.exclusive_max") for path in paths)

    changed_default = copy.deepcopy(authority)
    changed_default["general_pipeline"]["parameter_defaults"]["abundance_detection"][
        "minimum_tpm"
    ] = 1.0
    paths = [issue.path for issue in compare_web_authority(changed_default, snapshot)]
    assert any(
        path.endswith("parameter_defaults.abundance_detection.minimum_tpm") for path in paths
    )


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
        "package-general-runtime-boundary",
        "package-configuration-validation-boundary",
        "rpal-immutable-page-snapshot",
        "rfam-family-package-materialization",
    ]


def test_package_only_native_adaptation_is_hash_locked(
    authority: dict[str, Any],
    snapshot: dict[str, Any],
) -> None:
    assert "autobuild-general-reference-support" not in {
        record["id"] for record in authority["intentional_differences"]
    }
    assert compare_web_authority(authority, snapshot) == []

    missing = copy.deepcopy(snapshot)
    missing["intentional_differences"] = [
        record
        for record in missing["intentional_differences"]
        if record["id"] != "autobuild-general-reference-support"
    ]
    missing_paths = [difference.path for difference in compare_web_authority(authority, missing)]
    assert "native_sources.glycoserver/general_pipeline.py.package_sha256" in missing_paths

    changed_web_hash = copy.deepcopy(snapshot)
    adaptation = next(
        record
        for record in changed_web_hash["intentional_differences"]
        if record["id"] == "autobuild-general-reference-support"
    )
    adaptation["web_sha256"]["glycoserver/general_pipeline.py"] = "0" * 64
    changed_paths = [
        difference.path for difference in compare_web_authority(authority, changed_web_hash)
    ]
    assert "native_sources.glycoserver/general_pipeline.py.web_sha256" in changed_paths

    unreviewed = copy.deepcopy(snapshot)
    unreviewed["intentional_differences"].append(
        {"id": "unreviewed-package-change", "scope": "test", "reason": "test"}
    )
    unreviewed_paths = [
        difference.path for difference in compare_web_authority(authority, unreviewed)
    ]
    assert "intentional_differences.unreviewed-package-change" in unreviewed_paths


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
