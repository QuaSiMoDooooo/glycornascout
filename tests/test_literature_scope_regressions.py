"""Keep Cell21 single-pair inference and rPAL single-set description regressions."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path
from types import SimpleNamespace

from glycornascout.runtime import RuntimePaths, activated_runtime

ROOT = Path(__file__).resolve().parents[1]


def _bundled_runtime(tmp_path: Path) -> RuntimePaths:
    root = ROOT / "src/glycornascout/resources/native-runtime"
    return RuntimePaths(
        project_root=tmp_path / "runtime-project",
        pipeline_root=tmp_path / "pipeline",
        webserver_root=root / "web",
        unified_root=root / "unified",
        registry_directory=root / "registry",
        python_executable=Path(sys.executable),
        environment_prefix=Path(sys.prefix),
        source="test",
    )


def _sample(sample_id: str, condition: str, group: str = "human-1") -> dict[str, str]:
    return {
        "sample_id": sample_id,
        "run_id": sample_id,
        "group_id": group,
        "condition": condition,
        "replicate_id": "1",
        "species": "human",
    }


def test_cell21_single_pair_keeps_exact_rt_stop_test(tmp_path: Path) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        statistics = importlib.import_module("glycoserver.cell21_statistics")
        design = importlib.import_module("glycoserver.replicate_design")
        samples = [
            _sample("input-1", "Input"),
            _sample("enriched-1", "Enriched"),
        ]

        assert statistics.has_replication(samples) is False
        plan = design.comparisons({"pipeline_id": "cell21", "samples": samples})

    assert len(plan) == 1
    assert plan[0]["method"] == statistics.EXACT_METHOD
    assert plan[0]["status"] == "read_level"
    assert plan[0]["condition_counts"] == {"Input": 1, "Enriched": 1}


def test_rpal_single_complete_set_stays_descriptive(tmp_path: Path) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        design = importlib.import_module("glycoserver.replicate_design")
        runtime = importlib.import_module("glycoserver.replicate_runtime")
        samples = [
            _sample("input-1", "Input", "donor-1"),
            _sample("ip-1", "IP", "donor-1"),
            _sample("control-1", "Control", "donor-1"),
        ]

        plan = design.comparisons({"pipeline_id": "rpal", "samples": samples})
        cohort = SimpleNamespace(
            rows=[
                {
                    **sample,
                    "cohort": "user-defined-rpal",
                    "replicate": sample["replicate_id"],
                }
                for sample in samples
            ]
        )
        selected_rna = runtime.rpal_rna_rows(cohort)
        selected_site = runtime.rpal_site_rows(cohort)

    assert {entry["method"] for entry in plan} == {
        "Paired DESeq2",
        "Paired limma",
    }
    assert {entry["status"] for entry in plan} == {"descriptive"}
    assert {row["sample_id"] for row in selected_rna} == {
        "input-1",
        "ip-1",
        "control-1",
    }
    assert {row["sample_id"] for row in selected_site} == {"input-1", "ip-1"}
    assert [comparison.status for comparison in cohort.rpal_rna_comparisons] == ["descriptive"]
    assert [comparison.status for comparison in cohort.rpal_site_comparisons] == ["descriptive"]
