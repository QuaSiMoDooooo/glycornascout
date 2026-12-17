"""Exercise dynamic SCOOPS normalization in the packaged adapter and converter."""

from __future__ import annotations

import importlib
import importlib.util
import json
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

from glycornascout.runtime import RuntimePaths, activated_runtime

ROOT = Path(__file__).resolve().parents[1]
SCOOPS_ADAPTER = ROOT / "src/glycornascout/resources/adapters/scoops/cohort-analysis.py"


def _load_scoops_runtime() -> ModuleType:
    adapter = SCOOPS_ADAPTER.parent
    common = adapter.parent / "common"
    sys.path[:0] = [str(adapter), str(common)]
    try:
        spec = importlib.util.spec_from_file_location(
            "test_scoops_replicate_runtime",
            adapter / "replicate_runtime.py",
        )
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(adapter))
        sys.path.remove(str(common))


@pytest.fixture(scope="module")
def scoops_runtime() -> ModuleType:
    return _load_scoops_runtime()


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


def _dynamic_fixture(
    input_count: int,
    capture_count: int,
) -> tuple[Any, list[dict[str, str]], list[str], list[str]]:
    pd = pytest.importorskip("pandas")
    inputs = [f"input-{index}" for index in range(1, input_count + 1)]
    captures = [f"scoops-{index}" for index in range(1, capture_count + 1)]
    columns = [*inputs, *captures]
    data: list[list[float]] = [[100.0] * len(columns) for _ in range(7)]
    for _ in range(3):
        data.append([10.0] * input_count + [200.0] * capture_count)
    transcript_ids = [f"background-{index}" for index in range(1, 8)] + [
        f"target-{index}" for index in range(1, 4)
    ]
    matrix = pd.DataFrame(data, index=transcript_ids, columns=columns)
    matrix.index.name = "transcript_id"
    rows = [{"sample": sample, "group_id": "WT", "condition": "Input"} for sample in inputs] + [
        {"sample": sample, "group_id": "WT", "condition": "SCOOPS"} for sample in captures
    ]
    return matrix, rows, inputs, captures


@pytest.mark.parametrize(
    ("input_count", "capture_count"),
    [(1, 1), (2, 2), (3, 3), (5, 5), (3, 5)],
)
def test_shared_statistics_supports_dynamic_group_library_counts(
    scoops_runtime: ModuleType,
    input_count: int,
    capture_count: int,
) -> None:
    matrix, rows, inputs, captures = _dynamic_fixture(input_count, capture_count)
    calls, normalization = scoops_runtime.scoops_statistics(
        matrix,
        rows,
        {"log2fc": 2.0, "replicate_count": 50.0},
    )

    targets = calls.loc[calls["transcript_id"].str.startswith("target-")]
    backgrounds = calls.loc[calls["transcript_id"].str.startswith("background-")]
    assert targets["high_confidence"].all()
    assert not backgrounds["high_confidence"].any()
    assert normalization["samples"] == [*inputs, *captures]
    assert normalization["library_factors"] == pytest.approx([1.0] * (input_count + capture_count))
    assert normalization["shared_transcripts"] == len(matrix)
    assert normalization["thresholds"] == {"log2fc": 2.0, "replicate_count": 50.0}
    assert normalization["groups"] == {"WT": {"Input": inputs, "SCOOPS": captures}}


def test_shared_statistics_uses_all_task_libraries_for_multiple_groups(
    scoops_runtime: ModuleType,
) -> None:
    pd = pytest.importorskip("pandas")
    columns = [
        "wt-input-1",
        "wt-input-2",
        "wt-scoops-1",
        "ko-input-1",
        "ko-scoops-1",
        "ko-scoops-2",
    ]
    data = [[100.0] * len(columns) for _ in range(7)]
    data.extend(
        [
            [10.0, 10.0, 200.0, 10.0, 200.0, 200.0],
            [10.0, 10.0, 200.0, 10.0, 200.0, 200.0],
            [10.0, 10.0, 200.0, 10.0, 200.0, 200.0],
        ]
    )
    matrix = pd.DataFrame(
        data,
        index=[
            *(f"background-{index}" for index in range(1, 8)),
            *(f"target-{index}" for index in range(1, 4)),
        ],
        columns=columns,
    )
    rows = [
        {"sample": "wt-input-1", "group_id": "WT", "condition": "Input"},
        {"sample": "wt-input-2", "group_id": "WT", "condition": "Input"},
        {"sample": "wt-scoops-1", "group_id": "WT", "condition": "SCOOPS"},
        {"sample": "ko-input-1", "group_id": "KO", "condition": "Input"},
        {"sample": "ko-scoops-1", "group_id": "KO", "condition": "SCOOPS"},
        {"sample": "ko-scoops-2", "group_id": "KO", "condition": "SCOOPS"},
    ]

    calls, normalization = scoops_runtime.scoops_statistics(
        matrix,
        rows,
        {"log2fc": 2.0, "replicate_count": 50.0},
    )

    selected = calls.loc[
        calls["high_confidence"] & calls["transcript_id"].str.startswith("target-")
    ]
    assert set(selected["group_id"]) == {"WT", "KO"}
    assert set(selected["transcript_id"]) == {"target-1", "target-2", "target-3"}
    assert normalization["samples"] == columns
    assert normalization["library_factors"] == pytest.approx([1.0] * len(columns))
    assert normalization["groups"] == {
        "WT": {"Input": ["wt-input-1", "wt-input-2"], "SCOOPS": ["wt-scoops-1"]},
        "KO": {"Input": ["ko-input-1"], "SCOOPS": ["ko-scoops-1", "ko-scoops-2"]},
    }


def test_shared_statistics_applies_capture_threshold_to_every_scoops_library(
    scoops_runtime: ModuleType,
) -> None:
    pd = pytest.importorskip("pandas")
    columns = ["input-1", "input-2", "scoops-1", "scoops-2"]
    data = [[100.0] * len(columns) for _ in range(7)]
    data.extend(
        [
            [10.0, 10.0, 200.0, 200.0],
            [10.0, 10.0, 200.0, 20.0],
        ]
    )
    matrix = pd.DataFrame(
        data,
        index=[
            *(f"background-{index}" for index in range(1, 8)),
            "passes-all",
            "fails-one-capture",
        ],
        columns=columns,
    )
    rows = [
        {"sample": "input-1", "group_id": "WT", "condition": "Input"},
        {"sample": "input-2", "group_id": "WT", "condition": "Input"},
        {"sample": "scoops-1", "group_id": "WT", "condition": "SCOOPS"},
        {"sample": "scoops-2", "group_id": "WT", "condition": "SCOOPS"},
    ]

    calls, _ = scoops_runtime.scoops_statistics(
        matrix,
        rows,
        {"log2fc": 2.0, "replicate_count": 50.0},
    )
    indexed = calls.set_index("transcript_id")

    assert bool(indexed.loc["passes-all", "high_confidence"])
    assert not bool(indexed.loc["fails-one-capture", "high_confidence"])


def test_shared_statistics_rejects_missing_or_unknown_group_conditions(
    scoops_runtime: ModuleType,
) -> None:
    pd = pytest.importorskip("pandas")
    parameters = {"log2fc": 2.0, "replicate_count": 50.0}
    with pytest.raises(ValueError, match="requires Input and SCOOPS"):
        scoops_runtime.scoops_statistics(
            pd.DataFrame({"a": [1.0]}, index=["tx"]),
            [{"sample": "a", "group_id": "WT", "condition": "Input"}],
            parameters,
        )
    with pytest.raises(ValueError, match="Input or SCOOPS condition"):
        scoops_runtime.scoops_statistics(
            pd.DataFrame({"a": [1.0], "b": [2.0], "c": [3.0]}, index=["tx"]),
            [
                {"sample": "a", "group_id": "WT", "condition": "Input"},
                {"sample": "b", "group_id": "WT", "condition": "SCOOPS"},
                {"sample": "c", "group_id": "WT", "condition": "Other"},
            ],
            parameters,
        )


def test_shared_statistics_rejects_duplicate_samples_invalid_counts_and_shared_absence(
    scoops_runtime: ModuleType,
) -> None:
    pd = pytest.importorskip("pandas")
    parameters = {"log2fc": 2.0, "replicate_count": 50.0}
    with pytest.raises(ValueError, match="distinct sample identifiers"):
        scoops_runtime.scoops_statistics(
            pd.DataFrame({"a": [1.0]}, index=["tx"]),
            [
                {"sample": "a", "group_id": "WT", "condition": "Input"},
                {"sample": "a", "group_id": "WT", "condition": "SCOOPS"},
            ],
            parameters,
        )
    with pytest.raises(ValueError, match="Invalid SCOOPS transcript counts"):
        scoops_runtime.scoops_statistics(
            pd.DataFrame({"a": [-1.0], "b": [2.0]}, index=["tx"]),
            [
                {"sample": "a", "group_id": "WT", "condition": "Input"},
                {"sample": "b", "group_id": "WT", "condition": "SCOOPS"},
            ],
            parameters,
        )
    with pytest.raises(ValueError, match="needs transcripts detected in every included library"):
        scoops_runtime.scoops_statistics(
            pd.DataFrame({"a": [1.0, 0.0], "b": [0.0, 1.0]}, index=["tx-1", "tx-2"]),
            [
                {"sample": "a", "group_id": "WT", "condition": "Input"},
                {"sample": "b", "group_id": "WT", "condition": "SCOOPS"},
            ],
            parameters,
        )


def test_cohort_scoops_writes_only_the_shared_count_matrix(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pd = pytest.importorskip("pandas")
    root = SCOOPS_ADAPTER.parent
    common = root.parent / "common"
    sys.path[:0] = [str(root), str(common)]
    try:
        spec = importlib.util.spec_from_file_location(
            "test_scoops_cohort_adapter",
            SCOOPS_ADAPTER,
        )
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(root))
        sys.path.remove(str(common))

    matrix = pd.DataFrame({"s1": [10], "s2": [200]}, index=["tx"])
    matrix.index.name = "feature_id"
    cohort = module.Cohort.__new__(module.Cohort)
    cohort.rows = [
        {"sample": "s1", "assay": "scoops"},
        {"sample": "s2", "assay": "scoops"},
    ]
    cohort.out = tmp_path
    cohort.dest = tmp_path / "cohort"
    cohort.dest.mkdir()
    calls: list[tuple[list[dict[str, str]], str]] = []

    def group_matrix(rows: list[dict[str, str]], name: str) -> Any:
        calls.append((rows, name))
        matrix.to_csv(cohort.dest / f"{name}.counts.tsv", sep="\t")
        return matrix

    monkeypatch.setattr(cohort, "group_matrix", group_matrix)
    cohort.scoops()

    assert calls == [(cohort.rows, "scoops")]
    assert (cohort.dest / "scoops.counts.tsv").is_file()
    assert not (cohort.dest / "scoops-transcripts.tsv").exists()
    assert not (cohort.dest / "heprna-candidates.tsv").exists()
    assert not (cohort.dest / "normalization.json").exists()

    cohort.rows = [{"sample": "crispr", "assay": "crispr"}]
    with pytest.raises(ValueError, match="excludes CRISPR"):
        cohort.scoops()


def test_result_converter_uses_shared_group_thresholds_for_dynamic_scoops(
    tmp_path: Path,
) -> None:
    pd = pytest.importorskip("pandas")
    matrix, rows, inputs, captures = _dynamic_fixture(3, 5)
    fix = tmp_path / "cohort"
    fix.mkdir()
    matrix.to_csv(fix / "scoops.counts.tsv", sep="\t", index_label="feature_id")
    design = {
        "pipeline_id": "scoops",
        "samples": [
            {
                "sample_id": row["sample"],
                "group_id": row["group_id"],
                "condition": row["condition"],
            }
            for row in rows
        ],
    }

    with activated_runtime(_bundled_runtime(tmp_path)):
        literature = importlib.import_module("glycoserver.literature_results")
        candidates = list(
            literature.scoops_candidates(
                fix,
                design,
                {"log2fc": 2.0, "replicate_count": 50.0},
                lambda _transcript: True,
            )
        )

    assert {row["transcript_id"] for row in candidates} == {
        "target-1",
        "target-2",
        "target-3",
    }
    transcripts = pd.read_csv(fix / "csrna/transcripts.tsv", sep="\t")
    assert len(transcripts) == len(matrix)
    normalization = json.loads((fix / "csrna/normalization.json").read_text(encoding="utf-8"))
    assert normalization["samples"] == [*inputs, *captures]
    assert normalization["groups"] == {"WT": {"Input": inputs, "SCOOPS": captures}}
    assert normalization["library_factors"] == pytest.approx([1.0] * len(rows))
    assert normalization["thresholds"] == {"log2fc": 2.0, "replicate_count": 50.0}
