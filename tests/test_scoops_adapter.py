"""Exercise the packaged SCOOPS cohort adapter without the retired wrapper."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest


def test_scoops_uses_structured_parameters_and_one_eight_library_matrix(
    tmp_path: Path, monkeypatch
) -> None:
    pd = pytest.importorskip("pandas")
    root = Path(__file__).parents[1] / "src/glycornascout/resources/adapters"
    common = root / "common"
    adapter = root / "scoops/cohort-analysis.py"
    sys.path[:0] = [str(adapter.parent), str(common)]
    try:
        spec = importlib.util.spec_from_file_location("test_scoops_cohort", adapter)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(adapter.parent))
        sys.path.remove(str(common))

    parameters = {"log2fc": 2.5, "replicate_count": 40}
    seen = []
    matrix = pd.DataFrame(
        {"feature": [1, 2, 3]},
        index=["a", "b", "c"],
    )

    def statistics(selected, rows, configured):
        seen.append((selected, rows, configured))
        calls = pd.DataFrame(
            {
                "transcript_id": selected.index,
                "high_confidence": [True, False, True],
            }
        )
        return calls, {"samples": [row["sample"] for row in rows]}

    monkeypatch.setattr(module, "scoops_statistics", statistics)
    cohort = module.Cohort.__new__(module.Cohort)
    cohort.c = {"adapter_parameters": parameters}
    cohort.rows = [{"sample": f"s{i}", "assay": "scoops"} for i in range(8)]
    cohort.out = tmp_path
    cohort.dest = tmp_path / "cohort"
    cohort.dest.mkdir()
    cohort.group_matrix = lambda rows, name: matrix

    cohort.scoops()

    assert len(seen) == 1
    assert seen[0][0] is matrix
    assert seen[0][1] == cohort.rows
    assert seen[0][2] == parameters
    assert (cohort.dest / "scoops-transcripts.tsv").is_file()
    assert (
        (cohort.dest / "heprna-candidates.tsv")
        .read_text(encoding="utf-8")
        .splitlines()[1]
        .startswith("a\t")
    )

    cohort.rows = [{"sample": "crispr", "assay": "crispr"}]
    with pytest.raises(ValueError, match="excludes CRISPR"):
        cohort.scoops()
    assert len(seen) == 1
