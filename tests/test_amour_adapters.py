"""Exercise packaged AMOUR adapters through the structured effective contract."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest


def _package_adapter(name: str, relative: str):
    root = Path(__file__).parents[1] / "src/glycornascout/resources/adapters"
    common = root / "common"
    adapter = root / relative
    sys.path[:0] = [str(adapter.parent), str(common)]
    try:
        spec = importlib.util.spec_from_file_location(name, adapter)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(adapter.parent))
        sys.path.remove(str(common))


def _effective(tmp_path: Path, monkeypatch, parameters: dict[str, int | float]) -> Path:
    path = tmp_path / "effective.json"
    path.write_text(
        json.dumps(
            {
                "adapter_parameters": parameters,
                "replicate_mode": "cohort_single_end_kallisto",
                "target_rna_types": None,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", str(path))
    helper = sys.modules.get("web_adapter_config")
    if helper is not None:
        helper._document.cache_clear()
    return path


def test_kallisto_fragment_options_come_from_effective_configuration(
    tmp_path: Path, monkeypatch
) -> None:
    _effective(tmp_path, monkeypatch, {"fragment_mean": 55, "fragment_sd": 12, "tpm": 50})
    module = _package_adapter("test_amour_runtime", "amour/workflow-runtime.py")
    runner = module.Runner.__new__(module.Runner)
    runner.result = tmp_path / "result"
    runner.result.mkdir()
    runner.work = tmp_path / "work"
    runner.work.mkdir()
    runner.threads = 2
    runner.study = "25-proteincell-AMOUR"
    runner.sid = "s1"
    runner.species = "mouse"
    runner.reference = str(tmp_path / "reference")
    runner.commands = []
    runner.row = {"assay": "amour"}
    runner.assets = {"kallisto": str(tmp_path / "index")}
    runner.config = {
        "tools": {"kallisto": "kallisto"},
        "parameters": {"web_parameters": {"fragment_mean": 1, "fragment_sd": 1}},
    }
    (runner.result / "preprocess.json").write_text(
        json.dumps({"files": [str(tmp_path / "reads.fastq")]}) + "\n",
        encoding="utf-8",
    )
    calls: list[list[str]] = []

    def execute(command):
        calls.append([str(item) for item in command])
        folder = runner.result / "kallisto"
        folder.mkdir(parents=True)
        (folder / "abundance.tsv").write_text(
            "target_id\test_counts\ttpm\nt1\t4\t51\n", encoding="utf-8"
        )
        (folder / "run_info.json").write_text('{"n_processed": 4}\n', encoding="utf-8")

    runner.execute = execute
    runner.quantify()

    assert calls == [
        [
            "kallisto",
            "quant",
            "-i",
            str(tmp_path / "index"),
            "-o",
            str(runner.result / "kallisto"),
            "-t",
            "1",
            "--single",
            "-l",
            "55.0",
            "-s",
            "12.0",
            str(tmp_path / "reads.fastq"),
        ]
    ]
    quantification = json.loads((runner.result / "quantification.json").read_text(encoding="utf-8"))
    assert quantification["stage"] == "quantification_complete"


def test_tpm_cutoff_is_strict_and_preserves_full_quantification(
    tmp_path: Path, monkeypatch
) -> None:
    pd = pytest.importorskip("pandas")
    _effective(tmp_path, monkeypatch, {"fragment_mean": 30, "fragment_sd": 10, "tpm": 50})
    module = _package_adapter("test_amour_cohort", "amour/cohort-analysis.py")
    cohort = module.Cohort.__new__(module.Cohort)
    cohort.c = json.loads((tmp_path / "effective.json").read_text(encoding="utf-8"))
    cohort.rows = [
        {"sample": "s1", "species": "mouse", "cohort": "cohort"},
        {"sample": "s2", "species": "mouse", "cohort": "cohort"},
    ]
    cohort.out = tmp_path
    cohort.dest = tmp_path / "cohort"
    cohort.dest.mkdir()
    matrix = pd.DataFrame(index=["equal", "above"])
    cohort.group_matrix = lambda rows, name: matrix
    for sample, tpm in [("s1", 51), ("s2", 1)]:
        path = tmp_path / "samples" / sample / "kallisto/abundance.tsv"
        path.parent.mkdir(parents=True)
        path.write_text(f"target_id\ttpm\nequal\t50\nabove\t{tpm}\n", encoding="utf-8")

    cohort.amour()

    saved = pd.read_csv(tmp_path / "cohort/transcript-tpm.tsv", sep="\t")
    assert saved.to_dict(orient="list") == {
        "transcript_id": ["equal", "above"],
        "s1": [50, 51],
        "s2": [50, 1],
    }
    candidates = pd.read_csv(tmp_path / "cohort/surface-rna-candidates.tsv", sep="\t")
    assert candidates["transcript_id"].tolist() == ["above"]
