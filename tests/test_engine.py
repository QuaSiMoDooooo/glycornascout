import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from glycornascout.config import (
    AnalysisConfig,
    MotifConfig,
    ReferenceConfig,
    SampleConfig,
)
from glycornascout.engine import (
    AnalysisResult,
    _remove_intermediate_data,
    _run_configured_motif,
    build_design,
)
from glycornascout.errors import ConfigurationError


def _config() -> AnalysisConfig:
    return AnalysisConfig(
        workflow="cell24",
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(
                sample_id="input",
                condition="Input",
                cohort="pMN",
                replicate="1",
                template_role="pMN_Input",
                fastq1=Path("/data/input.fastq.gz"),
            ),
            SampleConfig(
                sample_id="wga",
                condition="WGA",
                cohort="pMN",
                replicate="1",
                template_role="pMN_WGA",
                fastq1=Path("/data/wga.fastq.gz"),
            ),
        ],
        output_dir=Path("/tmp/result"),
    )


def _template() -> dict:
    return {
        "samples": [
            {
                "template_role": "pMN_Input",
                "condition": "Input",
                "assay": "cell24-small",
                "library_structure": "",
                "read2_keys": [],
            },
            {
                "template_role": "pMN_WGA",
                "condition": "WGA",
                "assay": "cell24-small",
                "library_structure": "",
                "read2_keys": [],
            },
        ],
        "reference_snapshot": "unified-2026-11-07-v1",
    }


def test_build_design_maps_native_sample_roles() -> None:
    design, paths = build_design(
        _config(),
        _template(),
        "literature",
        "cell24:mouse",
        "GRCm39",
        reference_snapshot="unified-2026-11-07-v1",
        reference_revision=None,
        design_species="custom",
    )
    assert design["pipeline_id"] == "cell24"
    assert design["species"] == "custom"
    assert [sample["sample_id"] for sample in design["samples"]] == ["input", "wga"]
    assert paths == {
        "s1_r1_1": "/data/input.fastq.gz",
        "s2_r1_1": "/data/wga.fastq.gz",
    }


def test_build_design_rejects_condition_that_changes_native_role() -> None:
    config = _config()
    config.samples[1].condition = "Bio"
    with pytest.raises(ConfigurationError, match="differs from native role"):
        build_design(
            config,
            _template(),
            "literature",
            "cell24:mouse",
            "GRCm39",
            reference_snapshot="unified-2026-11-07-v1",
            reference_revision=None,
        )


def test_intermediate_cleanup_is_scoped_to_native_data(tmp_path: Path) -> None:
    data = tmp_path / "analysis/native/data"
    data.mkdir(parents=True)
    (data / "large.bin").write_bytes(b"data")
    cohort = tmp_path / "analysis/native/cohort"
    cohort.mkdir(parents=True)
    (cohort / "complete.json").write_text("{}\n", encoding="utf-8")

    assert _remove_intermediate_data(tmp_path) is True
    assert not data.exists()
    assert (cohort / "complete.json").is_file()
    assert _remove_intermediate_data(tmp_path) is False


def test_configured_motif_runs_after_site_result(tmp_path: Path, monkeypatch) -> None:
    job = tmp_path / "job"
    input_root = job / "analysis/motif/inputs"
    config_path = job / "config.yaml"

    class Preparation:
        workflow = "cell21"
        species = "human"
        sequences = input_root / "sequences.fasta"
        sites = input_root / "sites.tsv"

        def as_dict(self):
            return {
                "workflow": self.workflow,
                "species": self.species,
                "sequences": str(self.sequences),
                "sites": str(self.sites),
            }

    def prepare(*args, **kwargs):
        kwargs["output_dir"].mkdir(parents=True)
        return Preparation()

    class FakeMotifTool:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def run(self, **kwargs):
            kwargs["output_dir"].mkdir(parents=True)
            return {"tool": "motif", "methods": list(kwargs["methods"])}

    monkeypatch.setattr(
        "glycornascout.site_evidence.prepare_site_motif_inputs",
        prepare,
    )
    monkeypatch.setattr("glycornascout.tools.MotifTool", FakeMotifTool)
    config = SimpleNamespace(motif=MotifConfig(methods=["ame"], cohort="H9", flank=30))
    result = AnalysisResult(
        job_directory=job,
        workflow="cell21",
        species="human",
        route="site",
        candidates=job / "analysis/result/candidates.tsv",
        evidence=job / "analysis/result/evidence.tsv",
        annotations=job / "analysis/result/candidate-annotations.json",
        configuration=config_path,
    )

    directory, receipt = _run_configured_motif(config, result, object())

    assert directory == job / "analysis/motif/run"
    assert receipt.is_file()
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    assert payload["input_preparation"]["workflow"] == "cell21"
    assert payload["result"]["methods"] == ["ame"]
