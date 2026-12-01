from pathlib import Path

import pytest

from glycornascout.config import AnalysisConfig, ReferenceConfig, SampleConfig
from glycornascout.engine import build_design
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
    )
    assert design["pipeline_id"] == "cell24"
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
