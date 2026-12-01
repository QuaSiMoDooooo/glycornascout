from pathlib import Path

import pytest
from pydantic import ValidationError

from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    ReferenceConfig,
    SampleConfig,
    load_analysis_config,
)


def _sample(
    sample_id: str = "input-1",
    condition: str = "Input",
    cohort: str = "pMN",
    role: str = "input",
    replicate: str = "1",
) -> SampleConfig:
    return SampleConfig(
        sample_id=sample_id,
        condition=condition,
        cohort=cohort,
        replicate=replicate,
        template_role=role,
        fastq1=Path(f"/data/{sample_id}.fastq.gz"),
    )


def test_cell24_dynamic_design_is_valid() -> None:
    config = AnalysisConfig(
        workflow="cell24",
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            _sample("input", "Input", role="pMN_Input"),
            _sample("wga", "WGA", role="pMN_WGA"),
        ],
        parameters={"counts_per_library": 30, "fdr": 0.05, "rpm_fold": 4},
        output_dir=Path("/tmp/cell24"),
    )
    assert config.mode == "rna"


def test_cell24_requires_one_input_per_cohort() -> None:
    with pytest.raises(ValidationError, match="exactly one Input"):
        AnalysisConfig(
            workflow="cell24",
            species="mouse",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("input-1", "Input", role="pMN_Input"),
                _sample("input-2", "Input", role="pMN_Input"),
                _sample("wga", "WGA", role="pMN_WGA"),
            ],
            output_dir=Path("/tmp/cell24"),
        )


def test_duplicate_sample_ids_are_rejected() -> None:
    with pytest.raises(ValidationError, match="duplicate sample_id"):
        AnalysisConfig(
            workflow="merr",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("same", "Input", cohort="c", role="input", replicate="1"),
                _sample("same", "Enriched", cohort="c", role="enriched", replicate="2"),
            ],
            output_dir=Path("/tmp/merr"),
        )


def test_unknown_prepared_species_is_rejected() -> None:
    with pytest.raises(ValidationError, match="limited to the seven"):
        AnalysisConfig(
            workflow="merr",
            species="dog",
            reference=ReferenceConfig(mode="prepared"),
            samples=[_sample()],
            output_dir=Path("/tmp/dog"),
        )


def test_auto_build_requires_options() -> None:
    with pytest.raises(ValidationError, match="auto_build"):
        ReferenceConfig(mode="auto-build")

    reference = ReferenceConfig(
        mode="auto-build",
        auto_build=AutoBuildOptions(output_dir=Path("/tmp/reference")),
    )
    assert reference.auto_build is not None


def test_vegf_accepts_one_cohort_only() -> None:
    with pytest.raises(ValidationError, match="one cohort"):
        AnalysisConfig(
            workflow="vegf",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("in-1", "Input", "a", "input-1", "1"),
                _sample("in-2", "Input", "a", "input-2", "2"),
                _sample("ip-1", "VEGF", "b", "vegf-1", "1"),
                _sample("ip-2", "VEGF", "b", "vegf-2", "2"),
            ],
            output_dir=Path("/tmp/vegf"),
        )


def test_load_yaml_config(tmp_path: Path) -> None:
    path = tmp_path / "analysis.yml"
    path.write_text(
        """
schema_version: 1
workflow: merr
species: human
reference:
  mode: prepared
samples:
  - sample_id: input-1
    condition: Input
    cohort: cohort-a
    replicate: "1"
    template_role: input
    fastq1: /data/input.fastq.gz
output_dir: /tmp/result
""".strip()
        + "\n",
        encoding="utf-8",
    )
    config = load_analysis_config(path)
    assert config.workflow == "merr"
    assert config.samples[0].fastq1_files == [Path("/data/input.fastq.gz")]
