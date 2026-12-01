from pathlib import Path

import pytest
from pydantic import ValidationError

from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    MotifConfig,
    ReferenceConfig,
    SampleConfig,
    load_analysis_config,
)


def _sample(
    sample_id: str = "sample-1",
    condition: str = "label_enriched",
    cohort: str = "cohort-a",
    role: str = "SRR23851082",
    replicate: str = "1",
    paired: bool = True,
) -> SampleConfig:
    return SampleConfig(
        sample_id=sample_id,
        condition=condition,
        cohort=cohort,
        replicate=replicate,
        template_role=role,
        fastq1=Path(f"/data/{sample_id}.fastq.gz"),
        fastq2=Path(f"/data/{sample_id}_2.fastq.gz") if paired else None,
    )


def test_cell24_dynamic_design_is_valid() -> None:
    config = AnalysisConfig(
        workflow="cell24",
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            _sample("input", "Input", role="pMN_Input", paired=False),
            _sample("wga", "WGA", role="pMN_WGA", paired=False),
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
                _sample("input-1", "Input", role="pMN_Input", paired=False),
                _sample("input-2", "Input", role="pMN_Input", paired=False),
                _sample("wga", "WGA", role="pMN_WGA", paired=False),
            ],
            output_dir=Path("/tmp/cell24"),
        )


def test_duplicate_sample_ids_are_rejected() -> None:
    with pytest.raises(ValidationError, match="duplicate sample_id"):
        AnalysisConfig(
            workflow="cell24",
            species="mouse",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("same", "Input", cohort="pMN", role="pMN_Input", paired=False),
                _sample("same", "WGA", cohort="pMN", role="pMN_WGA", paired=False),
            ],
            output_dir=Path("/tmp/cell24"),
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


def test_site_motif_configuration_is_typed_and_validated() -> None:
    config = AnalysisConfig(
        workflow="cell21",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            _sample("input-1", "Input", "H9", "SRR10075168", "1", False),
            _sample("input-2", "Input", "H9", "SRR10075169", "2", False),
            _sample("enriched-1", "Enriched", "H9", "SRR10075170", "1", False),
            _sample("enriched-2", "Enriched", "H9", "SRR10075171", "2", False),
        ],
        motif=MotifConfig(methods=["ame"], cohort="H9", flank=30),
        output_dir=Path("/tmp/cell21-motif"),
    )
    assert config.motif is not None
    assert config.motif.methods == ["ame"]
    assert config.motif.flank == 30

    with pytest.raises(ValidationError, match="site-level"):
        AnalysisConfig(
            workflow="cell24",
            species="mouse",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("input", "Input", "pMN", "pMN_Input", "1", False),
                _sample("wga", "WGA", "pMN", "pMN_WGA", "1", False),
            ],
            motif=MotifConfig(methods=["ame"]),
            output_dir=Path("/tmp/cell24-motif"),
        )

    with pytest.raises(ValidationError, match="unique"):
        MotifConfig(methods=["ame", "ame"])


def test_vegf_accepts_one_cohort_only() -> None:
    with pytest.raises(ValidationError, match="one cohort"):
        AnalysisConfig(
            workflow="vegf",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                _sample("in-1", "input", "a", "input-1", "1", False),
                _sample("in-2", "input", "a", "input-2", "2", False),
                _sample("ip-1", "vegf", "b", "vegf-1", "1", False),
                _sample("ip-2", "vegf", "b", "vegf-2", "2", False),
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
    condition: label_enriched
    cohort: cohort-a
    replicate: "1"
    template_role: SRR23851082
    fastq1: /data/input.fastq.gz
    fastq2: /data/input_2.fastq.gz
output_dir: /tmp/result
""".strip()
        + "\n",
        encoding="utf-8",
    )
    config = load_analysis_config(path)
    assert config.workflow == "merr"
    assert config.samples[0].fastq1_files == [Path("/data/input.fastq.gz")]
    assert config.parameters["fdr"] == pytest.approx(0.05)
