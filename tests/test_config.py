from pathlib import Path

import pytest
from pydantic import ValidationError

from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    MotifConfig,
    ReferenceBuildConfig,
    ReferenceConfig,
    SampleConfig,
    load_analysis_config,
)
from glycornascout.errors import ConfigurationError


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


def test_reference_build_config_records_network_policy(tmp_path: Path) -> None:
    selected = ReferenceBuildConfig(
        workflow="MERR HRP-seq",
        species="human",
        output_dir=tmp_path / "reference",
        action="build",
        execute=True,
        allow_network=False,
    )
    assert selected.workflow == "MERR-HRP-seq"
    assert selected.allow_network is False
    assert selected.model_dump(mode="json")["allow_network"] is False


def test_cell24_dynamic_design_is_valid() -> None:
    config = AnalysisConfig(
        workflow="WGA glycoRNA profiling",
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


@pytest.mark.parametrize("old_name", ["cell21", "Cell21 RT-stop", "cell24", "Cell24"])
def test_analysis_yaml_rejects_old_workflow_names(tmp_path: Path, old_name: str) -> None:
    path = tmp_path / "analysis.yml"
    path.write_text(
        f"workflow: {old_name}\nspecies: mouse\nreference: {{mode: prepared}}\n"
        "samples: []\noutput_dir: out\n",
        encoding="utf-8",
    )
    with pytest.raises(ConfigurationError, match="current workflow name"):
        load_analysis_config(path)


@pytest.mark.parametrize("types", [[], [""], ["snoRNA", "snoRNA"]])
def test_rna_type_selection_requires_distinct_nonempty_labels(types: list[str]) -> None:
    with pytest.raises(ValidationError, match="target_rna_types"):
        AnalysisConfig(
            workflow="MERR HRP-seq",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[_sample()],
            output_dir=Path("/tmp/rna-types"),
            target_rna_types=types,
        )


def test_cell24_accepts_unbalanced_libraries_and_optional_roles() -> None:
    config = AnalysisConfig(
        workflow="WGA glycoRNA profiling",
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(sample_id=sample, group="pMN", condition=condition, fastq1=Path(sample))
            for sample, condition in [("input-1", "Input"), ("input-2", "Input"), ("wga", "WGA")]
        ],
        output_dir=Path("/tmp/cell24"),
    )
    assert len(config.samples) == 3
    assert config.samples[0].cohort == "pMN"
    assert config.samples[0].model_dump()["group"] == "pMN"
    assert config.samples[0].replicate is None


def test_duplicate_sample_ids_are_rejected() -> None:
    with pytest.raises(ValidationError, match="duplicate sample_id"):
        AnalysisConfig(
            workflow="WGA glycoRNA profiling",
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
            workflow="MERR HRP-seq",
            species="dog",
            reference=ReferenceConfig(mode="prepared"),
            samples=[_sample()],
            output_dir=Path("/tmp/dog"),
        )


@pytest.mark.parametrize("species", ["Homo sapiens", "Homo_sapiens", "human"])
def test_prepared_species_uses_the_reference_resolver(species: str) -> None:
    config = AnalysisConfig(
        workflow="MERR HRP-seq",
        species=species,
        reference=ReferenceConfig(mode="prepared"),
        samples=[_sample()],
        output_dir=Path("/tmp/species"),
    )
    assert config.species == "human"


def test_assembly_cannot_silently_select_a_species() -> None:
    with pytest.raises(ValidationError, match=r"reference\.assembly"):
        AnalysisConfig(
            workflow="MERR HRP-seq",
            species="mm10",
            reference=ReferenceConfig(mode="prepared"),
            samples=[_sample()],
            output_dir=Path("/tmp/species"),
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
        workflow="GlycoRNA RT-stop mapping",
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
            workflow="WGA glycoRNA profiling",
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


def test_vegf_accepts_multiple_groups() -> None:
    config = AnalysisConfig(
        workflow="VEGF-A165 RNA capture",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            _sample(f"{condition}-{group}", condition, group, f"{condition}-1", "1", False)
            for group in ("a", "b")
            for condition in ("input", "vegf", "control")
        ],
        output_dir=Path("/tmp/vegf"),
    )
    assert {sample.group for sample in config.samples} == {"a", "b"}


def test_technical_runs_require_matching_mates() -> None:
    with pytest.raises(ValidationError, match="R1 and R2 file counts"):
        SampleConfig(
            sample_id="a",
            fastq1=[Path("run1-r1.fq"), Path("run2-r1.fq")],
            fastq2=Path("run1-r2.fq"),
        )


def test_load_yaml_config(tmp_path: Path) -> None:
    path = tmp_path / "analysis.yml"
    path.write_text(
        """
schema_version: 1
workflow: MERR HRP-seq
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
    assert config.workflow == "MERR-HRP-seq"
    assert config.samples[0].fastq1_files == [Path("/data/input.fastq.gz")]
    assert config.parameters["fdr"] == pytest.approx(0.05)
