from pathlib import Path

import pytest

from glycornascout.catalog import GENERAL_PIPELINE, NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.config import AnalysisConfig, ReferenceConfig, SampleConfig
from glycornascout.contract import contract_document, workflow_contract
from glycornascout.errors import ConfigurationError
from glycornascout.general_runtime import CURRENT_EXECUTION_VERSION


def _minimal_config(workflow_id: str) -> AnalysisConfig:
    contract = workflow_contract(workflow_id)
    replicate_counts: dict[str, int] = {}
    samples: list[SampleConfig] = []
    for index, role in enumerate(contract.sample_roles, 1):
        replicate_counts[role.condition] = replicate_counts.get(role.condition, 0) + 1
        samples.append(
            SampleConfig(
                sample_id=f"sample-{index}",
                condition=role.condition,
                cohort="default",
                replicate=str(replicate_counts[role.condition]),
                assay=role.assay,
                template_role=role.template_role,
                fastq1=Path(f"/data/sample-{index}.fastq.gz"),
                fastq2=(Path(f"/data/sample-{index}_2.fastq.gz") if role.paired_end else None),
            )
        )
    return AnalysisConfig(
        workflow=contract.name,
        species=contract.example_species,
        reference=ReferenceConfig(mode="prepared"),
        samples=samples,
        output_dir=Path(f"/tmp/{workflow_id}"),
        validate_fastq=False,
        execute=False,
    )


def test_contract_contains_all_workflows_and_seven_species() -> None:
    document = contract_document()
    assert document.reference_snapshot == "unified-2026-11-07-v1"
    native_ids = {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}
    assert set(document.workflows) == native_ids
    public_ids = native_ids
    for contract in document.workflows.values():
        assert len(contract.species) == 7
        assert contract.sample_roles
        assert {role.assay for role in contract.sample_roles} <= public_ids
        assert contract.parameters
        assert set(contract.parameter_defaults) == set(contract.parameters)
    general = workflow_contract(GENERAL_PIPELINE)
    assert general.name == GENERAL_PIPELINE
    assert general.route == "rna"
    assert len(general.species) == 7
    assert general.sample_roles == []
    assert general.parameters
    assert set(general.parameter_defaults) <= set(general.parameters)


@pytest.mark.parametrize("workflow_id", [workflow.id for workflow in NATIVE_TEMPLATE_WORKFLOWS])
def test_all_twelve_workflow_templates_have_valid_package_designs(
    workflow_id: str,
) -> None:
    config = _minimal_config(workflow_id)
    contract = workflow_contract(workflow_id)
    assert config.mode == contract.route
    assert config.parameters == contract.parameter_defaults


def _general_config(**overrides: object) -> AnalysisConfig:
    payload: dict[str, object] = {
        "workflow": GENERAL_PIPELINE,
        "species": "mouse",
        "reference": ReferenceConfig(mode="prepared"),
        "samples": [
            SampleConfig(
                sample_id="input-1",
                condition="input",
                group="culture",
                replicate="1",
                fastq1=Path("/data/input.fastq.gz"),
            ),
            SampleConfig(
                sample_id="enriched-1",
                condition="enriched",
                group="culture",
                replicate="1",
                fastq1=Path("/data/enriched.fastq.gz"),
            ),
        ],
        "output_dir": Path("/tmp/general-pipeline"),
        "validate_fastq": False,
        "execute": False,
    }
    payload.update(overrides)
    return AnalysisConfig.model_validate(payload)


def test_general_pipeline_contract_has_a_valid_package_design() -> None:
    config = _general_config()
    contract = workflow_contract(GENERAL_PIPELINE)
    assert config.mode == contract.route == "rna"
    assert config.quantification_mode == "enrichment_comparison"
    assert config.read_layout == "single_end"
    assert config.execution_version == CURRENT_EXECUTION_VERSION
    assert config.preprocessing_preset == "none"
    assert set(config.parameters) <= set(contract.parameters)
    for name, value in config.parameters.items():
        assert value == contract.parameter_defaults[name]
    assert {"minimum_rpm", "minimum_tpm", "minimum_replicates"} <= set(contract.parameters)


def test_general_pipeline_rejects_legacy_execution_versions() -> None:
    with pytest.raises(ValueError, match="cutadapt-em-v1"):
        _general_config(execution_version="cutadapt-em-v1")


@pytest.mark.parametrize("value", [0, 0.0, 1, 1.0, -0.1, 1.1])
def test_general_contract_enforces_strict_em_tolerance_bounds(value: float) -> None:
    tolerance = workflow_contract(GENERAL_PIPELINE).parameters["em_tolerance"]
    with pytest.raises(ConfigurationError, match="em_tolerance"):
        tolerance.checked("em_tolerance", value)
    assert tolerance.checked("em_tolerance", 0.001) == 0.001


def test_parameter_schema_rejects_unknown_and_out_of_range_values() -> None:
    contract = workflow_contract("WGA-glycoRNA-profiling")
    with pytest.raises(ConfigurationError, match="Unknown workflow"):
        contract.effective_parameters({"not-a-parameter": 1})
    with pytest.raises(ConfigurationError, match="counts_per_library"):
        contract.effective_parameters({"counts_per_library": -1})


def test_retired_scoops_parameters_are_not_available_to_new_jobs() -> None:
    contract = workflow_contract("SCOOPS-seq")
    assert set(contract.parameters) == {"log2fc", "replicate_count"}
    with pytest.raises(ConfigurationError, match="Unknown workflow parameters: background_count"):
        contract.effective_parameters({"background_count": 99, "log2fc": 3})
    assert contract.effective_parameters({"log2fc": 3}) == {"log2fc": 3, "replicate_count": 32}


def test_sample_role_condition_and_layout_are_checked_offline() -> None:
    with pytest.raises(Exception, match="condition"):
        AnalysisConfig(
            workflow="WGA glycoRNA profiling",
            species="mouse",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                SampleConfig(
                    sample_id="input",
                    condition="WGA",
                    cohort="pMN",
                    replicate="1",
                    template_role="pMN_Input",
                    fastq1=Path("/data/input.fastq.gz"),
                )
            ],
            output_dir=Path("/tmp/bad"),
        )
    with pytest.raises(Exception, match="paired-end"):
        AnalysisConfig(
            workflow="MERR HRP-seq",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                SampleConfig(
                    sample_id="paired",
                    condition="label_enriched",
                    cohort="cohort",
                    replicate="1",
                    template_role="SRR23851082",
                    fastq1=Path("/data/read1.fastq.gz"),
                )
            ],
            output_dir=Path("/tmp/bad-paired"),
        )
