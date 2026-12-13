from pathlib import Path

import pytest

from glycornascout.catalog import WORKFLOWS
from glycornascout.config import AnalysisConfig, ReferenceConfig, SampleConfig
from glycornascout.contract import contract_document, workflow_contract
from glycornascout.errors import ConfigurationError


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
    assert set(document.workflows) == {workflow.public_id for workflow in WORKFLOWS}
    public_ids = {workflow.public_id for workflow in WORKFLOWS}
    for contract in document.workflows.values():
        assert len(contract.species) == 7
        assert contract.sample_roles
        assert {role.assay for role in contract.sample_roles} <= public_ids
        assert contract.parameters
        assert set(contract.parameter_defaults) == set(contract.parameters)


@pytest.mark.parametrize("workflow_id", [workflow.id for workflow in WORKFLOWS])
def test_all_twelve_workflow_templates_have_valid_package_designs(
    workflow_id: str,
) -> None:
    config = _minimal_config(workflow_id)
    contract = workflow_contract(workflow_id)
    assert config.mode == contract.route
    assert config.parameters == contract.parameter_defaults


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
