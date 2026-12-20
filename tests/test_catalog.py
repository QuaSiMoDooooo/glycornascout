import pytest

from glycornascout.catalog import (
    CORE_SPECIES,
    GENERAL_PIPELINE,
    NATIVE_TEMPLATE_WORKFLOWS,
    WORKFLOWS,
    get_workflow,
    native_template_combinations,
    supported_combinations,
    workflow_by_id,
    workflows_for_route,
)
from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError
from glycornascout.runtime import engine_key


def test_catalog_contains_twelve_native_templates_and_thirteen_public_workflows() -> None:
    assert len(NATIVE_TEMPLATE_WORKFLOWS) == 12
    assert len(WORKFLOWS) == 13
    assert len({workflow.id for workflow in WORKFLOWS}) == 13
    assert workflow_by_id(GENERAL_PIPELINE).public_id == GENERAL_PIPELINE
    assert GENERAL_PIPELINE not in {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}
    assert len(workflows_for_route("site")) == 1
    assert len(workflows_for_route("rna")) == 12


def test_catalog_exposes_all_core_combinations() -> None:
    combinations = supported_combinations()
    assert len(combinations) == 91
    assert {species for _, species in combinations} == set(CORE_SPECIES)
    native = native_template_combinations()
    assert len(native) == 84
    assert set(combinations) - set(native) == {
        (GENERAL_PIPELINE, species) for species in CORE_SPECIES
    }


def test_every_workflow_has_literature_and_dataset_metadata() -> None:
    for workflow in WORKFLOWS:
        assert workflow.publication
        assert workflow.venue
        assert workflow.year >= 2020
        if workflow.public_id == GENERAL_PIPELINE:
            assert workflow.dataset_accessions == ()
        else:
            assert workflow.dataset_accessions
        assert workflow.analysis


def test_workflow_by_id_uses_canonical_id() -> None:
    assert workflow_by_id("WGA-glycoRNA-profiling").route == "rna"
    assert workflow_by_id("GlycoRNA-RT-stop-mapping").route == "site"
    assert workflow_by_id(GENERAL_PIPELINE).route == "rna"


def test_public_names_match_the_exported_webserver_contract() -> None:
    assert len({workflow.name.casefold() for workflow in WORKFLOWS}) == 13
    for workflow in WORKFLOWS:
        assert workflow.name == workflow_contract(workflow.id).name
        assert get_workflow(workflow.name) == workflow_by_id(workflow.id)
        if workflow.public_id == GENERAL_PIPELINE:
            with pytest.raises(ConfigurationError, match="package-owned"):
                engine_key(workflow.public_id)
            continue
        with pytest.raises(ConfigurationError, match="current workflow name"):
            get_workflow(engine_key(workflow.public_id))
