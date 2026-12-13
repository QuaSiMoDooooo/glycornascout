import pytest

from glycornascout.catalog import (
    CORE_SPECIES,
    WORKFLOWS,
    get_workflow,
    supported_combinations,
    workflow_by_id,
    workflows_for_route,
)
from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError
from glycornascout.runtime import engine_key


def test_catalog_contains_twelve_unique_workflows() -> None:
    assert len(WORKFLOWS) == 12
    assert len({workflow.id for workflow in WORKFLOWS}) == 12
    assert len(workflows_for_route("site")) == 1
    assert len(workflows_for_route("rna")) == 11


def test_catalog_exposes_all_core_combinations() -> None:
    combinations = supported_combinations()
    assert len(combinations) == 84
    assert {species for _, species in combinations} == set(CORE_SPECIES)


def test_every_workflow_has_literature_and_dataset_metadata() -> None:
    for workflow in WORKFLOWS:
        assert workflow.publication
        assert workflow.venue
        assert workflow.year >= 2020
        assert workflow.dataset_accessions
        assert workflow.analysis


def test_workflow_by_id_uses_canonical_id() -> None:
    assert workflow_by_id("WGA-glycoRNA-profiling").route == "rna"
    assert workflow_by_id("GlycoRNA-RT-stop-mapping").route == "site"


def test_public_names_match_the_exported_webserver_contract() -> None:
    assert len({workflow.name.casefold() for workflow in WORKFLOWS}) == 12
    for workflow in WORKFLOWS:
        assert workflow.name == workflow_contract(workflow.id).name
        assert get_workflow(workflow.name) == workflow_by_id(workflow.id)
        with pytest.raises(ConfigurationError, match="current workflow name"):
            get_workflow(engine_key(workflow.public_id))
