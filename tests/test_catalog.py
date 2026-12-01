from glycornascout.catalog import (
    CORE_SPECIES,
    WORKFLOWS,
    get_workflow,
    supported_combinations,
    workflows_for_route,
)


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


def test_get_workflow_uses_canonical_id() -> None:
    assert get_workflow("cell24").route == "rna"
    assert get_workflow("cell21").route == "site"
