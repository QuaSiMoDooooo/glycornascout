from pathlib import Path

from glycornascout.autobuild import AutoBuildManager
from glycornascout.catalog import CORE_SPECIES, WORKFLOWS
from glycornascout.runtime import discover_runtime


def test_all_core_species_workflow_plans_use_bundled_runtime(tmp_path: Path) -> None:
    """Core planning must not depend on the external legacy pipeline tree."""
    manager = AutoBuildManager(discover_runtime())

    plans = [
        manager.plan(workflow.public_id, species, tmp_path / f"{workflow.id}-{species}")
        for species in CORE_SPECIES
        for workflow in WORKFLOWS
    ]

    assert len(plans) == len(CORE_SPECIES) * len(WORKFLOWS) == 84
    assert all(plan.executable for plan in plans)
    assert all(plan.integrity["unpinned_count"] == 0 for plan in plans)
    assert all(
        plan.integrity["static_pinned_count"]
        + plan.integrity["dynamic_snapshot_count"]
        + plan.integrity["dynamic_observed_count"]
        == plan.integrity["source_count"]
        for plan in plans
    )
    rpal = [plan for plan in plans if plan.workflow == "rPAL-seq"]
    assert len(rpal) == 7
    assert all(plan.integrity["dynamic_snapshot_count"] == 1 for plan in rpal)
    assert all(plan.manual_required == [] for plan in plans)
