import json
import zipfile
from pathlib import Path

import pytest

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    SpeciesResolution,
)
from glycornascout.prepared_roles import (
    REQUIRED_ROLES,
    PreparedRoleBuilder,
    output_format,
)


@pytest.mark.parametrize(("workflow", "roles"), REQUIRED_ROLES.items())
def test_prepared_role_builder_packages_every_workflow_role(
    tmp_path: Path,
    workflow: str,
    roles: tuple[str, ...],
) -> None:
    species = SpeciesResolution(
        requested="dog",
        canonical="dog",
        scientific_name="Canis lupus familiaris",
        aliases=("dog",),
        core=False,
    )
    sources = []
    mapping = {}
    suffixes = {
        "FASTA": ".fa",
        "GTF": ".gtf",
        "BED": ".bed",
        "CSV": ".csv",
        "TSV": ".tsv",
    }
    for role in roles:
        format_name = output_format(role)
        path = tmp_path / f"{role}{suffixes[format_name]}"
        path.write_text("source\n", encoding="utf-8")
        item = SourcePlanItem(
            source_id=role,
            role=f"source__{role}",
            name=path.name,
            format=format_name,
            urls=[f"https://example.invalid/{path.name}"],
            filenames=[path.name],
        )
        sources.append(item)
        mapping[item.role] = path
    plan = AutoBuildPlan(
        workflow=workflow,
        species=species,
        assembly="ROS_Cfam_1.0",
        output_dir=tmp_path / "output",
        sources=sources,
        source_metadata={"builder": "prepared-role"},
    )

    archive_path = PreparedRoleBuilder().build(plan, mapping)

    with zipfile.ZipFile(archive_path) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
        assert {row["role"] for row in manifest["files"]} == set(roles)
        assert manifest["species"] == "custom"
        assert manifest["workflow_id"] == workflow
        if workflow == "General Pipeline":
            assert manifest["pipeline_id"] == "general"
            assert manifest["reference"] == "auto-build-prepared-role"
            assert manifest["reference_revision"] == "prepared-role-v1"
        else:
            assert "pipeline_id" not in manifest
        assert len(manifest["files"]) == len(roles)
        assert all(f"reference/{row['path']}" in archive.namelist() for row in manifest["files"])


def test_manager_dispatches_prepared_role_build(tmp_path: Path, monkeypatch) -> None:
    sources = [
        SourcePlanItem(
            source_id=role,
            role=f"source__{role}",
            name=f"{role}.{'fa.gz' if role == 'transcripts' else 'csv'}",
            format="FASTA" if role == "transcripts" else "CSV",
        )
        for role in ("transcripts", "transcript_family")
    ]
    plan = AutoBuildPlan(
        workflow="rPAL-seq",
        species=SpeciesResolution("dog", "dog", "Canis lupus familiaris", ("dog",), False),
        assembly="ROS_Cfam_1.0",
        output_dir=tmp_path,
        sources=sources,
        source_metadata={"builder": "prepared-role"},
    )
    mapping = {}
    for item in sources:
        path = tmp_path / item.name
        path.write_text("source\n", encoding="utf-8")
        mapping[item.role] = path
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = object()
    monkeypatch.setattr(manager, "download_plan", lambda *args, **kwargs: mapping)

    archive = manager.build(plan)

    assert archive.name == "rPAL-seq-custom-reference.zip"
