import json
import zipfile
from pathlib import Path

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    SpeciesResolution,
)
from glycornascout.prepared_roles import PreparedRoleBuilder


def test_prepared_role_builder_packages_every_required_role(tmp_path: Path) -> None:
    species = SpeciesResolution(
        requested="dog",
        canonical="dog",
        scientific_name="Canis lupus familiaris",
        aliases=("dog",),
        core=False,
    )
    sources = []
    mapping = {}
    for role, suffix in (("transcripts", ".fa.gz"), ("transcript_family", ".csv")):
        path = tmp_path / f"{role}{suffix}"
        path.write_text("source\n", encoding="utf-8")
        item = SourcePlanItem(
            source_id=role,
            role=f"source__{role}",
            name=path.name,
            format="FASTA" if role == "transcripts" else "CSV",
            urls=[f"https://example.invalid/{path.name}"],
            filenames=[path.name],
        )
        sources.append(item)
        mapping[item.role] = path
    plan = AutoBuildPlan(
        workflow="rpal",
        species=species,
        assembly="ROS_Cfam_1.0",
        output_dir=tmp_path / "output",
        sources=sources,
        source_metadata={"builder": "prepared-role"},
    )

    archive_path = PreparedRoleBuilder().build(plan, mapping)

    with zipfile.ZipFile(archive_path) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
        assert {row["role"] for row in manifest["files"]} == {
            "transcripts",
            "transcript_family",
        }
        assert manifest["species"] == "custom"
        assert manifest["pipeline_id"] == "rpal"
        assert "reference/transcripts.fa.gz" in archive.namelist()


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
        workflow="rpal",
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

    assert archive.name == "rpal-custom-reference.zip"
