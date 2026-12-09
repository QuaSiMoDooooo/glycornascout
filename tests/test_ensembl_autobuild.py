import zipfile
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import httpx
import pytest

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    resolve_species,
)
from glycornascout.catalog import workflow_by_id
from glycornascout.ensembl_autobuild import (
    EnsemblOnlyBuilder,
    _compiler_slug,
    _source_role,
    resolve_genome,
)
from glycornascout.errors import ReferenceError


def _genome_payload() -> dict[str, object]:
    return {
        "name": "canis_lupus_familiaris",
        "scientific_name": "Canis lupus familiaris",
        "display_name": "Dog",
        "assembly_name": "ROS_Cfam_1.0",
        "assembly_accession": "GCA_014441545.1",
        "taxonomy_id": 9615,
        "url_name": "Canis_lupus_familiaris",
    }


def test_resolve_genome_uses_official_identity() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/info/software"):
            return httpx.Response(200, json={"release": 114})
        assert request.url.path.endswith("/info/genomes/canis_lupus_familiaris")
        return httpx.Response(200, json=_genome_payload())

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        genome = resolve_genome("Canis lupus familiaris", client)

    assert genome.slug == "canis_lupus_familiaris"
    assert genome.assembly_accession == "GCA_014441545.1"
    assert genome.taxonomy_id == 9615
    assert genome.release == 114


def test_ensembl_plan_records_compiler_metadata(tmp_path: Path) -> None:
    requested: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        requested.append(f"{request.method} {request.url}")
        if request.url.path.endswith("/info/software"):
            return httpx.Response(200, json={"release": 114})
        if "/info/genomes/" in request.url.path:
            return httpx.Response(200, json=_genome_payload())
        if "chr_patch_hapl_scaff" in request.url.path:
            return httpx.Response(404)
        return httpx.Response(200)

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        plan = EnsemblOnlyBuilder(
            SimpleNamespace(glycoserver_root=tmp_path),
            client=client,
        ).plan("Surface-FISHseq", "Canis lupus familiaris", tmp_path / "reference")

    assert plan.species.canonical == "canis-lupus-familiaris"
    assert plan.assembly == "ROS_Cfam_1.0"
    assert plan.source_metadata == {
        "builder": "ensembl",
        "provider": "Ensembl",
        "ensembl_slug": "canis_lupus_familiaris",
        "scientific_name": "Canis lupus familiaris",
        "assembly_accession": "GCA_014441545.1",
        "release": 114,
        "taxonomy_id": 9615,
    }
    assert [item.source_id for item in plan.sources] == [
        "ensembl-canis-lupus-familiaris-genome",
        "ensembl-canis-lupus-familiaris-gtf",
        "adapter",
    ]
    assert plan.sources[0].name.endswith(".dna.toplevel.fa.gz")
    assert plan.sources[1].name.endswith(".114.gtf.gz")
    assert (
        "release-114/fasta/canis_lupus_familiaris/dna/"
        "Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz"
    ) in plan.sources[0].urls[0]
    assert (
        plan.sources[1]
        .urls[0]
        .endswith(
            "release-114/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.ROS_Cfam_1.0.114.gtf.gz"
        )
    )
    assert any("chr_patch_hapl_scaff" in value for value in requested)


@pytest.mark.parametrize("status_code", [400, 404])
def test_ensembl_plan_rejects_unknown_species(
    tmp_path: Path,
    status_code: int,
) -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(status_code)

    with (
        httpx.Client(transport=httpx.MockTransport(handler)) as client,
        pytest.raises(ReferenceError, match="does not list"),
    ):
        EnsemblOnlyBuilder(SimpleNamespace(), client=client).plan(
            "MERR HRP-seq",
            "Unknown species",
            tmp_path,
        )


def test_source_role_accepts_automatic_and_explicit_names() -> None:
    automatic = SourcePlanItem(
        "ensembl-dog-genome",
        "source__ensembl-dog-genome",
        "genome.fa.gz",
        "FASTA.GZ",
    )
    explicit = SourcePlanItem("annotation", "source__gtf", "annotation.gtf.gz", "GTF.GZ")
    assert _source_role(automatic) == "genome"
    assert _source_role(explicit) == "gtf"


@pytest.mark.parametrize(
    ("workflow", "expected_roles"),
    [
        ("amour", ["genome", "gtf", "cdna", "ncrna"]),
        ("scoops", ["genome", "gtf", "cdna", "ncrna"]),
        ("ont", ["genome", "gtf", "cdna", "ncrna"]),
    ],
)
def test_ensembl_transcript_workflow_plans_complete_source_set(
    tmp_path: Path,
    workflow: str,
    expected_roles: list[str],
) -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/info/software"):
            return httpx.Response(200, json={"release": 114})
        if "/info/genomes/" in request.url.path:
            return httpx.Response(200, json=_genome_payload())
        if "chr_patch_hapl_scaff" in request.url.path:
            return httpx.Response(404)
        return httpx.Response(200)

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        plan = EnsemblOnlyBuilder(
            SimpleNamespace(glycoserver_root=tmp_path),
            client=client,
        ).plan(workflow_by_id(workflow).name, "Canis lupus familiaris", tmp_path / workflow)

    assert [_source_role(item) for item in plan.sources] == expected_roles


def test_ensembl_build_requires_official_compiler_metadata(tmp_path: Path) -> None:
    plan = AutoBuildPlan(
        "merr",
        resolve_species("Canis lupus familiaris"),
        "ROS_Cfam_1.0",
        tmp_path,
        [],
    )
    with pytest.raises(ReferenceError, match="assembly_accession and release"):
        EnsemblOnlyBuilder(SimpleNamespace()).build(plan, {})


def test_compiler_slug_and_source_role_reject_unsafe_values() -> None:
    assert _compiler_slug("Canis_lupus-familiaris") == "canis-lupus-familiaris"
    with pytest.raises(ReferenceError, match="Unsafe"):
        _compiler_slug("../unsafe")
    with pytest.raises(ReferenceError, match="Unsafe"):
        _compiler_slug("小鼠")
    with pytest.raises(ReferenceError, match="Could not map"):
        _source_role(SourcePlanItem("unknown", "source__unknown", "unknown", "TXT"))


def test_ensembl_build_uses_source_metadata_and_writes_manifest(
    tmp_path: Path,
    monkeypatch,
) -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/info/software"):
            return httpx.Response(200, json={"release": 114})
        if "/info/genomes/" in request.url.path:
            return httpx.Response(200, json=_genome_payload())
        if "chr_patch_hapl_scaff" in request.url.path:
            return httpx.Response(404)
        return httpx.Response(200)

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        builder = EnsemblOnlyBuilder(
            SimpleNamespace(glycoserver_root=tmp_path),
            client=client,
        )
        plan = builder.plan("MERR HRP-seq", "Canis lupus familiaris", tmp_path / "reference")
    plan = replace(plan, species=resolve_species("Canis lupus familiaris"))

    source_dir = tmp_path / "source"
    source_dir.mkdir()
    mapping = {}
    for item in plan.sources:
        path = source_dir / item.name
        path.write_bytes(b"source")
        mapping[item.role] = path

    captured: dict[str, object] = {}

    def prepare(spec, stage, sources, annotation_only=False):
        captured.update(
            spec=spec,
            sources=sources,
            annotation_only=annotation_only,
        )
        root = stage / "result/common/ensembl/complete-v2" / spec["species"]
        root.mkdir(parents=True)
        (root / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
        (root / "annotation.gtf").write_text("", encoding="utf-8")

    monkeypatch.setattr(
        "glycornascout.ensembl_autobuild.activated_runtime",
        lambda runtime: _NullContext(),
    )

    def module_loader(name, path):
        captured["module_path"] = path
        return SimpleNamespace(prepare=prepare)

    monkeypatch.setattr(
        "glycornascout.ensembl_autobuild._module",
        module_loader,
    )
    output = builder.build(plan, mapping)

    assert captured["spec"] == {
        "species": "canis-lupus-familiaris",
        "assembly": "ROS_Cfam_1.0",
        "assembly_accession": "GCA_014441545.1",
        "release": "114",
        "provider": "Ensembl",
        "taxid": 9615,
    }
    assert captured["annotation_only"] is True
    assert str(captured["module_path"]).endswith(
        "glycoserver/source_compiler/01-build-reference/script/prepare-ensembl.py"
    )
    source_specs = captured["sources"]
    assert isinstance(source_specs, dict)
    assert source_specs["ensembl-canis-lupus-familiaris-genome"]["release"] == "114"
    with zipfile.ZipFile(output) as archive:
        manifest = archive.read("web-reference.json").decode("utf-8")
    assert '"species": "custom"' in manifest
    assert '"source_species": "canis-lupus-familiaris"' in manifest


def test_non_core_ensembl_plan_delegates_to_generic_builder(
    tmp_path: Path,
    monkeypatch,
) -> None:
    expected = AutoBuildPlan(
        "merr",
        resolve_species("Canis lupus familiaris"),
        "ROS_Cfam_1.0",
        tmp_path,
        [],
    )

    def fake_plan(self, workflow, species, output_dir):
        assert workflow == "MERR HRP-seq"
        assert species == "Canis lupus familiaris"
        return expected

    monkeypatch.setattr(
        "glycornascout.ensembl_autobuild.EnsemblOnlyBuilder.plan",
        fake_plan,
    )
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = object()
    manager.resolve = lambda value: resolve_species(value)
    result = manager.plan(
        "MERR HRP-seq",
        "Canis lupus familiaris",
        tmp_path,
    )
    assert result is expected


def test_non_core_ensembl_build_delegates_after_download(
    tmp_path: Path,
    monkeypatch,
) -> None:
    plan = AutoBuildPlan(
        "merr",
        resolve_species("Canis lupus familiaris"),
        "ROS_Cfam_1.0",
        tmp_path,
        [],
    )
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = object()
    monkeypatch.setattr(
        AutoBuildManager,
        "download_plan",
        lambda self, selected, **kwargs: {"source__genome": tmp_path / "genome.fa"},
    )

    def fake_build(self, selected, sources):
        assert selected is plan
        assert sources == {"source__genome": tmp_path / "genome.fa"}
        return tmp_path / "reference.zip"

    monkeypatch.setattr(
        "glycornascout.ensembl_autobuild.EnsemblOnlyBuilder.build",
        fake_build,
    )
    assert manager.build(plan) == tmp_path / "reference.zip"


class _NullContext:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False
