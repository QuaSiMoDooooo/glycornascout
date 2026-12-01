from pathlib import Path
from types import ModuleType

import httpx
import pytest

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    SpeciesAliasResolver,
    normalize_name,
    resolve_species,
)
from glycornascout.errors import ReferenceError


def test_species_aliases_are_normalized() -> None:
    assert normalize_name("Homo_sapiens") == "homo sapiens"
    assert resolve_species("GRCh38").canonical == "human"
    assert resolve_species("Mus musculus").canonical == "mouse"
    assert resolve_species("TAIR10").canonical == "arabidopsis"


def test_unknown_species_becomes_safe_custom_slug() -> None:
    result = resolve_species("Canis lupus familiaris")
    assert result.canonical == "canis_lupus_familiaris"
    assert result.core is False


def test_explicit_auto_build_yaml_is_loaded(tmp_path: Path) -> None:
    spec = tmp_path / "sources.yml"
    spec.write_text(
        """
schema_version: 1
workflow: merr
species: Homo sapiens
assembly: GRCh38
sources:
  - source_id: genome
    role: source__genome
    name: genome.fa.gz
    format: FASTA.GZ
    urls:
      - https://example.invalid/genome.fa.gz
    destination: source/genome.fa.gz
  - source_id: gtf
    role: source__gtf
    name: annotation.gtf.gz
    format: GTF.GZ
    urls:
      - https://example.invalid/annotation.gtf.gz
    destination: source/annotation.gtf.gz
""".strip()
        + "\n",
        encoding="utf-8",
    )
    manager = AutoBuildManager.__new__(AutoBuildManager)
    plan = manager._explicit_plan(
        "merr",
        resolve_species("human"),
        tmp_path / "output",
        spec,
    )
    assert plan.executable is True
    assert plan.assembly == "GRCh38"
    assert len(plan.sources) == 2


def test_manual_template_can_be_written(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    species = resolve_species("Canis lupus familiaris")
    rows = manager.manual_template("merr", species, "provider not mapped")
    plan_dir = tmp_path / "plan"
    plan_dir.mkdir()
    from glycornascout.autobuild import AutoBuildPlan

    plan = AutoBuildPlan("merr", species, "custom", plan_dir, rows)
    target = tmp_path / "auto-build.yml"
    manager.write_spec(plan, target)
    text = target.read_text(encoding="utf-8")
    assert "workflow: merr" in text
    assert "provider not mapped" in text


def test_ensembl_resolution_uses_official_response() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        assert "rest.ensembl.org" in str(request.url)
        return httpx.Response(
            200,
            json={"name": "Canis lupus familiaris", "species": "canis_lupus_familiaris"},
        )

    client = httpx.Client(transport=httpx.MockTransport(handler))
    result = SpeciesAliasResolver(client=client).resolve_ensembl("dog")
    assert result.canonical == "canis_lupus_familiaris"
    client.close()


def test_download_uses_atomic_destination(tmp_path: Path, monkeypatch) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    species = resolve_species("human")
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa.gz",
        "FASTA.GZ",
        ["https://example.invalid/genome"],
        destination="source/genome.fa.gz",
    )
    plan = AutoBuildPlan("merr", species, "GRCh38", tmp_path / "output", [source])

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=b"ACGT")

    real_client = httpx.Client

    def client_factory(**kwargs):
        return real_client(transport=httpx.MockTransport(handler))

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client_factory)
    paths = manager.download(plan)
    assert paths[0].read_bytes() == b"ACGT"
    assert manager.download(plan)[0] == paths[0]


def test_download_rejects_unresolved_plan(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    species = resolve_species("human")
    plan = AutoBuildPlan(
        "merr",
        species,
        "GRCh38",
        tmp_path,
        [SourcePlanItem("gtf", "source__gtf", "annotation.gtf", "GTF")],
        ["gtf"],
    )
    with pytest.raises(ReferenceError, match="explicit URLs"):
        manager.download(plan)


def test_unknown_species_plan_writes_manual_requirements(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = object()
    manager.resolve = lambda value: resolve_species(value)
    plan = manager.plan("merr", "Canis lupus familiaris", tmp_path)
    assert plan.executable is False
    assert plan.manual_required
    assert plan.sources[0].reason


def test_core_species_plan_reads_frozen_source_contract(tmp_path: Path, monkeypatch) -> None:
    import sys

    class NullContext:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    parent = ModuleType("glycoserver")
    parent.__path__ = []
    compiler = ModuleType("glycoserver.source_compiler")
    compiler.__path__ = []
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.species_spec = lambda value: {"assembly": "GRCh38"}
    contract.requirements = lambda workflow, species: [
        {
            "source_id": "genome",
            "role": "source__genome",
            "name": "genome.fa.gz",
            "format": "FASTA.GZ",
            "source_url": "https://example.invalid/genome",
            "multiple": False,
        },
        {
            "source_id": "gtf",
            "role": "source__gtf",
            "name": "annotation.gtf.gz",
            "format": "GTF.GZ",
            "source_url": "",
            "multiple": False,
        },
    ]
    compiler.source_contract = contract
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler", compiler)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler.source_contract", contract)
    monkeypatch.setattr("glycornascout.autobuild.activated_runtime", lambda runtime: NullContext())
    manager = AutoBuildManager(object())
    plan = manager.plan("merr", "human", tmp_path / "reference")
    assert plan.assembly == "GRCh38"
    assert plan.manual_required == ["gtf"]
