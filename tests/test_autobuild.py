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


def test_manager_species_resolution_does_not_require_native_runtime() -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = None
    assert manager.resolve("Mus musculus").canonical == "mouse"
    assert manager.resolve("Canis lupus familiaris").core is False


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


@pytest.mark.parametrize(
    ("filename", "workflow", "species"),
    [
        ("auto-build.yml", "merr", "Mus musculus"),
        ("auto-build-ensembl-non-core.yml", "merr", "Canis lupus familiaris"),
    ],
)
def test_packaged_auto_build_examples_preserve_source_metadata(
    tmp_path: Path,
    filename: str,
    workflow: str,
    species: str,
) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    example = Path(__file__).parents[1] / "examples" / filename
    plan = manager._explicit_plan(
        workflow,
        resolve_species(species),
        tmp_path / "output",
        example,
    )
    assert plan.executable is True
    assert plan.source_metadata["assembly_accession"]
    assert plan.source_metadata["release"] == 116
    assert plan.source_metadata["taxonomy_id"] in {9615, 10090}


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


def test_non_core_cross_database_template_lists_every_native_role(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    rows = manager.manual_template(
        "rpal",
        resolve_species("Canis lupus familiaris"),
        "database mapping unavailable",
    )
    assert [row.role for row in rows] == [
        "source__transcripts",
        "source__transcript_family",
    ]
    assert all(row.name for row in rows)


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
    plan = manager.plan("rpal", "Canis lupus familiaris", tmp_path)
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
    rfam_module = ModuleType("glycoserver.rfam_sources")
    rfam_module.family_details = lambda workflow, species: []
    rfam_module.DIRECTORY_URL = "https://example.invalid/rfam/"
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler", compiler)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler.source_contract", contract)
    monkeypatch.setitem(sys.modules, "glycoserver.rfam_sources", rfam_module)
    monkeypatch.setattr("glycornascout.autobuild.activated_runtime", lambda runtime: NullContext())
    manager = AutoBuildManager(object())
    plan = manager.plan("merr", "human", tmp_path / "reference")
    assert plan.assembly == "GRCh38"
    assert plan.manual_required == ["gtf"]


def test_build_delegates_to_native_normalizer(tmp_path: Path, monkeypatch) -> None:
    import sys

    class NullContext:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    local = tmp_path / "genome.raw"
    local.write_bytes(b"ACGT")
    source = SourcePlanItem(
        source_id="genome",
        role="source__genome",
        name="genome.fa",
        format="FASTA",
        destination="source/genome.fa",
        filenames=["genome.fa"],
        provider="local",
        local_source=str(local),
    )
    plan = AutoBuildPlan(
        "merr",
        resolve_species("human"),
        "GRCh38",
        tmp_path / "auto",
        [source],
    )
    captured = {}
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    raw = ModuleType("glycoserver.raw_references")

    def normalize_direct(directory, design, sources):
        captured.update(directory=directory, design=design, sources=sources)
        path = tmp_path / "native-reference.zip"
        path.write_bytes(b"zip")
        return str(path)

    raw.normalize_direct = normalize_direct
    compiler = ModuleType("glycoserver.source_compiler")
    compiler.__path__ = []
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.MINIMAL_SCHEMA = "original-files-v2"
    compiler.source_contract = contract
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.raw_references", raw)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler", compiler)
    monkeypatch.setitem(sys.modules, "glycoserver.source_compiler.source_contract", contract)
    monkeypatch.setattr(
        "glycornascout.autobuild.activated_runtime",
        lambda runtime: NullContext(),
    )
    result = AutoBuildManager(object()).build(plan)
    assert result.read_bytes() == b"zip"
    assert captured["design"]["reference_input_schema"] == "original-files-v2"
    assert captured["sources"] == {"source__genome": tmp_path / "auto/source/genome.fa"}


def test_non_core_cross_database_build_is_rejected(tmp_path: Path) -> None:
    plan = AutoBuildPlan(
        "rpal",
        resolve_species("Canis lupus familiaris"),
        "custom",
        tmp_path,
        [],
    )
    with pytest.raises(ReferenceError, match="cross-database sources"):
        AutoBuildManager(object()).build(plan)


def test_cached_sources_can_be_resolved_offline(tmp_path: Path, monkeypatch) -> None:
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa.gz",
        "FASTA.GZ",
        ["https://example.invalid/genome.fa.gz"],
        filenames=["genome.fa.gz"],
    )
    plan = AutoBuildPlan(
        "merr",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )
    target = tmp_path / "source/genome.fa.gz"
    target.parent.mkdir()
    target.write_bytes(b"cached")
    mapping = AutoBuildManager(object()).download_plan(plan, allow_network=False)
    assert mapping["source__genome"] == target


def test_uncached_source_rejects_disabled_network(tmp_path: Path) -> None:
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa.gz",
        "FASTA.GZ",
        ["https://example.invalid/genome.fa.gz"],
        filenames=["genome.fa.gz"],
    )
    plan = AutoBuildPlan(
        "merr",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )
    with pytest.raises(ReferenceError, match="not cached"):
        AutoBuildManager(object()).download_plan(plan, allow_network=False)


def test_rnacentral_pages_are_expanded(tmp_path: Path, monkeypatch) -> None:
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=1000"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
    )
    plan = AutoBuildPlan(
        "rpal",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )

    def handler(request: httpx.Request) -> httpx.Response:
        start = int(request.url.params.get("start", "0"))
        entries = [{"id": start}, {"id": start + 1}]
        return httpx.Response(200, json={"hitCount": 1500, "entries": entries})

    real_client = httpx.Client

    def client_factory(**kwargs):
        return real_client(transport=httpx.MockTransport(handler))

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client_factory)
    mapping = AutoBuildManager(object()).download_plan(plan)
    pages = mapping["source__rnacentral-metadata-pages"]
    assert isinstance(pages, list)
    assert [path.name for path in pages] == [
        "RNAcentral-response-pages-0000.json",
        "RNAcentral-response-pages-0001.json",
    ]
