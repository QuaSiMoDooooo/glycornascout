import gzip
import hashlib
import json
import shutil
import sys
import threading
import zipfile
from contextlib import nullcontext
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
from glycornascout.errors import ConfigurationError, ReferenceError


@pytest.fixture(autouse=True)
def _isolated_download_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GLYCORNASCOUT_DOWNLOAD_CACHE", str(tmp_path / "download-cache"))
    monkeypatch.setattr("glycornascout.autobuild._download_sleep", lambda _: None)


def test_species_aliases_are_normalized() -> None:
    assert normalize_name("Homo_sapiens") == "homo sapiens"
    assert resolve_species("GRCh38").canonical == "human"
    assert resolve_species("Mus musculus").canonical == "mouse"
    assert resolve_species("TAIR10").canonical == "arabidopsis"


def test_unknown_species_becomes_safe_custom_slug() -> None:
    result = resolve_species("Canis lupus familiaris")
    assert result.canonical == "canis_lupus_familiaris"
    assert result.core is False


def test_offline_non_core_plan_reuses_existing_auto_build_yaml(tmp_path: Path) -> None:
    output = tmp_path / "reference"
    output.mkdir()
    (output / "auto-build.yml").write_text(
        """
schema_version: 1
workflow: MERR HRP-seq
species: Canis lupus familiaris
assembly: ROS_Cfam_1.0
sources:
  - source_id: genome
    role: source__genome
    name: genome.fa.gz
    format: FASTA.GZ
    urls:
      - https://example.invalid/genome.fa.gz
    destination: source/genome.fa.gz
""".strip()
        + "\n",
        encoding="utf-8",
    )
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = None
    plan = manager.plan(
        "MERR HRP-seq",
        "Canis lupus familiaris",
        output,
        allow_network=False,
    )
    assert plan.assembly == "ROS_Cfam_1.0"
    assert plan.sources[0].source_id == "genome"


def test_offline_non_core_plan_without_spec_fails_before_network(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = None
    with pytest.raises(ReferenceError, match="Offline Ensembl planning"):
        manager.plan(
            "MERR HRP-seq",
            "Canis lupus familiaris",
            tmp_path / "reference",
            allow_network=False,
        )


def test_auto_build_plan_translates_output_path_failure(tmp_path: Path) -> None:
    loop = tmp_path / "loop"
    loop.symlink_to(loop)
    manager = AutoBuildManager.__new__(AutoBuildManager)
    manager.runtime = None
    with pytest.raises(ReferenceError, match="Could not normalize auto-build output directory"):
        manager.plan("WGA-glycoRNA-profiling", "human", loop)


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
workflow: MERR HRP-seq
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
        "MERR-HRP-seq",
        resolve_species("human"),
        tmp_path / "output",
        spec,
    )
    assert plan.executable is True
    assert plan.assembly == "GRCh38"
    assert len(plan.sources) == 2
    with pytest.raises(ConfigurationError, match="species differs"):
        manager._explicit_plan("MERR-HRP-seq", resolve_species("mouse"), tmp_path, spec)


def test_explicit_auto_build_bad_utf8_fails_before_output_exists(tmp_path: Path) -> None:
    spec = tmp_path / "sources.yml"
    spec.write_bytes(b"\xff\xfe\x00invalid")
    output = tmp_path / "missing-parent" / "output"
    manager = AutoBuildManager.__new__(AutoBuildManager)
    with pytest.raises(ConfigurationError, match="Could not read") as captured:
        manager._explicit_plan(
            "MERR-HRP-seq",
            resolve_species("human"),
            output,
            spec,
        )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


@pytest.mark.parametrize(
    ("filename", "workflow", "species"),
    [
        ("auto-build.yml", "MERR-HRP-seq", "Mus musculus"),
        ("auto-build-ensembl-non-core.yml", "MERR-HRP-seq", "Canis lupus familiaris"),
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
    rows = manager.manual_template("MERR HRP-seq", species, "provider not mapped")
    plan_dir = tmp_path / "plan"
    plan_dir.mkdir()
    from glycornascout.autobuild import AutoBuildPlan

    plan = AutoBuildPlan("MERR-HRP-seq", species, "custom", plan_dir, rows)
    target = tmp_path / "auto-build.yml"
    manager.write_spec(plan, target)
    text = target.read_text(encoding="utf-8")
    assert "workflow: MERR-HRP-seq" in text
    assert (
        manager._explicit_plan("MERR-HRP-seq", species, plan_dir, target).workflow == "MERR-HRP-seq"
    )
    target.write_text(text.replace("MERR-HRP-seq", "merr"), encoding="utf-8")
    with pytest.raises(ConfigurationError, match="current workflow name"):
        manager._explicit_plan("MERR-HRP-seq", species, plan_dir, target)
    assert "provider not mapped" in text


def test_non_core_cross_database_template_lists_every_native_role(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    rows = manager.manual_template(
        "rPAL-seq",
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
        sha256=hashlib.sha256(b"ACGT").hexdigest(),
        destination="source/genome.fa.gz",
    )
    plan = AutoBuildPlan("MERR-HRP-seq", species, "GRCh38", tmp_path / "output", [source])

    def handler(request: httpx.Request) -> httpx.Response:
        assert request.headers["Accept-Encoding"] == "identity"
        return httpx.Response(200, content=b"ACGT")

    real_client = httpx.Client

    def client_factory(**kwargs):
        return real_client(transport=httpx.MockTransport(handler), **kwargs)

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client_factory)
    paths = manager.download(plan)
    assert paths[0].read_bytes() == b"ACGT"
    assert manager.download(plan)[0] == paths[0]
    paths[0].write_bytes(b"corrupt cached file")
    with pytest.raises(ReferenceError, match="SHA-256 mismatch"):
        manager.download(plan)
    assert manager.download(plan, overwrite=True)[0].read_bytes() == b"ACGT"
    source.sha256 = "0" * 64
    with pytest.raises(ReferenceError, match="SHA-256 mismatch"):
        manager.download(plan, overwrite=True)
    assert paths[0].read_bytes() == b"ACGT"
    assert not paths[0].with_suffix(".gz.part").exists()


def test_download_rejects_unresolved_plan(tmp_path: Path) -> None:
    manager = AutoBuildManager.__new__(AutoBuildManager)
    species = resolve_species("human")
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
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
    plan = manager.plan("rPAL-seq", "Canis lupus familiaris", tmp_path)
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
    plan = manager.plan("MERR HRP-seq", "human", tmp_path / "reference")
    assert plan.assembly == "GRCh38"
    assert plan.manual_required == ["gtf"]


def test_core_plan_resolves_rnacentral_and_adapter_inside_runtime_scope(
    tmp_path: Path, monkeypatch
) -> None:
    import sys

    active = False

    class RuntimeScope:
        def __enter__(self):
            nonlocal active
            active = True
            return self

        def __exit__(self, *args):
            nonlocal active
            active = False
            return False

    parent = ModuleType("glycoserver")
    parent.__path__ = []
    compiler = ModuleType("glycoserver.source_compiler")
    compiler.__path__ = []
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.species_spec = lambda value: {"assembly": "GRCh38"}
    contract.requirements = lambda workflow, species: [
        {
            "source_id": "rnacentral-metadata-pages",
            "role": "source__rnacentral-metadata-pages",
            "name": "RNAcentral.json.gz",
            "format": "JSON.GZ",
            "source_url": "",
            "multiple": True,
        },
        {
            "source_id": "adapter",
            "role": "source__adapter",
            "name": "adapter.fa",
            "format": "FASTA",
            "source_url": "",
            "multiple": False,
        },
    ]
    compiler.source_contract = contract
    rfam_module = ModuleType("glycoserver.rfam_sources")
    rfam_module.family_details = lambda workflow, species: []
    rfam_module.DIRECTORY_URL = "https://example.invalid/rfam/"
    rnacentral = ModuleType("glycoserver.rnacentral_sources")

    def source_url(species):
        assert active
        return "https://example.invalid/RNAcentral"

    rnacentral.source_url = source_url
    for module in (parent, compiler, contract, rfam_module, rnacentral):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr("glycornascout.autobuild.activated_runtime", lambda runtime: RuntimeScope())

    plan = AutoBuildManager(object()).plan(
        "Surface-FISHseq",
        "human",
        tmp_path / "reference",
    )

    assert plan.executable is True
    assert {item.source_id for item in plan.sources} == {
        "rnacentral-metadata-pages",
        "adapter",
    }
    assert plan.sources[0].urls == ["https://example.invalid/RNAcentral"]
    adapter = plan.sources[1].local_source
    assert adapter is not None
    assert Path(adapter).is_file()
    assert Path(adapter).name == "surface-seq-adapter.fa"


def test_build_delegates_to_native_normalizer(tmp_path: Path, monkeypatch) -> None:
    class NullContext:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    local = tmp_path / "genome.raw"
    local.write_text(">genome\nACGT\n", encoding="utf-8")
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
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path / "auto",
        [source],
    )
    captured = {}
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    raw = ModuleType("glycoserver.raw_references")

    def normalize_direct(directory, design, sources, **kwargs):
        captured.update(directory=directory, design=design, sources=sources, **kwargs)
        path = tmp_path / "native-reference.zip"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("web-reference.json", json.dumps({"pipeline_id": "merr"}))
            archive.writestr("source/genome.fa", ">genome\nACGT\n")
        return {"reference_bundle": str(path)}

    raw.normalize_direct = normalize_direct
    compiler = ModuleType("glycoserver.source_compiler")
    compiler.__path__ = []
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.MINIMAL_SCHEMA = "original-files-v2"
    contract.species_spec = lambda species: {"assembly": "GRCh38"}
    contract.requirements = lambda workflow, species: [{"role": "source__genome"}]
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
    assert result == tmp_path / "auto/public-reference.zip"
    with zipfile.ZipFile(result) as archive:
        assert json.loads(archive.read("web-reference.json")) == {"workflow_id": "MERR-HRP-seq"}
    with zipfile.ZipFile(tmp_path / "native-reference.zip") as archive:
        assert json.loads(archive.read("web-reference.json")) == {"pipeline_id": "merr"}
    build_receipt = json.loads((tmp_path / "auto/reference-build.json").read_text())
    assert (
        build_receipt["public_bundle"]["sha256"] == hashlib.sha256(result.read_bytes()).hexdigest()
    )
    assert (
        build_receipt["native_bundle"]["sha256"]
        == hashlib.sha256((tmp_path / "native-reference.zip").read_bytes()).hexdigest()
    )
    assert captured["design"]["reference_input_schema"] == "original-files-v2"
    staged_source = captured["sources"]["source__genome"]
    assert staged_source.name == "genome.fa"
    assert staged_source.read_text(encoding="utf-8") == ">genome\nACGT\n"
    assert AutoBuildManager(object()).build(plan) == result
    with zipfile.ZipFile(tmp_path / "native-reference.zip") as archive:
        assert json.loads(archive.read("web-reference.json")) == {"pipeline_id": "merr"}
    plan.sources.clear()
    with pytest.raises(ReferenceError, match="Missing original files: source__genome"):
        AutoBuildManager(object()).build(plan)


def test_core_source_build_applies_human_cell21_paperlike_method_contract(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GLYCORNASCOUT_METHOD_SOURCE_CACHE", str(tmp_path / "method-cache"))
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    raw = ModuleType("glycoserver.raw_references")
    compiler = ModuleType("glycoserver.source_compiler")
    compiler.__path__ = []
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.MINIMAL_SCHEMA = "original-files-v2"
    compiler.source_contract = contract
    contracts = ModuleType("glycoserver.reference_contracts")
    contracts.PAPERLIKE_REVISION = "paperlike-unified-sources-v3"
    contracts.PAPERLIKE_SCHEMA = "cell21-paperlike-repeat-trna-v1"
    captured: dict[str, object] = {}

    def normalize_direct(directory: Path, design: dict[str, object], sources: object, **kwargs):
        captured.update(directory=directory, design=design, sources=sources, **kwargs)
        path = tmp_path / "native-reference.zip"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr(
                "web-reference.json",
                json.dumps(
                    {
                        "pipeline_id": "cell21",
                        "reference_revision": design.get("reference_revision"),
                        "reference_schema": design.get("reference_schema"),
                    }
                ),
            )
        return {"reference_bundle": str(path)}

    raw.normalize_direct = normalize_direct
    for module in (parent, raw, compiler, contract, contracts):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr("glycornascout.autobuild.activated_runtime", lambda runtime: nullcontext())
    manager = AutoBuildManager(object())
    human_plan = AutoBuildPlan(
        "GlycoRNA-RT-stop-mapping",
        resolve_species("human"),
        "GRCh38.p14",
        tmp_path / "human",
        [],
    )
    result = manager._compile_core_sources(human_plan, {})
    assert captured["design"] == {
        "pipeline_id": "cell21",
        "species": "human",
        "assembly": "GRCh38.p14",
        "reference_source": "custom",
        "reference_input_schema": "original-files-v2",
        "reference_revision": "paperlike-unified-sources-v3",
        "reference_schema": "cell21-paperlike-repeat-trna-v1",
    }
    assert captured["allow_network"] is False
    assert captured["method_cache_root"] == tmp_path / "method-cache"
    with zipfile.ZipFile(result) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
    assert manifest == {
        "workflow_id": "GlycoRNA-RT-stop-mapping",
        "reference_revision": "paperlike-unified-sources-v3",
        "reference_schema": "cell21-paperlike-repeat-trna-v1",
    }

    mouse_plan = AutoBuildPlan(
        "GlycoRNA-RT-stop-mapping",
        resolve_species("mouse"),
        "GRCm39",
        tmp_path / "mouse",
        [],
    )
    manager._compile_core_sources(mouse_plan, {})
    assert captured["design"] == {
        "pipeline_id": "cell21",
        "species": "mouse",
        "assembly": "GRCm39",
        "reference_source": "custom",
        "reference_input_schema": "original-files-v2",
    }


def test_combined_sources_are_expanded_for_one_compile(tmp_path: Path, monkeypatch) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    rfam = ModuleType("glycoserver.rfam_sources")
    rnacentral = ModuleType("glycoserver.rnacentral_sources")
    raw = ModuleType("glycoserver.raw_references")
    contract = ModuleType("glycoserver.source_compiler.source_contract")
    contract.MINIMAL_SCHEMA = "original-files-v2"
    calls = []
    role_families = "source__rfam-family-fastas"
    role_metadata = "source__rnacentral-metadata-pages"

    def expand_file(path, folder, label):
        calls.append((path.name, label))
        folder.mkdir()
        target = folder / label
        target.write_bytes(b"expanded")
        return [target]

    def normalize(directory, design, sources, **kwargs):
        assert design["assembly"] == "GRCh38"
        assert set(sources) == {role_families, role_metadata}
        assert all(value[0].read_bytes() == b"expanded" for value in sources.values())
        path = directory / "native-reference.zip"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("web-reference.json", json.dumps({"pipeline_id": "rpal"}))
            archive.writestr("source/reference.fa", ">reference\nACGT\n")
        return {"reference_bundle": str(path)}

    rfam.family_details = lambda workflow, species: [{"filename": "RF00001.fa.gz"}]
    rfam.split_families = lambda path, folder, families: expand_file(path, folder, families[0])
    rnacentral.expand = lambda path, folder: expand_file(path, folder, "RNAcentral.json")
    raw.normalize_direct = normalize
    for module in (parent, rfam, rnacentral, raw, contract):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr("glycornascout.autobuild.activated_runtime", lambda runtime: nullcontext())
    manager = AutoBuildManager(object())
    plan = AutoBuildPlan("rPAL-seq", resolve_species("human"), "GRCh38", tmp_path, [])
    sources = {
        role_families: [tmp_path / "Rfam.fa.gz"],
        role_metadata: tmp_path / "RNAcentral.json.gz",
    }
    result = manager._compile_core_sources(plan, sources)
    with zipfile.ZipFile(result) as archive:
        assert json.loads(archive.read("web-reference.json")) == {"workflow_id": "rPAL-seq"}
    assert sorted(path.name for path in result.parent.iterdir()) == [
        "native-reference.zip",
        "public-reference.zip",
    ]
    with zipfile.ZipFile(result.parent / "native-reference.zip") as archive:
        assert json.loads(archive.read("web-reference.json")) == {"pipeline_id": "rpal"}
    assert calls == [("Rfam.fa.gz", "RF00001.fa.gz"), ("RNAcentral.json.gz", "RNAcentral.json")]
    sources[role_families].append(tmp_path / "RF00001.fa.gz")
    with pytest.raises(ReferenceError, match="or separate originals"):
        manager._compile_core_sources(plan, sources)


def test_non_core_cross_database_build_is_rejected(tmp_path: Path) -> None:
    plan = AutoBuildPlan(
        "rPAL-seq",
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
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=b"cached")

    real_client = httpx.Client

    def client_factory(**kwargs):
        return real_client(transport=httpx.MockTransport(handler))

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client_factory)
    mapping = AutoBuildManager(object()).download_plan(plan)
    target = mapping["source__genome"]
    assert target.read_bytes() == b"cached"
    assert AutoBuildManager(object()).download_plan(plan, allow_network=False) == mapping


def test_source_lock_supports_cross_directory_offline_reuse(
    tmp_path: Path,
    monkeypatch,
) -> None:
    first = tmp_path / "first"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        first,
        [
            SourcePlanItem(
                "genome",
                "source__genome",
                "genome.fa",
                "FASTA",
                ["https://example.invalid/genome.fa"],
                filenames=["genome.fa"],
            )
        ],
    )
    manager = AutoBuildManager(object())
    manager.write_spec(plan, first / "auto-build.yml")
    requests: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        requests.append(str(request.url))
        return httpx.Response(200, content=b">genome\nACGT\n")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    first_mapping = manager.download_plan(plan)
    first_source = first_mapping["source__genome"]
    assert first_source.read_bytes() == b">genome\nACGT\n"
    lock = first / "auto-build.lock.yml"
    assert lock.is_file()

    second = tmp_path / "second"
    second.mkdir()
    shutil.copy2(first / "auto-build.yml", second / "auto-build.yml")
    shutil.copy2(lock, second / "auto-build.lock.yml")
    shutil.copytree(first / "source", second / "source")
    reused = manager.plan(
        "MERR HRP-seq",
        "human",
        second,
        spec_file=second / "auto-build.yml",
        allow_network=False,
    )
    assert reused.source_metadata["source_lock"] == "auto-build.lock.yml"
    assert all(item.checksum_status == "pinned" for item in reused.sources)
    second_mapping = manager.download_plan(reused, allow_network=False)
    assert second_mapping["source__genome"].read_bytes() == first_source.read_bytes()
    assert requests == ["https://example.invalid/genome.fa"]


def test_source_lock_rejects_changed_bytes_before_offline_compile(
    tmp_path: Path,
    monkeypatch,
) -> None:
    output = tmp_path / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [
            SourcePlanItem(
                "genome",
                "source__genome",
                "genome.fa",
                "FASTA",
                ["https://example.invalid/genome.fa"],
                filenames=["genome.fa"],
            )
        ],
    )
    manager = AutoBuildManager(object())
    manager.write_spec(plan, output / "auto-build.yml")

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=b">genome\nACGT\n")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    mapping = manager.download_plan(plan)
    mapping["source__genome"].write_bytes(b">genome\nTGCA\n")
    locked = manager.plan(
        "MERR HRP-seq",
        "human",
        output,
        spec_file=output / "auto-build.yml",
        allow_network=False,
    )
    with pytest.raises(ReferenceError, match="SHA-256 mismatch"):
        manager.download_plan(locked, allow_network=False)


def test_same_filename_from_different_origins_uses_distinct_caches(
    tmp_path: Path,
    monkeypatch,
) -> None:
    def plan(url: str, source_id: str) -> AutoBuildPlan:
        return AutoBuildPlan(
            "MERR-HRP-seq",
            resolve_species("human"),
            "GRCh38",
            tmp_path,
            [
                SourcePlanItem(
                    source_id,
                    f"source__{source_id}",
                    "source.fa.gz",
                    "FASTA.GZ",
                    [url],
                    filenames=["source.fa.gz"],
                )
            ],
        )

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            content=b"first" if "first" in str(request.url) else b"second",
        )

    real_client = httpx.Client

    def client_factory(**kwargs):
        return real_client(transport=httpx.MockTransport(handler))

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client_factory)
    manager = AutoBuildManager(object())
    first = manager.download_plan(plan("https://example.invalid/first/source.fa.gz", "genome"))
    second = manager.download_plan(plan("https://example.invalid/second/source.fa.gz", "genome"))
    first_path = first["source__genome"]
    second_path = second["source__genome"]
    assert first_path != second_path
    assert first_path.read_bytes() == b"first"
    assert second_path.read_bytes() == b"second"
    assert (
        manager.download_plan(
            plan("https://example.invalid/first/source.fa.gz", "genome"),
            allow_network=False,
        )
        == first
    )


def test_source_receipts_redact_url_credentials_and_query(
    tmp_path: Path,
    monkeypatch,
) -> None:
    source = SourcePlanItem(
        "archive",
        "source__archive",
        "archive.fa",
        "FASTA",
        ["https://user:secret@example.invalid/archive.fa?token=super-secret#fragment"],
        filenames=["archive.fa"],
    )
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path / "reference",
        [source],
    )

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=b">archive\nACGT\n")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    mapping = AutoBuildManager(object()).download_plan(plan)
    target = mapping["source__archive"]
    receipt = (plan.output_dir / "source-download.json").read_text(encoding="utf-8")
    provenance = target.with_name(f"{target.name}.source.json").read_text(encoding="utf-8")
    public_plan = json.dumps(plan.as_dict(), sort_keys=True)
    for payload in (receipt, provenance, public_plan):
        assert "secret" not in payload
        assert "super-secret" not in payload
        assert "fragment" not in payload
        assert "https://example.invalid/archive.fa" in payload


def test_partial_http_failure_leaves_no_output_or_partial_file(
    tmp_path: Path,
    monkeypatch,
) -> None:
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        ["https://example.invalid/genome.fa"],
        filenames=["genome.fa"],
    )
    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(503, content=b"unavailable")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    monkeypatch.setattr("glycornascout.autobuild._download_sleep", lambda _: None)
    with pytest.raises(ReferenceError, match="Download failed"):
        AutoBuildManager(object()).download_plan(plan)
    assert not output.exists()
    assert not output.parent.exists()


def test_interrupted_source_download_resumes_from_the_partial_byte_offset(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b">genome\nACGT\n"
    split = 8
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        ["https://example.invalid/genome.fa"],
        sha256=hashlib.sha256(payload).hexdigest(),
        filenames=["genome.fa"],
    )
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )

    class BrokenStream(httpx.SyncByteStream):
        def __iter__(self):
            yield payload[:split]
            raise httpx.ReadError("connection closed")

    class RemainingStream(httpx.SyncByteStream):
        def __iter__(self):
            yield payload[split:]

    ranges: list[str | None] = []

    def handler(request: httpx.Request) -> httpx.Response:
        byte_range = request.headers.get("Range")
        ranges.append(byte_range)
        if byte_range is None:
            return httpx.Response(
                200,
                headers={
                    "Content-Length": str(len(payload)),
                    "ETag": '"genome-v1"',
                },
                stream=BrokenStream(),
            )
        assert byte_range == f"bytes={split}-{len(payload) - 1}"
        assert request.headers["If-Range"] == '"genome-v1"'
        return httpx.Response(
            206,
            headers={
                "Content-Range": f"bytes {split}-{len(payload) - 1}/{len(payload)}",
                "Content-Length": str(len(payload) - split),
                "ETag": '"genome-v1"',
            },
            stream=RemainingStream(),
        )

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    mapping = AutoBuildManager(object()).download_plan(plan)
    target = mapping["source__genome"]
    assert target.read_bytes() == payload
    assert ranges == [None, f"bytes={split}-{len(payload) - 1}"]
    assert not target.with_name(f".{target.name}.part").exists()


def test_offline_rnacentral_cache_miss_leaves_no_output(tmp_path: Path) -> None:
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
    )
    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    with pytest.raises(ReferenceError, match="no complete cache"):
        AutoBuildManager(object()).download_plan(plan, allow_network=False)
    assert not output.exists()
    assert not output.parent.exists()


def test_concurrent_source_requests_reuse_one_download(
    tmp_path: Path,
    monkeypatch,
) -> None:
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        ["https://example.invalid/genome.fa"],
        filenames=["genome.fa"],
    )
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )
    barrier = threading.Barrier(2)
    calls = 0
    calls_lock = threading.Lock()

    def handler(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        with calls_lock:
            calls += 1
        return httpx.Response(200, content=b">genome\nACGT\n")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )

    def worker() -> None:
        barrier.wait()
        AutoBuildManager(object()).download_plan(plan)

    threads = [threading.Thread(target=worker) for _ in range(2)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert calls == 1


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
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )
    with pytest.raises(ReferenceError, match="not cached"):
        AutoBuildManager(object()).download_plan(plan, allow_network=False)


@pytest.mark.parametrize("mode", ["bad-utf8", "missing"])
def test_local_reference_preflight_failure_leaves_no_output(
    tmp_path: Path,
    mode: str,
) -> None:
    source_path = tmp_path / "local-genome.fa"
    if mode == "bad-utf8":
        source_path.write_bytes(b"\xff\xfe\x00invalid")
    source = SourcePlanItem(
        source_id="genome",
        role="source__genome",
        name="genome.fa",
        format="FASTA",
        filenames=["genome.fa"],
        provider="local",
        local_source=str(source_path),
    )
    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    with pytest.raises(ReferenceError):
        AutoBuildManager(object()).download_plan(plan, allow_network=False)
    assert not output.exists()
    assert not output.parent.exists()


@pytest.mark.parametrize("source_format", ["ZIP", "TAR.GZ"])
def test_local_binary_source_is_not_decoded_as_utf8(
    tmp_path: Path,
    source_format: str,
) -> None:
    source_path = tmp_path / "source.bin"
    source_path.write_bytes(b"\xff\xfe\x00binary")
    source = SourcePlanItem(
        source_id="archive",
        role="source__archive",
        name="source.bin",
        format=source_format,
        filenames=["source.bin"],
        provider="local",
        local_source=str(source_path),
    )
    output = tmp_path / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    mapping = AutoBuildManager(object()).download_plan(plan, allow_network=False)
    assert mapping["source__archive"].read_bytes() == b"\xff\xfe\x00binary"


def test_ensembl_missing_metadata_fails_before_stage_creation(tmp_path: Path) -> None:
    from glycornascout.ensembl_autobuild import EnsemblOnlyBuilder

    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("Canis lupus familiaris"),
        "ROS_Cfam_1.0",
        output,
        [],
        source_metadata={},
    )
    with pytest.raises(ReferenceError, match="assembly_accession and release"):
        EnsemblOnlyBuilder(object()).build(plan, {})
    assert not output.exists()
    assert not output.parent.exists()


def test_rnacentral_pages_are_expanded(tmp_path: Path, monkeypatch) -> None:
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
    )
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path,
        [source],
    )

    calls = []
    duplicate = False

    def handler(request: httpx.Request) -> httpx.Response:
        start = int(request.url.params.get("start", "0"))
        calls.append(start)
        ids = [0, 1] if not start else ([1] if duplicate else [2])
        return httpx.Response(200, json={"hitCount": 3, "entries": [{"id": str(i)} for i in ids]})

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
    assert calls == [0, 2]
    manager = AutoBuildManager(object())
    assert manager.download_plan(plan, allow_network=False) == mapping
    assert calls == [0, 2]
    duplicate = True
    with pytest.raises(ReferenceError, match="duplicate record ID"):
        manager.download_plan(plan, overwrite=True)
    assert manager.download_plan(plan, allow_network=False) == mapping
    pages[0].write_text("{}", encoding="utf-8")
    with pytest.raises(ReferenceError, match="page checksum differs"):
        manager.download_plan(plan, allow_network=False)


def test_rnacentral_immutable_archive_supports_cold_start_and_offline_reuse(
    tmp_path: Path,
    monkeypatch,
) -> None:
    pages = [
        {"hitCount": 3, "entries": [{"id": "0"}, {"id": "1"}]},
        {"hitCount": 3, "entries": [{"id": "2"}]},
    ]
    canonical = [
        hashlib.sha256(
            json.dumps(page, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        for page in pages
    ]
    envelope = {
        "schema_version": 1,
        "snapshot": "ebi-test-v1",
        "species": "human",
        "records": 3,
        "page_count": 2,
        "pages": pages,
    }
    archive = gzip.compress(
        json.dumps(envelope, ensure_ascii=False, separators=(",", ":")).encode(),
        mtime=0,
    )
    archive_sha = hashlib.sha256(archive).hexdigest()
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
        sha256_by_index=canonical,
        expected_records=3,
        snapshot="ebi-test-v1",
        checksum_status="snapshot",
        archive_schema_version=1,
        archive_url="https://assets.invalid/rpal/human.json.gz",
        archive_sha256=archive_sha,
        archive_bytes=len(archive),
    )
    output = tmp_path / "reference"
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    calls: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        calls.append(str(request.url))
        assert str(request.url) == source.archive_url
        return httpx.Response(200, content=archive)

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    manager = AutoBuildManager(object())
    mapping = manager.download_plan(plan)
    assert calls == [source.archive_url]
    assert [path.name for path in mapping[source.role]] == [
        "RNAcentral-response-pages-0000.json",
        "RNAcentral-response-pages-0001.json",
    ]
    assert manager.download_plan(plan, allow_network=False) == mapping
    assert calls == [source.archive_url]

    page_pointer = next((output / "source").glob("rnacentral-pages-*.json"))
    cache = json.loads(page_pointer.read_text(encoding="utf-8"))
    assert cache["source_method"] == "immutable-archive"
    assert cache["archive_sha256"] == archive_sha


def test_rnacentral_immutable_archive_checksum_failure_leaves_no_output(
    tmp_path: Path,
    monkeypatch,
) -> None:
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
        sha256_by_index=["0" * 64],
        expected_records=1,
        snapshot="ebi-test-v1",
        checksum_status="snapshot",
        archive_schema_version=1,
        archive_url="https://assets.invalid/rpal/human.json.gz",
        archive_sha256="1" * 64,
        archive_bytes=10,
    )
    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )

    def handler(_: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=b"0123456789")

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    with pytest.raises(ReferenceError, match="SHA-256 differs"):
        AutoBuildManager(object()).download_plan(plan)
    assert not output.exists()
    assert not output.parent.exists()


def test_locked_rnacentral_snapshot_requires_immutable_archive(tmp_path: Path) -> None:
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
        sha256_by_index=["0" * 64],
        expected_records=1,
        snapshot="ebi-test-v1",
        checksum_status="snapshot",
    )
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path / "reference",
        [source],
    )
    with pytest.raises(ReferenceError, match="requires an immutable archive"):
        AutoBuildManager(object()).download_plan(plan, allow_network=False)
    assert not plan.output_dir.exists()


def test_rnacentral_archive_fields_roundtrip_through_spec_and_reuse_cache(
    tmp_path: Path,
    monkeypatch,
) -> None:
    pages = [
        {"hitCount": 3, "entries": [{"id": "0"}, {"id": "1"}]},
        {"hitCount": 3, "entries": [{"id": "2"}]},
    ]
    canonical = [
        hashlib.sha256(
            json.dumps(page, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        for page in pages
    ]
    envelope = {
        "schema_version": 1,
        "snapshot": "ebi-test-v1",
        "species": "human",
        "records": 3,
        "page_count": 2,
        "pages": pages,
    }
    archive = gzip.compress(
        json.dumps(envelope, ensure_ascii=False, separators=(",", ":")).encode(),
        mtime=0,
    )
    archive_sha = hashlib.sha256(archive).hexdigest()
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
        sha256_by_index=canonical,
        expected_records=3,
        snapshot="ebi-test-v1",
        checksum_status="snapshot",
        archive_schema_version=1,
        archive_url="https://assets.invalid/rpal/human.json.gz",
        archive_sha256=archive_sha,
        archive_bytes=len(archive),
    )
    output = tmp_path / "reference"
    original = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    manager = AutoBuildManager(object())
    spec = tmp_path / "auto-build.yml"
    manager.write_spec(original, spec)
    restored = manager._explicit_plan(
        "rPAL-seq",
        resolve_species("human"),
        output,
        spec,
    )
    restored_source = restored.sources[0]
    assert restored_source.archive_schema_version == 1
    assert restored_source.archive_url == source.archive_url
    assert restored_source.archive_sha256 == archive_sha
    assert restored_source.archive_bytes == len(archive)

    calls: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        calls.append(str(request.url))
        assert str(request.url) == source.archive_url
        return httpx.Response(200, content=archive)

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    mapping = manager.download_plan(restored)
    assert calls == [source.archive_url]
    assert manager.download_plan(restored, allow_network=False) == mapping
    assert calls == [source.archive_url]
    receipt = json.loads((output / "source-download.json").read_text(encoding="utf-8"))
    archive_record = receipt["inputs"][0]["archive"]
    assert archive_record == {
        "schema_version": 1,
        "url": source.archive_url,
        "sha256": archive_sha,
        "bytes": len(archive),
    }


def test_rnacentral_archive_rejects_page_digest_drift_without_build_receipt(
    tmp_path: Path,
    monkeypatch,
) -> None:
    page = {"hitCount": 1, "entries": [{"id": "0"}]}
    envelope = {
        "schema_version": 1,
        "snapshot": "ebi-test-v1",
        "species": "human",
        "records": 1,
        "page_count": 1,
        "pages": [page],
    }
    archive = gzip.compress(
        json.dumps(envelope, ensure_ascii=False, separators=(",", ":")).encode(),
        mtime=0,
    )
    source = SourcePlanItem(
        "rnacentral-metadata-pages",
        "source__rnacentral-metadata-pages",
        "RNAcentral-response-pages.json",
        "JSON",
        ["https://example.invalid/search?query=test&start=0&size=2"],
        multiple=True,
        filenames=["RNAcentral-response-pages.json"],
        provider="rnacentral-pages",
        sha256_by_index=["0" * 64],
        expected_records=1,
        snapshot="ebi-test-v1",
        checksum_status="snapshot",
        archive_schema_version=1,
        archive_url="https://assets.invalid/rpal/human.json.gz",
        archive_sha256=hashlib.sha256(archive).hexdigest(),
        archive_bytes=len(archive),
    )
    output = tmp_path / "missing-parent" / "reference"
    plan = AutoBuildPlan(
        "rPAL-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )

    def handler(_: httpx.Request) -> httpx.Response:
        return httpx.Response(200, content=archive)

    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler)),
    )
    with pytest.raises(ReferenceError, match="page 0 differs from the source lock"):
        AutoBuildManager(object()).download_plan(plan)
    assert not output.exists()
    assert not output.parent.exists()
