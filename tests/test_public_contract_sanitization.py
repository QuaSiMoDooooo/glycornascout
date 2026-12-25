"""Exercise both directions of the native/public workflow boundary."""

import io
import json
import re
import sys
import tarfile
import zipfile
from contextlib import nullcontext
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml
from typer.testing import CliRunner

from glycornascout import GlycoRNAScout, cli
from glycornascout.autobuild import AutoBuildPlan, resolve_species
from glycornascout.catalog import (
    GENERAL_PIPELINE,
    NATIVE_TEMPLATE_WORKFLOWS,
    WORKFLOWS,
)
from glycornascout.contract import contract_document, workflow_contract
from glycornascout.engine import AnalysisResult
from glycornascout.errors import ConfigurationError
from glycornascout.result_contract import COMPATIBILITY_MARKER
from glycornascout.results import ResultRepository, _public_fasta_header
from glycornascout.runtime import (
    _NATIVE_ASSAYS,
    _WORKFLOW_ADAPTERS,
    RuntimePaths,
    activated_runtime,
    engine_key,
    native_reference_bundle,
    public_native_identifier,
    public_native_label,
    public_native_record,
    public_reference_bundle,
)

KEYS = [engine_key(workflow.public_id) for workflow in NATIVE_TEMPLATE_WORKFLOWS]
NATIVE_VALUES = [*KEYS, *_NATIVE_ASSAYS]
INTERNAL = re.compile(
    r"(?<![A-Za-z0-9])(?:" + "|".join(map(re.escape, NATIVE_VALUES)) + r")(?![A-Za-z0-9])"
)


def clean(text):
    assert (match := INTERNAL.search(text)) is None, match


def mark_legacy_result(root):
    (root / COMPATIBILITY_MARKER).write_text(
        json.dumps(
            {
                "schema_version": 1,
                "kind": "legacy-result",
                "status": "committed",
                "candidate_namespace": "native",
            }
        )
        + "\n",
        encoding="utf-8",
    )


def bundled_runtime(tmp_path):
    root = Path(__file__).resolve().parents[1] / "src/glycornascout/resources/native-runtime"
    return RuntimePaths(
        project_root=tmp_path / "runtime-project",
        pipeline_root=tmp_path / "pipeline",
        webserver_root=root / "web",
        unified_root=root / "unified",
        registry_directory=root / "registry",
        python_executable=Path(sys.executable),
        environment_prefix=Path(sys.prefix),
        source="test",
    )


def minimal_config(public_id, output):
    from glycornascout.config import AnalysisConfig, ReferenceConfig, SampleConfig
    from glycornascout.contract import workflow_contract

    contract = workflow_contract(public_id)
    roles = [contract.sample_roles[0]]
    if public_id == "SCOOPS-seq":
        roles = [
            next(role for role in contract.sample_roles if role.condition == condition)
            for condition in ("Input_WT", "SCOOPS_WT")
        ]
    return AnalysisConfig(
        workflow=public_id,
        species=contract.example_species,
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(
                sample_id="sample" if index == 0 else f"sample-{index}",
                condition=role.condition,
                assay=role.assay,
                template_role=role.template_role,
                fastq1="reads.fastq.gz",
                fastq2="reads-2.fastq.gz" if role.paired_end else None,
            )
            for index, role in enumerate(roles)
        ],
        output_dir=output,
        validate_fastq=False,
        execute=False,
    )


def test_public_catalog_and_frozen_native_contract_share_public_ids():
    public_ids = {workflow.public_id for workflow in WORKFLOWS}
    native_ids = {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}
    assert set(_WORKFLOW_ADAPTERS) == native_ids
    assert set(contract_document().workflows) == native_ids
    for workflow in NATIVE_TEMPLATE_WORKFLOWS:
        contract = contract_document().workflows[workflow.public_id]
        assert contract.name == workflow.display_name
        assert contract.sample_roles
        assert {role.assay for role in contract.sample_roles} == {workflow.public_id}
        assert (
            _NATIVE_ASSAYS[_WORKFLOW_ADAPTERS[workflow.public_id].native_assay]
            == workflow.public_id
        )
    general = workflow_contract(GENERAL_PIPELINE)
    assert general.name == GENERAL_PIPELINE
    assert general.route == "rna"
    assert general.sample_roles == []
    assert public_ids == native_ids | {GENERAL_PIPELINE}
    with pytest.raises(ConfigurationError, match="package-owned"):
        engine_key(GENERAL_PIPELINE)


def test_ambiguous_workflow_keys_do_not_rewrite_scientific_prose():
    assert public_native_label("cell surface RNA") == "cell surface RNA"
    assert public_native_label("mapper: map-ont") == "mapper: map-ont"
    assert public_native_label("Native template: surface") == "Native template: Surface-FISHseq"
    assert (
        public_native_label("native assay: cell24-small") == "native assay: WGA-glycoRNA-profiling"
    )
    assert public_native_identifier("surface:123") == "Surface-FISHseq:123"
    assert (
        _public_fasta_header(">surface:123 cell surface RNA")
        == ">Surface-FISHseq:123 cell surface RNA"
    )
    assert public_native_record(
        {
            "pipeline_id": "surface",
            "description": "cell surface RNA",
            "rna_id": "surface:123",
            "assay": "surface-fishseq",
        }
    ) == {
        "workflow_id": "Surface-FISHseq",
        "description": "cell surface RNA",
        "rna_id": "Surface-FISHseq:123",
        "assay": "Surface-FISHseq",
    }


def test_saved_result_contracts_use_public_workflow_identity(tmp_path):
    import importlib

    with activated_runtime(bundled_runtime(tmp_path)):
        annotations = importlib.import_module("glycoserver.result_annotations")
        literature = importlib.import_module("glycoserver.literature_results")

        job = tmp_path / "job"
        result = job / "analysis/result"
        native = job / "analysis/native"
        result.mkdir(parents=True)
        (native / "samples").mkdir(parents=True)
        (result / "candidates.tsv").write_text(
            "candidate_id\trna_id\tannotation_locus\tdescription\tprojection_source\n"
            "site-1\tNR_000001.1\tchr1:10-20(+)\tRNA one\tNative RNA annotation\n",
            encoding="utf-8",
        )
        design = {
            "pipeline_id": "cell21",
            "species": "human",
            "assembly": "GRCh38",
            "reference_source": "prepared",
        }

        annotations.save_annotations(job, design)
        annotation_payload = json.loads(
            (result / "candidate-annotations.json").read_text(encoding="utf-8")
        )
        assert annotation_payload["workflow_id"] == "GlycoRNA-RT-stop-mapping"
        assert "pipeline_id" not in annotation_payload
        clean(json.dumps(annotation_payload, sort_keys=True))

        literature.finish(job, native, design)
        comparison = json.loads((result / "archive-comparison.json").read_text(encoding="utf-8"))
        assert comparison["workflow_id"] == "GlycoRNA-RT-stop-mapping"
        assert "pipeline_id" not in comparison
        clean(json.dumps(comparison, sort_keys=True))


def test_existing_native_annotations_are_projected_through_public_boundary(tmp_path):
    job = tmp_path / "job"
    result = job / "analysis/result"
    result.mkdir(parents=True)
    internal = "SEQ_9b1a1ae8af798079ff2015d2"
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\tdescription\tsequence\n"
        f"{internal}\t{internal}\tRNA internal\tACGT\n",
        encoding="utf-8",
    )
    (result / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "version": "candidate-annotations-v17",
                "source_sha256": {"reference": "private"},
                "input_signature": {"files": ["private"]},
                "workflow_id": "WGA-glycoRNA-profiling",
                "candidates": {
                    internal: {
                        "rna_id": internal,
                        "candidate_id": internal,
                        "reference_ids": ["URS00027E1AA4_10090"],
                        "rna_name": "RNA reference",
                        "source_records": [{"candidate_id": internal}],
                    }
                },
            }
        ),
        encoding="utf-8",
    )

    mark_legacy_result(job)
    repository = ResultRepository(job)
    output = repository.export_artifact("annotations", tmp_path / "public-annotations.json")
    rendered = output.read_text(encoding="utf-8")
    payload = json.loads(rendered)

    assert set(payload) == {"workflow_id", "candidates"}
    assert list(payload["candidates"]) == ["Candidate-000001"]
    annotation = payload["candidates"]["Candidate-000001"]
    assert annotation["candidate_id"] == "Candidate-000001"
    assert annotation["rna_id"] == "Candidate-000001"
    assert annotation["reference_ids"] == ["URS00027E1AA4_10090"]
    assert annotation["source_records"] == [{"candidate_id": "Candidate-000001"}]
    assert internal not in rendered
    assert "source_sha256" not in rendered
    assert "input_signature" not in rendered


def test_native_tables_force_public_runtime_projection(tmp_path, monkeypatch):
    job = tmp_path / "job"
    result = job / "analysis/result"
    result.mkdir(parents=True)
    internal = "SEQ_9b1a1ae8af798079ff2015d2"
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\tdescription\tsequence\n"
        f"{internal}\t{internal}\tRNA internal\tACGT\n",
        encoding="utf-8",
    )
    (result / "evidence.tsv").write_text(
        f'candidate_id\tnative_result\n{internal}\t"{{\\"candidate_id\\":\\"{internal}\\"}}"\n',
        encoding="utf-8",
    )
    (job / "config.yaml").write_text(
        yaml.safe_dump({"web_design": {"pipeline_id": "cell24"}}),
        encoding="utf-8",
    )

    runtime_calls = 0

    def runtime_factory():
        nonlocal runtime_calls
        runtime_calls += 1
        return object()

    public_results = ModuleType("glycoserver.public_results")

    def public_result_table(_root, _design, name):
        if name == "candidates.tsv":
            text = (
                "candidate_id\trna_id\tdescription\tsequence\n"
                "Candidate-000001\tURS0000000001\tRNA public\tACGT\n"
            )
        else:
            text = (
                "candidate_id\tnative_result\n"
                'Candidate-000001\t{"candidate_id":"Candidate-000001"}\n'
            )
        return io.BytesIO(text.encode())

    public_results.public_result_table = public_result_table
    sys.modules[public_results.__name__] = public_results

    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda _: nullcontext())
    mark_legacy_result(job)
    repository = ResultRepository(job, runtime_factory=runtime_factory)
    candidates = repository.export_table("candidates", tmp_path / "public-candidates.tsv")
    evidence = repository.export_table("evidence", tmp_path / "public-evidence.tsv")

    assert runtime_calls == 1
    assert "Candidate-000001" in candidates.read_text(encoding="utf-8")
    assert "Candidate-000001" in evidence.read_text(encoding="utf-8")
    assert internal not in candidates.read_text(encoding="utf-8")
    assert internal not in evidence.read_text(encoding="utf-8")


def test_public_tables_do_not_discover_runtime(tmp_path):
    job = tmp_path / "job"
    result = job / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\tdescription\tsequence\n"
        "Candidate-000001\tURS0000000001\tRNA public\tACGT\n",
        encoding="utf-8",
    )
    (result / "evidence.tsv").write_text(
        'candidate_id\tnative_result\nCandidate-000001\t{"candidate_id":"Candidate-000001"}\n',
        encoding="utf-8",
    )

    def unexpected_runtime():
        raise AssertionError("public examples must not discover the native runtime")

    mark_legacy_result(job)
    repository = ResultRepository(job, runtime_factory=unexpected_runtime)
    candidates = repository.export_table("candidates", tmp_path / "candidates.tsv")
    evidence = repository.export_table("evidence", tmp_path / "evidence.tsv")

    assert "Candidate-000001" in candidates.read_text(encoding="utf-8")
    assert "Candidate-000001" in evidence.read_text(encoding="utf-8")


def test_version_fields_are_projected_to_public_workflow_names():
    record = public_native_record(
        {
            "version": "unified-cell21-source-v1",
            "annotation_integrity": {"version": "unified-cell24-source-v1"},
        }
    )
    clean(json.dumps(record))
    assert record["version"] == "unified-GlycoRNA-RT-stop-mapping-source-v1"
    assert record["annotation_integrity"]["version"] == "unified-WGA-glycoRNA-profiling-source-v1"


def test_bootstrap_and_native_tool_public_metadata_do_not_leak_machine_keys(tmp_path, monkeypatch):
    from glycornascout.bootstrap import plan_bootstrap
    from glycornascout.native_tools import native_tool_environments, native_tool_manifest

    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    plan = plan_bootstrap(tmp_path / "tools", solver="micromamba")
    plan_payload = plan.as_dict()
    clean(json.dumps(plan_payload, sort_keys=True))
    assert "rt_stop_prefix" in plan_payload
    assert "cell21_prefix" not in plan_payload

    manifest, _manifest_sha = native_tool_manifest()
    public_inventory = {
        "environments": {
            name: {
                "relative_prefix": record["relative_prefix"],
                "recipe": record["recipe"],
            }
            for name, record in native_tool_environments().items()
        },
        "package_tools": {
            name: {"resource": record["resource"]}
            for name, record in manifest["package_tools"].items()
        },
        "external_tools": {
            name: {
                "environment": record["environment"],
                "relative_executable": record.get("relative_executable"),
            }
            for name, record in manifest["external_tools"].items()
        },
    }
    clean(json.dumps(public_inventory, sort_keys=True))


@pytest.mark.parametrize("filename", ["parameters.md", "parameters.zh.md"])
def test_bilingual_role_reference_matches_public_contract(filename):
    page = Path(__file__).resolve().parents[1] / "docs" / filename
    current = None
    in_roles = False
    observed = {}
    by_heading = {
        "GlycoRNA RT-stop mapping": "GlycoRNA-RT-stop-mapping",
        "MERR HRP-seq": "MERR-HRP-seq",
        "SPCgRNA (N-glycoRNA)": "SPCgRNA-N-glycoRNA",
        "WGA glycoRNA profiling": "WGA-glycoRNA-profiling",
        "GalNAz-ONT glycoRNA profiling": "GalNAz-ONT-glycoRNA-profiling",
        "TnORNA (Tn-type O-glycoRNA)": "TnORNA-Tn-type-O-glycoRNA",
        "Large-EV glycoRNA profiling": "Large-EV-glycoRNA-profiling",
        "VEGF-A165 RNA capture": "VEGF-A165-RNA-capture",
    }
    workflows = {item.public_id: item for item in NATIVE_TEMPLATE_WORKFLOWS}
    for line in page.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            heading = line[3:]
            public_id = by_heading.get(heading, heading)
            current = workflows.get(public_id)
            if current is None:
                in_roles = False
                continue
            observed[current.public_id] = {}
            in_roles = False
        elif line.startswith("### "):
            in_roles = line in {"### Historical example roles", "### 文献示例角色"}
        elif in_roles and line.startswith("| ") and not line.startswith("| ---"):
            cells = [cell.strip().strip("`") for cell in line.split("|")[1:-1]]
            if cells and cells[0] not in {"Template role", "模板角色"}:
                observed[current.public_id][cells[0]] = cells[2]

    assert set(observed) == {workflow.public_id for workflow in NATIVE_TEMPLATE_WORKFLOWS}
    for workflow in NATIVE_TEMPLATE_WORKFLOWS:
        expected = {
            role.template_role: role.assay
            for role in contract_document().workflows[workflow.public_id].sample_roles
        }
        assert observed[workflow.public_id] == expected


@pytest.mark.parametrize("workflow", NATIVE_TEMPLATE_WORKFLOWS, ids=lambda item: item.public_id)
def test_rejected_native_assay_values_do_not_leak_in_validation_errors(workflow, tmp_path):
    from glycornascout.config import load_analysis_config

    config = minimal_config(workflow.public_id, tmp_path / "result").model_dump(mode="json")
    config["samples"][0]["assay"] = _WORKFLOW_ADAPTERS[workflow.public_id].native_assay
    source = tmp_path / "invalid.yml"
    source.write_text(yaml.safe_dump(config), encoding="utf-8")
    with pytest.raises(ConfigurationError) as error:
        load_analysis_config(source)
    clean(str(error.value))


def test_reference_bundle_manifest_stays_public_outside_runtime(tmp_path):
    workflow = next(
        item for item in NATIVE_TEMPLATE_WORKFLOWS if item.public_id == "WGA-glycoRNA-profiling"
    )
    source = tmp_path / "native.zip"
    with zipfile.ZipFile(source, "w") as archive:
        archive.writestr(
            "web-reference.json",
            json.dumps(
                {
                    "pipeline_id": engine_key(workflow.public_id),
                    "species": "mouse",
                    "files": [],
                }
            ),
        )
        archive.writestr("reference/example.fa", ">RNA\nACGT\n")
    original_bytes = source.read_bytes()

    public = public_reference_bundle(source, workflow.public_id)
    assert source.read_bytes() == original_bytes
    with zipfile.ZipFile(public) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
        clean(json.dumps(manifest))
        assert manifest["workflow_id"] == workflow.public_id
        assert "pipeline_id" not in manifest

    destination = tmp_path / "private/native.zip"
    native = native_reference_bundle(public, workflow.public_id, destination)
    assert native == public
    assert public.read_bytes() == native.read_bytes()
    assert not destination.exists()
    with zipfile.ZipFile(native) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
        assert manifest["workflow_id"] == workflow.public_id
        assert "pipeline_id" not in manifest

    legacy = tmp_path / "legacy.zip"
    with zipfile.ZipFile(legacy, "w") as archive:
        archive.writestr("web-reference.json", json.dumps({"pipeline_id": "cell24"}))
    with pytest.raises(ConfigurationError, match="public workflow_id"):
        native_reference_bundle(legacy, workflow.public_id, tmp_path / "rejected.zip")


@pytest.mark.parametrize(
    "workflow", NATIVE_TEMPLATE_WORKFLOWS, ids=lambda workflow: workflow.public_id
)
def test_public_workflow_outputs(workflow, tmp_path, monkeypatch, capsys):
    public_id = workflow.public_id
    key = engine_key(public_id)
    result_dir = tmp_path / "analysis/result"
    result_dir.mkdir(parents=True)
    native_row = f"workflow\tcandidate_id\trna_id\tsequence\n{key}\t{key}:123\t{key}:123\tACGT\n"
    candidates = result_dir / "candidates.tsv"
    candidates.write_text(native_row, encoding="utf-8")
    (tmp_path / "config.yaml").write_text(
        yaml.safe_dump({"web_design": {"pipeline_id": key}}), encoding="utf-8"
    )
    (result_dir / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "candidates": {f"{key}:123": {"workflow": key, "rna_name": "RNA one"}},
            }
        ),
        encoding="utf-8",
    )
    native_files = {
        f"{key}/candidates.tsv": native_row,
        f"{key}/sites.fa": f">{key}:123\nACGT\n",
        f"{key}/summary.json": json.dumps({"workflow": key}),
        f"{key}/effective.json": json.dumps(
            {"workflow": key, "reference": f"{key}:mouse", "name_policy": f"{key}-reference-rank"}
        ),
        f"{key}/effective.yaml": f"workflow: {key}\n",
        f"{key}/workflow.log": f"Native template: {key}\n",
    }
    native = result_dir / "native-results.tar.gz"
    with tarfile.open(native, "w:gz") as archive:
        for name, content in native_files.items():
            raw = content.encode()
            member = tarfile.TarInfo(name)
            member.size = len(raw)
            archive.addfile(member, io.BytesIO(raw))

    monkeypatch.setattr(cli, "_runtime", lambda _: object())
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda _: nullcontext())
    public_results = ModuleType("glycoserver.public_results")
    public_results.public_result_table = lambda *_: io.BytesIO(native_row.encode())
    public_results.public_annotation_document = lambda data: data
    public_results.public_native_archive = lambda *_: None
    annotations = ModuleType("glycoserver.result_annotations")
    annotations.load_annotations = lambda *_: {"workflow": key}
    for module in (public_results, annotations):
        monkeypatch.setitem(sys.modules, module.__name__, module)

    def run_analysis(config):
        assert config.workflow_id == public_id
        return AnalysisResult(
            tmp_path,
            config.workflow_id,
            "human",
            workflow.route,
            candidates,
            None,
            None,
            tmp_path / "config.yaml",
        )

    api_client = GlycoRNAScout(object(), engine=SimpleNamespace(run=run_analysis))
    api_result = api_client.identify(minimal_config(public_id, tmp_path / "api-result"))
    assert api_result.workflow == public_id
    clean(json.dumps(api_result.as_dict()))
    monkeypatch.setattr("glycornascout.api.discover_runtime", lambda *_: object())
    monkeypatch.setattr("glycornascout.api.WebserverEngine", lambda *_: api_client.engine)

    spec = tmp_path / "analysis.yml"
    config = minimal_config(public_id, tmp_path / "result").model_dump(mode="json")
    config["workflow"] = workflow.display_name
    spec.write_text(yaml.safe_dump(config), encoding="utf-8")

    runner = CliRunner()
    catalog = runner.invoke(cli.app, ["catalog", "--json"])
    assert catalog.exit_code == 0, catalog.output
    catalog_rows = json.loads(catalog.stdout)
    for item in catalog_rows:
        clean(item["id"])
        clean(item["public_id"])
        clean(item["display_name"])
    assert {item["public_id"] for item in catalog_rows} == {item.public_id for item in WORKFLOWS}
    item = next(row for row in catalog_rows if row["public_id"] == public_id)
    assert {role["assay"] for role in item["sample_roles"]} == {public_id}
    plain = runner.invoke(cli.app, ["catalog", "--route", workflow.route])
    assert workflow.display_name in plain.stdout
    receipt = runner.invoke(cli.app, ["identify", "--config", str(spec)])
    assert receipt.exit_code == 0, receipt.exception
    clean(receipt.stdout)
    assert json.loads(receipt.stdout)["workflow"] == public_id

    monkeypatch.setattr(
        cli.AutoBuildManager,
        "plan",
        lambda *_args, **_kwargs: AutoBuildPlan(
            public_id,
            resolve_species("human"),
            "GRCh38",
            tmp_path,
            [],
        ),
    )
    reference = runner.invoke(
        cli.app,
        [
            "reference",
            "--workflow",
            public_id,
            "--species",
            "human",
            "--out",
            str(tmp_path),
            "--write-template",
            str(tmp_path / "auto-build.yml"),
        ],
    )
    assert reference.exit_code == 0, reference.exception
    clean(reference.stdout)
    assert json.loads(reference.stdout)["workflow"] == public_id
    clean((tmp_path / "auto-build.yml").read_text(encoding="utf-8"))

    query = tmp_path / "query.fa"
    target = tmp_path / "target.fa"
    query.write_text(">query\nACGT\n", encoding="utf-8")
    target.write_text(">target\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(cli, "_runtime", lambda _: object())
    monkeypatch.setattr(
        "glycornascout.tools.BlastTool.run",
        lambda *_args, **_kwargs: {
            "workflow": key,
            "workflow_id": key,
            "assay": _WORKFLOW_ADAPTERS[public_id].native_assay,
        },
    )
    tool = runner.invoke(
        cli.app,
        [
            "tool",
            "--blast",
            "--query",
            str(query),
            "--target",
            str(target),
            "--out",
            str(tmp_path / "tool-result"),
        ],
    )
    assert tool.exit_code == 0, tool.exception
    clean(tool.stdout)
    tool_payload = json.loads(tool.stdout)
    assert tool_payload["workflow"] == public_id
    assert tool_payload["workflow_id"] == public_id
    assert tool_payload["assay"] == public_id

    mark_legacy_result(tmp_path)
    repository = ResultRepository(tmp_path)
    fasta = repository.fasta(rna_id=f"{public_id}:123")
    clean(fasta)
    assert fasta == ">Candidate-000001\nACGT\n"
    assert repository.candidates()[0]["workflow"] == public_id
    assert repository.design()["workflow_id"] == public_id
    assert "pipeline_id" not in repository.design()
    clean(json.dumps(repository.annotations()))
    assert "pipeline_id" not in json.dumps(repository.design())

    for kind in ("candidates", "evidence", "reproduction", "annotations", "native"):
        destination = tmp_path / f"{kind}.out"
        exported = runner.invoke(
            cli.app,
            ["export", "--result", str(tmp_path), "--kind", kind, "--out", str(destination)],
        )
        assert exported.exit_code == 0, exported.exception
        if kind == "native":
            with tarfile.open(destination) as archive:
                for member in archive:
                    clean(member.name)
                    content = archive.extractfile(member).read().decode()
                    clean(content)
                    if member.name.endswith((".json", ".yaml", ".yml")):
                        assert public_id in content
        else:
            content = destination.read_text(encoding="utf-8")
            clean(content)
            assert public_id in content
    assert candidates.read_text(encoding="utf-8") == native_row

    config = minimal_config(public_id, tmp_path / "invalid").model_dump(mode="json")
    config["workflow"] = key
    spec.write_text(yaml.safe_dump(config), encoding="utf-8")
    invalid = runner.invoke(cli.app, ["identify", "--config", str(spec)])
    assert invalid.exit_code != 0
    clean(str(invalid.exception))
    assert "current workflow name" in str(invalid.exception)

    monkeypatch.setattr(cli, "app", lambda: (_ for _ in ()).throw(invalid.exception))
    with pytest.raises(SystemExit):
        cli.main()
    clean(capsys.readouterr().err)
