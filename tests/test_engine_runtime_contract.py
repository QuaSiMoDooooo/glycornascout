import csv
import io
import json
import os
import subprocess
import sys
import tarfile
import threading
import zipfile
from contextlib import nullcontext
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml
from pydantic import ValidationError
from typer.testing import CliRunner

from glycornascout import cli
from glycornascout.autobuild import AutoBuildPlan, SourcePlanItem, SpeciesResolution
from glycornascout.catalog import workflow_by_id
from glycornascout.cli import app
from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    MotifConfig,
    ReferenceConfig,
    SampleConfig,
    load_analysis_config,
)
from glycornascout.engine import WebserverEngine, _uploaded_reference_profile
from glycornascout.errors import ConfigurationError, ReferenceError, WorkflowError
from glycornascout.execution import OutputDirectoryLock
from glycornascout.task_plan import TaskPlan, save_bound_effective


class FakeEntry:
    def __init__(self) -> None:
        self.template_species: list[str] = []

    def entry(self, pipeline_id):
        assert pipeline_id == "merr"
        return {"example": {"species": "human"}}

    def template(self, workflow, species, **kwargs):
        self.template_species.append(species)
        return {
            "samples": [
                {
                    "template_role": "SRR23851082",
                    "condition": "label_enriched",
                    "assay": "native",
                    "library_structure": "",
                    "read2_keys": ["r2"],
                }
            ],
            "assembly": "GRCh38",
            "reference_snapshot": "unified-test",
            "reference_revision": "v1",
        }

    def validate(self, design):
        assert design["pipeline_id"] == "merr"
        return design

    def inspect_bundle(self, path):
        raise AssertionError("test must supply a reference inspector")

    def make_config(self, output, design, paths):
        path = output / "config.yaml"
        path.write_text(
            yaml.safe_dump(
                {
                    "environment_prefix": sys.prefix,
                    "references": {"human": "/tmp/reference"},
                    "files": paths,
                }
            ),
            encoding="utf-8",
        )
        (output / "native-template/main").mkdir(parents=True, exist_ok=True)
        return path


def _runtime(tmp_path: Path) -> SimpleNamespace:
    return SimpleNamespace(
        unified_root=tmp_path / "unified",
        registry_directory=tmp_path / "registry",
        metadata=lambda: {"runtime": "test"},
    )


def _config(tmp_path: Path, *, execute: bool = False) -> AnalysisConfig:
    return AnalysisConfig(
        workflow="MERR HRP-seq",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(
                sample_id="input",
                condition="label_enriched",
                cohort="cohort",
                replicate="1",
                template_role="SRR23851082",
                fastq1=tmp_path / "input.fastq.gz",
                fastq2=tmp_path / "input_2.fastq.gz",
            )
        ],
        output_dir=tmp_path / "job",
        validate_fastq=False,
        execute=execute,
    )


def _rt_stop_config(tmp_path: Path) -> AnalysisConfig:
    reference = tmp_path / "reference"
    reference.mkdir()
    (reference / "web-reference.json").write_text(
        json.dumps(
            {
                "assembly": "synthetic-v1",
                "contract_version": 3,
                "files": [
                    {
                        "format": "FASTA",
                        "path": "repeat.fa",
                        "required": True,
                        "role": "repeat_fasta",
                    }
                ],
                "reference_root": "payload",
                "species": "custom",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (reference / "payload").mkdir()
    (reference / "payload/repeat.fa").write_text(
        ">Repeat_regions\n" + "ACGT" * 200 + "\n", encoding="utf-8"
    )
    roles = [
        ("SRR10075164", "Input"),
        ("SRR10075165", "Input"),
        ("SRR10075166", "Enriched"),
        ("SRR10075167", "Enriched"),
        ("SRR10075168", "Input"),
        ("SRR10075169", "Input"),
        ("SRR10075170", "Enriched"),
        ("SRR10075171", "Enriched"),
    ]
    return AnalysisConfig(
        workflow="GlycoRNA RT-stop mapping",
        species="synthetic_fixture",
        reference=ReferenceConfig(mode="custom", root=reference),
        samples=[
            SampleConfig(
                sample_id=f"library-{index}",
                condition=condition,
                cohort="cohort",
                replicate=str(index),
                template_role=role,
                fastq1=tmp_path / "reads" / f"library-{index}.fastq.gz",
            )
            for index, (role, condition) in enumerate(roles, start=1)
        ],
        output_dir=tmp_path / "job",
        validate_fastq=False,
        generate_report=False,
        execute=False,
    )


def _write_rt_stop_archive(task: Path) -> Path:
    result = task / "analysis/result"
    result.mkdir(parents=True)
    rows = []
    for index in range(20):
        rows.append(
            {
                "site_id": f"SITE_{index:09d}",
                "cohort": "cohort",
                "branch": "repeat",
                "reference_id": "Repeat_regions",
                "reference_position": "100",
                "strand": "+" if index % 2 else "-",
                "reads_input": "10",
                "RPM_input": "1.0",
                "reads_enriched": "20" if index < 10 else "1",
                "RPM_enriched": "4.0" if index < 10 else "0.2",
                "log2FC": "2.0" if index < 10 else "-2.0",
                "site_enriched": "True" if index < 10 else "False",
            }
        )
    payload = io.StringIO()
    writer = csv.DictWriter(payload, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    data = payload.getvalue().encode("utf-8")
    archive = result / "native-results.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        member = tarfile.TarInfo("cohort/custom/all-rtstop-sites.tsv")
        member.size = len(data)
        handle.addfile(member, io.BytesIO(data))
    return archive


def _modules(monkeypatch, entry=None) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    selected_entry = entry or FakeEntry()
    modules = {
        "glycoserver.fastq_validation": {"inspect_fastq": lambda *args, **kwargs: {}},
        "glycoserver.literature_results": {
            "convert": lambda *args, **kwargs: None,
            "finish": lambda *args, **kwargs: None,
        },
        "glycoserver.group_runtime": {"requires_fanout": lambda design: False},
        "glycoserver.result_alignment": {"save": lambda *args: None},
        "glycoserver.screening_overview": {"publish": lambda *args: None},
        "glycoserver.public_results": {"redact_text": lambda text, aliases: text},
        "glycoserver.literature_worker": {
            "check_pairs": lambda *args, **kwargs: None,
            "prepare_rpal_cpup": lambda *args, **kwargs: None,
        },
        "glycoserver.reference_builders": {"build_reference": lambda *args, **kwargs: {}},
        "glycoserver.reference_uploads": {"stage_bundle": lambda *args, **kwargs: ({}, {})},
        "glycoserver.result_groups": {
            "evidence_groups": lambda *args: SimpleNamespace(project_many=lambda row: [row]),
        },
        "glycoserver.task_reference_sources": {"consumer": lambda *args: None},
        "glycoserver.workflow": {"make_config": selected_entry.make_config},
        "glycoserver.workflow_selection": {
            "current_entry": lambda: selected_entry,
            "validate": selected_entry.validate,
        },
    }
    for name, attributes in modules.items():
        module = ModuleType(name)
        for key, value in attributes.items():
            setattr(module, key, value)
        monkeypatch.setitem(sys.modules, name, module)

    def materialize(output, design, paths, *, type_subset, saved_design, runtime):
        from glycornascout.errors import TemplateCompatibilityError

        assert runtime is not None
        previous = set(output.iterdir())
        try:
            path = selected_entry.make_config(output, design, paths)
        except (OSError, ValueError, KeyError) as error:
            for created in set(output.iterdir()) - previous:
                if created.is_dir() and not created.is_symlink():
                    import shutil

                    shutil.rmtree(created)
                else:
                    created.unlink()
            raise TemplateCompatibilityError(
                f"Native template binding failed for {design['pipeline_id']}: {error}"
            ) from None
        payload = yaml.safe_load(path.read_text(encoding="utf-8"))
        payload["web_design"] = saved_design
        payload["files"] = paths
        payload["environment_prefix"] = sys.prefix
        if type_subset:
            payload["target_rna_types"] = design["target_rna_types"]
        path.write_text(yaml.safe_dump(payload), encoding="utf-8")
        (output / "task-binding.json").write_text(
            json.dumps({"status": "task_configuration_bound_not_scientific_execution_accepted"})
            + "\n",
            encoding="utf-8",
        )
        return path

    # Engine tests use a dependency double. Real sealed-template installation
    # is covered independently in test_adapter_contract.py.
    monkeypatch.setattr("glycornascout.engine.materialize_native_template", materialize)


def _result_repository(monkeypatch) -> None:
    class Repository:
        def __init__(self, directory, *, runtime, allow_internal_staging=False):
            assert allow_internal_staging is True
            self.directory = directory

        def export_table(self, kind, destination):
            if kind == "candidates":
                destination.write_text(
                    "candidate_id\trna_id\nCandidate-000001\tRNA1\n",
                    encoding="utf-8",
                )
            else:
                destination.write_text(
                    "candidate_id\nCandidate-000001\n",
                    encoding="utf-8",
                )
            return destination

        def export_artifact(self, kind, destination, *, candidate_aliases=None):
            assert kind == "annotations"
            destination.write_text(
                '{"candidates": {"Candidate-000001": {}}}\n',
                encoding="utf-8",
            )
            return destination

        def sections(self):
            return {}

        def distribution(self):
            return {}

    monkeypatch.setattr("glycornascout.engine.ResultRepository", Repository)


def _write_execution_results(output: Path) -> None:
    result = output / "analysis/result"
    result.mkdir(parents=True, exist_ok=True)
    (result / "candidates.tsv").write_text("candidate_id\nr1\n", encoding="utf-8")
    (result / "evidence.tsv").write_text("candidate_id\nr1\n", encoding="utf-8")


def test_engine_configuration_only_path(tmp_path: Path, monkeypatch) -> None:
    def unexpected(*args, **kwargs):
        pytest.fail("planning accessed the native runtime")

    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    result = WebserverEngine(runtime_context=unexpected, runner=unexpected).run(_config(tmp_path))
    assert result.configuration.name == "config.json"
    public = result.configuration.read_text(encoding="utf-8")
    assert "pipeline_id" not in public
    assert load_analysis_config(result.configuration).workflow == "MERR-HRP-seq"
    assert {path.name for path in result.job_directory.iterdir()} == {
        "config.json",
        "effective.json",
    }


def test_prepared_reference_rejects_explicit_assembly_mismatch(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.reference.assembly = "GRCh37"
    with pytest.raises(ReferenceError, match="Prepared reference assembly is 'GRCh38'"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)


@pytest.mark.parametrize(
    "manifest",
    [
        {"workflow_id": "MERR-HRP-seq"},
        {"pipeline_id": "merr"},
    ],
)
def test_custom_non_core_reference_uses_example_template_and_source_identity(
    tmp_path: Path,
    monkeypatch,
    manifest: dict[str, str],
) -> None:
    class CustomEntry(FakeEntry):
        def validate(self, design):
            assert design["species"] == "custom"
            assert design["reference_source"] == "custom"
            assert design["reference"] == "custom"
            return design

    entry = CustomEntry()
    _modules(monkeypatch, entry)
    monkeypatch.setattr(
        "glycornascout.engine._uploaded_reference_profile",
        lambda *args, **kwargs: ("ROS_Cfam_1.0", None),
    )
    reference_bundle = tmp_path / "reference.zip"
    with zipfile.ZipFile(reference_bundle, "w") as archive:
        archive.writestr("web-reference.json", json.dumps(manifest))
    config = _config(tmp_path, execute=True).model_copy(
        update={
            "species": "canis_lupus_familiaris",
            "reference": ReferenceConfig(
                mode="custom", bundle=reference_bundle, assembly="ROS_Cfam_1.0"
            ),
        }
    )

    def staged(output, design, bundle):
        assert design["species"] == "custom"
        assert Path(bundle).name == "reference.zip"
        raise ReferenceError("staging checked")

    monkeypatch.setattr(sys.modules["glycoserver.reference_uploads"], "stage_bundle", staged)
    with pytest.raises(ReferenceError, match="staging checked"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)
    assert (
        load_analysis_config(config.output_dir / "config.json").reference.bundle == reference_bundle
    )
    assert entry.template_species == ["custom"]


def test_engine_rejects_existing_task(tmp_path: Path) -> None:
    output = tmp_path / "job"
    output.mkdir()
    (output / "config.yaml").write_text("existing", encoding="utf-8")
    config = _config(tmp_path)
    with pytest.raises(Exception, match="already contains"):
        WebserverEngine(_runtime(tmp_path)).run(config)


def test_reference_profile_binds_zip_assembly_and_source_species(
    tmp_path: Path, monkeypatch
) -> None:
    path = tmp_path / "reference.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("web-reference.json", '{"contract_version": 3}')
    manifest = {
        "pipeline_id": "merr",
        "species": "custom",
        "source_species": "canis-lupus-familiaris",
        "assembly": "ROS_Cfam_1.0",
    }
    parent = ModuleType("glycoserver")
    parent.raw_references = ModuleType("glycoserver.raw_references")
    parent.source_zip = ModuleType("glycoserver.source_zip")
    uploads = ModuleType("glycoserver.reference_uploads")

    def old_inspector(path):
        pytest.fail("native source ZIP reached the old reference inspector")

    uploads.inspect_bundle = old_inspector
    inspect_native = lambda path, design=None: manifest  # noqa: E731
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.reference_uploads", uploads)
    assert _uploaded_reference_profile(
        path, "merr", "custom", "canis_lupus_familiaris", None, inspect_native=inspect_native
    ) == (
        "ROS_Cfam_1.0",
        None,
    )
    for arguments, field in [
        (("amour", "custom", "canis_lupus_familiaris", None), "pipeline_id"),
        (("merr", "human", "human", None), "species"),
        (("merr", "custom", "felis_catus", None), "source species"),
        (("merr", "custom", "canis_lupus_familiaris", "other"), "assembly"),
    ]:
        with pytest.raises(ReferenceError, match=field):
            _uploaded_reference_profile(path, *arguments, inspect_native=inspect_native)
    with pytest.raises(ReferenceError, match="Cannot read"):
        _uploaded_reference_profile(
            tmp_path / "absent.zip", "merr", "human", "human", None, inspect_native=inspect_native
        )

    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("genome.fa.gz", "placeholder")
    parent.raw_references.peek = lambda path, design: False
    parent.source_zip.SCHEMA = "original-source-zip-v3"
    parent.source_zip.inspect = lambda path, design: dict(design, assembly="GRCh38")
    assert _uploaded_reference_profile(
        path, "merr", "human", "human", None, inspect_native=inspect_native
    ) == (
        "GRCh38",
        "original-source-zip-v3",
    )


def test_reference_profile_rejects_oversized_or_nonobject_manifest(
    tmp_path: Path,
) -> None:
    path = tmp_path / "reference.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("web-reference.json", "x" * 65_537)
    with pytest.raises(ReferenceError, match="exceeds 64 KiB"):
        _uploaded_reference_profile(
            path,
            "merr",
            "human",
            "human",
            None,
            inspect_native=lambda _path, _design=None: pytest.fail(
                "oversized manifest was inspected"
            ),
        )

    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("web-reference.json", "[]")
    with pytest.raises(ReferenceError, match="must be a JSON object"):
        _uploaded_reference_profile(
            path,
            "merr",
            "human",
            "human",
            None,
            inspect_native=lambda _path, _design=None: pytest.fail(
                "non-object manifest was inspected"
            ),
        )


def test_reference_profile_uses_raw_reference_manifest_without_cross_fallback(
    tmp_path: Path,
    monkeypatch,
) -> None:
    path = tmp_path / "reference.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("genome.fa", ">chr1\nACGT\n")
    parent = ModuleType("glycoserver")
    raw = ModuleType("glycoserver.raw_references")
    source = ModuleType("glycoserver.source_zip")
    uploads = ModuleType("glycoserver.reference_uploads")
    calls = []
    manifest = {"reference_type": "raw"}
    raw.peek = lambda selected, design: Path(selected) == path
    raw.manifest_for = lambda workflow, species: calls.append((workflow, species)) or manifest
    uploads.inspect_bundle = lambda selected, selected_manifest: (
        calls.append((Path(selected), selected_manifest))
        or {
            "pipeline_id": "merr",
            "species": "human",
            "assembly": "GRCh38",
        }
    )
    source.inspect = lambda *args: pytest.fail("raw reference reached source ZIP inspection")
    parent.raw_references = raw
    parent.source_zip = source
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, raw.__name__, raw)
    monkeypatch.setitem(sys.modules, source.__name__, source)
    monkeypatch.setitem(sys.modules, uploads.__name__, uploads)
    assert _uploaded_reference_profile(
        path, "merr", "human", "human", None, inspect_native=lambda _path, _design=None: {}
    ) == ("GRCh38", None)
    assert calls == [
        ("merr", "human"),
        (path, manifest),
    ]


def test_engine_auto_build_plan_requires_review(tmp_path: Path, monkeypatch) -> None:
    config = _config(tmp_path, execute=True)
    config.reference = ReferenceConfig(
        mode="auto-build",
        auto_build=AutoBuildOptions(output_dir=tmp_path / "reference", execute=False),
    )
    species = SpeciesResolution("dog", "dog", "Canis", ("dog",), False)
    plan = AutoBuildPlan(
        "merr",
        species,
        "custom",
        tmp_path / "reference",
        [SourcePlanItem("genome", "source__genome", "genome.fa", "FASTA")],
        ["genome"],
    )

    class FakeManager:
        def __init__(self, runtime) -> None:
            pass

        def plan(self, *args, **kwargs):
            return plan

        def write_spec(self, plan, path):
            path = Path(path)
            path.write_text("workflow: merr\n", encoding="utf-8")
            return path

    monkeypatch.setattr("glycornascout.engine.AutoBuildManager", FakeManager)
    monkeypatch.setattr("glycornascout.engine._runtime_for", lambda config: _runtime(tmp_path))
    with pytest.raises(ValidationError, match="ambiguous"):
        WebserverEngine().run(config)
    assert not (tmp_path / "job/auto-build.yml").exists()


@pytest.mark.parametrize("mode", ["prepared", "custom", "auto-build"])
def test_dry_run_never_opens_inputs(tmp_path: Path, monkeypatch, mode: str) -> None:
    from glycornascout.api import GlycoRNAScout

    def unexpected(*args, **kwargs):
        pytest.fail("dry-run entered the native runtime or reference builder")

    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    monkeypatch.setattr("glycornascout.engine.AutoBuildManager", unexpected)
    monkeypatch.setattr("glycornascout.api.discover_runtime", unexpected)
    config = _config(tmp_path)
    config.validate_fastq = True
    custom_bundle = tmp_path / "reference.zip"
    with zipfile.ZipFile(custom_bundle, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr("genome.fa", ">chr1\nACGT\n")
    config.reference = ReferenceConfig(
        mode=mode,
        bundle=custom_bundle if mode == "custom" else None,
        auto_build=AutoBuildOptions(output_dir=tmp_path / "references", execute=True)
        if mode == "auto-build"
        else None,
    )
    result = GlycoRNAScout(tmp_path / "missing-runtime").identify(config)
    effective = json.loads((result.job_directory / "effective.json").read_text())
    assert effective["schema_version"] == 1
    assert effective["reference"]["mode"] == mode
    assert effective["parameters"] == config.parameters
    assert {path.name for path in result.job_directory.iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert not (tmp_path / "references").exists()


@pytest.mark.parametrize("failure", [None, "process", "missing", "empty", "annotation", "json"])
def test_execution_and_atomic_publication(tmp_path: Path, monkeypatch, failure: str | None) -> None:
    _modules(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.validate_fastq = True
    config.generate_report = False
    output = config.output_dir
    calls = []

    def runner(command, *, cwd, stdout, stderr, env, check):
        calls.append(command)
        assert cwd == output and check is False
        assert command[command.index("--cores") + 1] == str(config.threads)
        assert env["PYTHONDONTWRITEBYTECODE"] == "1"
        assert stderr == subprocess.STDOUT
        stdout.write("synthetic workflow\n")
        return subprocess.CompletedProcess(command, 7 if failure == "process" else 0)

    def convert(directory, design):
        assert directory == output
        assert design["analysis_parameters"] == config.parameters
        result = output / "analysis/result"
        result.mkdir(parents=True)
        (output / "analysis/native/data").mkdir(parents=True)
        (result / "candidates.tsv").write_text("candidate_id\n")
        if failure != "missing":
            (result / "evidence.tsv").write_text("" if failure == "empty" else "candidate_id\n")
        return result

    class Repository:
        def __init__(self, directory, *, runtime, allow_internal_staging=False):
            assert allow_internal_staging is True
            assert directory == output

        def export_table(self, kind, destination):
            destination.write_bytes((output / f"analysis/result/{kind}.tsv").read_bytes())
            return destination

        def export_artifact(self, kind, destination, *, candidate_aliases=None):
            assert kind == "annotations"
            if failure == "annotation":
                raise WorkflowError("annotation export failed")
            destination.write_text("" if failure == "json" else '{"candidates": {}}\n')
            return destination

    monkeypatch.setattr(sys.modules["glycoserver.literature_results"], "convert", convert)
    monkeypatch.setattr("glycornascout.engine.ResultRepository", Repository)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext, runner=runner)
    if failure is not None:
        with pytest.raises(
            WorkflowError,
            match={
                "process": "exited with 7",
                "missing": "missing or empty",
                "empty": "missing or empty",
                "annotation": "annotation export failed",
                "json": "missing or empty",
            }[failure],
        ):
            engine.run(config)
        assert not (output / "analysis/public").exists()
        assert not (output / "glycornascout-run.json").exists()
        assert not list((output / "analysis").glob(".public-*"))
    else:
        result = engine.run(config)
        assert result.candidates.read_text() == "candidate_id\n"
        assert result.annotations.is_file()
        assert not (output / "analysis/native/data").exists()
        receipt = json.loads((output / "glycornascout-run.json").read_text())
        assert receipt["intermediates_removed"] is True
    assert len(calls) == 1


def test_missing_registry_is_reported_before_template_binding(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    monkeypatch.setattr(
        sys.modules["glycoserver.workflow_selection"], "current_entry", lambda: None
    )
    config = _config(tmp_path, execute=True)
    with pytest.raises(WorkflowError, match="No active unified workflow registry"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)
    assert not (config.output_dir / "native-template").exists()


def test_template_incompatibility_stops_before_launch(tmp_path: Path, monkeypatch) -> None:
    from glycornascout.errors import TemplateCompatibilityError

    class MissingTemplate(FakeEntry):
        def make_config(self, output, design, paths):
            (output / "native-template").mkdir()
            (output / "config.yaml").write_text("{}")
            raise FileNotFoundError("cohort-analysis.py")

    def unexpected(*args, **kwargs):
        pytest.fail("incompatible template was launched")

    _modules(monkeypatch, MissingTemplate())
    config = _config(tmp_path, execute=True)
    with pytest.raises(TemplateCompatibilityError, match=r"MERR.HRP-seq.*cohort-analysis\.py"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext, runner=unexpected).run(
            config
        )
    assert {path.name for path in config.output_dir.iterdir()} == {
        ".glycornascout-run-state.json",
        ".glycornascout-run.lock",
        "config.json",
        "effective.json",
    }


def test_failed_prebinding_run_retries_in_same_output_directory(
    tmp_path: Path, monkeypatch
) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False
    output = config.output_dir

    import glycornascout.engine as engine_module

    real_materialize = engine_module.materialize_native_template
    calls = 0

    def fail_once(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 1:
            raise WorkflowError("pre-binding runtime failure")
        return real_materialize(*args, **kwargs)

    def execute(native_output, design, config_path, cfg, bound, threads):
        _write_execution_results(native_output)
        return native_output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine.materialize_native_template", fail_once)
    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)

    with pytest.raises(WorkflowError, match="pre-binding runtime failure"):
        engine.run(config)

    state = json.loads((output / ".glycornascout-run-state.json").read_text())
    assert state["status"] == "failed"
    assert state["recoverable"] is True
    assert json.loads((output / "effective.json").read_text())["status"] == "planned"
    (output / "native-template").mkdir()
    (output / "native-template/partial.txt").write_text("partial\n", encoding="utf-8")
    (output / "reference-source-binding.json").write_text(
        '{"schema_version": 1}\n', encoding="utf-8"
    )

    result = engine.run(config)

    assert calls == 2
    assert result.candidates.is_file()
    assert not (output / "native-template/partial.txt").exists()
    receipt = json.loads((output / "glycornascout-run.json").read_text())
    assert receipt["status"] == "committed"
    state = json.loads((output / ".glycornascout-run-state.json").read_text())
    assert state["status"] == "committed"
    assert state["schema_version"] == 2


def test_failed_run_rejects_changed_contract_in_same_output_directory(
    tmp_path: Path, monkeypatch
) -> None:
    _modules(monkeypatch)
    config = _config(tmp_path, execute=True)

    def fail_binding(*args, **kwargs):
        raise WorkflowError("binding failed")

    monkeypatch.setattr("glycornascout.engine.materialize_native_template", fail_binding)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)
    with pytest.raises(WorkflowError, match="binding failed"):
        engine.run(config)

    changed = config.model_copy(update={"threads": config.threads + 1})
    with pytest.raises(WorkflowError, match=r"config\.threads"):
        engine.run(changed)


@pytest.mark.parametrize("contents", [None, b"invalid ZIP"])
def test_invalid_reference_archive_fails_at_config_boundary(
    tmp_path: Path, monkeypatch, contents
) -> None:
    _modules(monkeypatch)
    bundle = tmp_path / "input.zip"
    if contents is not None:
        bundle.write_bytes(contents)
    config = _config(tmp_path, execute=True)
    with pytest.raises(ValidationError, match="Custom reference ZIP"):
        ReferenceConfig(mode="custom", bundle=bundle)
    assert not (config.output_dir / "config.yaml").exists()


@pytest.mark.parametrize(
    ("payload", "message"),
    [
        (
            {"mode": "custom"},
            "exactly one of bundle or root",
        ),
        (
            {"mode": "custom", "bundle": "reference.zip", "root": "reference"},
            "exactly one of bundle or root",
        ),
    ],
)
def test_custom_reference_requires_exactly_one_source(
    tmp_path: Path, payload: dict[str, str], message: str
) -> None:
    from pydantic import ValidationError

    normalized = {
        key: value if key == "mode" else tmp_path / value for key, value in payload.items()
    }
    with pytest.raises(ValidationError, match=message):
        ReferenceConfig.model_validate(normalized)


@pytest.mark.parametrize("field", ["bundle", "root"])
def test_custom_reference_accepts_bundle_or_root(tmp_path: Path, field: str) -> None:
    path = tmp_path / field
    if field == "bundle":
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("web-reference.json", "{}\n")
            archive.writestr("genome.fa", ">chr1\nACGT\n")
    else:
        path.mkdir()
        (path / "web-reference.json").write_text("{}\n", encoding="utf-8")
        (path / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    reference = ReferenceConfig.model_validate({"mode": "custom", field: path})
    assert getattr(reference, field) == path


@pytest.mark.parametrize("assembly", [None, "GRCh38", "GRCh37"])
def test_auto_build_respects_assembly_and_network_permission(tmp_path, monkeypatch, assembly):
    _modules(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.reference = ReferenceConfig(
        mode="auto-build",
        assembly=assembly,
        auto_build=AutoBuildOptions(
            output_dir=tmp_path / "reference", execute=True, allow_network=False
        ),
    )
    bundle = tmp_path / "compiled.zip"
    with zipfile.ZipFile(bundle, "w") as archive:
        archive.writestr("source.fa", ">synthetic\nACGU\n")
    plan = SimpleNamespace(
        assembly="GRCh38",
        species=SimpleNamespace(canonical="human"),
        executable=True,
    )
    calls = []

    def build(selected, **options):
        assert selected is plan
        calls.append(options)
        return bundle

    def stage(output, design, path):
        assert Path(path) == bundle
        assert design["reference_input_schema"] == "test-source-zip-v3"
        return tmp_path / "staged", {"manifest": {"assembly": "GRCh38"}}

    def compile_reference(reference, manifest, cfg, threads):
        assert reference == tmp_path / "staged"
        assert manifest == {"assembly": "GRCh38"}
        return {"assembly": "GRCh38"}

    monkeypatch.setattr(
        "glycornascout.engine.AutoBuildManager",
        lambda runtime: SimpleNamespace(plan=lambda *args, **kwargs: plan, build=build),
    )
    monkeypatch.setattr(
        "glycornascout.engine._uploaded_reference_profile",
        lambda *args, **kwargs: (
            "GRCh38",
            "test-source-zip-v3",
        ),
    )
    monkeypatch.setattr(sys.modules["glycoserver.reference_uploads"], "stage_bundle", stage)
    monkeypatch.setattr(
        sys.modules["glycoserver.reference_builders"], "build_reference", compile_reference
    )
    engine = WebserverEngine(
        _runtime(tmp_path),
        runtime_context=nullcontext,
        runner=lambda command, **kwargs: subprocess.CompletedProcess(command, 3),
    )
    if assembly == "GRCh37":
        with pytest.raises(ReferenceError, match="Auto-build assembly"):
            engine.run(config)
        assert not calls
    else:
        with pytest.raises(WorkflowError, match="exited with 3"):
            engine.run(config)
        assert calls == [{"overwrite": False, "allow_network": False}]
        assert json.loads((config.output_dir / "reference-build.json").read_text()) == {
            "assembly": "GRCh38"
        }


@pytest.mark.parametrize("valid", [True, False])
def test_engine_selection_and_prepared_source_consumer(tmp_path, monkeypatch, valid):
    _modules(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.analysis_name = "Synthetic task"
    config.target_rna_types = ["tRNA" if valid else "unknown"]
    types = ModuleType("glycoserver.rna_types")

    def validate(design):
        assert design["target_rna_types"] == config.target_rna_types
        if not valid:
            raise ValueError("Invalid RNA type")

    types.validate = validate
    types.subset = lambda design: True
    types.supported = lambda *args: ["tRNA", "rRNA"]
    monkeypatch.setitem(sys.modules, "glycoserver.rna_types", types)
    seen = []
    monkeypatch.setattr(
        sys.modules["glycoserver.task_reference_sources"],
        "consumer",
        lambda *args: SimpleNamespace(sources=lambda design: seen.append(design)),
    )
    engine = WebserverEngine(
        _runtime(tmp_path),
        runtime_context=nullcontext,
        runner=lambda command, **kwargs: subprocess.CompletedProcess(command, 3),
    )
    if valid:
        with pytest.raises(WorkflowError, match="exited with 3"):
            engine.run(config)
        effective = json.loads((config.output_dir / "effective.json").read_text())
        assert (effective["status"], effective["assembly"]) == ("bound", "GRCh38")
        assert seen[0]["experiment_name"] == "Synthetic task"
    else:
        with pytest.raises(ConfigurationError, match="Supported RNA types: tRNA, rRNA"):
            engine.run(config)
        assert not seen


def test_custom_reference_root_is_archived_before_runtime_entry(
    tmp_path: Path, monkeypatch
) -> None:
    _modules(monkeypatch)
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    config = _config(tmp_path, execute=True)
    config.reference = ReferenceConfig(mode="custom", root=root)
    archived = []

    def archive(source, destination):
        archived.append((source, destination))
        destination.parent.mkdir(parents=True)
        destination.write_bytes(b"zip")
        return destination

    def stop(self, selected, workflow, output, bundle, source_species, *, runtime):
        assert bundle == (
            config.output_dir / "analysis/reference-source/reference-root.zip"
        )
        raise WorkflowError("archive checked")

    monkeypatch.setattr("glycornascout.engine._archive_reference_root", archive)
    monkeypatch.setattr(WebserverEngine, "_run_in_runtime", stop)
    with pytest.raises(WorkflowError, match="archive checked"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)
    assert archived == [
        (root, config.output_dir / "analysis/reference-source/reference-root.zip")
    ]


def test_bound_preflight_stops_before_runtime_archive_and_template_rewrite(
    tmp_path: Path, monkeypatch
) -> None:
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    config = _config(tmp_path, execute=True)
    config.reference = ReferenceConfig(mode="custom", root=root)
    engine = WebserverEngine(runtime_context=nullcontext)
    task = engine.plan(config)
    engine.render_config(task)
    save_bound_effective(
        task.output,
        task.effective.model_copy(update={"status": "bound", "assembly": "GRCh38"}),
    )

    def unexpected(*args, **kwargs):
        pytest.fail("bound preflight did not stop before execution side effects")

    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    monkeypatch.setattr("glycornascout.engine._archive_reference_root", unexpected)
    monkeypatch.setattr("glycornascout.engine.materialize_native_template", unexpected)

    with pytest.raises(WorkflowError, match="bound task configuration"):
        engine.execute(engine.plan(config))
    assert not (task.output / "analysis/reference-source/reference-root.zip").exists()


def test_engine_wraps_unexpected_native_failure_under_public_identity(
    tmp_path: Path, monkeypatch
) -> None:
    _modules(monkeypatch)

    def explode(self, *args, **kwargs):
        raise ValueError("native component failed")

    monkeypatch.setattr(WebserverEngine, "_run_in_runtime", explode)
    with pytest.raises(
        WorkflowError,
        match=r"MERR HRP-seq: native component failed",
    ):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(
            _config(tmp_path, execute=True)
        )


def test_runtime_import_failure_is_actionable(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setitem(sys.modules, "flask", None)
    config = _config(tmp_path, execute=True)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)
    with pytest.raises(WorkflowError, match="Could not import native runtime"):
        engine._run_in_runtime(
            config,
            workflow_by_id(config.workflow_id),
            config.output_dir,
            None,
            "human",
            runtime=_runtime(tmp_path),
        )


def test_default_runner_and_motif_postprocessing_are_published(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    plan = TaskPlan.from_config(config)
    plan.config.motif = MotifConfig(methods=["ame"], cohort="cohort", flank=20)
    config = plan.config
    config.generate_report = False
    calls = []

    def execute(output, design, config_path, cfg, bound, threads):
        calls.append((output, design["pipeline_id"], threads))
        _write_execution_results(output)
        return output / "analysis/result"

    motif_directory = config.output_dir / "analysis/motif/run"
    motif_receipt = config.output_dir / "analysis/motif/motif-result.json"
    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr(
        TaskPlan,
        "from_config",
        classmethod(lambda cls, selected: plan),
    )
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr(
        "glycornascout.engine._run_configured_motif",
        lambda *args: (motif_directory, motif_receipt),
    )

    result = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)

    assert calls == [(config.output_dir, "merr", config.threads)]
    assert result.motif_directory == motif_directory
    assert result.motif_receipt == motif_receipt
    receipt = json.loads((config.output_dir / "glycornascout-run.json").read_text(encoding="utf-8"))
    assert receipt["motif_directory"] == "analysis/motif/run"


def test_run_receipt_uses_public_species_for_custom_reference(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    config = _config(tmp_path, execute=True)
    config.species = "synthetic_fixture"
    config.reference = ReferenceConfig(mode="custom", root=root)
    config.generate_report = False

    monkeypatch.setattr(
        "glycornascout.engine.source_reference_bundle",
        lambda path, *args: path,
    )
    monkeypatch.setattr(
        "glycornascout.engine._uploaded_reference_profile",
        lambda *args, **kwargs: ("GRCh38", None),
    )
    monkeypatch.setattr(
        sys.modules["glycoserver.reference_uploads"],
        "stage_bundle",
        lambda *args, **kwargs: ({}, {"manifest": {}}),
    )

    def execute(output, design, config_path, cfg, bound, threads):
        assert design["species"] == "custom"
        _write_execution_results(output)
        return output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    result = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)

    receipt = json.loads((config.output_dir / "glycornascout-run.json").read_text())
    assert receipt["species"] == "custom"
    assert receipt["requested_species"] == "synthetic_fixture"
    assert result.species == "custom"


def test_identify_motif_export_chain_is_absolute_public_and_task_local(
    tmp_path: Path, monkeypatch
) -> None:
    config = _rt_stop_config(tmp_path)
    config_path = tmp_path / "analysis.yml"
    config_path.write_text(
        yaml.safe_dump(config.model_dump(mode="json"), sort_keys=False),
        encoding="utf-8",
    )
    runner = CliRunner()
    identified = runner.invoke(
        app,
        ["identify", "--config", str(config_path), "--dry-run"],
    )
    assert identified.exit_code == 0, identified.output

    task = config.output_dir
    assert json.loads((task / "effective.json").read_text(encoding="utf-8"))["species"] == "custom"
    archive = _write_rt_stop_archive(task)
    (task / "analysis/result/candidates.tsv").write_text(
        "candidate_id\ncandidate-1\n", encoding="utf-8"
    )
    (task / "config.yaml").write_text(
        yaml.safe_dump(
            {
                "web_design": {
                    "pipeline_id": "cell21",
                    "species": "custom",
                    "assembly": "synthetic-v1",
                    "reference_source": "custom",
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (task / "glycornascout-run.json").write_text(
        json.dumps(
            {
                "workflow": "GlycoRNA-RT-stop-mapping",
                "species": "custom",
                "requested_species": "synthetic_fixture",
                "site_result": str(task),
                "sites": str(archive),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    reference = tmp_path / "reference/payload/repeat.fa"
    monkeypatch.setattr(
        "glycornascout.site_evidence._source_paths",
        lambda task_path, config_value, design, needed_roles: {"repeat_fasta": reference},
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence.activated_runtime",
        lambda runtime: nullcontext(),
    )
    monkeypatch.setattr(cli, "_runtime", lambda project_root: object())
    seen: dict[str, object] = {}

    def run_motif(
        self,
        *,
        species: str,
        output_dir: Path,
        motif_mode: str,
        workflow: str | None,
        sequences: Path | None,
        sites: Path | None,
        positive_fasta: Path | None,
        control_fasta: Path | None,
        motif_annotations: Path | None,
        methods: tuple[str, ...],
        resource_directory: Path | None,
    ) -> dict[str, object]:
        seen.update(
            {
                "workflow": workflow,
                "species": species,
                "motif_mode": motif_mode,
                "sequences": sequences,
                "sites": sites,
                "positive_fasta": positive_fasta,
                "control_fasta": control_fasta,
                "motif_annotations": motif_annotations,
                "output_dir": output_dir,
                "methods": methods,
                "resource_directory": resource_directory,
            }
        )
        return {"workflow": workflow, "species": species, "methods": list(methods)}

    monkeypatch.setattr("glycornascout.tools.MotifTool.run", run_motif)
    motif_run = tmp_path / "motif-run"
    tool = runner.invoke(
        app,
        [
            "tool",
            "--motif",
            "--site-result",
            str(task),
            "--group",
            "cohort",
            "--flank",
            "25",
            "--max-per-label",
            "10",
            "--motif-methods",
            "ame",
            "--out",
            str(motif_run),
        ],
    )
    assert tool.exit_code == 0, tool.output
    assert seen["workflow"] == "GlycoRNA-RT-stop-mapping"
    assert seen["species"] == "custom"
    assert seen["motif_mode"] == "site"
    assert Path(seen["sequences"]).is_absolute()
    assert Path(seen["sites"]).is_absolute()
    tool_config = json.loads((motif_run / ".plan/config.json").read_text(encoding="utf-8"))
    assert Path(tool_config["site_result"]).is_absolute()
    assert Path(tool_config["output_dir"]).is_absolute()

    class Repository:
        def __init__(
            self,
            result: Path,
            *,
            runtime: object | None = None,
            runtime_factory: object | None = None,
        ) -> None:
            assert result == task
            assert runtime is None
            assert callable(runtime_factory)

        def export_table(self, kind: str, output: Path) -> Path:
            assert kind == "candidates"
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes((task / "analysis/result/candidates.tsv").read_bytes())
            return output

    monkeypatch.setattr(cli, "ResultRepository", Repository)
    export_output = tmp_path / "exports/candidates.tsv"
    exported = runner.invoke(
        app,
        [
            "export",
            "--result",
            str(task),
            "--kind",
            "candidates",
            "--out",
            str(export_output),
        ],
    )
    assert exported.exit_code == 0, exported.output
    assert export_output.is_file()
    export_plan = export_output.parent / "candidates.tsv.plan"
    export_config = json.loads((export_plan / "config.json").read_text(encoding="utf-8"))
    assert Path(export_config["result"]).is_absolute()
    assert Path(export_config["output"]).is_absolute()

    outward = [
        task / "config.json",
        task / "effective.json",
        task / "glycornascout-run.json",
        motif_run / ".plan/config.json",
        motif_run / ".plan/effective.json",
        export_plan / "config.json",
        export_plan / "effective.json",
    ]
    for path in outward:
        text = path.read_text(encoding="utf-8")
        assert "cell21" not in text
        assert "cell24" not in text
        assert "engine_key" not in text
    run_receipt = json.loads((task / "glycornascout-run.json").read_text(encoding="utf-8"))
    assert run_receipt["species"] == "custom"
    assert run_receipt["requested_species"] == "synthetic_fixture"


def test_intermediate_cleanup_failure_never_commits_public_results(
    tmp_path: Path, monkeypatch
) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False

    def execute(output, design, config_path, cfg, bound, threads):
        _write_execution_results(output)
        return output / "analysis/result"

    def fail_cleanup(output):
        raise OSError("cleanup unavailable")

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr("glycornascout.engine._remove_intermediate_data", fail_cleanup)
    with pytest.raises(WorkflowError, match="cleanup unavailable"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)
    assert not (config.output_dir / "analysis/public").exists()
    assert not (config.output_dir / "glycornascout-run.json").exists()
    state = json.loads((config.output_dir / ".glycornascout-run-state.json").read_text())
    assert state["status"] == "failed"
    assert state["recoverable"] is True


def test_report_failure_never_commits_public_results(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)

    def execute(output, design, config_path, cfg, bound, threads):
        _write_execution_results(output)
        return output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr(
        "glycornascout.engine.generate_result_report",
        lambda *args, **kwargs: (_ for _ in ()).throw(WorkflowError("report unavailable")),
    )

    with pytest.raises(WorkflowError, match="report unavailable"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)

    assert not (config.output_dir / "analysis/public").exists()
    assert not (config.output_dir / "glycornascout-run.json").exists()


def test_motif_failure_never_commits_public_results(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    plan = TaskPlan.from_config(config)
    plan.config.motif = MotifConfig(methods=["ame"], cohort="cohort", flank=20)
    config = plan.config
    config.generate_report = False

    def execute(output, design, config_path, cfg, bound, threads):
        _write_execution_results(output)
        return output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr(
        "glycornascout.engine._run_configured_motif",
        lambda *args: (_ for _ in ()).throw(WorkflowError("motif unavailable")),
    )
    monkeypatch.setattr(
        TaskPlan,
        "from_config",
        classmethod(lambda cls, selected: plan),
    )

    with pytest.raises(WorkflowError, match="motif unavailable"):
        WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext).run(config)

    assert not (config.output_dir / "analysis/public").exists()
    assert not (config.output_dir / "glycornascout-run.json").exists()


def test_receipt_write_failure_rolls_back_public_and_can_retry(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False
    calls = 0

    def execute(output, design, config_path, cfg, bound, threads):
        nonlocal calls
        calls += 1
        _write_execution_results(output)
        return output / "analysis/result"

    import glycornascout.engine as engine_module

    real_write = engine_module.write_text_atomic
    failed_once = False

    def fail_receipt_once(path, text, **kwargs):
        nonlocal failed_once
        if path.name == "glycornascout-run.json" and not failed_once:
            failed_once = True
            raise WorkflowError("receipt unavailable")
        return real_write(path, text, **kwargs)

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr("glycornascout.engine.write_text_atomic", fail_receipt_once)
    monkeypatch.setattr("glycornascout.engine.verify_bound_task", lambda output: None)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)

    with pytest.raises(WorkflowError, match="receipt unavailable"):
        engine.run(config)

    assert not (config.output_dir / "analysis/public").exists()
    assert not (config.output_dir / "glycornascout-run.json").exists()
    state = json.loads((config.output_dir / ".glycornascout-run-state.json").read_text())
    assert state["status"] == "failed"

    result = engine.run(config)

    assert calls == 2
    assert result.candidates.is_file()
    receipt = json.loads((config.output_dir / "glycornascout-run.json").read_text())
    assert receipt["status"] == "committed"
    assert receipt["public_directory"] == "analysis/public"
    state = json.loads((config.output_dir / ".glycornascout-run-state.json").read_text())
    assert state["status"] == "committed"


def test_staging_derivative_failure_leaves_no_public_result_and_can_retry(
    tmp_path: Path,
    monkeypatch,
) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False

    def execute(output, design, config_path, cfg, bound, threads):
        _write_execution_results(output)
        return output / "analysis/result"

    import glycornascout.engine as engine_module

    real_write = engine_module.write_text_atomic
    failed_once = False

    def fail_derived_once(path, text, **kwargs):
        nonlocal failed_once
        if path.name == "result-sections.json" and not failed_once:
            failed_once = True
            raise WorkflowError("section artifact unavailable")
        return real_write(path, text, **kwargs)

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr("glycornascout.engine.write_text_atomic", fail_derived_once)
    monkeypatch.setattr("glycornascout.engine.verify_bound_task", lambda output: None)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)

    with pytest.raises(WorkflowError, match="section artifact unavailable"):
        engine.run(config)

    assert not (config.output_dir / "analysis/public").exists()
    assert not (config.output_dir / "glycornascout-run.json").exists()
    assert not list((config.output_dir / "analysis").glob(".glycornascout-public-*"))

    result = engine.run(config)
    assert result.candidates.is_file()
    assert (config.output_dir / "glycornascout-run.json").is_file()


def test_committed_receipt_survives_lifecycle_update_failure_for_new_process(
    tmp_path: Path,
    monkeypatch,
) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False
    calls = 0

    def execute(output, design, config_path, cfg, bound, threads):
        nonlocal calls
        calls += 1
        _write_execution_results(output)
        return output / "analysis/result"

    import glycornascout.engine as engine_module

    real_write_state = engine_module._write_run_state

    def fail_committed_state(output, *, status, workflow, config=None, error=None):
        if status == "committed":
            raise WorkflowError("committed lifecycle update unavailable")
        return real_write_state(
            output,
            status=status,
            workflow=workflow,
            config=config,
            error=error,
        )

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    monkeypatch.setattr("glycornascout.engine._write_run_state", fail_committed_state)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)

    result = engine.run(config)

    receipt = json.loads((config.output_dir / "glycornascout-run.json").read_text())
    state = json.loads((config.output_dir / ".glycornascout-run-state.json").read_text())
    assert receipt["status"] == "committed"
    assert state["status"] == "staging"
    assert result.candidates.is_file()

    export = tmp_path / "new-process-evidence.tsv"
    script = """
import sys
from pathlib import Path
from glycornascout.results import ResultRepository

repository = ResultRepository(Path(sys.argv[1]))
assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"
repository.export_table("evidence", Path(sys.argv[2]))
"""
    completed = subprocess.run(
        [sys.executable, "-c", script, str(config.output_dir), str(export)],
        cwd=Path(__file__).resolve().parents[1],
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")},
        check=False,
        text=True,
        capture_output=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert "Candidate-000001" in export.read_text(encoding="utf-8")

    with pytest.raises(WorkflowError, match="already contains a committed"):
        engine.run(config)
    assert calls == 1


def test_output_lock_rejects_a_second_process(tmp_path: Path) -> None:
    lock_path = tmp_path / ".glycornascout-run.lock"
    script = """
import sys
from pathlib import Path
from glycornascout.errors import WorkflowError
from glycornascout.execution import OutputDirectoryLock

try:
    with OutputDirectoryLock(
        Path(sys.argv[1]),
        error_type=WorkflowError,
        context="analysis output directory",
    ):
        raise SystemExit(0)
except WorkflowError as error:
    if "already locked" in str(error):
        raise SystemExit(7) from None
    raise
"""
    with OutputDirectoryLock(
        lock_path,
        error_type=WorkflowError,
        context="analysis output directory",
    ):
        completed = subprocess.run(
            [sys.executable, "-c", script, str(lock_path)],
            cwd=Path(__file__).resolve().parents[1],
            env={
                **os.environ,
                "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src"),
            },
            check=False,
            text=True,
            capture_output=True,
        )
    assert completed.returncode == 7, completed.stderr


def test_committed_result_cannot_be_overwritten(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False
    calls = 0

    def execute(output, design, config_path, cfg, bound, threads):
        nonlocal calls
        calls += 1
        _write_execution_results(output)
        return output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)
    engine.run(config)
    candidates = config.output_dir / "analysis/public/candidates.tsv"
    receipt = config.output_dir / "glycornascout-run.json"
    original_candidates = candidates.read_bytes()
    original_receipt = receipt.read_bytes()

    with pytest.raises(WorkflowError, match="already contains a committed"):
        engine.run(config)

    assert calls == 1
    assert candidates.read_bytes() == original_candidates
    assert receipt.read_bytes() == original_receipt


def test_concurrent_execution_is_rejected_by_output_lock(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    _result_repository(monkeypatch)
    config = _config(tmp_path, execute=True)
    config.generate_report = False
    started = threading.Event()
    release = threading.Event()
    errors: list[BaseException] = []
    results = []

    def execute(output, design, config_path, cfg, bound, threads):
        started.set()
        if not release.wait(timeout=5):
            raise WorkflowError("concurrency test timed out")
        _write_execution_results(output)
        return output / "analysis/result"

    monkeypatch.setattr("glycornascout.engine._execute_native", execute)
    monkeypatch.setattr("glycornascout.engine._publish_result_sections", lambda *args: None)
    engine = WebserverEngine(_runtime(tmp_path), runtime_context=nullcontext)
    task = engine.plan(config)
    rendered = engine.render_config(task)
    configuration = rendered.configuration

    def worker() -> None:
        try:
            results.append(engine.execute(task, configuration=configuration))
        except BaseException as error:
            errors.append(error)

    thread = threading.Thread(target=worker)
    thread.start()
    try:
        assert started.wait(timeout=5)
        with pytest.raises(WorkflowError, match="already locked"):
            engine.execute(task, configuration=configuration)
    finally:
        release.set()
        thread.join(timeout=5)

    assert not thread.is_alive()
    assert errors == []
    assert len(results) == 1
    receipt = json.loads((config.output_dir / "glycornascout-run.json").read_text())
    assert receipt["status"] == "committed"
