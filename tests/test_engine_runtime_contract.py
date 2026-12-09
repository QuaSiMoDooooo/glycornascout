import sys
import zipfile
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml

from glycornascout.autobuild import AutoBuildPlan, SourcePlanItem, SpeciesResolution
from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    ReferenceConfig,
    SampleConfig,
)
from glycornascout.engine import WebserverEngine, _uploaded_reference_profile
from glycornascout.errors import ConfigurationError, ReferenceError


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

    def make_config(self, output, design, paths):
        path = output / "config.yaml"
        path.write_text(
            yaml.safe_dump(
                {
                    "environment_prefix": sys.prefix,
                    "references": {"human": "/tmp/reference"},
                }
            ),
            encoding="utf-8",
        )
        (output / "native-template/main").mkdir(parents=True)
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


def _modules(monkeypatch, entry=None) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    selected_entry = entry or FakeEntry()
    modules = {
        "glycoserver.fastq_validation": {"inspect_fastq": lambda *args, **kwargs: {}},
        "glycoserver.literature_results": {"convert": lambda *args, **kwargs: None},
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


def test_engine_configuration_only_path(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    engine = WebserverEngine(_runtime(tmp_path))
    (tmp_path / "job").mkdir()
    result = engine._run_in_runtime(
        _config(tmp_path),
        SimpleNamespace(route="rna"),
        tmp_path / "job",
        None,
        "human",
    )
    assert result.configuration.name == "config.yaml"
    saved = yaml.safe_load(result.configuration.read_text(encoding="utf-8"))
    assert saved["web_design"]["project_name"] == ""
    assert saved["web_design"]["experiment_name"] == ""


def test_prepared_reference_rejects_explicit_assembly_mismatch(tmp_path: Path, monkeypatch) -> None:
    _modules(monkeypatch)
    config = _config(tmp_path)
    config.reference.assembly = "GRCh37"
    with pytest.raises(ReferenceError, match="Prepared reference assembly is 'GRCh38'"):
        WebserverEngine(_runtime(tmp_path))._run_in_runtime(
            config, SimpleNamespace(route="rna"), tmp_path / "job", None, "human"
        )


def test_custom_non_core_reference_uses_example_template_and_custom_identity(
    tmp_path: Path,
    monkeypatch,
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
        lambda *args: ("ROS_Cfam_1.0", None),
    )
    config = _config(tmp_path)
    config.species = "canis_lupus_familiaris"
    config.reference = ReferenceConfig(
        mode="custom",
        bundle=tmp_path / "reference.zip",
        assembly="ROS_Cfam_1.0",
    )
    output = tmp_path / "job"
    output.mkdir()

    result = WebserverEngine(_runtime(tmp_path))._run_in_runtime(
        config,
        SimpleNamespace(route="rna"),
        output,
        tmp_path / "reference.zip",
        "canis_lupus_familiaris",
    )

    assert result.configuration.name == "config.yaml"
    assert entry.template_species == ["human"]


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
        archive.writestr("web-reference.json", "{}")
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
    uploads.inspect_bundle = lambda path: manifest
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.reference_uploads", uploads)
    assert _uploaded_reference_profile(path, "merr", "custom", "canis_lupus_familiaris", None) == (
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
            _uploaded_reference_profile(path, *arguments)
    with pytest.raises(ReferenceError, match="Cannot read"):
        _uploaded_reference_profile(tmp_path / "absent.zip", "merr", "human", "human", None)

    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("genome.fa.gz", "placeholder")
    parent.raw_references.peek = lambda path, design: False
    parent.source_zip.SCHEMA = "original-source-zip-v3"
    parent.source_zip.inspect = lambda path, design: dict(design, assembly="GRCh38")
    assert _uploaded_reference_profile(path, "merr", "human", "human", None) == (
        "GRCh38",
        "original-source-zip-v3",
    )


def test_engine_auto_build_plan_requires_review(tmp_path: Path, monkeypatch) -> None:
    config = _config(tmp_path)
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
    with pytest.raises(ConfigurationError, match="planned"):
        WebserverEngine().run(config)
    assert (tmp_path / "job/auto-build.yml").is_file()
