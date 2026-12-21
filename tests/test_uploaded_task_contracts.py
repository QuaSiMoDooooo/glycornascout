"""Unit contracts for sealed uploaded-reference task construction."""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from contextlib import nullcontext
from copy import deepcopy
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml

from glycornascout import uploaded_task as module
from glycornascout.errors import ReferenceError, WorkflowError


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class _Registry:
    SNAPSHOT = "synthetic-snapshot"

    def __init__(self, base: Path, template: Path, reference: Path) -> None:
        self.base = base
        self.template = template
        self.reference = reference

    def local(self, base: Path, relative: str, *, file: bool = True) -> Path:
        assert base == self.base
        if relative == "template":
            return self.template
        if relative == "reference":
            return self.reference
        return base / relative

    def stage_template(self, base: Path, binding: dict[str, object], destination: Path) -> Path:
        assert base == self.base
        assert binding["path"] == "template"
        shutil.copytree(self.template, destination)
        return destination

    def read(self, path: Path) -> dict[str, object]:
        return json.loads(path.read_text(encoding="utf-8"))

    def sha(self, path: Path) -> str:
        return _sha(path.read_bytes())


def _fixture(tmp_path: Path, monkeypatch, *, custom: bool = True):
    base = tmp_path / "base"
    template = base / "template"
    (template / "main/config").mkdir(parents=True)
    (template / "main/config/samples.tsv").write_text(
        "sample_id\tgroup_id\ns1\tcontrol\n", encoding="utf-8"
    )
    (template / "main/config/config.json").write_text(
        json.dumps({"references": {}, "samples": "", "output": ""}) + "\n",
        encoding="utf-8",
    )
    (template / "main/config/source-workflow.json").write_text(
        json.dumps({"source": "template"}) + "\n", encoding="utf-8"
    )
    reference = base / "reference"
    reference.mkdir()
    (reference / "complete.json").write_text("{}", encoding="utf-8")
    helper_file = base / "03-workflow-templates/main/src/unified-task-config.py"
    helper_file.parent.mkdir(parents=True)
    helper_file.write_text("", encoding="utf-8")
    (helper_file.parent / "unified-job-runtime.py").write_text("", encoding="utf-8")

    registry = _Registry(base, template, reference)
    helpers = ModuleType("synthetic_task_helpers")
    helpers.REGISTRY = registry
    helpers.native_samples = lambda design, frozen, paths, validate: [
        {"sample_id": "s1", "group_id": "control"}
    ]
    helpers.rebind = lambda payload, original, snapshot: deepcopy(payload)
    helpers.SOURCES = SimpleNamespace(
        write_binding=lambda directory, cfg, manifest, **kwargs: {"role": "synthetic"}
    )
    helpers.RUNTIME_FILES = ("unified-job-runtime.py",)
    helpers.__file__ = str(helper_file)
    helpers.json_sha = lambda value: _sha(json.dumps(value, sort_keys=True).encode("utf-8"))

    profile = {
        "native_manifest_sha256": _sha((reference / "complete.json").read_bytes()),
        "bundle_complete_sha256": "bundle",
        "native_reference": "reference",
    }
    entry = {
        "delivery_template": {"path": "template"},
        "references": {"human": profile},
    }
    custom_manifest = {
        "contract_version": 3,
        "pipeline_id": "merr",
        "species": "custom",
        "assembly": "GRCh38",
        "reference_root": "reference",
        "reference_snapshot": "synthetic-snapshot",
        "reference_revision": "synthetic-revision",
        "files": [{"role": "genome", "path": "genome.fa", "format": "FASTA"}],
    }
    prepared_manifest = {
        "contract_version": 3,
        "pipeline_id": "merr",
        "species": "human",
        "assembly": "GRCh38",
        "reference_root": "reference",
        "reference_snapshot": "synthetic-snapshot",
        "reference_revision": "synthetic-revision",
        "files": [{"role": "genome", "path": "genome.fa", "format": "FASTA"}],
    }
    prepared_contract = {
        "manifest": prepared_manifest,
        "native_manifest_sha256": profile["native_manifest_sha256"],
        "bundle_complete_sha256": "bundle",
    }
    raw = SimpleNamespace(
        base=base,
        defaults={"merr": {"minimum_reads": 1}},
        entry=lambda pid: entry,
        validate=lambda design: None,
        validate_groups=lambda: None,
        inspect_bundle=lambda path, design: deepcopy(custom_manifest),
        prepared_contract=lambda pid, species: deepcopy(prepared_contract),
    )
    selection = ModuleType("glycoserver.workflow_selection")
    selection._group_aware_validation = lambda selected: nullcontext()
    selection._native_role_design = lambda design, selected: design
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.workflow_selection", selection)
    monkeypatch.setattr(module, "_task_helpers", lambda selected: helpers)
    monkeypatch.setattr(module, "adapter_parameters", lambda pid, values: {"minimum_reads": 1})
    monkeypatch.setattr(
        module,
        "adapter_spec",
        lambda pid: SimpleNamespace(public_id="MERR-HRP-seq", replicate_mode="paired"),
    )
    monkeypatch.setattr(
        module, "workflow_from_engine", lambda pid: SimpleNamespace(public_id="merr")
    )
    design = {
        "pipeline_id": "merr",
        "species": "custom" if custom else "human",
        "assembly": "GRCh38",
        "reference_source": "custom" if custom else "literature",
        "analysis_parameters": {"minimum_reads": 1},
        "adapter_parameters": {"minimum_reads": 1},
        "target_rna_types": None,
    }
    paths = {"reference_bundle": str(tmp_path / "input.zip")}
    return SimpleNamespace(
        raw=raw,
        registry=registry,
        helpers=helpers,
        design=design,
        paths=paths,
        custom_manifest=custom_manifest,
        prepared_contract=prepared_contract,
        profile=profile,
    )


def test_make_sealed_task_custom_binds_config_and_receipt(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    output = tmp_path / "task"
    output.mkdir()
    path = module.make_sealed_task(
        SimpleNamespace(raw=fixture.raw),
        output,
        fixture.design,
        fixture.paths,
    )

    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    receipt = json.loads((output / "task-binding.json").read_text(encoding="utf-8"))
    assert cfg["species"] == "custom"
    assert cfg["adapter_parameters"] == {"minimum_reads": 1}
    assert cfg["adapter_contract"]["public_id"] == "MERR-HRP-seq"
    assert cfg["uploaded_reference"]["root"] == str(output / "custom-reference/reference")
    assert cfg["web_source_runtime"]["sha256"]["unified-job-runtime.py"] == _sha(b"")
    assert receipt["pipeline_id"] == "merr"
    assert receipt["mode"] == "custom"
    assert receipt["config_sha256"] == _sha(path.read_bytes())


def test_make_sealed_task_prepared_uses_registry_reference(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch, custom=False)
    output = tmp_path / "task"
    output.mkdir()
    path = module.make_sealed_task(
        SimpleNamespace(raw=fixture.raw),
        output,
        fixture.design,
        fixture.paths,
    )
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    assert cfg["species"] == "human"
    assert cfg["references"] == {"human": str(fixture.registry.reference)}
    assert "uploaded_reference" not in cfg


@pytest.mark.parametrize(
    ("update", "message"),
    [
        ({"pipeline_id": "other"}, "Reference identity"),
        ({"reference_root": "../outside"}, "safe relative directory"),
    ],
)
def test_make_sealed_task_rejects_invalid_manifest_identity_or_root(
    tmp_path: Path, monkeypatch, update, message
) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.custom_manifest.update(update)
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(WorkflowError, match=message):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw),
            output,
            fixture.design,
            fixture.paths,
        )


def test_make_sealed_task_rejects_prepared_hash_mismatch(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch, custom=False)
    fixture.profile["native_manifest_sha256"] = "wrong"
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(ReferenceError, match="differs from the selected registry"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw),
            output,
            fixture.design,
            fixture.paths,
        )


def test_make_sealed_task_rejects_overlapping_staging(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    output = fixture.registry.template
    with pytest.raises(WorkflowError, match="cannot overlap"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw),
            output,
            fixture.design,
            fixture.paths,
        )


def test_make_sealed_task_rejects_invalid_adapter_parameters(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.design["adapter_parameters"] = []
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(WorkflowError, match="parameters must be an object"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw),
            output,
            fixture.design,
            fixture.paths,
        )


def test_make_sealed_task_rejects_missing_runtime_helper(tmp_path: Path, monkeypatch) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.helpers.RUNTIME_FILES = ("missing-runtime.py",)
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(FileNotFoundError):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw),
            output,
            fixture.design,
            fixture.paths,
        )


def test_task_helpers_reject_unverified_template_module(tmp_path: Path) -> None:
    base = tmp_path / "base"
    source = base / "03-workflow-templates/main/src/unified-task-config.py"
    source.parent.mkdir(parents=True)
    source.write_text("raise RuntimeError\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="verified template helper"):
        module._task_helpers(base)


def test_make_sealed_task_propagates_paperlike_reference_contract(
    tmp_path: Path, monkeypatch
) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.raw.defaults["cell21"] = {"minimum_reads": 1}
    fixture.design.update(pipeline_id="cell21", species="human")
    fixture.design["adapter_parameters"] = {"mapq": 30}
    fixture.design["analysis_parameters"] = {"mapq": 30}
    monkeypatch.setattr(module, "adapter_parameters", lambda pid, values: {"mapq": 30})
    fixture.custom_manifest.update(
        pipeline_id="cell21",
        species="human",
        reference_revision=module._PAPERLIKE_REVISION,
        reference_schema=module._PAPERLIKE_SCHEMA,
    )
    output = tmp_path / "task"
    output.mkdir()
    path = module.make_sealed_task(
        SimpleNamespace(raw=fixture.raw), output, fixture.design, fixture.paths
    )
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    references = json.loads(
        (output / "native-template/main/config/references.json").read_text(encoding="utf-8")
    )
    receipt = json.loads((output / "task-binding.json").read_text(encoding="utf-8"))
    assert cfg["reference_revision"] == module._PAPERLIKE_REVISION
    assert cfg["reference_schema"] == module._PAPERLIKE_SCHEMA
    assert cfg["uploaded_reference"]["schema"] == module._PAPERLIKE_SCHEMA
    assert cfg["parameters"]["cell21_rtstop_filters"] == {
        "repeat": "30",
        "trna": "unique",
        "genome": "30",
    }
    assert references["reference_schema"] == module._PAPERLIKE_SCHEMA
    assert receipt["reference_schema"] == module._PAPERLIKE_SCHEMA
    assert fixture.design["reference_revision"] == module._PAPERLIKE_REVISION


def test_make_sealed_task_rejects_nonstandard_human_cell21_mapq(
    tmp_path: Path, monkeypatch
) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.raw.defaults["cell21"] = {"minimum_reads": 1}
    fixture.design.update(pipeline_id="cell21", species="human")
    fixture.design["adapter_parameters"] = {"mapq": 29}
    fixture.design["analysis_parameters"] = {"mapq": 29}
    monkeypatch.setattr(module, "adapter_parameters", lambda pid, values: {"mapq": 29})
    fixture.custom_manifest.update(
        pipeline_id="cell21",
        species="human",
        reference_revision=module._PAPERLIKE_REVISION,
        reference_schema=module._PAPERLIKE_SCHEMA,
    )
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(WorkflowError, match="MAPQ 30"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw), output, fixture.design, fixture.paths
        )


def test_make_sealed_task_rejects_conflicting_or_nonhuman_paperlike_reference(
    tmp_path: Path, monkeypatch
) -> None:
    fixture = _fixture(tmp_path, monkeypatch)
    fixture.raw.defaults["cell21"] = {"minimum_reads": 1}
    fixture.design.update(pipeline_id="cell21", species="human")
    fixture.custom_manifest.update(
        pipeline_id="cell21",
        species="human",
        reference_revision=module._PAPERLIKE_REVISION,
        reference_schema=module._PAPERLIKE_SCHEMA,
    )
    fixture.design["reference_schema"] = "other-schema"
    output = tmp_path / "conflict"
    output.mkdir()
    with pytest.raises(ReferenceError, match="differs from the submitted design"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw), output, fixture.design, fixture.paths
        )
    fixture = _fixture(tmp_path / "nonhuman-fixture", monkeypatch)
    fixture.raw.defaults["cell21"] = {"minimum_reads": 1}
    fixture.design.update(pipeline_id="cell21", species="custom")
    fixture.custom_manifest.update(
        pipeline_id="cell21",
        species="custom",
        reference_revision=module._PAPERLIKE_REVISION,
        reference_schema=module._PAPERLIKE_SCHEMA,
    )
    output = tmp_path / "nonhuman"
    output.mkdir()
    with pytest.raises(ReferenceError, match="human-specific"):
        module.make_sealed_task(
            SimpleNamespace(raw=fixture.raw), output, fixture.design, fixture.paths
        )
