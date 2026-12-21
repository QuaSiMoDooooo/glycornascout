"""Focused regression tests for the native-template transaction boundary."""

from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path
from types import ModuleType

import pytest
import yaml

import glycornascout.template_adapter as adapter_module
from glycornascout import native_tools as native_tools_module
from glycornascout.errors import ReferenceError, TemplateCompatibilityError, WorkflowError


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _install_selection(monkeypatch, *, entry=True):
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    selection = ModuleType("glycoserver.workflow_selection")
    selection.for_submission = lambda design: "entry" if entry else None
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.workflow_selection", selection)
    return parent


def _design(*, custom: bool = False, type_subset: bool = False) -> dict[str, object]:
    design: dict[str, object] = {
        "pipeline_id": "merr",
        "reference_source": "custom" if custom else "prepared",
        "analysis_parameters": {"minimum_reads": 1},
        "adapter_parameters": {"minimum_reads": 1},
    }
    if type_subset:
        design["target_rna_types"] = ["tRNA"]
    return design


def _fake_sealed_task(
    output: Path,
    *,
    uploaded: bool = False,
    runtime: bytes | None = b"native\n",
    runtime_hash: str | None = None,
) -> Path:
    snapshot = output / "native-template"
    (snapshot / "main/src").mkdir(parents=True)
    if runtime is not None:
        (snapshot / "main/src/workflow-runtime.py").write_bytes(runtime)
    provenance = {
        "task_payload_sha256": {},
        "task_changes": {},
        "original_payload_sha256": {},
    }
    if uploaded:
        provenance["task_payload_sha256"]["main/src/workflow-runtime.py"] = (
            runtime_hash if runtime_hash is not None else _sha(runtime or b"")
        )
    payload: dict[str, object] = {
        "web_provenance": provenance,
        "adapter_contract": {"engine_key": "merr"},
    }
    if uploaded:
        payload["uploaded_reference"] = {"root": "custom-reference"}
    path = output / "config.yaml"
    path.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
    (output / "task-binding.json").write_text(
        json.dumps({"config_sha256": "before", "status": "bound"}),
        encoding="utf-8",
    )
    return path


def _bound_task(tmp_path: Path) -> Path:
    output = tmp_path / "bound-task"
    snapshot = output / "native-template/main/src"
    snapshot.mkdir(parents=True)
    runtime = snapshot / "workflow-runtime.py"
    runtime.write_bytes(b"def native():\n    return 1\n")
    samples = output / "native-samples.tsv"
    samples.write_text("sample_id\ninput\n", encoding="utf-8")
    runtime_dir = output / "reference-runtime"
    runtime_dir.mkdir()
    (runtime_dir / "unified-job-runtime.py").write_text("runtime\n", encoding="utf-8")

    manifest = {
        "assembly": "synthetic-v1",
        "contract_version": 3,
        "files": [
            {
                "format": "FASTA",
                "path": "genome.fa",
                "required": True,
                "role": "genome",
                "sha256": _sha(b">chr1\nACGT\n"),
            }
        ],
        "pipeline_id": "merr",
        "reference_root": "reference",
        "species": "custom",
        "source_species": "synthetic_fixture",
    }
    manifest_sha = hashlib.sha256(
        json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    archive = output / "reference.zip"
    archive.write_bytes(b"reference archive\n")
    reference = output / "custom-reference"
    (reference / "reference").mkdir(parents=True)
    (reference / "web-reference.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    (reference / "reference/genome.fa").write_bytes(b">chr1\nACGT\n")

    binding = {
        "schema_version": 1,
        "manifest": manifest,
        "manifest_sha256": manifest_sha,
        "design": {
            "pipeline_id": "merr",
            "species": "custom",
            "assembly": "synthetic-v1",
            "reference_source": "custom",
        },
        "upload_archive": {"path": str(archive), "sha256": _sha(archive.read_bytes())},
    }
    binding_path = output / "reference-source-binding.json"
    binding_data = (json.dumps(binding, indent=2) + "\n").encode("utf-8")
    binding_path.write_bytes(binding_data)
    runtime_sha = _sha((runtime_dir / "unified-job-runtime.py").read_bytes())
    provenance = {
        "task_payload_sha256": {"main/src/workflow-runtime.py": _sha(runtime.read_bytes())},
        "task_changes": {
            "main/src/workflow-runtime.py": {
                "before": None,
                "after": _sha(runtime.read_bytes()),
            }
        },
        "source_manifest_sha256": manifest_sha,
        "template": {"path": "native-template"},
    }
    config = {
        "web_design": binding["design"],
        "web_provenance": provenance,
        "adapter_contract": {"engine_key": "merr", "public_id": "MERR-HRP-seq"},
        "tools": {"cell24_collapse": "collapse-fastq"},
        "web_source_binding": {
            "path": "reference-source-binding.json",
            "sha256": _sha(binding_data),
            "manifest_sha256": manifest_sha,
        },
        "web_source_runtime": {
            "schema_version": 2,
            "directory": "reference-runtime",
            "entry": "unified-job-runtime.py",
            "sha256": {"unified-job-runtime.py": runtime_sha},
        },
        "web_reference_profile": manifest,
    }
    tool_runtime = adapter_module.RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path,
        webserver_root=tmp_path,
        unified_root=tmp_path,
        registry_directory=None,
        python_executable=Path(sys.executable),
        environment_prefix=tmp_path / "environment",
        tool_prefix=tmp_path / "tool-prefix",
    )
    native_tools_receipt = native_tools_module.bind_native_tools(
        config,
        tool_runtime,
        task_root=output,
    )
    config_path = output / "config.yaml"
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    receipt = {
        "status": adapter_module._BOUND_RECEIPT_STATUS,
        "pipeline_id": "merr",
        "species": "custom",
        "mode": "custom",
        "source_manifest_sha256": manifest_sha,
        "config_sha256": _sha(config_path.read_bytes()),
        "samples_sha256": _sha(samples.read_bytes()),
        "task_changes": provenance["task_changes"],
        "adapter_contract": config["adapter_contract"],
        "source_binding": config["web_source_binding"],
        "source_runtime": config["web_source_runtime"],
        "native_tools": native_tools_receipt,
    }
    (output / "task-binding.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    source_input = output / "source-input.zip"
    source_input.write_bytes(b"original source input\n")
    adapter_module.record_bound_reference_source(output, source_input, kind="bundle")
    (output / "effective.json").write_text(
        json.dumps({"status": "bound", "execute": True}) + "\n", encoding="utf-8"
    )
    return output


def _refresh_bound_config_hash(output: Path) -> None:
    receipt_path = output / "task-binding.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    receipt["config_sha256"] = _sha((output / "config.yaml").read_bytes())
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def _install_materializer(monkeypatch, fake):
    _install_selection(monkeypatch)
    monkeypatch.setattr(adapter_module, "make_sealed_task", fake)
    monkeypatch.setattr(adapter_module, "install_adapter_resources", lambda *args, **kwargs: None)


def test_materialize_native_template_updates_config_and_receipt(
    tmp_path: Path, monkeypatch
) -> None:
    def fake(entry, output, design, paths, *, runtime=None):
        assert entry == "entry"
        assert paths == {"reference_bundle": "reference.zip"}
        assert runtime is None
        return _fake_sealed_task(output)

    _install_materializer(monkeypatch, fake)
    output = tmp_path / "task"
    output.mkdir()
    design = _design(type_subset=True)
    path = adapter_module.materialize_native_template(
        output,
        design,
        {"reference_bundle": "reference.zip"},
        type_subset=True,
        saved_design=design,
    )

    payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    receipt = json.loads((output / "task-binding.json").read_text(encoding="utf-8"))
    assert payload["web_design"] == design
    assert payload["target_rna_types"] == ["tRNA"]
    assert receipt["config_sha256"] == _sha(path.read_bytes())
    assert receipt["target_rna_types"] == ["tRNA"]
    assert receipt["adapter_contract"] == {"engine_key": "merr"}


def test_materialize_native_template_reuses_verified_bound_task(
    tmp_path: Path, monkeypatch
) -> None:
    output = _bound_task(tmp_path)
    design = {
        "pipeline_id": "merr",
        "species": "custom",
        "assembly": "synthetic-v1",
        "reference_source": "custom",
        "analysis_parameters": {"minimum_reads": 1},
        "adapter_parameters": {"minimum_reads": 1},
    }
    config_path = output / "config.yaml"
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    config["web_design"] = design
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    _refresh_bound_config_hash(output)
    before = config_path.read_bytes()

    _install_materializer(
        monkeypatch,
        lambda *args, **kwargs: pytest.fail("bound task was restaged"),
    )
    path = adapter_module.materialize_native_template(
        output,
        design,
        {"reference_bundle": str(output / "reference.zip")},
        type_subset=False,
        saved_design=design,
    )
    assert path == config_path
    assert config_path.read_bytes() == before

    changed = {**design, "analysis_parameters": {"minimum_reads": 2}}
    with pytest.raises(WorkflowError, match="differs from the requested task design"):
        adapter_module.materialize_native_template(
            output,
            design,
            {"reference_bundle": str(output / "reference.zip")},
            type_subset=False,
            saved_design=changed,
        )


def test_verify_bound_task_rejects_config_binding_and_payload_tampering(tmp_path: Path) -> None:
    output = _bound_task(tmp_path)
    adapter_module.verify_bound_task(output)

    config_path = output / "config.yaml"
    config_path.write_text(
        config_path.read_text(encoding="utf-8") + "# changed\n", encoding="utf-8"
    )
    with pytest.raises(WorkflowError, match="configuration checksum"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "receipt")
    receipt_path = output / "task-binding.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    receipt["pipeline_id"] = "cell21"
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="receipt workflow"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "payload")
    (output / "native-template/main/src/workflow-runtime.py").write_text(
        "tampered\n", encoding="utf-8"
    )
    with pytest.raises(WorkflowError, match="native-template checksum"):
        adapter_module.verify_bound_task(output)


def test_verify_bound_task_rejects_invalid_bound_metadata(tmp_path: Path) -> None:
    output = _bound_task(tmp_path / "invalid-json")
    (output / "effective.json").write_text("{", encoding="utf-8")
    with pytest.raises(WorkflowError, match="not valid JSON"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "invalid-yaml")
    (output / "config.yaml").write_text("[]\n", encoding="utf-8")
    _refresh_bound_config_hash(output)
    with pytest.raises(WorkflowError, match="YAML mapping"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "missing-samples")
    (output / "native-samples.tsv").unlink()
    with pytest.raises(WorkflowError, match="regular task-local file"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "bad-status")
    receipt_path = output / "task-binding.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    receipt["status"] = "wrong"
    receipt_path.write_text(json.dumps(receipt) + "\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="unsupported status"):
        adapter_module.verify_bound_task(output)


def test_verify_bound_task_rejects_extra_payload_and_runtime_changes(tmp_path: Path) -> None:
    output = _bound_task(tmp_path / "extra")
    (output / "native-template/main/src/extra.py").write_text("extra\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="inventory changed"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "runtime")
    (output / "reference-runtime/unified-job-runtime.py").write_text("changed\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="runtime checksum"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "missing-manifest")
    (output / "custom-reference/web-reference.json").unlink()
    with pytest.raises(WorkflowError, match="regular task-local file"):
        adapter_module.verify_bound_task(output)


def test_verify_bound_task_accepts_registered_public_reference_workflow_id(tmp_path: Path) -> None:
    output = _bound_task(tmp_path / "public-identity")
    manifest_path = output / "custom-reference/web-reference.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest.pop("pipeline_id")
    manifest["workflow_id"] = "MERR-HRP-seq"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    adapter_module.verify_bound_task(output)

    manifest["workflow_id"] = "Unregistered workflow"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="workflow is not registered"):
        adapter_module.verify_bound_task(output)


def test_verify_bound_task_rejects_custom_reference_tampering(tmp_path: Path) -> None:
    output = _bound_task(tmp_path)
    (output / "custom-reference/reference/genome.fa").write_text(">chr1\nTGCA\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="reference payload changed"):
        adapter_module.verify_bound_task(output)

    output = _bound_task(tmp_path / "source")
    source_input = output / "source-input.zip"
    source_input.write_bytes(b"changed source input\n")
    with pytest.raises(WorkflowError, match="bundle reference source changed"):
        adapter_module.verify_bound_task(output)


def test_bound_root_reference_source_is_hashed_and_compared(tmp_path: Path) -> None:
    output = _bound_task(tmp_path)
    source = tmp_path / "source-root"
    (source / "reference").mkdir(parents=True)
    manifest = {
        "reference_root": "reference",
        "files": [{"path": "genome.fa", "sha256": _sha(b">chr1\nACGT\n")}],
    }
    (source / "web-reference.json").write_text(json.dumps(manifest), encoding="utf-8")
    (source / "reference/genome.fa").write_bytes(b">chr1\nACGT\n")
    snapshot = output / "analysis/native/reference-root.zip"
    snapshot.parent.mkdir(parents=True)
    with zipfile.ZipFile(snapshot, "w") as archive:
        archive.write(source / "web-reference.json", "web-reference.json")
        archive.write(source / "reference/genome.fa", "reference/genome.fa")

    adapter_module.record_bound_reference_source(
        output,
        source,
        kind="root",
        snapshot=snapshot,
    )
    adapter_module.verify_bound_task(output)

    (source / "reference/genome.fa").write_bytes(b">chr1\nTGCA\n")
    with pytest.raises(WorkflowError, match="root reference source changed"):
        adapter_module.verify_bound_task(output)


def test_bound_root_reference_rejects_stale_or_changed_snapshot(tmp_path: Path) -> None:
    output = _bound_task(tmp_path)
    source = tmp_path / "source-root"
    (source / "reference").mkdir(parents=True)
    (source / "web-reference.json").write_text("{}", encoding="utf-8")
    (source / "reference/genome.fa").write_bytes(b">chr1\nACGT\n")
    snapshot = output / "analysis/native/reference-root.zip"
    snapshot.parent.mkdir(parents=True)
    with zipfile.ZipFile(snapshot, "w") as archive:
        archive.write(source / "web-reference.json", "web-reference.json")
        archive.write(source / "reference/genome.fa", "reference/genome.fa")

    (source / "reference/genome.fa").write_bytes(b">chr1\nTGCA\n")
    with pytest.raises(WorkflowError, match="snapshot differs"):
        adapter_module.record_bound_reference_source(
            output,
            source,
            kind="root",
            snapshot=snapshot,
        )

    (source / "reference/genome.fa").write_bytes(b">chr1\nACGT\n")
    adapter_module.record_bound_reference_source(
        output,
        source,
        kind="root",
        snapshot=snapshot,
    )
    snapshot.write_bytes(b"changed snapshot\n")
    with pytest.raises(WorkflowError, match="snapshot changed"):
        adapter_module.verify_bound_task(output)


def test_materialize_native_template_installs_uploaded_runtime(tmp_path: Path, monkeypatch) -> None:
    runtime = b"def native():\n    return 1\n"

    def fake(entry, output, design, paths, **kwargs):
        assert kwargs == {}
        return _fake_sealed_task(output, uploaded=True, runtime=runtime)

    _install_materializer(monkeypatch, fake)
    output = tmp_path / "task"
    output.mkdir()
    design = _design()
    path = adapter_module.materialize_native_template(
        output,
        design,
        {"reference_bundle": "reference.zip"},
        type_subset=False,
        saved_design=design,
    )

    payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    companion = output / "native-template/main/src/uploaded-native-runtime.py"
    assert companion.read_bytes() == runtime
    assert payload["web_provenance"]["task_payload_sha256"][
        "main/src/uploaded-native-runtime.py"
    ] == _sha(runtime)
    receipt = json.loads((output / "task-binding.json").read_text(encoding="utf-8"))
    assert "main/src/uploaded-native-runtime.py" in receipt["task_changes"]


@pytest.mark.parametrize(
    ("runtime", "runtime_hash", "message"),
    [
        (None, None, "No such file"),
        (b"runtime\n", "0" * 64, "differs from its verified task copy"),
    ],
)
def test_uploaded_runtime_failure_rolls_back_new_task_files(
    tmp_path: Path,
    monkeypatch,
    runtime: bytes | None,
    runtime_hash: str | None,
    message: str,
) -> None:
    def fake(entry, output, design, paths, **kwargs):
        assert kwargs == {}
        return _fake_sealed_task(
            output,
            uploaded=True,
            runtime=runtime,
            runtime_hash=runtime_hash,
        )

    _install_materializer(monkeypatch, fake)
    output = tmp_path / "task"
    output.mkdir()
    (output / "keep.txt").write_text("keep\n", encoding="utf-8")
    with pytest.raises(TemplateCompatibilityError, match=message):
        adapter_module.materialize_native_template(
            output,
            _design(),
            {"reference_bundle": "reference.zip"},
            type_subset=False,
            saved_design=_design(),
        )
    assert {path.name for path in output.iterdir()} == {"keep.txt"}


def test_native_config_path_escape_is_rejected_without_residue(tmp_path: Path, monkeypatch) -> None:
    outside = tmp_path / "outside.yaml"
    outside.write_text(
        yaml.safe_dump({"web_provenance": {"task_changes": {}}, "adapter_contract": {}}),
        encoding="utf-8",
    )

    def fake(entry, output, design, paths, *, runtime=None):
        assert runtime is None
        return outside

    _install_materializer(monkeypatch, fake)
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(TemplateCompatibilityError, match="outside the task"):
        adapter_module.materialize_native_template(
            output,
            _design(),
            {"reference_bundle": "reference.zip"},
            type_subset=False,
            saved_design=_design(),
        )
    assert not list(output.iterdir())


def test_task_file_rejects_symlink_escape(tmp_path: Path) -> None:
    snapshot = tmp_path / "snapshot"
    snapshot.mkdir()
    outside = tmp_path / "outside.py"
    outside.write_text("native\n", encoding="utf-8")
    link = snapshot / "workflow-runtime.py"
    try:
        link.symlink_to(outside)
    except OSError as error:
        pytest.skip(f"Symlinks are unavailable: {error}")
    with pytest.raises(WorkflowError, match="task-local file"):
        adapter_module._task_file(snapshot, "workflow-runtime.py")


def test_reference_error_is_preserved_and_new_files_are_removed(
    tmp_path: Path, monkeypatch
) -> None:
    def fake(entry, output, design, paths, *, runtime=None):
        assert runtime is None
        (output / "created").mkdir()
        raise ReferenceError("reference unavailable")

    _install_materializer(monkeypatch, fake)
    output = tmp_path / "task"
    output.mkdir()
    with pytest.raises(ReferenceError, match="reference unavailable"):
        adapter_module.materialize_native_template(
            output,
            _design(),
            {"reference_bundle": "reference.zip"},
            type_subset=False,
            saved_design=_design(),
        )
    assert not list(output.iterdir())


def test_restore_public_design_rejects_non_mapping(tmp_path: Path) -> None:
    path = tmp_path / "config.yaml"
    path.write_text("[]\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="not a mapping"):
        adapter_module._restore_public_design(path, _design())


def test_make_task_config_rejects_missing_runtime_entry(tmp_path: Path, monkeypatch) -> None:
    _install_selection(monkeypatch, entry=False)
    with pytest.raises(ReferenceError, match="RNA type selection"):
        adapter_module._make_task_config(
            tmp_path,
            _design(),
            {"reference_bundle": "reference.zip"},
            type_subset=False,
        )


@pytest.mark.parametrize("adapter_parameters", [[], "invalid"])
def test_make_task_config_rejects_invalid_adapter_parameters(
    tmp_path: Path, monkeypatch, adapter_parameters
) -> None:
    _install_selection(monkeypatch)
    monkeypatch.setattr(
        adapter_module, "make_sealed_task", lambda *args: _fake_sealed_task(tmp_path)
    )
    monkeypatch.setattr(adapter_module, "install_adapter_resources", lambda *args, **kwargs: None)
    design = _design()
    design["adapter_parameters"] = adapter_parameters
    with pytest.raises(WorkflowError, match="parameters must be an object"):
        adapter_module._make_task_config(
            tmp_path,
            design,
            {"reference_bundle": "reference.zip"},
            type_subset=False,
        )


def test_make_task_config_normalizes_custom_reference(tmp_path: Path, monkeypatch) -> None:
    parent = _install_selection(monkeypatch)
    source_zip = ModuleType("glycoserver.source_zip")
    compact = ModuleType("glycoserver.compact_references")
    source_zip.selected = lambda design: True
    source_zip.normalize = lambda archive, output, design: output / "normalized.zip"
    compact.normalize_archive = lambda archive, output, design: (output / "compact.zip", None)
    parent.source_zip = source_zip
    parent.compact_references = compact
    monkeypatch.setitem(sys.modules, "glycoserver.source_zip", source_zip)
    monkeypatch.setitem(sys.modules, "glycoserver.compact_references", compact)
    monkeypatch.setattr(adapter_module, "install_adapter_resources", lambda *args, **kwargs: None)
    seen: list[object] = []

    def make(entry, output, design, paths, *, runtime=None):
        assert runtime is None
        seen.append(paths["reference_bundle"])
        return _fake_sealed_task(output)

    monkeypatch.setattr(adapter_module, "make_sealed_task", make)
    output = tmp_path / "task"
    output.mkdir()
    adapter_module._make_task_config(
        output,
        _design(custom=True),
        {"reference_bundle": str(tmp_path / "input.zip")},
        type_subset=False,
    )
    assert [Path(item) for item in seen] == [output / "compact.zip"]
