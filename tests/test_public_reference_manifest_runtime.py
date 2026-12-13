"""Public reference identity normalization at the saved-task runtime boundary."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
import zipfile
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[1]
RUNTIME_SOURCE = ROOT / (
    "src/glycornascout/resources/native-runtime/unified/"
    "03-workflow-templates/main/src/unified-job-runtime.py"
)
IDENTITY_SOURCE = ROOT / (
    "src/glycornascout/resources/native-runtime/web/glycoserver/workflow_identity.py"
)
REFERENCE_SEQUENCE_SOURCE = ROOT / (
    "src/glycornascout/resources/native-runtime/web/glycoserver/reference_sequences.py"
)


def _load(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _manifest(*, workflow_id: str = "GlycoRNA-RT-stop-mapping") -> dict[str, object]:
    return {
        "contract_version": 3,
        "workflow_id": workflow_id,
        "species": "human",
        "assembly": "GRCh38",
        "reference_root": "reference",
        "reference_snapshot": "unified-test",
        "files": [
            {
                "role": "genome",
                "path": "genome.fa",
                "format": "FASTA",
                "required": True,
                "sha256": "0" * 64,
            }
        ],
    }


def _load_runtime(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    package = ModuleType("glycoserver")
    package.__path__ = [str(IDENTITY_SOURCE.parent)]
    monkeypatch.setitem(sys.modules, "glycoserver", package)
    identity = _load("glycoserver.workflow_identity", IDENTITY_SOURCE)
    monkeypatch.setitem(sys.modules, "glycoserver.workflow_identity", identity)
    return _load("saved_task_reference_runtime_test", RUNTIME_SOURCE)


def _load_reference_sequences(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    package = ModuleType("glycoserver")
    package.__path__ = [str(IDENTITY_SOURCE.parent)]
    monkeypatch.setitem(sys.modules, "glycoserver", package)
    identity = _load("glycoserver.workflow_identity", IDENTITY_SOURCE)
    monkeypatch.setitem(sys.modules, "glycoserver.workflow_identity", identity)
    return _load("selected_reference_sequences_test", REFERENCE_SEQUENCE_SOURCE)


def _archive(tmp_path: Path, manifest: dict[str, object]) -> Path:
    path = tmp_path / "reference.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("web-reference.json", json.dumps(manifest))
    return path


def test_uploaded_archive_accepts_equivalent_public_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    runtime = _load_runtime(monkeypatch)
    public = _manifest()
    saved = dict(public)
    saved.pop("workflow_id")
    saved["pipeline_id"] = "cell21"
    path = _archive(tmp_path, public)
    payload = path.read_bytes()
    record = {
        "manifest": saved,
        "upload_archive": {"path": str(path), "sha256": hashlib.sha256(payload).hexdigest()},
    }
    config = {"files": {"reference_bundle": str(path)}}

    actual = runtime._archive(
        record,
        config,
        lambda item: hashlib.sha256(Path(item).read_bytes()).hexdigest(),
    )
    assert actual == path


def test_uploaded_archive_rejects_non_identity_manifest_change(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    runtime = _load_runtime(monkeypatch)
    public = _manifest()
    saved = dict(public)
    saved.pop("workflow_id")
    saved["pipeline_id"] = "cell21"
    public["assembly"] = "GRCh37"
    path = _archive(tmp_path, public)
    payload = path.read_bytes()
    record = {
        "manifest": saved,
        "upload_archive": {"path": str(path), "sha256": hashlib.sha256(payload).hexdigest()},
    }
    config = {"files": {"reference_bundle": str(path)}}

    with pytest.raises(ValueError, match="Uploaded archive manifest differs"):
        runtime._archive(
            record,
            config,
            lambda item: hashlib.sha256(Path(item).read_bytes()).hexdigest(),
        )


def test_selected_reference_accepts_public_workflow_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    reference_sequences = _load_reference_sequences(monkeypatch)
    upload = tmp_path / "custom-reference"
    reference = upload / "reference"
    reference.mkdir(parents=True)
    (reference / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")

    manifest = _manifest()
    manifest["reference_snapshot"] = reference_sequences.SNAPSHOT
    manifest["reference_root"] = "reference"
    manifest["files"][0]["sha256"] = hashlib.sha256(b">chr1\nACGT\n").hexdigest()
    (upload / "web-reference.json").write_text(json.dumps(manifest), encoding="utf-8")
    (tmp_path / "config.yaml").write_text(
        f"references:\n  human: {reference}\n",
        encoding="utf-8",
    )

    selected = reference_sequences.selected_reference(
        tmp_path,
        {
            "pipeline_id": "cell21",
            "species": "human",
            "reference_source": "custom",
        },
    )

    assert selected is not None
    assert selected.manifest["pipeline_id"] == "cell21"
