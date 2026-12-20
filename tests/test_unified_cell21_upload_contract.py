"""Cell21 source contracts preserve required roles and optional human projections."""

from __future__ import annotations

import hashlib
import importlib
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
GLYCOSERVER_ROOT = ROOT / "src/glycornascout/resources/native-runtime/web"


def _module(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    monkeypatch.syspath_prepend(str(GLYCOSERVER_ROOT))
    sys.modules.pop("glycoserver.unified_cell21_uploads", None)
    return importlib.import_module("glycoserver.unified_cell21_uploads")


def _reference(
    module: ModuleType, tmp_path: Path, *, include_optional: bool
) -> tuple[Path, dict[str, Any]]:
    root = tmp_path / "reference"
    root.mkdir()
    selected = set(module.roles("human"))
    if include_optional:
        selected.update(module.OPTIONAL_HUMAN_PROJECTIONS)
    files = []
    for role in sorted(selected):
        path = root / f"{role}.txt"
        path.write_bytes(role.encode("utf-8"))
        files.append(
            {
                "role": role,
                "path": path.name,
                "format": "FASTA" if role.endswith("_fasta") or role == "genome" else "TSV",
                "required": True,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    manifest: dict[str, Any] = {
        "pipeline_id": "cell21",
        "reference_snapshot": "unified-2026-11-07-v1",
        "species": "human",
        "assembly": "synthetic",
        "files": files,
    }
    return root, manifest


def test_human_upload_accepts_only_declared_optional_projection_roles(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = _module(monkeypatch)
    root, manifest = _reference(module, tmp_path, include_optional=True)
    monkeypatch.setattr(
        "glycoserver.unified_cell21_uploads.SNAPSHOT", manifest["reference_snapshot"]
    )
    selected = module.sources(root, manifest)
    assert set(selected) == module.roles("human") | module.OPTIONAL_HUMAN_PROJECTIONS


def test_human_upload_still_rejects_undeclared_extra_role(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = _module(monkeypatch)
    root, manifest = _reference(module, tmp_path, include_optional=False)
    extra = root / "extra.txt"
    extra.write_text("extra\n", encoding="utf-8")
    manifest["files"].append(
        {
            "role": "unexpected_role",
            "path": extra.name,
            "format": "TSV",
            "required": True,
            "sha256": hashlib.sha256(extra.read_bytes()).hexdigest(),
        }
    )
    monkeypatch.setattr(
        "glycoserver.unified_cell21_uploads.SNAPSHOT", manifest["reference_snapshot"]
    )
    with pytest.raises(ValueError, match="complete RNA/source/annotation contract"):
        module.sources(root, manifest)


def test_paperlike_contract_enforces_human_identity_and_old_schema_compatibility(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _module(monkeypatch)
    contracts = importlib.import_module("glycoserver.reference_contracts")
    cell21 = importlib.import_module("glycoserver.reference_cell21")
    integrity = importlib.import_module("glycoserver.reference_integrity")
    required = contracts.required_roles("cell21", "human", None, cell21.PAPERLIKE_REVISION)
    assert required == (
        cell21.PAPERLIKE_REQUIRED
        | {role + "_fasta" for role in ("DV", "ZV", "HCV_JFH1", "retroviral")}
        | {"retroviral_metadata"}
    )
    assert (
        contracts.optional_roles(
            "cell21", "unified-2026-11-07-v1", cell21.PAPERLIKE_REVISION, cell21.PAPERLIKE_SCHEMA
        )
        == set()
    )
    assert contracts.optional_roles("cell21", "unified-2026-11-07-v1") == {
        "reference_catalog",
        "projection_repeat",
        "projection_trna",
        "projection_loci",
    }
    assert integrity._reference_contract(
        "cell21", "human", cell21.PAPERLIKE_REVISION, cell21.PAPERLIKE_SCHEMA
    ) == (cell21.PAPERLIKE_REVISION, cell21.PAPERLIKE_SCHEMA)
    with pytest.raises(ValueError, match="human-specific"):
        contracts.required_roles("cell21", "mouse", None, cell21.PAPERLIKE_REVISION)
    with pytest.raises(ValueError, match="conflicts"):
        contracts.required_roles(
            "cell21", "human", None, cell21.PAPERLIKE_REVISION, reference_schema="other-schema"
        )
    with pytest.raises(ValueError, match="conflicts"):
        integrity._reference_contract(
            "cell21", "human", "source-sequences-v3", cell21.PAPERLIKE_SCHEMA
        )


def test_paperlike_upload_requires_exact_versioned_roles(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = _module(monkeypatch)
    root = tmp_path / "reference"
    root.mkdir()
    files = []
    for role in sorted(module.paperlike_roles()):
        path = root / (role + ".txt")
        path.write_bytes(role.encode("utf-8"))
        files.append(
            {
                "role": role,
                "path": path.name,
                "format": "FASTA" if role.endswith("_fasta") else "TSV",
                "required": True,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    manifest = {
        "pipeline_id": "cell21",
        "reference_snapshot": "unified-2026-11-07-v1",
        "reference_revision": module.PAPERLIKE_REVISION,
        "reference_schema": module.PAPERLIKE_SCHEMA,
        "species": "human",
        "assembly": "synthetic",
        "files": files,
    }
    monkeypatch.setattr(
        "glycoserver.unified_cell21_uploads.SNAPSHOT", manifest["reference_snapshot"]
    )
    assert set(module.sources(root, manifest)) == module.paperlike_roles()
    extra = root / "projection-repeat.txt"
    extra.write_bytes(b"extra")
    manifest["files"].append(
        {
            "role": "projection_repeat",
            "path": extra.name,
            "format": "FASTA",
            "required": True,
            "sha256": hashlib.sha256(extra.read_bytes()).hexdigest(),
        }
    )
    with pytest.raises(ValueError, match="complete RNA/source/annotation contract"):
        module.sources(root, manifest)
    manifest["files"].pop()
    manifest["reference_schema"] = "other-schema"
    with pytest.raises(ValueError, match="conflicts"):
        module.sources(root, manifest)
