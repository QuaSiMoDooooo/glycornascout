"""Cell21 source contracts preserve required roles and optional human projections."""

from __future__ import annotations

import hashlib
import importlib
import json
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


def _completed_build_fixture(
    module: ModuleType, tmp_path: Path
) -> tuple[Path, dict[str, Any], dict[str, Path], dict[str, str], dict[str, Any], dict[str, Any]]:
    root = tmp_path / "reference"
    root.mkdir()
    files = []
    for role in sorted(module.paperlike_roles()):
        source = root / f"{role}.txt"
        source.write_bytes(role.encode("utf-8"))
        files.append(
            {
                "role": role,
                "path": source.name,
                "format": "FASTA" if role.endswith("_fasta") or role == "genome" else "TSV",
                "required": True,
                "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            }
        )
    manifest: dict[str, Any] = {
        "pipeline_id": "cell21",
        "reference_snapshot": module.SNAPSHOT,
        "reference_revision": module.PAPERLIKE_REVISION,
        "reference_schema": module.PAPERLIKE_SCHEMA,
        "species": "human",
        "assembly": "synthetic",
        "files": files,
    }
    supplied = {row["role"]: root / row["path"] for row in files}
    expected = {row["role"]: row["sha256"] for row in files}
    software = {"version": "synthetic 2.4.4", "path": "/synthetic/bowtie2-build", "sha256": {}}
    built = root / "built"
    built.mkdir()
    genome = built / "genome.fa"
    genome.write_text(">chr1\nA\n", encoding="ascii")
    (built / "genome.fa.fai").write_text("chr1\t1\t6\t1\t2\n", encoding="ascii")
    order = ["DV", "ZV", "HCV_JFH1", "repeat", "retroviral", "trna", "genome"]
    for role in order:
        prefix = built / "indexes" / role / role
        prefix.parent.mkdir(parents=True)
        for component in module.COMPONENTS:
            (Path(str(prefix) + "." + component + ".bt2")).write_bytes(b"index")
        (Path(str(prefix) + ".1.bt2")).write_bytes(b"index")
    assets = {
        role: str(source.relative_to(root)) for role, source in supplied.items() if role != "genome"
    }
    assets["genome_fasta"] = "built/genome.fa"
    assets["genome_fai"] = "built/genome.fa.fai"
    for role in order:
        assets[role] = f"built/indexes/{role}/{role}"
    identity = {
        "pipeline_id": "cell21",
        "species": "human",
        "reference_snapshot": module.SNAPSHOT,
        "reference_revision": module.PAPERLIKE_REVISION,
        "reference_variant": module.PAPERLIKE_REVISION,
        "reference_schema": module.PAPERLIKE_SCHEMA,
    }
    annotation = {role: expected[role] for role in supplied if role != "genome"}
    inputs = {
        role: {"path": str(source.relative_to(root)), "sha256": expected[role]}
        for role, source in supplied.items()
    }
    report = {
        **identity,
        "commands": [],
        "software": software,
        "annotation_integrity": {"annotation_sha256": annotation},
        "inputs": inputs,
        "assets": assets,
        "status": "completed",
    }
    relative = {role: str(source.relative_to(root)) for role, source in supplied.items()}
    bundle = {
        "species": "human",
        "assembly": "synthetic",
        "genome_mask": False,
        "cascade": [
            {
                "name": role,
                "fasta": assets["genome_fasta"] if role == "genome" else relative[role + "_fasta"],
                "bowtie2_index": assets[role],
            }
            for role in order
        ],
        "annotation_bed12": relative["annotation"],
        "annotation_genome_compatible_bed12": relative["compatible_annotation"],
        "annotation_metadata": relative["metadata"],
        "reference_loci": relative["reference_loci"],
        "reference_catalog": relative["reference_catalog"],
        "viral_layers": list(module.HUMAN_FILTERS),
        "reference_snapshot": module.SNAPSHOT,
        "reference_revision": module.PAPERLIKE_REVISION,
        "reference_variant": module.PAPERLIKE_REVISION,
        "reference_schema": module.PAPERLIKE_SCHEMA,
        "repeat_segments": relative["repeat_segments"],
        "trna_sequences": relative["trna_sequences"],
        "path_resolution": "relative_to_bundle_directory",
    }
    (built / "build-report.json").write_text(json.dumps(report), encoding="utf-8")
    (built / "library-integrity.json").write_text(
        json.dumps(
            {
                **identity,
                "annotation_sha256": annotation,
            }
        ),
        encoding="utf-8",
    )
    (built / "commands.log").write_text("{}\n", encoding="utf-8")
    (root / "web-assets.json").write_text(
        json.dumps({**identity, "assets": assets}), encoding="utf-8"
    )
    (root / "main/config").mkdir(parents=True)
    (root / "main/config/bundle.json").write_text(json.dumps(bundle), encoding="utf-8")
    return root, manifest, supplied, expected, software, report


def test_completed_cell21_build_is_reused_only_for_matching_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = _module(monkeypatch)
    root, manifest, supplied, expected, software, report = _completed_build_fixture(
        module, tmp_path
    )
    assert module._reuse_completed_build(root, manifest, supplied, expected, software) == report
    changed = dict(expected)
    changed["trna_fasta"] = "0" * 64
    with pytest.raises(ValueError, match="different source files"):
        module._reuse_completed_build(root, manifest, supplied, changed, software)
    (root / "built/indexes/repeat/repeat.1.bt2").unlink()
    with pytest.raises(ValueError, match="incomplete index: repeat"):
        module._reuse_completed_build(root, manifest, supplied, expected, software)
