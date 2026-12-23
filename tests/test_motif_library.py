from __future__ import annotations

import hashlib
import json
import stat
import zipfile
from pathlib import Path

import pytest

from glycornascout.errors import ToolError
from glycornascout.motif_library import (
    _Source,
    diagnose_motif_libraries,
    inspect_motif_library_resource,
    prepare_motif_library,
    prepared_motif_library,
)

TABLE = (
    "DBID\tDBID\tMotif_ID\tRBP_Status\tRBP_Species\tRBP_Name\tMSource_Type\n"
    "D1\tD2\tM001_2.00\tD\tHomo_sapiens\tExample RBP One\tPBM\n"
    "I1\tI2\tM001_2.00\tI\tHomo_sapiens\tExample RBP One\tInferred\n"
    "E1\tE2\tM002_2.00\tD\tHomo_sapiens\tEmpty RBP\tPBM\n"
    "I3\tI4\tM003_2.00\tI\tHomo_sapiens\tInferred RBP\tInferred\n"
)
MATRIX_ONE = "Pos\tA\tC\tG\tU\n1\t0.25\t0.25\t0.25\t0.25\n2\t0.4\t0.1\t0.1\t0.4\n"
MATRIX_THREE = "Pos\tA\tC\tG\tU\n1\t0.1\t0.4\t0.4\t0.1\n"


def _official_source(root: Path) -> Path:
    (root / "pwms").mkdir(parents=True, exist_ok=True)
    (root / "RBP_Information.txt").write_text(TABLE, encoding="utf-8")
    (root / "pwms/M001_2.00.txt").write_text(MATRIX_ONE, encoding="utf-8")
    (root / "pwms/M002_2.00.txt").write_bytes(b"")
    (root / "pwms/M003_2.00.txt").write_text(MATRIX_THREE, encoding="utf-8")
    return root


def _official_zip(path: Path, *, prefix: str = "CISBP-RNA_Build_2.00/") -> Path:
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(f"{prefix}RBP_Information.txt", TABLE)
        archive.writestr(f"{prefix}pwms/M001_2.00.txt", MATRIX_ONE)
        archive.writestr(f"{prefix}pwms/M002_2.00.txt", b"")
        archive.writestr(f"{prefix}pwms/M003_2.00.txt", MATRIX_THREE)
    return path


def test_prepare_motif_library_from_directory_and_zip_have_identical_identity(
    tmp_path: Path,
) -> None:
    source = _official_source(tmp_path / "source")
    archive = _official_zip(tmp_path / "CISBP-RNA_entire_RBPinfo_PWMs.zip")

    directory_result = prepare_motif_library(
        "human",
        source,
        cache_root=tmp_path / "cache-directory",
    )
    zip_result = prepare_motif_library(
        "Homo_sapiens",
        archive,
        cache_root=tmp_path / "cache-zip",
    )

    assert directory_result["content_sha256"] == zip_result["content_sha256"]
    assert directory_result["metadata_motif_count"] == 3
    assert directory_result["motif_count"] == 2
    assert directory_result["empty_pwm_motif_count"] == 1
    assert zip_result["source"]["kind"] == "zip"
    assert directory_result["source"]["kind"] == "directory"

    prepared_path = Path(str(directory_result["path"]))
    manifest = json.loads((prepared_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["empty_pwm_motif_ids"] == ["M002_2.00"]
    assert manifest["direct_motif_count"] == 1
    assert manifest["inferred_motif_count"] == 1
    library = json.loads(
        (prepared_path / "libraries/Homo_sapiens.json").read_text(encoding="utf-8")
    )
    assert set(library) == {"M001_2_00", "M003_2_00"}
    assert library["M001_2_00"]["evidence"] == ["D", "I"]
    assert len(library["M001_2_00"]["matrix"]) == 2
    meme = (prepared_path / "libraries/Homo_sapiens.meme").read_text(encoding="utf-8")
    assert "MOTIF M001_2_00" in meme
    assert "MOTIF M003_2_00" in meme
    catalog = json.loads((prepared_path / "catalog.json").read_text(encoding="utf-8"))
    assert catalog["release"] == "2.00"
    assert catalog["source_sha256"] == hashlib.sha256(TABLE.encode()).hexdigest()


def test_prepare_motif_library_reuses_verified_cache_and_rebuilds_corruption(
    tmp_path: Path,
) -> None:
    source = _official_source(tmp_path / "source")
    cache_root = tmp_path / "cache"
    first = prepare_motif_library("human", source, cache_root=cache_root)
    second = prepare_motif_library("human", source, cache_root=cache_root)

    assert first["reused"] is False
    assert second["reused"] is True
    assert second["path"] == first["path"]
    assert second["manifest_sha256"] == first["manifest_sha256"]

    destination = Path(str(first["path"]))
    (destination / "catalog.json").write_text("tampered", encoding="utf-8")
    with pytest.raises(ToolError, match="digest changed"):
        prepared_motif_library("human", cache_root=cache_root)

    rebuilt = prepare_motif_library("human", source, cache_root=cache_root)
    assert rebuilt["reused"] is False
    assert prepared_motif_library("human", cache_root=cache_root) == destination


def test_directory_digest_uses_the_same_pwm_bytes_as_matrix_parsing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = _official_source(tmp_path / "source")
    table_bytes = TABLE.encode("utf-8")
    original_one = MATRIX_ONE.encode("utf-8")
    original_three = MATRIX_THREE.encode("utf-8")
    expected = hashlib.sha256()
    expected.update(b"RBP_Information.txt\0")
    expected.update(table_bytes)
    for motif_id, payload in (
        ("M001_2.00", original_one),
        ("M003_2.00", original_three),
    ):
        expected.update(f"\0PWMS\0{motif_id}\0".encode("ascii"))
        expected.update(payload)

    reads: list[str] = []
    original_pwm_bytes = _Source.pwm_bytes

    def mutating_read(self: _Source, motif_id: str) -> bytes:
        reads.append(motif_id)
        payload = original_pwm_bytes(self, motif_id)
        if motif_id == "M001_2.00":
            (source / "pwms/M001_2.00.txt").write_text(
                "Pos\tA\tC\tG\tU\n1\t1\t0\t0\t0\n",
                encoding="utf-8",
            )
        return payload

    monkeypatch.setattr(_Source, "pwm_bytes", mutating_read)
    result = prepare_motif_library(
        "human",
        source,
        cache_root=tmp_path / "cache",
    )
    assert sorted(reads) == ["M001_2.00", "M002_2.00", "M003_2.00"]
    assert result["source"]["artifact_sha256"] == expected.hexdigest()


@pytest.mark.parametrize(
    ("table", "message"),
    [
        (
            "Motif_ID\tRBP_Status\tRBP_Species\tRBP_Name\tMSource_Type\n",
            "no D/I motifs",
        ),
        (
            "Motif_ID\tRBP_Status\tRBP_Species\tRBP_Name\nM001_2.00\tD\tHomo_sapiens\tRBP\n",
            "needs one column",
        ),
        (
            "Motif_ID\tRBP_Status\tRBP_Species\tRBP_Name\tMSource_Type\n"
            "M001_1.00\tD\tHomo_sapiens\tRBP\tPBM\n",
            "Build 2.00",
        ),
    ],
)
def test_prepare_motif_library_rejects_invalid_metadata_without_cache(
    tmp_path: Path,
    table: str,
    message: str,
) -> None:
    source = tmp_path / "source"
    (source / "pwms").mkdir(parents=True)
    (source / "RBP_Information.txt").write_text(table, encoding="utf-8")
    cache_base = tmp_path / "cache"

    with pytest.raises(ToolError, match=message):
        prepare_motif_library("human", source, cache_root=cache_base)

    assert not cache_base.exists()


@pytest.mark.parametrize(
    ("payload", "message"),
    [
        (b"\xff\xfeinvalid", "not valid UTF-8"),
        (b"Pos\tA\tC\tG\n1\t1\t0\t0\n", "header must be"),
        (b"Pos\tA\tC\tG\tU\n1\t0.5\t0.5\t0.5\t0.5\n", "probability distribution"),
        (b"Pos\tA\tC\tG\tU\n", "has no matrix rows"),
    ],
)
def test_prepare_motif_library_rejects_invalid_pwm_without_cache(
    tmp_path: Path,
    payload: bytes,
    message: str,
) -> None:
    source = _official_source(tmp_path / "source")
    (source / "pwms/M001_2.00.txt").write_bytes(payload)
    cache_base = tmp_path / "cache"

    with pytest.raises(ToolError, match=message):
        prepare_motif_library("human", source, cache_root=cache_base)

    assert not cache_base.exists()


def test_prepare_motif_library_rejects_zip_traversal_and_links(tmp_path: Path) -> None:
    traversal = tmp_path / "traversal.zip"
    with zipfile.ZipFile(traversal, "w") as archive:
        archive.writestr("../RBP_Information.txt", TABLE)
    with pytest.raises(ToolError, match="unsafe member"):
        prepare_motif_library("human", traversal, cache_root=tmp_path / "cache")

    linked = tmp_path / "linked.zip"
    with zipfile.ZipFile(linked, "w") as archive:
        archive.writestr("RBP_Information.txt", TABLE)
        info = zipfile.ZipInfo("pwms/M001_2.00.txt")
        info.external_attr = (stat.S_IFLNK | 0o777) << 16
        archive.writestr(info, "pwms/target.txt")
    with pytest.raises(ToolError, match="symbolic link"):
        prepare_motif_library("human", linked, cache_root=tmp_path / "cache")


def test_motif_library_resource_validation_reports_species_and_pointer_damage(
    tmp_path: Path,
) -> None:
    source = _official_source(tmp_path / "source")
    cache_root = tmp_path / "cache"
    prepared = prepare_motif_library("human", source, cache_root=cache_root)
    destination = Path(str(prepared["path"]))

    identity = inspect_motif_library_resource(destination, "human")
    assert identity["species"] == "Homo_sapiens"
    assert identity["content_sha256"] == prepared["content_sha256"]
    with pytest.raises(ToolError, match="not requested species"):
        inspect_motif_library_resource(destination, "mouse")

    pointer = cache_root / "motif-libraries/CISBP-RNA/2.00/Homo_sapiens/current.json"
    payload = json.loads(pointer.read_text(encoding="utf-8"))
    payload["manifest_sha256"] = "0" * 64
    pointer.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ToolError, match="manifest digest differs"):
        prepared_motif_library("human", cache_root=cache_root)

    diagnosis = diagnose_motif_libraries(cache_root)
    assert "human" in diagnosis["invalid_species"]
    assert "mouse" in diagnosis["unprepared_species"]


def test_prepared_and_explicit_library_reject_symlink_directories(tmp_path: Path) -> None:
    source = _official_source(tmp_path / "source")
    link = tmp_path / "source-link"
    link.symlink_to(source, target_is_directory=True)
    with pytest.raises(ToolError, match="must not be a symbolic link"):
        prepare_motif_library("human", link, cache_root=tmp_path / "cache")

    resource = tmp_path / "resource"
    resource.symlink_to(source, target_is_directory=True)
    with pytest.raises(ToolError, match="must not be a symbolic link"):
        inspect_motif_library_resource(resource, "human")
