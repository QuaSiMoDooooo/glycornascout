#!/usr/bin/env python3
# Purpose: Verify the fixed 0.1.0 release contract and bind a receipt to exact artifacts
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Verify fixed-version release metadata, artifacts and receipt hashes."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import tarfile
import tempfile
import tomllib
import zipfile
from dataclasses import dataclass
from email.parser import Parser
from pathlib import Path
from typing import Any

PACKAGE_NAME = "glycornascout"
EXPECTED_VERSION = "0.1.0"
WHEEL_TAG = "py3-none-manylinux_2_39_x86_64"
PAGES_DIST_DIRECTORY = Path("assets/dist") / EXPECTED_VERSION
SOURCE_COMMIT = re.compile(r"^[0-9a-f]{40}$")


class ReleaseContractError(RuntimeError):
    """Report a release contract violation with an actionable message."""


@dataclass(frozen=True)
class ArtifactRecord:
    """One verified distribution artifact."""

    filename: str
    kind: str
    bytes: int
    sha256: str

    def as_dict(self) -> dict[str, object]:
        return {
            "filename": self.filename,
            "kind": self.kind,
            "bytes": self.bytes,
            "sha256": self.sha256,
        }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def project_version(root: Path) -> str:
    """Read the static package version and reject any value other than 0.1.0."""
    path = root / "pyproject.toml"
    payload = tomllib.loads(path.read_text(encoding="utf-8"))
    project = payload.get("project")
    if not isinstance(project, dict):
        raise ReleaseContractError(f"{path} has no [project] table")
    version = project.get("version")
    if version != EXPECTED_VERSION:
        raise ReleaseContractError(
            f"package version must be {EXPECTED_VERSION!r}, found {version!r} in {path}"
        )
    return EXPECTED_VERSION


def validate_tag(tag: str, version: str) -> None:
    """Require the exact stable tag matching package metadata."""
    expected = f"v{version}"
    if tag != expected:
        raise ReleaseContractError(f"release tag must be {expected!r}, found {tag!r}")


def _metadata(payload: bytes, *, label: str) -> tuple[str, str]:
    metadata = Parser().parsestr(payload.decode("utf-8"))
    name = metadata.get("Name")
    version = metadata.get("Version")
    if name != PACKAGE_NAME or version != EXPECTED_VERSION:
        raise ReleaseContractError(
            f"{label} metadata must be {PACKAGE_NAME} {EXPECTED_VERSION}, "
            f"found {name!r} {version!r}"
        )
    return name, version


def _inspect_wheel(path: Path) -> None:
    expected_metadata = f"{PACKAGE_NAME}-{EXPECTED_VERSION}.dist-info/METADATA"
    with zipfile.ZipFile(path) as archive:
        matches = [name for name in archive.namelist() if name == expected_metadata]
        if len(matches) != 1:
            raise ReleaseContractError(
                f"{path.name} must contain exactly one {expected_metadata}, found {len(matches)}"
            )
        _metadata(archive.read(expected_metadata), label=path.name)


def _inspect_sdist(path: Path) -> None:
    expected_metadata = f"{PACKAGE_NAME}-{EXPECTED_VERSION}/PKG-INFO"
    with tarfile.open(path, mode="r:gz") as archive:
        matches = [
            member
            for member in archive.getmembers()
            if member.isfile() and member.name == expected_metadata
        ]
        if len(matches) != 1:
            raise ReleaseContractError(
                f"{path.name} must contain exactly one {expected_metadata}, found {len(matches)}"
            )
        stream = archive.extractfile(matches[0])
        if stream is None:
            raise ReleaseContractError(f"could not read {expected_metadata} from {path.name}")
        _metadata(stream.read(), label=path.name)


def verify_artifact_set(dist: Path, *, version: str = EXPECTED_VERSION) -> list[ArtifactRecord]:
    """Verify exact artifact names, metadata and payload hashes."""
    if not dist.is_dir():
        raise ReleaseContractError(f"distribution directory does not exist: {dist}")
    files = sorted(path for path in dist.iterdir() if path.is_file())
    unexpected = sorted(path.name for path in dist.iterdir() if not path.is_file())
    if unexpected:
        raise ReleaseContractError(
            f"distribution directory contains non-file entries: {unexpected}"
        )
    expected_wheel = f"{PACKAGE_NAME}-{version}-{WHEEL_TAG}.whl"
    expected_sdist = f"{PACKAGE_NAME}-{version}.tar.gz"
    expected_names = {expected_wheel, expected_sdist}
    actual_names = {path.name for path in files}
    if actual_names != expected_names:
        raise ReleaseContractError(
            f"distribution set must be exactly {sorted(expected_names)}, "
            f"found {sorted(actual_names)}"
        )

    wheel = dist / expected_wheel
    sdist = dist / expected_sdist
    _inspect_wheel(wheel)
    _inspect_sdist(sdist)
    records = [
        ArtifactRecord(
            filename=wheel.name,
            kind="wheel",
            bytes=wheel.stat().st_size,
            sha256=_sha256(wheel),
        ),
        ArtifactRecord(
            filename=sdist.name,
            kind="sdist",
            bytes=sdist.stat().st_size,
            sha256=_sha256(sdist),
        ),
    ]
    return records


def _receipt_payload(
    artifacts: list[ArtifactRecord],
    *,
    source_commit: str,
) -> dict[str, object]:
    if SOURCE_COMMIT.fullmatch(source_commit) is None:
        raise ReleaseContractError(
            f"source commit must be a lowercase 40-character SHA, found {source_commit!r}"
        )
    return {
        "schema_version": 1,
        "package": PACKAGE_NAME,
        "version": EXPECTED_VERSION,
        "source_commit": source_commit,
        "artifacts": [artifact.as_dict() for artifact in artifacts],
    }


def _write_json(path: Path, payload: object) -> None:
    encoded = json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(encoded)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def write_receipt(
    path: Path,
    artifacts: list[ArtifactRecord],
    *,
    source_commit: str,
) -> dict[str, object]:
    """Write the deterministic receipt that authorizes the exact artifact bytes."""
    payload = _receipt_payload(artifacts, source_commit=source_commit)
    _write_json(path, payload)
    return payload


def verify_receipt(
    path: Path,
    artifacts: list[ArtifactRecord],
    *,
    source_commit: str | None = None,
) -> dict[str, object]:
    """Require the receipt to equal the recomputed artifact binding."""
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ReleaseContractError(f"release receipt must be an object: {path}")
    recorded_commit = payload.get("source_commit")
    if not isinstance(recorded_commit, str):
        raise ReleaseContractError(f"release receipt has no source commit: {path}")
    expected = _receipt_payload(artifacts, source_commit=recorded_commit)
    if payload != expected:
        raise ReleaseContractError(
            f"release receipt does not match the current artifact bytes: {path}"
        )
    if source_commit is not None and recorded_commit != source_commit:
        raise ReleaseContractError(
            f"release receipt source commit is {recorded_commit}, expected {source_commit}"
        )
    return payload


def pages_candidate_directory(source_commit: str) -> Path:
    """Return the immutable Pages directory for one source commit."""
    if SOURCE_COMMIT.fullmatch(source_commit) is None:
        raise ReleaseContractError(
            f"source commit must be a lowercase 40-character SHA, found {source_commit!r}"
        )
    return PAGES_DIST_DIRECTORY / source_commit


def _copy_verified_artifacts(
    dist: Path,
    destination: Path,
    artifacts: list[ArtifactRecord],
    *,
    receipt: Path | None,
) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    for artifact in artifacts:
        source = dist / artifact.filename
        if source.stat().st_size != artifact.bytes:
            raise ReleaseContractError(
                f"verified artifact size changed before Pages staging: {source}"
            )
        if _sha256(source) != artifact.sha256:
            raise ReleaseContractError(
                f"verified artifact SHA-256 changed before Pages staging: {source}"
            )
        shutil.copy2(source, destination / artifact.filename)
    if receipt is not None:
        shutil.copy2(receipt, destination / "release-receipt.json")


def _assert_immutable_artifact_set(
    directory: Path,
    dist: Path,
    artifacts: list[ArtifactRecord],
    *,
    receipt: Path | None,
) -> None:
    """Require an existing commit-scoped directory to retain exactly its first bytes."""
    expected = {artifact.filename for artifact in artifacts}
    if receipt is not None:
        expected.add("release-receipt.json")
    actual = {path.name for path in directory.iterdir() if path.is_file() and not path.is_symlink()}
    if actual != expected:
        raise ReleaseContractError(
            f"immutable Pages artifact set differs at {directory}: "
            f"expected={sorted(expected)}, actual={sorted(actual)}"
        )
    for artifact in artifacts:
        target = directory / artifact.filename
        if target.stat().st_size != artifact.bytes or _sha256(target) != artifact.sha256:
            raise ReleaseContractError(
                f"same source commit would replace immutable Pages artifact {target.name}"
            )
    if receipt is not None:
        target = directory / "release-receipt.json"
        if target.read_bytes() != receipt.read_bytes():
            raise ReleaseContractError(
                "same source commit would replace the immutable Pages release receipt"
            )


def stage_pages_artifacts(
    dist: Path,
    site: Path,
    artifacts: list[ArtifactRecord],
    *,
    receipt: Path | None = None,
    source_commit: str,
) -> tuple[Path, Path]:
    """Atomically stage fixed-version and immutable commit-scoped Pages assets."""
    immutable = pages_candidate_directory(source_commit)
    site = site.resolve()
    if not site.is_dir():
        raise ReleaseContractError(f"Pages artifact directory does not exist: {site}")
    destination = site / PAGES_DIST_DIRECTORY
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_symlink() or (destination.exists() and not destination.is_dir()):
        raise ReleaseContractError(
            f"Pages distribution path is not a regular directory: {destination}"
        )

    if destination.exists():
        for existing in destination.rglob("*"):
            if existing.is_symlink() or not (existing.is_file() or existing.is_dir()):
                raise ReleaseContractError(
                    f"Pages distribution contains an unsafe entry: {existing}"
                )

    backup = destination.parent / f".{destination.name}.previous"
    if backup.exists() or backup.is_symlink():
        raise ReleaseContractError(f"stale Pages staging backup exists: {backup}")

    staging = Path(
        tempfile.mkdtemp(
            prefix=f".{destination.name}.",
            dir=destination.parent,
        )
    )
    moved_existing = False
    try:
        if destination.exists():
            shutil.copytree(destination, staging, dirs_exist_ok=True)
        for entry in list(staging.iterdir()):
            if entry.name == immutable.name and entry.is_dir() and not entry.is_symlink():
                continue
            if entry.is_file() or entry.is_symlink():
                entry.unlink()
            elif SOURCE_COMMIT.fullmatch(entry.name) is None:
                shutil.rmtree(entry)

        immutable_staging = staging / immutable.name
        if immutable_staging.exists():
            _assert_immutable_artifact_set(
                immutable_staging,
                dist,
                artifacts,
                receipt=receipt,
            )
        else:
            _copy_verified_artifacts(
                dist,
                immutable_staging,
                artifacts,
                receipt=receipt,
            )
        _copy_verified_artifacts(
            dist,
            staging,
            artifacts,
            receipt=receipt,
        )

        if destination.exists():
            destination.replace(backup)
            moved_existing = True
        staging.replace(destination)
        if moved_existing:
            shutil.rmtree(backup)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        if moved_existing and backup.exists() and not destination.exists():
            backup.replace(destination)
        raise
    return destination, site / immutable


def verify(
    *,
    root: Path,
    tag: str | None = None,
    dist: Path | None = None,
    receipt: Path | None = None,
    write_receipt_path: Path | None = None,
    source_commit: str | None = None,
    stage_pages_dir: Path | None = None,
) -> dict[str, Any] | None:
    """Validate the selected release contract surfaces."""
    version = project_version(root)
    if tag is not None:
        validate_tag(tag, version)
    if dist is None:
        if receipt is not None or write_receipt_path is not None:
            raise ReleaseContractError("--dist is required with a release receipt")
        if tag is None:
            raise ReleaseContractError("provide --tag, --dist, or both")
        return None

    artifacts = verify_artifact_set(dist, version=version)
    if receipt is not None:
        verify_receipt(receipt, artifacts, source_commit=source_commit)
        if stage_pages_dir is not None:
            if source_commit is None:
                raise ReleaseContractError("--source-commit is required with --stage-pages-dir")
            stage_pages_artifacts(
                dist,
                stage_pages_dir,
                artifacts,
                receipt=receipt,
                source_commit=source_commit,
            )
    elif stage_pages_dir is not None:
        raise ReleaseContractError("--receipt is required with --stage-pages-dir")
    if write_receipt_path is not None:
        if source_commit is None:
            raise ReleaseContractError("--source-commit is required with --write-receipt")
        write_receipt(write_receipt_path, artifacts, source_commit=source_commit)
    return {
        "version": version,
        "artifacts": [artifact.as_dict() for artifact in artifacts],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--tag", help="Exact Git tag, for example v0.1.0")
    parser.add_argument("--dist", type=Path, help="Directory containing one wheel and one sdist")
    parser.add_argument("--receipt", type=Path, help="Receipt produced after the shared wheel gate")
    parser.add_argument("--write-receipt", type=Path, help="Write a receipt for the verified bytes")
    parser.add_argument("--source-commit", help="40-character source commit bound into the receipt")
    parser.add_argument(
        "--stage-pages-dir",
        type=Path,
        help="Copy the receipt-bound wheel and sdist into an exported Pages site",
    )
    args = parser.parse_args(argv)
    try:
        result = verify(
            root=args.root.resolve(),
            tag=args.tag,
            dist=args.dist.resolve() if args.dist is not None else None,
            receipt=args.receipt.resolve() if args.receipt is not None else None,
            write_receipt_path=(
                args.write_receipt.resolve() if args.write_receipt is not None else None
            ),
            source_commit=args.source_commit,
            stage_pages_dir=(
                args.stage_pages_dir.resolve() if args.stage_pages_dir is not None else None
            ),
        )
    except (
        OSError,
        ReleaseContractError,
        shutil.Error,
        tarfile.TarError,
        zipfile.BadZipFile,
    ) as error:
        print(f"release artifact contract failed: {error}")
        return 1
    if result is None:
        print(f"verified release tag {args.tag} for {PACKAGE_NAME} {EXPECTED_VERSION}")
        return 0
    print(
        f"verified {PACKAGE_NAME} {result['version']} artifacts: "
        + ", ".join(f"{item['filename']}={item['sha256']}" for item in result["artifacts"])
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
