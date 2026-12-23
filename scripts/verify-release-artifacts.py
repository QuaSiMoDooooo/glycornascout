#!/usr/bin/env python3
# Purpose: Verify the package release contract and bind a receipt to exact artifacts
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Verify package-version release metadata, artifacts and receipt hashes."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import tarfile
import tempfile
import tomllib
import zipfile
from dataclasses import dataclass
from email.parser import Parser
from pathlib import Path

PACKAGE_NAME = "glycornascout"
PYTHON_REQUIRES = ">=3.11,<3.14"
WHEEL_TAG = "py3-none-manylinux_2_39_x86_64"
SOURCE_COMMIT = re.compile(r"^[0-9a-f]{40}$")
VERSION = re.compile(r"^[0-9]+\.[0-9]+\.[0-9]+(?:[.-][0-9A-Za-z]+)*$")
WHEEL_ARTIFACT = re.compile(rf"^{PACKAGE_NAME}-(?P<version>.+)-{re.escape(WHEEL_TAG)}\.whl$")
SDIST_ARTIFACT = re.compile(rf"^{PACKAGE_NAME}-(?P<version>.+)\.tar\.gz$")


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


def _canonical_python_requirement(value: str | None) -> tuple[str, ...] | None:
    if value is None:
        return None
    return tuple(sorted("".join(item.split()) for item in value.split(",")))


def project_version(root: Path) -> str:
    """Read the single package version and verified Python range."""
    path = root / "pyproject.toml"
    payload = tomllib.loads(path.read_text(encoding="utf-8"))
    project = payload.get("project")
    if not isinstance(project, dict):
        raise ReleaseContractError(f"{path} has no [project] table")
    name = project.get("name")
    if name != PACKAGE_NAME:
        raise ReleaseContractError(
            f"package name must be {PACKAGE_NAME!r}, found {name!r} in {path}"
        )
    version = project.get("version")
    if not isinstance(version, str) or VERSION.fullmatch(version) is None:
        raise ReleaseContractError(
            f"package version must be a static release version, found {version!r} in {path}"
        )
    python_requires = project.get("requires-python")
    if not isinstance(python_requires, str) or (
        _canonical_python_requirement(python_requires)
        != _canonical_python_requirement(PYTHON_REQUIRES)
    ):
        raise ReleaseContractError(
            f"package requires-python must be {PYTHON_REQUIRES!r}, "
            f"found {python_requires!r} in {path}"
        )
    return version


def validate_tag(tag: str, version: str) -> None:
    """Require the exact stable tag matching package metadata."""
    expected = f"v{version}"
    if tag != expected:
        raise ReleaseContractError(f"release tag must be {expected!r}, found {tag!r}")


def _metadata(payload: bytes, *, label: str, expected_version: str) -> tuple[str, str]:
    metadata = Parser().parsestr(payload.decode("utf-8"))
    name = metadata.get("Name")
    version = metadata.get("Version")
    python_requires = metadata.get("Requires-Python")
    if name != PACKAGE_NAME or version != expected_version:
        raise ReleaseContractError(
            f"{label} metadata must be {PACKAGE_NAME} {expected_version}, "
            f"found {name!r} {version!r}"
        )
    if _canonical_python_requirement(python_requires) != _canonical_python_requirement(
        PYTHON_REQUIRES
    ):
        raise ReleaseContractError(
            f"{label} Requires-Python must be {PYTHON_REQUIRES!r}, found {python_requires!r}"
        )
    return name, version


def _inspect_wheel(path: Path, *, expected_version: str) -> None:
    expected_metadata = f"{PACKAGE_NAME}-{expected_version}.dist-info/METADATA"
    with zipfile.ZipFile(path) as archive:
        matches = [name for name in archive.namelist() if name == expected_metadata]
        if len(matches) != 1:
            raise ReleaseContractError(
                f"{path.name} must contain exactly one {expected_metadata}, found {len(matches)}"
            )
        _metadata(
            archive.read(expected_metadata),
            label=path.name,
            expected_version=expected_version,
        )


def _inspect_sdist(path: Path, *, expected_version: str) -> None:
    expected_metadata = f"{PACKAGE_NAME}-{expected_version}/PKG-INFO"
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
        _metadata(
            stream.read(),
            label=path.name,
            expected_version=expected_version,
        )


def _inferred_version(dist: Path) -> str:
    versions: set[str] = set()
    for path in sorted(dist.iterdir()):
        match = WHEEL_ARTIFACT.fullmatch(path.name)
        if match is None:
            match = SDIST_ARTIFACT.fullmatch(path.name)
        if match is not None:
            versions.add(match.group("version"))
    if len(versions) != 1:
        raise ReleaseContractError(
            f"could not infer one package version from artifact names in {dist}"
        )
    return next(iter(versions))


def verify_artifact_set(dist: Path, *, version: str | None = None) -> list[ArtifactRecord]:
    """Verify exact artifact names, metadata and payload hashes."""
    if not dist.is_dir():
        raise ReleaseContractError(f"distribution directory does not exist: {dist}")
    if version is None:
        if (dist.parent / "pyproject.toml").is_file():
            version = project_version(dist.parent)
        else:
            version = _inferred_version(dist)
    elif VERSION.fullmatch(version) is None:
        raise ReleaseContractError(f"invalid release version: {version!r}")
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
    _inspect_wheel(wheel, expected_version=version)
    _inspect_sdist(sdist, expected_version=version)
    return [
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


def _artifact_set_version(artifacts: list[ArtifactRecord]) -> str:
    versions: set[str] = set()
    kinds: set[str] = set()
    for artifact in artifacts:
        pattern = WHEEL_ARTIFACT if artifact.kind == "wheel" else SDIST_ARTIFACT
        match = pattern.fullmatch(artifact.filename)
        if match is None:
            raise ReleaseContractError(
                f"artifact filename does not match its kind: {artifact.filename!r}"
            )
        versions.add(match.group("version"))
        kinds.add(artifact.kind)
    if kinds != {"wheel", "sdist"} or len(versions) != 1:
        raise ReleaseContractError(
            "release receipt requires one wheel and one sdist with the same version"
        )
    version = next(iter(versions))
    if VERSION.fullmatch(version) is None:
        raise ReleaseContractError(f"invalid release version in artifact names: {version!r}")
    return version


def _receipt_payload(
    artifacts: list[ArtifactRecord],
    *,
    version: str,
    source_commit: str,
) -> dict[str, object]:
    if SOURCE_COMMIT.fullmatch(source_commit) is None:
        raise ReleaseContractError(
            f"source commit must be a lowercase 40-character SHA, found {source_commit!r}"
        )
    return {
        "schema_version": 1,
        "package": PACKAGE_NAME,
        "version": version,
        "python_requires": PYTHON_REQUIRES,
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
    version = _artifact_set_version(artifacts)
    payload = _receipt_payload(artifacts, version=version, source_commit=source_commit)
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
    version = _artifact_set_version(artifacts)
    expected = _receipt_payload(artifacts, version=version, source_commit=recorded_commit)
    if payload != expected:
        raise ReleaseContractError(
            f"release receipt does not match the current artifact bytes: {path}"
        )
    if source_commit is not None and recorded_commit != source_commit:
        raise ReleaseContractError(
            f"release receipt source commit is {recorded_commit}, expected {source_commit}"
        )
    return payload


def verify(
    *,
    root: Path,
    tag: str | None = None,
    dist: Path | None = None,
    receipt: Path | None = None,
    write_receipt_path: Path | None = None,
    source_commit: str | None = None,
) -> dict[str, object] | None:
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
    parser.add_argument("--tag", help="Exact Git tag matching the package version")
    parser.add_argument("--dist", type=Path, help="Directory containing one wheel and one sdist")
    parser.add_argument("--receipt", type=Path, help="Receipt produced after the shared wheel gate")
    parser.add_argument("--write-receipt", type=Path, help="Write a receipt for the verified bytes")
    parser.add_argument("--source-commit", help="40-character source commit bound into the receipt")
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
        )
    except (OSError, ReleaseContractError, tarfile.TarError, zipfile.BadZipFile) as error:
        print(f"release artifact contract failed: {error}")
        return 1
    if result is None:
        version = project_version(args.root.resolve())
        print(f"verified release tag {args.tag} for {PACKAGE_NAME} {version}")
        return 0
    print(
        f"verified {PACKAGE_NAME} {result['version']} artifacts: "
        + ", ".join(f"{item['filename']}={item['sha256']}" for item in result["artifacts"])
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
