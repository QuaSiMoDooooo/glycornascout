#!/usr/bin/env python3
"""Compare an installed distribution with the official release wheel."""

from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.metadata
import json
import sys
from pathlib import Path
from zipfile import BadZipFile, ZipFile

_FORBIDDEN_ASSET_TOKENS = (
    "rbp_information",
    "rbp_information_all_motifs",
    "cisbp-rna_entire_rbpin",
    "motif-resources",
    "/pwms/",
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _metadata_fields(payload: bytes) -> dict[str, str]:
    fields: dict[str, str] = {}
    for line in payload.decode("utf-8").splitlines():
        if line.startswith(("Name:", "Version:", "Requires-Python:")):
            key, value = line.split(":", 1)
            fields[key] = value.strip()
    return fields


def _is_forbidden_asset(name: str) -> bool:
    normalized = "/" + name.replace("\\", "/").casefold().lstrip("/")
    return any(token in normalized for token in _FORBIDDEN_ASSET_TOKENS)


def _unexpected_package_files(package: Path, expected: set[str]) -> list[str]:
    unexpected: list[str] = []
    for path in sorted(package.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in {".pyc", ".pyo"}:
            continue
        relative = path.relative_to(package.parent).as_posix()
        if relative not in expected:
            unexpected.append(relative)
    return unexpected


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--expected-version")
    parser.add_argument("--expected-sha256")
    args = parser.parse_args()

    module = importlib.import_module("glycornascout")
    package = Path(module.__file__).resolve().parent
    site_packages = package.parent
    installed_version = importlib.metadata.version("glycornascout")
    actual_wheel_sha256 = _sha256_file(args.wheel)
    if args.expected_sha256 and actual_wheel_sha256 != args.expected_sha256:
        raise SystemExit(
            f"official wheel SHA-256 mismatch: {actual_wheel_sha256} != {args.expected_sha256}"
        )
    if args.expected_version and installed_version != args.expected_version:
        raise SystemExit(
            f"installed version {installed_version!r} differs from {args.expected_version!r}"
        )

    mismatches: list[dict[str, str]] = []
    checked: list[dict[str, object]] = []
    archive_metadata: dict[str, str] = {}
    expected_package_members: set[str] = set()
    unexpected_archive_members: list[str] = []
    forbidden_assets: list[str] = []
    try:
        with ZipFile(args.wheel) as archive:
            names = [
                name
                for name in archive.namelist()
                if not name.endswith("/") and not name.endswith(".dist-info/RECORD")
            ]
            for name in names:
                if _is_forbidden_asset(name):
                    forbidden_assets.append(name)
                if name.startswith("glycornascout/"):
                    expected_package_members.add(name)
                elif ".dist-info/" not in name:
                    unexpected_archive_members.append(name)
                    continue
                installed = site_packages / name
                if name.endswith(".dist-info/METADATA"):
                    payload = archive.read(name)
                    archive_metadata = _metadata_fields(payload)
                else:
                    payload = archive.read(name)
                if not installed.is_file():
                    mismatches.append({"member": name, "reason": "missing"})
                    continue
                installed_payload = installed.read_bytes()
                if installed_payload != payload:
                    mismatches.append(
                        {
                            "member": name,
                            "reason": "content differs",
                            "wheel_sha256": _sha256_bytes(payload),
                            "installed_sha256": _sha256_bytes(installed_payload),
                        }
                    )
                    continue
                checked.append(
                    {
                        "member": name,
                        "bytes": len(payload),
                        "sha256": _sha256_bytes(payload),
                    }
                )
    except (OSError, BadZipFile, UnicodeError) as error:
        raise SystemExit(f"cannot verify wheel {args.wheel}: {error}") from None

    unexpected_package_members = _unexpected_package_files(package, expected_package_members)
    installed_forbidden_assets = [
        str(path.relative_to(site_packages))
        for path in sorted(package.rglob("*"))
        if path.is_file()
        and (
            _is_forbidden_asset(path.relative_to(site_packages).as_posix())
            or any(
                token in f"/{path.relative_to(package).as_posix().casefold()}"
                for token in _FORBIDDEN_ASSET_TOKENS
            )
        )
    ]
    all_forbidden_assets = sorted(set(forbidden_assets + installed_forbidden_assets))
    installed_metadata = {
        "Name": importlib.metadata.metadata("glycornascout").get("Name"),
        "Version": installed_version,
        "Requires-Python": importlib.metadata.metadata("glycornascout").get("Requires-Python"),
    }
    metadata_matches = all(
        archive_metadata.get(field) == value for field, value in installed_metadata.items()
    )

    payload = {
        "wheel": args.wheel.name,
        "wheel_sha256": actual_wheel_sha256,
        "installed_version": installed_version,
        "package_directory": str(package),
        "files_checked": len(checked),
        "mismatches": mismatches,
        "unexpected_archive_members": sorted(unexpected_archive_members),
        "unexpected_package_members": unexpected_package_members,
        "forbidden_assets": all_forbidden_assets,
        "archive_metadata": archive_metadata,
        "installed_metadata": installed_metadata,
        "metadata_matches": metadata_matches,
        "package_manifest_sha256": _sha256_bytes(
            json.dumps(checked, sort_keys=True, separators=(",", ":")).encode("utf-8")
        ),
    }
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    failed = bool(
        mismatches
        or unexpected_archive_members
        or unexpected_package_members
        or all_forbidden_assets
        or not metadata_matches
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
