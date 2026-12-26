#!/usr/bin/env python3
"""Write the installed container package, tool and Conda package inventory."""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from glycornascout.native_tools import (
    native_tool_environment_paths,
    native_tool_manifest,
)
from glycornascout.runtime import discover_runtime, tool_lifecycle_directory

_REFERENCE_SUFFIXES = (
    ".fa",
    ".fasta",
    ".fna",
    ".gtf",
    ".gff",
    ".gff3",
    ".fa.gz",
    ".fasta.gz",
    ".fna.gz",
    ".gtf.gz",
    ".gff.gz",
    ".gff3.gz",
)
_CISBP_TOKENS = (
    "cisbp-rna_entire_rbpin",
    "rbp_information",
    "rbp_information_all_motifs",
    "motif-resources",
    "/pwms/",
)


def _conda_environment(path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    metadata_dir = path / "conda-meta"
    for item in sorted(metadata_dir.glob("*.json")):
        payload = json.loads(item.read_text(encoding="utf-8"))
        records.append(
            {
                "name": payload.get("name"),
                "version": payload.get("version"),
                "build": payload.get("build"),
                "build_number": payload.get("build_number"),
                "channel": payload.get("channel"),
                "subdir": payload.get("subdir"),
                "url": payload.get("url"),
                "fn": payload.get("fn"),
                "md5": payload.get("md5"),
                "sha256": payload.get("sha256"),
                "license": payload.get("license"),
                "license_family": payload.get("license_family"),
            }
        )
    return records


def _os_release() -> dict[str, str]:
    values: dict[str, str] = {}
    for line in Path("/etc/os-release").read_text(encoding="utf-8").splitlines():
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key in {"NAME", "VERSION_ID", "PRETTY_NAME"}:
            values[key] = value.strip('"')
    return values


def _command_version(command: list[str]) -> str | None:
    try:
        completed = subprocess.run(
            command,
            check=False,
            text=True,
            capture_output=True,
            timeout=20,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    text = (completed.stdout or completed.stderr).strip().splitlines()
    return text[0].strip() if text else None


def _python_distributions() -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for distribution in importlib.metadata.distributions():
        metadata = distribution.metadata
        records.append(
            {
                "name": metadata.get("Name"),
                "version": distribution.version,
                "requires_python": metadata.get("Requires-Python"),
                "license": metadata.get("License-Expression") or metadata.get("License"),
                "home_page": metadata.get("Home-page"),
                "project_urls": sorted(metadata.get_all("Project-URL") or []),
                "location": str(distribution.locate_file("")),
            }
        )
    return sorted(
        records,
        key=lambda record: (
            str(record["name"]).casefold(),
            str(record["version"]),
            str(record["location"]),
        ),
    )


def _apt_packages() -> list[dict[str, str]]:
    try:
        completed = subprocess.run(
            [
                "dpkg-query",
                "-W",
                "-f=${binary:Package}\t${Version}\t${Architecture}\t"
                "${source:Package}\t${source:Version}\n",
            ],
            check=False,
            text=True,
            capture_output=True,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        return []
    records: list[dict[str, str]] = []
    for line in completed.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) != 5:
            continue
        name, version, architecture, source, source_version = parts
        records.append(
            {
                "name": name,
                "version": version,
                "architecture": architecture,
                "source": source or name,
                "source_version": source_version or version,
            }
        )
    return sorted(records, key=lambda record: (record["name"], record["architecture"]))


def _files_below(path: Path) -> list[str]:
    if not path.is_dir():
        return []
    return [str(item.relative_to(path)) for item in sorted(path.rglob("*")) if item.is_file()]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--doctor", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--package-version", required=True)
    parser.add_argument("--package-commit", required=True)
    parser.add_argument("--image-revision", required=True)
    args = parser.parse_args()

    runtime = discover_runtime()
    tool_root = (runtime.tool_prefix or runtime.environment_prefix).resolve()
    manifest, manifest_sha = native_tool_manifest()
    bootstrap_receipt = tool_lifecycle_directory(tool_root) / "bootstrap-receipt.json"
    receipt = json.loads(bootstrap_receipt.read_text(encoding="utf-8"))
    doctor_payload = json.loads(args.doctor.read_text(encoding="utf-8"))

    environments = []
    environment_paths = native_tool_environment_paths(tool_root)
    for (name, record), prefix in zip(
        manifest["environments"].items(), environment_paths, strict=True
    ):
        environments.append(
            {
                "name": name,
                "relative_prefix": record["relative_prefix"],
                "prefix": str(prefix.relative_to(tool_root)) if prefix != tool_root else ".",
                "recipe": record["recipe"],
                "conda_packages": _conda_environment(prefix),
            }
        )

    import glycornascout

    package_file = Path(glycornascout.__file__).resolve()
    package_bytes = package_file.read_bytes()
    package_root = package_file.parent
    notices = package_file.parent / "resources" / "THIRD_PARTY_NOTICES.md"
    if not notices.is_file():
        notices = package_file.parent / "THIRD_PARTY_NOTICES.md"
    user_cache = Path(os.environ.get("GLYCORNASCOUT_HOME", Path.home() / ".cache/glycornascout"))
    runtime_cache = runtime.project_root.resolve()
    runtime_cache_files = _files_below(runtime_cache)
    cached_files = [
        str(path.relative_to(user_cache))
        for path in sorted(user_cache.rglob("*"))
        if path.is_file() and not path.resolve().is_relative_to(runtime_cache)
    ]
    package_paths = [
        path.relative_to(package_root).as_posix()
        for path in sorted(package_root.rglob("*"))
        if path.is_file()
    ]
    package_cisbp_assets = [
        item
        for item in package_paths
        if any(token in f"/{item.casefold()}" for token in _CISBP_TOKENS)
    ]
    runtime_manifest_path = package_root / "resources" / "native-runtime" / "manifest.json"
    runtime_manifest = json.loads(runtime_manifest_path.read_text(encoding="utf-8"))
    bundled_reference_like_files = [
        {
            "path": name,
            "sha256": checksum,
            "bytes": (runtime_cache / name).stat().st_size
            if (runtime_cache / name).is_file()
            else None,
        }
        for name, checksum in sorted(runtime_manifest["files"].items())
        if name.casefold().endswith(_REFERENCE_SUFFIXES)
    ]
    external_reference_files = [
        item for item in cached_files if item.casefold().endswith(_REFERENCE_SUFFIXES)
    ]
    data_files = _files_below(Path("/data"))
    work_files = _files_below(Path("/work"))
    conda_names = {
        package["name"].casefold()
        for environment in environments
        for package in environment["conda_packages"]
        if package["name"]
    }

    payload = {
        "schema_version": 1,
        "generated_at": datetime.now(UTC).isoformat(),
        "image_revision": args.image_revision,
        "package": {
            "name": "glycornascout",
            "version": importlib.metadata.version("glycornascout"),
            "expected_version": args.package_version,
            "source_commit": args.package_commit,
            "source_file": str(package_file),
            "source_sha256": hashlib.sha256(package_bytes).hexdigest(),
            "requires_python": importlib.metadata.metadata("glycornascout").get("Requires-Python"),
            "third_party_notices": (
                {
                    "path": str(notices),
                    "sha256": hashlib.sha256(notices.read_bytes()).hexdigest(),
                }
                if notices.is_file()
                else None
            ),
        },
        "environment": {
            "architecture": platform.machine(),
            "python": platform.python_version(),
            "glibc": platform.libc_ver()[1],
            "os_release": _os_release(),
            "micromamba": _command_version(["/usr/local/bin/micromamba", "--version"]),
        },
        "tool_prefix": str(tool_root),
        "native_tool_manifest_sha256": manifest_sha,
        "bootstrap": {
            "receipt": str(bootstrap_receipt),
            "status": receipt.get("status"),
            "completed_at": receipt.get("completed_at"),
            "environments": receipt.get("environments"),
            "environment_recipes": receipt.get("environment_recipes"),
            "commands": receipt.get("commands"),
            "tools": receipt.get("tools"),
        },
        "doctor": doctor_payload,
        "conda_environments": environments,
        "python_distributions": _python_distributions(),
        "system_packages": _apt_packages(),
        "user_cache": {
            "root": str(user_cache),
            "materialized_runtime_root": str(runtime_cache),
            "materialized_runtime_file_count": len(runtime_cache_files),
            "files_outside_materialized_runtime": cached_files,
            "cisbp_or_motif_library_present": any(
                token in f"/{item.casefold()}" for item in cached_files for token in _CISBP_TOKENS
            ),
            "bundled_runtime_reference_like_files": bundled_reference_like_files,
            "external_reference_files_outside_runtime": external_reference_files,
            "reference_database_present": bool(
                external_reference_files or data_files or work_files
            ),
            "data_mount_files": data_files,
            "work_mount_files": work_files,
        },
        "package_cisbp_assets": package_cisbp_assets,
        "package_cisbp_assets_present": bool(package_cisbp_assets),
        "conda_environment_has_cisbp_package": any("cisbp" in name for name in conda_names),
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
