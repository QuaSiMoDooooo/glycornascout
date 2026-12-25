#!/usr/bin/env python3
# Purpose: Stage verified GitHub Release assets, checksum manifest, and release notes
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Prepare an exact, source-bound GitHub Release asset directory."""

from __future__ import annotations

import argparse
import importlib.util
import re
import shutil
import sys
import tempfile
from pathlib import Path
from types import ModuleType
from typing import Any, cast

ROOT = Path(__file__).resolve().parents[1]
CONTRACT_PATH = ROOT / "scripts" / "verify-release-artifacts.py"


def _contracts() -> ModuleType:
    module_name = "glycornascout_github_release_contracts"
    existing = sys.modules.get(module_name)
    if existing is not None:
        return existing
    spec = importlib.util.spec_from_file_location(module_name, CONTRACT_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {CONTRACT_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def render_release_notes(root: Path, *, version: str, source_commit: str, tag: str) -> str:
    """Render release notes from the frozen changelog section."""
    changelog = (root / "CHANGELOG.md").read_text(encoding="utf-8")
    pattern = re.compile(
        rf"^## \[{re.escape(version)}\][^\n]*\n(.*?)(?=^## \[|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    match = pattern.search(changelog)
    if match is None:
        raise ValueError(f"CHANGELOG.md has no [{version}] section")
    changes = match.group(1).strip()
    wheel = f"glycornascout-{version}-py3-none-manylinux_2_39_x86_64.whl"
    return (
        f"# GlycoRNAScout {version}\n\n"
        f"Release tag: `{tag}`  \n"
        f"Source commit: `{source_commit}`\n\n"
        f"{changes}\n\n"
        "## Release assets\n\n"
        f"- `{wheel}`\n"
        f"- `glycornascout-{version}.tar.gz`\n"
        f"- `glycornascout-{version}-SHA256SUMS`\n"
        f"- `glycornascout-{version}-release-receipt.json`\n\n"
        "## Install\n\n"
        "Download the wheel and checksum manifest from this GitHub Release, verify the "
        "files, and install the wheel inside an isolated Python environment:\n\n"
        "```bash\n"
        f"sha256sum -c glycornascout-{version}-SHA256SUMS\n"
        f"python -m pip install ./{wheel}\n"
        "glycornascout bootstrap --execute\n"
        "glycornascout doctor --json\n"
        "```\n\n"
        "GitHub Releases is the official package distribution channel. PyPI, TestPyPI, "
        "and Bioconda are not publication targets for this release.\n"
    )


def prepare_release(
    *,
    root: Path,
    dist: Path,
    receipt: Path,
    tag: str,
    source_commit: str,
    output: Path,
) -> dict[str, object]:
    """Verify and materialize the exact GitHub Release asset directory."""
    contracts = cast(Any, _contracts())
    version = cast(str, contracts.project_version(root))
    contracts.validate_tag(tag, version)
    artifacts = cast(list[Any], contracts.verify_artifact_set(dist, version=version))
    payload = cast(
        dict[str, object], contracts.verify_receipt(receipt, artifacts, source_commit=source_commit)
    )
    if output.exists():
        raise FileExistsError(f"release asset directory already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{output.name}.", dir=output.parent))
    try:
        for artifact in artifacts:
            shutil.copy2(
                dist / cast(str, artifact.filename), staging / cast(str, artifact.filename)
            )
        receipt_name = f"glycornascout-{version}-release-receipt.json"
        shutil.copy2(receipt, staging / receipt_name)
        sums_name = f"glycornascout-{version}-SHA256SUMS"
        (staging / sums_name).write_text(
            "".join(
                f"{cast(str, artifact.sha256)}  {cast(str, artifact.filename)}\n"
                for artifact in artifacts
            ),
            encoding="ascii",
        )
        (staging / "RELEASE_NOTES.md").write_text(
            render_release_notes(
                root,
                version=version,
                source_commit=source_commit,
                tag=tag,
            ),
            encoding="utf-8",
        )
        staging.replace(output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return {
        "version": version,
        "tag": tag,
        "source_commit": payload["source_commit"],
        "assets": sorted(path.name for path in output.iterdir() if path.is_file()),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--dist", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        result = prepare_release(
            root=args.root.resolve(),
            dist=args.dist.resolve(),
            receipt=args.receipt.resolve(),
            tag=args.tag,
            source_commit=args.source_commit,
            output=args.output.resolve(),
        )
    except (OSError, ValueError, RuntimeError) as error:
        print(f"GitHub Release preparation failed: {error}")
        return 1
    print(
        f"prepared GitHub Release {result['tag']} for {result['source_commit']}: "
        + ", ".join(cast(list[str], result["assets"]))
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
