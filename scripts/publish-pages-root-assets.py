#!/usr/bin/env python3
"""Publish immutable reference snapshots to stable root-level Pages URLs."""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ASSET_RELATIVE = Path("assets/reference-snapshots/rpal/ebi-2026-11-07-v1")
SOURCE_ROOT = ROOT / "docs" / ASSET_RELATIVE


def _run(arguments: list[str], *, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        arguments,
        cwd=cwd,
        check=True,
        text=True,
        capture_output=True,
    )


def _source_files() -> list[Path]:
    files = sorted(SOURCE_ROOT.glob("*.json.gz"))
    if len(files) != 7:
        raise RuntimeError(f"expected seven rPAL snapshots, found {len(files)} in {SOURCE_ROOT}")
    unexpected = sorted(
        path.name for path in SOURCE_ROOT.iterdir() if path.is_file() and path not in files
    )
    if unexpected:
        raise RuntimeError(f"unexpected files in immutable snapshot source: {unexpected}")
    return files


def materialize_immutable_assets(source_files: list[Path], checkout: Path) -> list[str]:
    """Copy only absent files and reject any mutation of an existing snapshot."""
    destination = checkout / ASSET_RELATIVE
    destination.mkdir(parents=True, exist_ok=True)
    changed: list[str] = []
    for source in source_files:
        target = destination / source.name
        if target.exists():
            if target.read_bytes() != source.read_bytes():
                raise RuntimeError(f"immutable snapshot differs at {ASSET_RELATIVE / source.name}")
            continue
        shutil.copy2(source, target)
        changed.append(source.name)
    return changed


def main() -> int:
    source_files = _source_files()
    _run(["git", "fetch", "origin", "gh-pages"], cwd=ROOT)
    with tempfile.TemporaryDirectory(prefix="glycornascout-pages-assets-") as temporary:
        checkout = Path(temporary) / "gh-pages"
        _run(
            ["git", "worktree", "add", "--detach", str(checkout), "origin/gh-pages"],
            cwd=ROOT,
        )
        try:
            changed = materialize_immutable_assets(source_files, checkout)
            if not changed:
                print(f"immutable Pages assets already current: {ASSET_RELATIVE}")
                return 0
            _run(
                [
                    "git",
                    "add",
                    "--",
                    str(ASSET_RELATIVE),
                ],
                cwd=checkout,
            )
            _run(
                ["git", "commit", "-m", "docs: publish immutable reference snapshots"],
                cwd=checkout,
            )
            _run(["git", "push", "origin", "HEAD:gh-pages"], cwd=checkout)
            commit = _run(["git", "rev-parse", "--short", "HEAD"], cwd=checkout).stdout.strip()
            print(f"published immutable Pages assets at {commit}: {ASSET_RELATIVE}")
        finally:
            subprocess.run(
                ["git", "worktree", "remove", "--force", str(checkout)],
                cwd=ROOT,
                check=False,
                text=True,
                capture_output=True,
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
