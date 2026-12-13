#!/usr/bin/env python3
# Purpose: Persist receipt-bound release artifacts on the GitHub Pages data branch
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Publish the exact gated 0.1.0 wheel and sdist to durable Pages URLs."""

from __future__ import annotations

import argparse
import importlib.util
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import ModuleType
from typing import Any, cast

ROOT = Path(__file__).resolve().parents[1]
RELEASE_CONTRACT_PATH = ROOT / "scripts" / "verify-release-artifacts.py"
PAGES_DIST_RELATIVE = Path("assets/dist/0.1.0")


class PagesReleaseError(RuntimeError):
    """Report an unsafe or inconsistent durable Pages publication."""


def _run(arguments: list[str], *, cwd: Path) -> str:
    completed = subprocess.run(
        arguments,
        cwd=cwd,
        check=True,
        text=True,
        capture_output=True,
    )
    return completed.stdout


def _release_contracts() -> ModuleType:
    module_name = "glycornascout_release_contracts"
    existing = sys.modules.get(module_name)
    if existing is not None:
        return existing
    spec = importlib.util.spec_from_file_location(module_name, RELEASE_CONTRACT_PATH)
    if spec is None or spec.loader is None:
        raise PagesReleaseError(f"could not load {RELEASE_CONTRACT_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def materialize_release_assets(
    *,
    dist: Path,
    receipt: Path,
    checkout: Path,
    source_commit: str,
) -> bool:
    """Verify the receipt and atomically publish fixed and immutable candidate assets."""
    contracts = _release_contracts()
    artifacts = cast(
        list[Any],
        cast(Any, contracts).verify_artifact_set(dist),
    )
    cast(Any, contracts).verify_receipt(
        receipt,
        artifacts,
        source_commit=source_commit,
    )
    cast(Any, contracts).stage_pages_artifacts(
        dist,
        checkout,
        artifacts,
        receipt=receipt,
        source_commit=source_commit,
    )
    destination = checkout / PAGES_DIST_RELATIVE
    immutable = cast(Any, contracts).pages_candidate_directory(source_commit)
    immutable_destination = checkout / immutable
    expected_names = {cast(str, item.filename) for item in artifacts}
    expected_names.add("release-receipt.json")
    for label, directory in (("fixed", destination), ("immutable", immutable_destination)):
        actual_names = {
            path.name for path in directory.iterdir() if path.is_file() and not path.is_symlink()
        }
        if actual_names != expected_names:
            raise PagesReleaseError(
                f"{label} public release directory must contain exactly "
                f"{sorted(expected_names)}, found {sorted(actual_names)}"
            )
    status = _run(
        ["git", "status", "--porcelain=v1", "--", str(PAGES_DIST_RELATIVE)],
        cwd=checkout,
    )
    return bool(status.strip())


def _publish(
    *,
    dist: Path,
    receipt: Path,
    source_commit: str,
    branch: str,
    remote: str,
) -> str:
    _run(["git", "fetch", remote, branch], cwd=ROOT)
    with tempfile.TemporaryDirectory(prefix="glycornascout-release-pages-") as temporary:
        checkout = Path(temporary) / "gh-pages"
        _run(
            [
                "git",
                "worktree",
                "add",
                "--detach",
                str(checkout),
                f"{remote}/{branch}",
            ],
            cwd=ROOT,
        )
        try:
            changed = materialize_release_assets(
                dist=dist,
                receipt=receipt,
                checkout=checkout,
                source_commit=source_commit,
            )
            if changed:
                _run(
                    ["git", "add", "--", str(PAGES_DIST_RELATIVE)],
                    cwd=checkout,
                )
                _run(
                    [
                        "git",
                        "commit",
                        "-m",
                        f"release: publish gated 0.1.0 artifacts for {source_commit[:12]}",
                    ],
                    cwd=checkout,
                )
                _run(
                    ["git", "push", remote, f"HEAD:{branch}"],
                    cwd=checkout,
                )
            return _run(["git", "rev-parse", "HEAD"], cwd=checkout).strip()
        finally:
            subprocess.run(
                ["git", "worktree", "remove", "--force", str(checkout)],
                cwd=ROOT,
                check=False,
                text=True,
                capture_output=True,
            )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--branch", default="gh-pages")
    parser.add_argument("--remote", default="origin")
    parser.add_argument(
        "--commit-file",
        type=Path,
        help="Write the exact published Pages commit for the deployment exporter.",
    )
    args = parser.parse_args(argv)
    try:
        commit = _publish(
            dist=args.dist.resolve(),
            receipt=args.receipt.resolve(),
            source_commit=args.source_commit,
            branch=args.branch,
            remote=args.remote,
        )
        if args.commit_file is not None:
            commit_file = args.commit_file.resolve()
            commit_file.parent.mkdir(parents=True, exist_ok=True)
            commit_file.write_text(f"{commit}\n", encoding="utf-8")
        print(f"published receipt-bound 0.1.0 assets on Pages commit {commit}")
    except (
        OSError,
        PagesReleaseError,
        shutil.Error,
        subprocess.CalledProcessError,
    ) as error:
        print(f"Pages release publication failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
