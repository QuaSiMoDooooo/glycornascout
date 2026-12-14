#!/usr/bin/env python3
# Purpose: Assemble, verify and publish one internally consistent GitHub Pages commit
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-15
"""Build one complete Pages candidate and publish it with one non-force push."""

from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import ModuleType
from typing import Any, cast

ROOT = Path(__file__).resolve().parents[1]
VERSION = "0.1.0"
BRANCH = "gh-pages"
REQUIRED_SITE_FILES = (
    "index.html",
    "versions.json",
    "dev/index.html",
    "dev/zh/index.html",
    f"{VERSION}/index.html",
    f"{VERSION}/zh/index.html",
    "latest/index.html",
    "latest/zh/index.html",
)


class PagesTransactionError(RuntimeError):
    """Report a Pages candidate that cannot be published atomically."""


def _run(arguments: list[str], *, cwd: Path) -> str:
    try:
        completed = subprocess.run(
            arguments,
            cwd=cwd,
            check=True,
            text=True,
            capture_output=True,
        )
    except subprocess.CalledProcessError as error:
        stderr = (error.stderr or "").strip()
        detail = f": {stderr}" if stderr else ""
        command = " ".join(arguments)
        raise PagesTransactionError(
            f"command failed with exit code {error.returncode}: {command}{detail}"
        ) from error
    return completed.stdout.strip()


def _module(name: str, relative: str) -> ModuleType:
    path = ROOT / relative
    module_name = f"glycornascout_pages_transaction_{name}"
    existing = sys.modules.get(module_name)
    if existing is not None:
        return existing
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise PagesTransactionError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def _release_contracts() -> ModuleType:
    return _module("release_contracts", "scripts/verify-release-artifacts.py")


def _root_assets() -> ModuleType:
    return _module("root_assets", "scripts/publish-pages-root-assets.py")


def _release_assets() -> ModuleType:
    return _module("release_assets", "scripts/publish-release-pages-assets.py")


def _link_rewrite() -> ModuleType:
    return _module("link_rewrite", "scripts/rewrite-pages-candidate-links.py")


def _verify_fixed_release(checkout: Path) -> str:
    """Verify the receipt-bound fixed release and its immutable copy."""
    contracts = cast(Any, _release_contracts())
    fixed = checkout / "assets" / "dist" / VERSION
    receipt = fixed / "release-receipt.json"
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise PagesTransactionError("fixed release receipt must be a JSON object")
    source_commit = payload.get("source_commit")
    if not isinstance(source_commit, str):
        raise PagesTransactionError("fixed release receipt has no source commit")
    with tempfile.TemporaryDirectory(prefix="glycornascout-fixed-release-") as temporary:
        dist = Path(temporary)
        for path in fixed.iterdir():
            if path.is_file() and path.name != "release-receipt.json":
                shutil.copy2(path, dist / path.name)
        artifacts = contracts.verify_artifact_set(dist)
        contracts.verify_receipt(
            receipt,
            artifacts,
            source_commit=source_commit,
        )
    immutable = checkout / contracts.pages_candidate_directory(source_commit)
    expected_names = {artifact.filename for artifact in artifacts} | {"release-receipt.json"}
    actual_names = {
        path.name for path in immutable.iterdir() if path.is_file() and not path.is_symlink()
    }
    if actual_names != expected_names:
        raise PagesTransactionError(
            "immutable release directory does not match the fixed receipt: "
            f"expected={sorted(expected_names)}, actual={sorted(actual_names)}"
        )
    for name, source in (
        *(("release-receipt.json", receipt),),
        *((artifact.filename, fixed / artifact.filename) for artifact in artifacts),
    ):
        target = immutable / name
        if target.read_bytes() != source.read_bytes():
            raise PagesTransactionError(f"immutable release bytes differ: {name}")
    return source_commit


def _mike_executable() -> str:
    executable = Path(sys.executable).with_name("mike")
    if not executable.is_file():
        raise PagesTransactionError(f"mike is not installed beside {sys.executable}")
    return str(executable)


def _prepare_candidate(
    *,
    mode: str,
    candidate: str,
    dist: Path | None,
    receipt: Path | None,
    source_commit: str | None,
) -> str:
    _run(["git", "fetch", "origin", BRANCH], cwd=ROOT)
    base_commit = _run(["git", "rev-parse", "FETCH_HEAD"], cwd=ROOT)
    completed = subprocess.run(
        ["git", "show-ref", "--verify", "--quiet", f"refs/heads/{candidate}"],
        cwd=ROOT,
        check=False,
    )
    if completed.returncode == 0:
        _run(["git", "branch", "-D", candidate], cwd=ROOT)
    _run(["git", "branch", candidate, base_commit], cwd=ROOT)
    mike = _mike_executable()
    if mode == "stable":
        _run(
            [
                mike,
                "deploy",
                "--branch",
                candidate,
                "--update-aliases",
                "--alias-type",
                "copy",
                VERSION,
                "latest",
            ],
            cwd=ROOT,
        )
        _run([mike, "set-default", "--branch", candidate, "latest"], cwd=ROOT)
    else:
        _run([mike, "deploy", "--branch", candidate, "dev"], cwd=ROOT)

    with tempfile.TemporaryDirectory(
        prefix=".glycornascout-pages-candidate-",
        dir=ROOT,
    ) as temporary:
        checkout = Path(temporary) / "site"
        _run(["git", "worktree", "add", "--detach", str(checkout), candidate], cwd=ROOT)
        try:
            root_assets = cast(Any, _root_assets())
            root_assets.materialize_immutable_assets(root_assets._source_files(), checkout)
            if mode == "stable":
                if dist is None or receipt is None or source_commit is None:
                    raise PagesTransactionError(
                        "stable Pages transaction requires dist, receipt and source commit"
                    )
                release_assets = cast(Any, _release_assets())
                release_assets.materialize_release_assets(
                    dist=dist,
                    receipt=receipt,
                    checkout=checkout,
                    source_commit=source_commit,
                )
            fixed_commit = _verify_fixed_release(checkout)
            rewrite = cast(Any, _link_rewrite())
            rewrite.rewrite_pages_candidate_links(
                checkout,
                source_commit=source_commit or fixed_commit,
            )
            status = _run(
                ["git", "status", "--porcelain=v1", "--untracked-files=all"],
                cwd=checkout,
            )
            if status:
                _run(["git", "add", "-A"], cwd=checkout)
            base_tree = _run(
                ["git", "rev-parse", f"{base_commit}^{{tree}}"],
                cwd=checkout,
            )
            final_tree = _run(["git", "write-tree"], cwd=checkout)
            if final_tree == base_tree:
                commit = base_commit
                should_push = False
            else:
                if status:
                    _run(
                        [
                            "git",
                            "-c",
                            "user.name=github-actions[bot]",
                            "-c",
                            "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                            "-c",
                            "commit.gpgSign=false",
                            "commit",
                            "--no-verify",
                            "-m",
                            (
                                "Publish verified Pages transaction for "
                                f"{source_commit or fixed_commit}"
                            ),
                        ],
                        cwd=checkout,
                    )
                commit = _run(["git", "rev-parse", "HEAD"], cwd=checkout)
                should_push = True
            export = _module("export_site", "scripts/export-pages-site.py")
            exported = Path(temporary) / "verified-site"
            cast(Any, export).export_ref(commit, exported, root=ROOT)
            for relative in REQUIRED_SITE_FILES:
                if not (exported / relative).is_file():
                    raise PagesTransactionError(f"verified Pages transaction is missing {relative}")
            _verify_fixed_release(exported)
            if should_push:
                _run(["git", "push", "origin", f"{commit}:{BRANCH}"], cwd=checkout)
            return commit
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
    parser.add_argument("--mode", choices=("dev", "stable"), required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--dist", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--source-commit")
    parser.add_argument("--commit-file", type=Path)
    args = parser.parse_args(argv)
    try:
        commit = _prepare_candidate(
            mode=args.mode,
            candidate=args.candidate,
            dist=args.dist.resolve() if args.dist is not None else None,
            receipt=args.receipt.resolve() if args.receipt is not None else None,
            source_commit=args.source_commit,
        )
        if args.commit_file is not None:
            destination = args.commit_file.resolve()
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(f"{commit}\n", encoding="utf-8")
        print(f"published complete Pages transaction {commit} in {args.mode} mode")
    except (
        OSError,
        ValueError,
        PagesTransactionError,
        subprocess.CalledProcessError,
    ) as error:
        print(f"Pages transaction failed: {error}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
