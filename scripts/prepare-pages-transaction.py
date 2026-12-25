#!/usr/bin/env python3
# Purpose: Assemble, verify and publish one internally consistent GitHub Pages commit
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Build one complete Pages candidate and publish it with one non-force push."""

from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path
from types import ModuleType
from typing import Any, cast

ROOT = Path(__file__).resolve().parents[1]
BRANCH = "gh-pages"


class PagesTransactionError(RuntimeError):
    """Report a Pages candidate that cannot be published atomically."""


def _project_version(root: Path = ROOT) -> str:
    payload = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    project = payload.get("project")
    version = project.get("version") if isinstance(project, dict) else None
    if not isinstance(version, str) or not version:
        raise PagesTransactionError(f"{root / 'pyproject.toml'} does not declare a version")
    return version


def _updated_channels(mode: str, version: str) -> tuple[str, ...]:
    """Return only the documentation channels rebuilt by this transaction."""
    if mode == "dev":
        return ("dev",)
    if mode == "stable":
        return (version, "latest")
    raise PagesTransactionError(f"unsupported Pages transaction mode: {mode}")


def _channels_from_versions(site: Path) -> tuple[str, ...]:
    versions_path = site / "versions.json"
    if not versions_path.is_file():
        raise PagesTransactionError("verified Pages transaction is missing versions.json")
    try:
        payload = json.loads(versions_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise PagesTransactionError(f"versions.json is unreadable: {error}") from None
    if not isinstance(payload, list):
        raise PagesTransactionError("versions.json must contain a version list")
    channels: list[str] = []
    for item in payload:
        if not isinstance(item, dict) or not isinstance(item.get("version"), str):
            raise PagesTransactionError("versions.json contains an invalid version entry")
        aliases = item.get("aliases", [])
        if not isinstance(aliases, list) or any(
            not isinstance(alias, str) or not alias for alias in aliases
        ):
            raise PagesTransactionError("versions.json contains invalid aliases")
        for channel in (item["version"], *aliases):
            if not channel or "/" in channel or "\\" in channel or channel in {".", ".."}:
                raise PagesTransactionError(f"invalid Pages channel: {channel!r}")
            if channel not in channels:
                channels.append(channel)
    if "dev" not in channels:
        raise PagesTransactionError("verified Pages transaction does not contain dev")
    return tuple(channels)


def required_site_files(mode: str, version: str) -> tuple[str, ...]:
    """Return root and bilingual entry files expected after one transaction."""
    updated = _updated_channels(mode, version)
    required = [
        "index.html",
        "versions.json",
        "dev/index.html",
        "dev/zh/index.html",
    ]
    for channel in updated:
        required.extend((f"{channel}/index.html", f"{channel}/zh/index.html"))
    return tuple(dict.fromkeys(required))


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


def _root_assets() -> ModuleType:
    return _module("root_assets", "scripts/publish-pages-root-assets.py")


def _install_links() -> ModuleType:
    return _module("install_links", "scripts/verify-pages-install-links.py")


def _mike_executable() -> str:
    executable = Path(sys.executable).with_name("mike")
    if not executable.is_file():
        raise PagesTransactionError(f"mike is not installed beside {sys.executable}")
    return str(executable)


def _retired_public_versions(
    mike: str,
    *,
    candidate: str,
    version: str,
) -> tuple[str, ...]:
    raw = _run(
        [mike, "list", "--branch", candidate, "--json"],
        cwd=ROOT,
    )
    try:
        payload = json.loads(raw)
    except json.JSONDecodeError as error:
        raise PagesTransactionError(f"mike list returned invalid JSON: {error}") from None
    if not isinstance(payload, list):
        raise PagesTransactionError("mike list JSON must contain a version list")
    retired: list[str] = []
    for item in payload:
        if not isinstance(item, dict) or not isinstance(item.get("version"), str):
            raise PagesTransactionError("mike list JSON contains an invalid version entry")
        listed = item["version"]
        if listed not in {"dev", version} and listed not in retired:
            retired.append(listed)
    return tuple(retired)


def _prepare_candidate(
    *,
    mode: str,
    candidate: str,
    source_commit: str | None,
) -> str:
    version = _project_version()
    if mode == "stable" and source_commit is None:
        raise PagesTransactionError("stable Pages transaction requires a source commit")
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
                version,
                "latest",
            ],
            cwd=ROOT,
        )
        retired = _retired_public_versions(
            mike,
            candidate=candidate,
            version=version,
        )
        if retired:
            _run(
                [mike, "delete", "--branch", candidate, *retired],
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
            links = cast(Any, _install_links())
            channels = _updated_channels(mode, version)
            links.verify_pages_install_links(
                checkout,
                version=version,
                channels=channels,
            )
            status = _run(
                ["git", "status", "--porcelain=v1", "--untracked-files=all"],
                cwd=checkout,
            )
            if status:
                _run(["git", "add", "-A"], cwd=checkout)
            base_tree = _run(["git", "rev-parse", f"{base_commit}^{{tree}}"], cwd=checkout)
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
                            (f"Publish verified Pages transaction for {source_commit or 'dev'}"),
                        ],
                        cwd=checkout,
                    )
                commit = _run(["git", "rev-parse", "HEAD"], cwd=checkout)
                should_push = True
            export = _module("export_site", "scripts/export-pages-site.py")
            exported = Path(temporary) / "verified-site"
            cast(Any, export).export_ref(commit, exported, root=ROOT)
            for relative in required_site_files(mode, version):
                if not (exported / relative).is_file():
                    raise PagesTransactionError(f"verified Pages transaction is missing {relative}")
            available_channels = _channels_from_versions(exported)
            if mode == "stable" and set(available_channels) != {"dev", version, "latest"}:
                raise PagesTransactionError(
                    "verified stable Pages transaction must expose only "
                    f"dev, {version}, and latest: {available_channels}"
                )
            for channel in available_channels:
                for relative in (f"{channel}/index.html", f"{channel}/zh/index.html"):
                    if not (exported / relative).is_file():
                        raise PagesTransactionError(
                            f"verified Pages transaction is missing {relative}"
                        )
            links.verify_pages_install_links(
                exported,
                version=version,
                channels=channels,
            )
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
    parser.add_argument("--source-commit")
    parser.add_argument("--commit-file", type=Path)
    args = parser.parse_args(argv)
    try:
        commit = _prepare_candidate(
            mode=args.mode,
            candidate=args.candidate,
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
