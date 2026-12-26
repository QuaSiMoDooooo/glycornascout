#!/usr/bin/env python3
# Purpose: Verify bilingual development, release and latest documentation channels
# Created: 2026-12-12
# Creator: Quasimodo
# Last modified: 2026-12-12
"""Build a temporary Mike site and verify release/latest bilingual paths."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
MIKE = Path(sys.executable).with_name("mike")
COPY_ITEMS = ("docs", "src", "examples")
COPY_FILES = ("mkdocs.yml", "README.md", "pyproject.toml")
COPY_TREES = ("overrides",)
SITEMAP_NAMESPACE = {
    "sitemap": "http://www.sitemaps.org/schemas/sitemap/0.9",
    "xhtml": "http://www.w3.org/1999/xhtml",
}


def _project_version() -> str:
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    match = re.search(r'^version\s*=\s*"([^"]+)"', text, re.MULTILINE)
    if match is None:
        raise SystemExit("pyproject.toml does not declare a static project version")
    return match.group(1)


def _run(arguments: list[str], *, cwd: Path) -> str:
    environment = dict(os.environ)
    environment["PATH"] = (
        str(Path(sys.executable).parent) + os.pathsep + environment.get("PATH", "")
    )
    try:
        completed = subprocess.run(
            arguments,
            cwd=cwd,
            check=True,
            text=True,
            capture_output=True,
            env=environment,
        )
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            f"command failed ({error.returncode}): {' '.join(arguments)}\n"
            f"{error.stdout}\n{error.stderr}"
        ) from error
    return completed.stdout


def _copy_inputs(destination: Path) -> None:
    ignore = shutil.ignore_patterns("__pycache__", "*.pyc", ".pytest_cache", "site", "dist")
    for name in COPY_ITEMS:
        shutil.copytree(ROOT / name, destination / name, ignore=ignore)
    for name in COPY_TREES:
        shutil.copytree(ROOT / name, destination / name, ignore=ignore)
    for name in COPY_FILES:
        shutil.copy2(ROOT / name, destination / name)


def _assert_tree(
    repository: Path,
    branch: str,
    version: str,
    aliases: tuple[str, ...],
) -> None:
    required = [f"{version}/index.html", f"{version}/zh/index.html"]
    required.extend(f"{alias}/index.html" for alias in aliases)
    required.extend(f"{alias}/zh/index.html" for alias in aliases)
    for relative in (*required, "index.html", "versions.json"):
        _run(["git", "cat-file", "-e", f"{branch}:{relative}"], cwd=repository)
    versions = json.loads(_run(["git", "show", f"{branch}:versions.json"], cwd=repository))
    assert isinstance(versions, list), versions
    release = next(
        (item for item in versions if isinstance(item, dict) and item.get("version") == version),
        None,
    )
    assert release is not None, versions
    assert set(release.get("aliases", [])) == set(aliases), versions
    for alias in aliases:
        for relative in (f"{alias}/index.html", f"{alias}/zh/index.html"):
            html = _run(["git", "show", f"{branch}:{relative}"], cwd=repository)
            canonical = re.findall(
                r'<link[^>]+rel="canonical"[^>]+href="([^"]+)"',
                html,
            )
            assert len(canonical) == 1, relative
            assert f"/{version}/" in urlsplit(canonical[0]).path, (relative, canonical[0])
            alternates = re.findall(
                r'<link[^>]+rel="alternate"[^>]+href="([^"]+)"[^>]+hreflang="(en|zh)"',
                html,
            )
            assert {locale for _, locale in alternates} == {"en", "zh"}, relative
            for href, locale in alternates:
                assert f"/{version}/" in urlsplit(href).path, (relative, locale, href)
    sitemap = ET.fromstring(
        _run(["git", "show", f"{branch}:{version}/sitemap.xml"], cwd=repository)
    )
    entries = sitemap.findall("sitemap:url", SITEMAP_NAMESPACE)
    assert entries, f"empty sitemap for {version}"
    for entry in entries:
        location = urlsplit(entry.findtext("sitemap:loc", default="", namespaces=SITEMAP_NAMESPACE))
        alternates = {
            link.get("hreflang"): urlsplit(link.get("href", ""))
            for link in entry.findall("xhtml:link", SITEMAP_NAMESPACE)
        }
        assert set(alternates) == {"en", "zh"}, location.path
        english_path = alternates["en"].path
        chinese_path = alternates["zh"].path
        prefix = f"/glycornascout/{version}/"
        assert english_path.startswith(prefix), english_path
        suffix = english_path[len(prefix) :]
        expected_chinese = f"{prefix}zh/{suffix}"
        assert chinese_path == expected_chinese, (english_path, chinese_path)
        assert location.path in {english_path, chinese_path}, (
            location.path,
            english_path,
            chinese_path,
        )


def main() -> int:
    if not MIKE.is_file():
        raise SystemExit(f"mike is not installed beside {sys.executable}")
    version = _project_version()
    with tempfile.TemporaryDirectory(prefix="glycornascout-versioned-docs-") as temporary:
        repository = Path(temporary) / "repository"
        repository.mkdir()
        _copy_inputs(repository)
        _run(["git", "init", "-q"], cwd=repository)
        _run(["git", "config", "user.name", "GlycoRNAScout documentation check"], cwd=repository)
        _run(
            ["git", "config", "user.email", "docs-check@localhost"],
            cwd=repository,
        )
        _run(["git", "add", "."], cwd=repository)
        _run(["git", "commit", "-qm", "documentation inputs"], cwd=repository)
        _run(
            [
                str(MIKE),
                "deploy",
                "--branch",
                "docs-check",
                "--ignore-remote-status",
                "dev",
            ],
            cwd=repository,
        )
        _run(
            [
                str(MIKE),
                "deploy",
                "--branch",
                "docs-check",
                "--ignore-remote-status",
                "--alias-type",
                "copy",
                "--update-aliases",
                version,
                "latest",
            ],
            cwd=repository,
        )
        _run(
            [
                str(MIKE),
                "set-default",
                "--branch",
                "docs-check",
                "--ignore-remote-status",
                "latest",
            ],
            cwd=repository,
        )
        _assert_tree(repository, "docs-check", version, ("latest",))
        _assert_tree(repository, "docs-check", "dev", ())
    print(f"verified versioned docs: dev, {version}, latest, English and Chinese")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
