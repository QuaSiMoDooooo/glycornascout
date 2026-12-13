#!/usr/bin/env python3
# Purpose: Keep the latest documentation alias on the newest stable release
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Verify or repair Mike's latest alias and bilingual release links."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
MIKE = Path(sys.executable).with_name("mike")
STABLE_VERSION = re.compile(r"^(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)$")
LINK = re.compile(r"<link\b[^>]*>", re.IGNORECASE)
ATTRIBUTE = re.compile(r'([A-Za-z_:][-A-Za-z0-9_:.]*)="([^"]*)"')


def _run(arguments: list[str], *, cwd: Path) -> str:
    environment = dict(os.environ)
    environment["PATH"] = (
        str(Path(sys.executable).parent) + os.pathsep + environment.get("PATH", "")
    )
    completed = subprocess.run(
        arguments,
        cwd=cwd,
        check=True,
        text=True,
        capture_output=True,
        env=environment,
    )
    return completed.stdout


def _fetch(branch: str) -> None:
    _run(["git", "fetch", "origin", branch], cwd=ROOT)


def _versions(branch: str) -> list[dict[str, object]]:
    payload = json.loads(_run(["git", "show", f"origin/{branch}:versions.json"], cwd=ROOT))
    if not isinstance(payload, list) or not all(isinstance(item, dict) for item in payload):
        raise RuntimeError("versions.json must be a list of objects")
    return payload


def _stable_release(versions: list[dict[str, object]]) -> str:
    releases = [
        str(item["version"])
        for item in versions
        if isinstance(item.get("version"), str)
        and STABLE_VERSION.fullmatch(str(item["version"])) is not None
    ]
    if not releases:
        raise RuntimeError("versions.json has no stable semantic release")
    return max(releases, key=lambda version: tuple(int(part) for part in version.split(".")))


def _latest_owners(versions: list[dict[str, object]]) -> list[str]:
    owners: list[str] = []
    for item in versions:
        aliases = item.get("aliases", [])
        if isinstance(aliases, list) and "latest" in aliases:
            owners.append(str(item.get("version")))
    return sorted(owners)


def _links(html: str, *, relation: str) -> list[dict[str, str]]:
    links: list[dict[str, str]] = []
    for tag in LINK.findall(html):
        attributes = dict(ATTRIBUTE.findall(tag))
        if attributes.get("rel") == relation:
            links.append(attributes)
    return links


def _assert_html_contract(html: str, *, version: str) -> None:
    canonical = _links(html, relation="canonical")
    if len(canonical) != 1:
        raise RuntimeError(f"expected one canonical link, found {len(canonical)}")
    if f"/{version}/" not in urlsplit(canonical[0].get("href", "")).path:
        raise RuntimeError(f"canonical link does not target release {version}: {canonical[0]}")

    languages = {
        link.get("hreflang"): link.get("href", "")
        for link in _links(html, relation="alternate")
        if link.get("hreflang") in {"en", "zh"}
    }
    if set(languages) != {"en", "zh"}:
        raise RuntimeError(f"expected English and Chinese alternates, found {sorted(languages)}")
    for locale, href in languages.items():
        if f"/{version}/" not in urlsplit(href).path:
            raise RuntimeError(f"{locale} alternate escapes release {version}: {href}")


def _assert_alias_contract(branch: str, version: str) -> None:
    versions = _versions(branch)
    owners = _latest_owners(versions)
    if owners != [version]:
        raise RuntimeError(f"latest alias must target {version}, found {owners}")
    for relative in ("latest/index.html", "latest/zh/index.html"):
        html = _run(["git", "show", f"origin/{branch}:{relative}"], cwd=ROOT)
        _assert_html_contract(html, version=version)


def _repair_alias(branch: str, version: str) -> None:
    if not MIKE.is_file():
        raise RuntimeError(f"mike is not installed beside {sys.executable}")
    _run(
        [
            str(MIKE),
            "alias",
            "--update-aliases",
            "--alias-type",
            "copy",
            "--push",
            "--message",
            f"docs: point latest alias to {version}",
            version,
            "latest",
        ],
        cwd=ROOT,
    )
    _fetch(branch)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--branch", default="gh-pages")
    parser.add_argument("--repair", action="store_true")
    arguments = parser.parse_args()

    _fetch(arguments.branch)
    versions = _versions(arguments.branch)
    version = _stable_release(versions)
    try:
        _assert_alias_contract(arguments.branch, version)
    except RuntimeError:
        if not arguments.repair:
            raise
        _repair_alias(arguments.branch, version)
        _assert_alias_contract(arguments.branch, version)
    print(
        f"verified latest documentation alias: {version}; "
        "English and Chinese links preserve the release channel"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
