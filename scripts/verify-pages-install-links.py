#!/usr/bin/env python3
# Purpose: Ensure rendered documentation uses GitHub Releases instead of retired channels
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Reject retired package links in the documentation channels updated by a transaction."""

from __future__ import annotations

import argparse
import json
import tomllib
from collections.abc import Sequence
from pathlib import Path

FORBIDDEN = (
    "assets/dist/",
    "files.pythonhosted.org",
    "pypi.org/project/glycornascout",
    "test.pypi.org",
    "python -m pip install glycornascout",
)
ROOT = Path(__file__).resolve().parents[1]


class PagesInstallLinkError(RuntimeError):
    """Report documentation that still points at a retired package channel."""


def _project_version() -> str:
    payload = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = payload.get("project")
    version = project.get("version") if isinstance(project, dict) else None
    if not isinstance(version, str) or not version:
        raise PagesInstallLinkError("pyproject.toml does not declare a package version")
    return version


def wheel_name(version: str) -> str:
    """Return the release wheel name for one package version."""
    return f"glycornascout-{version}-py3-none-manylinux_2_39_x86_64.whl"


def _site_channels(site: Path) -> tuple[str, ...]:
    versions_path = site / "versions.json"
    if not versions_path.is_file():
        raise PagesInstallLinkError("Pages artifact is missing versions.json")
    try:
        payload = json.loads(versions_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise PagesInstallLinkError(f"versions.json is unreadable: {error}") from None
    if not isinstance(payload, list):
        raise PagesInstallLinkError("versions.json must contain a list of documentation versions")
    channels: list[str] = []
    for item in payload:
        if not isinstance(item, dict):
            raise PagesInstallLinkError("versions.json contains a non-object version entry")
        version = item.get("version")
        aliases = item.get("aliases", [])
        if (
            not isinstance(version, str)
            or not version
            or "/" in version
            or "\\" in version
            or version in {".", ".."}
        ):
            raise PagesInstallLinkError(f"versions.json has an invalid version: {version!r}")
        if not isinstance(aliases, list) or any(
            not isinstance(alias, str)
            or not alias
            or "/" in alias
            or "\\" in alias
            or alias in {".", ".."}
            for alias in aliases
        ):
            raise PagesInstallLinkError("versions.json has an invalid alias list")
        for channel in (version, *aliases):
            if channel not in channels:
                channels.append(channel)
    if "dev" not in channels:
        raise PagesInstallLinkError("versions.json does not contain the dev channel")
    return tuple(channels)


def _normalize_channels(
    available: tuple[str, ...],
    version: str,
    channels: Sequence[str] | None,
) -> tuple[str, ...]:
    if channels is None:
        if version not in available:
            raise PagesInstallLinkError(
                f"current version {version!r} is not present in versions.json"
            )
        return available
    selected = tuple(channels)
    if not selected:
        raise PagesInstallLinkError("at least one updated Pages channel must be selected")
    unknown = [channel for channel in selected if channel not in available]
    if unknown:
        raise PagesInstallLinkError(f"unknown Pages channels: {unknown}")
    if len(set(selected)) != len(selected):
        raise PagesInstallLinkError("updated Pages channels must not contain duplicates")
    return selected


def verify_pages_install_links(
    site: Path,
    *,
    version: str | None = None,
    channels: Sequence[str] | None = None,
) -> int:
    """Verify updated channels while requiring inherited channels to remain readable.

    A development deployment inherits the existing stable channels, and a stable
    deployment inherits the existing development channel. Only channels rebuilt
    by the current transaction are checked for the new install-link contract;
    every channel must still have its English and Chinese installation pages so
    one transaction cannot silently remove another channel.
    """
    site = site.resolve()
    if not site.is_dir():
        raise PagesInstallLinkError(f"Pages artifact directory does not exist: {site}")
    resolved_version = version or _project_version()
    available = _site_channels(site)
    selected = _normalize_channels(available, resolved_version, channels)

    required_pages = [
        Path(channel) / language / "installation/index.html"
        for channel in available
        for language in ("", "zh")
    ]
    required_roots = [
        Path(channel) / language / "index.html" for channel in available for language in ("", "zh")
    ]
    for relative in required_roots:
        if not (site / relative).is_file():
            raise PagesInstallLinkError(f"documentation entry page is missing: {relative}")
    for relative in required_pages:
        if not (site / relative).is_file():
            raise PagesInstallLinkError(f"installation page is missing: {relative}")

    checked = 0
    for channel in selected:
        root = site / channel
        if not root.is_dir():
            raise PagesInstallLinkError(f"Pages documentation channel does not exist: {root}")
        for page in sorted(root.rglob("*.html")):
            payload = page.read_text(encoding="utf-8")
            checked += 1
            for retired in FORBIDDEN:
                if retired in payload:
                    raise PagesInstallLinkError(
                        f"retired installation reference {retired!r} remains in "
                        f"{page.relative_to(site)}"
                    )
        for language in ("", "zh"):
            relative = Path(channel) / language / "installation/index.html"
            payload = (site / relative).read_text(encoding="utf-8")
            if "GitHub Releases" not in payload or wheel_name(resolved_version) not in payload:
                raise PagesInstallLinkError(
                    "installation page does not document GitHub Releases and the "
                    f"v{resolved_version} wheel: {relative}"
                )
    return checked


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument("--version")
    parser.add_argument(
        "--channel",
        action="append",
        dest="channels",
        help="Channel rebuilt by this transaction; repeat for each updated channel (default: all)",
    )
    args = parser.parse_args(argv)
    try:
        checked = verify_pages_install_links(
            args.site.resolve(),
            version=args.version,
            channels=args.channels,
        )
    except (OSError, PagesInstallLinkError) as error:
        print(f"Pages installation link check failed: {error}")
        return 1
    value = ", ".join(args.channels) if args.channels else "all channels"
    print(f"verified GitHub Releases guidance for {value} across {checked} rendered pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
