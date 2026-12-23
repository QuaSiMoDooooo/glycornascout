#!/usr/bin/env python3
# Purpose: Ensure rendered documentation uses GitHub Releases instead of retired channels
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Reject retired package links in the documentation channels updated by a transaction."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

FORBIDDEN = (
    "assets/dist/",
    "files.pythonhosted.org",
    "pypi.org/project/glycornascout",
    "test.pypi.org",
    "python -m pip install glycornascout",
)
WHEEL_NAME = "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"


class PagesInstallLinkError(RuntimeError):
    """Report documentation that still points at a retired package channel."""


def _normalize_channels(
    version: str,
    channels: Sequence[str] | None,
) -> tuple[str, ...]:
    required = ("dev", version, "latest")
    if channels is None:
        return required
    selected = tuple(channels)
    if not selected:
        raise PagesInstallLinkError("at least one updated Pages channel must be selected")
    unknown = [channel for channel in selected if channel not in required]
    if unknown:
        raise PagesInstallLinkError(f"unknown Pages channels: {unknown}")
    if len(set(selected)) != len(selected):
        raise PagesInstallLinkError("updated Pages channels must not contain duplicates")
    return selected


def verify_pages_install_links(
    site: Path,
    *,
    version: str = "0.1.0",
    channels: Sequence[str] | None = None,
) -> int:
    """Verify updated channels and require every retained channel entry to exist.

    A development deployment inherits the existing stable channels, and a stable
    deployment inherits the existing development channel. Only channels rebuilt
    by the current transaction are checked for the new install-link contract;
    every channel must still have its English and Chinese installation pages so
    one transaction cannot silently remove another channel.
    """
    site = site.resolve()
    if not site.is_dir():
        raise PagesInstallLinkError(f"Pages artifact directory does not exist: {site}")
    required_channels = ("dev", version, "latest")
    selected = _normalize_channels(version, channels)

    required_pages = [
        Path(channel) / language / "installation/index.html"
        for channel in required_channels
        for language in ("", "zh")
    ]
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
            if "GitHub Releases" not in payload or WHEEL_NAME not in payload:
                raise PagesInstallLinkError(
                    "installation page does not document GitHub Releases and the "
                    f"v{version} wheel: {relative}"
                )
    return checked


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument("--version", default="0.1.0")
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
