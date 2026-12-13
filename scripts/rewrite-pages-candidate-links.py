#!/usr/bin/env python3
# Purpose: Point rendered Pages installation commands at commit-scoped candidate assets
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Rewrite fixed-version candidate links in a rendered Pages artifact."""

from __future__ import annotations

import argparse
import json
import os
import re
import tempfile
from pathlib import Path

EXPECTED_PACKAGE = "glycornascout"
EXPECTED_VERSION = "0.1.0"
PAGES_DIST_DIRECTORY = Path("assets/dist") / EXPECTED_VERSION
VERSION_ROOTS = ("dev", EXPECTED_VERSION, "latest")
SOURCE_COMMIT = re.compile(r"^[0-9a-f]{40}$")
REQUIRED_LINK_PAGES = (
    Path(EXPECTED_VERSION) / "installation/index.html",
    Path(EXPECTED_VERSION) / "zh/installation/index.html",
    Path("latest") / "installation/index.html",
    Path("latest") / "zh/installation/index.html",
)


class PagesLinkRewriteError(RuntimeError):
    """Report an incomplete or unsafe rendered Pages candidate link contract."""


def _write_text_atomic(path: Path, payload: str) -> None:
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(payload)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def source_commit_from_receipt(site: Path) -> str:
    """Read the verified source commit from the rendered fixed-version receipt."""
    receipt = site / PAGES_DIST_DIRECTORY / "release-receipt.json"
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise PagesLinkRewriteError(f"release receipt must be an object: {receipt}")
    if payload.get("package") != EXPECTED_PACKAGE or payload.get("version") != EXPECTED_VERSION:
        raise PagesLinkRewriteError(
            f"release receipt must describe {EXPECTED_PACKAGE} {EXPECTED_VERSION}: {receipt}"
        )
    source_commit = payload.get("source_commit")
    if not isinstance(source_commit, str) or SOURCE_COMMIT.fullmatch(source_commit) is None:
        raise PagesLinkRewriteError(
            f"release receipt must contain a lowercase 40-character source commit: {receipt}"
        )
    return source_commit


def rewrite_pages_candidate_links(
    site: Path,
    *,
    source_commit: str | None = None,
) -> tuple[Path, ...]:
    """Rewrite fixed release URLs and require the bilingual install pages to use them."""
    site = site.resolve()
    if not site.is_dir():
        raise PagesLinkRewriteError(f"Pages artifact directory does not exist: {site}")
    commit = source_commit_from_receipt(site) if source_commit is None else source_commit
    if SOURCE_COMMIT.fullmatch(commit) is None:
        raise PagesLinkRewriteError(
            f"source commit must be a lowercase 40-character SHA, found {commit!r}"
        )

    fixed_prefix = f"/assets/dist/{EXPECTED_VERSION}/"
    immutable_prefix = f"/assets/dist/{EXPECTED_VERSION}/{commit}/"
    fixed_pattern = re.compile(
        re.escape(fixed_prefix) + r"(?![0-9a-f]{40}/)",
    )
    rewritten: list[Path] = []
    for version in VERSION_ROOTS:
        root = site / version
        if not root.is_dir():
            raise PagesLinkRewriteError(f"Pages version directory does not exist: {root}")
        for page in sorted(root.rglob("*.html")):
            payload = page.read_text(encoding="utf-8")
            updated = fixed_pattern.sub(immutable_prefix, payload)
            if updated != payload:
                _write_text_atomic(page, updated)
                rewritten.append(page.relative_to(site))

    missing: list[Path] = []
    for relative in REQUIRED_LINK_PAGES:
        page = site / relative
        if not page.is_file():
            missing.append(relative)
            continue
        if immutable_prefix not in page.read_text(encoding="utf-8"):
            missing.append(relative)
    if missing:
        rendered = ", ".join(str(path) for path in missing)
        raise PagesLinkRewriteError(
            "required bilingual installation pages do not use immutable candidate links: "
            f"{rendered}"
        )
    return tuple(rewritten)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument(
        "--source-commit",
        help="Override the source commit recorded by the fixed-version receipt",
    )
    args = parser.parse_args(argv)
    try:
        rewritten = rewrite_pages_candidate_links(
            args.site.resolve(),
            source_commit=args.source_commit,
        )
    except (OSError, ValueError, json.JSONDecodeError, PagesLinkRewriteError) as error:
        print(f"Pages candidate link rewrite failed: {error}")
        return 1
    print(f"rewrote {len(rewritten)} rendered Pages files to immutable candidate links")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
