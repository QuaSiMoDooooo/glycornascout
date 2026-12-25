#!/usr/bin/env python3
# Purpose: Verify that the public GitHub Pages site matches the exported artifact
# Created: 2026-12-25
# Creator: Quasimodo
# Last modified: 2026-12-25
"""Fail closed until public Pages bytes match the verified local artifact."""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

CHANNEL_FILES = (
    "index.html",
    "zh/index.html",
    "installation/index.html",
    "zh/installation/index.html",
    "reference-auto-build/index.html",
    "zh/reference-auto-build/index.html",
    "workflows/general-pipeline/index.html",
    "zh/workflows/general-pipeline/index.html",
)


class PublicPagesVerificationError(RuntimeError):
    """Report a public Pages deployment that does not expose the exported bytes."""


def _channels(artifact: Path) -> tuple[str, ...]:
    versions_path = artifact / "versions.json"
    if not versions_path.is_file():
        raise PublicPagesVerificationError(f"Pages artifact is missing {versions_path}")
    try:
        payload = json.loads(versions_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise PublicPagesVerificationError(
            f"Pages artifact versions.json is unreadable: {error}"
        ) from None
    if not isinstance(payload, list) or not payload:
        raise PublicPagesVerificationError("Pages artifact versions.json must be a non-empty list")
    channels: list[str] = []
    for item in payload:
        if not isinstance(item, dict) or not isinstance(item.get("version"), str):
            raise PublicPagesVerificationError("versions.json contains an invalid version entry")
        aliases = item.get("aliases", [])
        if not isinstance(aliases, list) or any(
            not isinstance(alias, str) or not alias for alias in aliases
        ):
            raise PublicPagesVerificationError("versions.json contains invalid aliases")
        for channel in (item["version"], *aliases):
            if channel not in channels:
                channels.append(channel)
    if "dev" not in channels:
        raise PublicPagesVerificationError("Pages artifact does not contain dev")
    return tuple(channels)


def verification_paths(artifact: Path) -> tuple[str, ...]:
    """Return critical local files that must be served byte-for-byte publicly."""
    paths = ["versions.json", "index.html"]
    for channel in _channels(artifact):
        for suffix in CHANNEL_FILES:
            relative = f"{channel}/{suffix}"
            if (artifact / relative).is_file():
                paths.append(relative)
    return tuple(dict.fromkeys(paths))


def _fetch_page(url: str, *, timeout_seconds: float = 30) -> bytes:
    request = Request(
        url,
        headers={
            "Cache-Control": "no-cache, no-store",
            "Pragma": "no-cache",
            "User-Agent": "glycornascout-pages-verifier",
        },
    )
    with urlopen(request, timeout=timeout_seconds) as response:
        if response.status != 200:
            raise PublicPagesVerificationError(
                f"public Pages URL returned HTTP {response.status}: {url}"
            )
        payload = response.read()
        if not isinstance(payload, bytes):
            raise PublicPagesVerificationError(f"public Pages URL did not return bytes: {url}")
        return payload


def verify_public_pages(
    *,
    artifact: Path,
    site_url: str,
    deployment_id: str,
    timeout_seconds: float = 600,
    poll_interval_seconds: float = 10,
    fetch: Callable[[str], bytes] = _fetch_page,
    sleep: Callable[[float], None] = time.sleep,
    monotonic: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    if timeout_seconds <= 0 or poll_interval_seconds <= 0:
        raise PublicPagesVerificationError("timeout and poll interval must be positive")
    if not deployment_id:
        raise PublicPagesVerificationError("deployment id is required")
    artifact = artifact.resolve()
    paths = verification_paths(artifact)
    expected = {relative: (artifact / relative).read_bytes() for relative in paths}
    base = site_url.rstrip("/") + "/"
    deadline = monotonic() + timeout_seconds
    probe = 0
    last_mismatch = "no request was made"
    while True:
        probe += 1
        mismatch: str | None = None
        for relative in paths:
            query = urlencode({"deployment": deployment_id, "probe": probe})
            url = f"{base}{relative}?{query}"
            try:
                actual = fetch(url)
            except (HTTPError, URLError, OSError, TimeoutError) as error:
                mismatch = f"{relative}: {error}"
                break
            if actual != expected[relative]:
                mismatch = f"{relative}: public bytes differ from exported artifact"
                break
        if mismatch is None:
            return {
                "deployment_id": deployment_id,
                "paths": len(paths),
                "site_url": base,
                "probes": probe,
            }
        last_mismatch = mismatch
        if monotonic() >= deadline:
            raise PublicPagesVerificationError(
                f"public Pages did not expose the exported artifact within "
                f"{timeout_seconds:g} seconds: {last_mismatch}"
            )
        sleep(poll_interval_seconds)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact", type=Path, required=True)
    parser.add_argument("--site-url", required=True)
    parser.add_argument("--deployment-id", required=True)
    parser.add_argument("--timeout-seconds", type=float, default=600)
    parser.add_argument("--poll-interval-seconds", type=float, default=10)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        result = verify_public_pages(
            artifact=args.artifact,
            site_url=args.site_url,
            deployment_id=args.deployment_id,
            timeout_seconds=args.timeout_seconds,
            poll_interval_seconds=args.poll_interval_seconds,
        )
    except (OSError, PublicPagesVerificationError, ValueError) as error:
        print(f"public Pages verification failed: {error}", file=sys.stderr)
        return 1
    print(
        f"public_pages_verified=true paths={result['paths']} probes={result['probes']} "
        f"site={result['site_url']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
