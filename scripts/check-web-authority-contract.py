#!/usr/bin/env python3
# Purpose: Fail when package science contracts drift from the versioned Web authority
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-14
"""Fail when package science contracts drift from the versioned Web authority."""

from __future__ import annotations

import argparse
import json
import re
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from glycornascout.web_authority import compare_web_authority

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_AUTHORITY = ROOT / "contracts/web-authority/2026-12-13/f1a17d4e/contract.json"
DEFAULT_SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"
DEFAULT_MAX_AGE_HOURS = 168.0


def _object(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON contract must be an object: {path}")
    return payload


def _freshness_errors(
    authority: dict[str, Any],
    *,
    max_age_hours: float,
    now: datetime,
) -> list[str]:
    """Validate that the reviewed source baseline is bounded and still fresh."""
    errors: list[str] = []
    metadata = authority.get("authority")
    if not isinstance(metadata, dict):
        return ["authority metadata must be an object"]
    commit = metadata.get("commit")
    if not isinstance(commit, str) or re.fullmatch(r"[0-9a-f]{40}", commit) is None:
        errors.append("authority.commit must be a 40-character lowercase Git commit")
    captured_at = metadata.get("captured_at")
    if not isinstance(captured_at, str):
        return [*errors, "authority.captured_at must be an ISO-8601 timestamp"]
    try:
        captured = datetime.fromisoformat(captured_at)
    except ValueError:
        return [*errors, "authority.captured_at must be an ISO-8601 timestamp"]
    if captured.tzinfo is None:
        return [*errors, "authority.captured_at must include a timezone"]
    age_hours = (now - captured.astimezone(UTC)).total_seconds() / 3600
    if age_hours < -1:
        errors.append("authority.captured_at is in the future")
    elif age_hours > max_age_hours:
        errors.append(
            f"authority contract is stale: {age_hours:.1f} hours old; "
            f"maximum is {max_age_hours:.1f}"
        )
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--authority", type=Path, default=DEFAULT_AUTHORITY)
    parser.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    parser.add_argument("--max-age-hours", type=float, default=DEFAULT_MAX_AGE_HOURS)
    parser.add_argument("--now", help="ISO-8601 evaluation time; defaults to the current time.")
    args = parser.parse_args(argv)
    authority = _object(args.authority)
    snapshot = _object(args.snapshot)
    differences = compare_web_authority(authority, snapshot)
    if differences:
        for difference in differences:
            print(difference.message())
        print(
            f"Web authority drift: {len(differences)} field(s) differ. Baseline: {args.authority}"
        )
        return 1
    now = datetime.fromisoformat(args.now) if args.now else datetime.now(UTC)
    freshness_errors = _freshness_errors(
        authority,
        max_age_hours=args.max_age_hours,
        now=now,
    )
    if freshness_errors:
        for error in freshness_errors:
            print(error)
        print(f"Web authority freshness gate failed: {args.authority}")
        return 1
    print(
        f"verified Web authority parity: {args.authority}; "
        f"freshness <= {args.max_age_hours:g} hours; "
        "representative scientific equivalence is frozen; production cutover remains false"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
