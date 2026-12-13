#!/usr/bin/env python3
# Purpose: Fail when package science contracts drift from the versioned Web authority
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Fail when package science contracts drift from the versioned Web authority."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from glycornascout.web_authority import compare_web_authority

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_AUTHORITY = ROOT / "contracts/web-authority/2026-12-13/f1a17d4e/contract.json"
DEFAULT_SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"


def _object(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON contract must be an object: {path}")
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--authority", type=Path, default=DEFAULT_AUTHORITY)
    parser.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    args = parser.parse_args(argv)
    differences = compare_web_authority(_object(args.authority), _object(args.snapshot))
    if differences:
        for difference in differences:
            print(difference.message())
        print(
            f"Web authority drift: {len(differences)} field(s) differ. Baseline: {args.authority}"
        )
        return 1
    print(
        f"verified Web authority parity: {args.authority}; "
        "production equivalence remains separately unverified"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
