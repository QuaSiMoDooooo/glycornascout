#!/usr/bin/env python3
# Purpose: Detect current-checkout Web contract drift before package release
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-20
"""Regenerate the Web contract from this checkout and compare the packaged gates."""

from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import ModuleType
from typing import Any, cast

from glycornascout.web_authority import compare_web_authority

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_AUTHORITY = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/contract.json"
DEFAULT_RECEIPT = ROOT / "contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json"
DEFAULT_SNAPSHOT = ROOT / "src/glycornascout/resources/web-contract-snapshot.json"


def _export_module() -> ModuleType:
    path = ROOT / "scripts/export-web-authority-contract.py"
    name = "glycornascout_web_authority_export"
    existing = sys.modules.get(name)
    if existing is not None:
        return existing
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _object(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON contract must be an object: {path}")
    return payload


def _head_commit(root: Path) -> str:
    completed = subprocess.run(
        ("git", "rev-parse", "HEAD"),
        cwd=root,
        check=True,
        capture_output=True,
        text=True,
    )
    return completed.stdout.strip()


def verify(
    *,
    root: Path,
    commit: str,
    authority_path: Path,
    receipt_path: Path,
    snapshot_path: Path,
) -> list[str]:
    """Return actionable drift messages for the current Web source checkout."""
    generated = cast(
        dict[str, Any],
        _export_module().build_contract(
            root,
            root,
            commit,
            receipt_path=receipt_path,
        ),
    )
    snapshot = _object(snapshot_path)
    authority = _object(authority_path)
    messages = [difference.message() for difference in compare_web_authority(generated, snapshot)]
    messages.extend(
        f"reviewed authority {difference.message()}"
        for difference in compare_web_authority(authority, snapshot)
    )
    return messages


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--commit")
    parser.add_argument("--authority", type=Path, default=DEFAULT_AUTHORITY)
    parser.add_argument("--receipt", type=Path, default=DEFAULT_RECEIPT)
    parser.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    try:
        commit = args.commit or _head_commit(root)
        messages = verify(
            root=root,
            commit=commit,
            authority_path=args.authority.resolve(),
            receipt_path=args.receipt.resolve(),
            snapshot_path=args.snapshot.resolve(),
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"Current Web authority verification failed: {error}")
        return 2
    if messages:
        for message in messages:
            print(message)
        print(
            f"Current Web source at {commit} differs from the reviewed package contract "
            "in the fields above."
        )
        return 1
    print(
        f"verified current Web source at {commit} against the packaged science contract; "
        "representative scientific equivalence is frozen; production cutover remains false"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
