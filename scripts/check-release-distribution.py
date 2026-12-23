#!/usr/bin/env python3
# Purpose: Gate public GitHub Release publication on recorded redistribution evidence
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Check bundled third-party components against the release distribution contract."""

from __future__ import annotations

import argparse
import hashlib
import json
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTRACT = Path("contracts/release-distribution.json")


class DistributionAuthorizationError(RuntimeError):
    """Report an unresolved third-party redistribution decision."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_contract(root: Path = ROOT) -> dict[str, object]:
    """Load and verify the machine-readable distribution authorization record."""
    path = root / CONTRACT
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise DistributionAuthorizationError(f"{path} must be a schema_version=1 object")
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    if payload.get("version") != project.get("version"):
        raise DistributionAuthorizationError(
            f"{path} version {payload.get('version')!r} does not match package version "
            f"{project.get('version')!r}"
        )
    components = payload.get("components")
    if not isinstance(components, list) or not components:
        raise DistributionAuthorizationError(f"{path} has no component records")
    seen: set[str] = set()
    for component in components:
        if not isinstance(component, dict):
            raise DistributionAuthorizationError(f"{path} has a non-object component")
        identifier = component.get("id")
        status = component.get("status")
        if not isinstance(identifier, str) or not identifier or identifier in seen:
            raise DistributionAuthorizationError(
                f"invalid or duplicate component id: {identifier!r}"
            )
        seen.add(identifier)
        if status not in {"approved", "blocked"}:
            raise DistributionAuthorizationError(
                f"component {identifier} has invalid status {status!r}"
            )
        if status == "approved":
            for field in ("license", "basis"):
                if not isinstance(component.get(field), str) or not component[field].strip():
                    raise DistributionAuthorizationError(
                        f"approved component {identifier} lacks {field}"
                    )
        elif not isinstance(component.get("decision"), str) or not component["decision"].strip():
            raise DistributionAuthorizationError(
                f"blocked component {identifier} lacks a required decision"
            )
        evidence = component.get("evidence")
        if not isinstance(evidence, list) or not evidence:
            raise DistributionAuthorizationError(f"component {identifier} has no evidence files")
        for relative in evidence:
            if not isinstance(relative, str) or not (root / relative).is_file():
                raise DistributionAuthorizationError(
                    f"component {identifier} evidence file is missing: {relative!r}"
                )
        files = component.get("files")
        if not isinstance(files, list) or not files:
            raise DistributionAuthorizationError(f"component {identifier} has no bound files")
        for record in files:
            if not isinstance(record, dict):
                raise DistributionAuthorizationError(
                    f"component {identifier} has invalid file record"
                )
            relative = record.get("path")
            expected = record.get("sha256")
            if not isinstance(relative, str) or not isinstance(expected, str):
                raise DistributionAuthorizationError(
                    f"component {identifier} file record lacks path or sha256"
                )
            file_path = root / relative
            if not file_path.is_file():
                raise DistributionAuthorizationError(
                    f"component {identifier} file is missing: {relative}"
                )
            if _sha256(file_path) != expected:
                raise DistributionAuthorizationError(
                    f"component {identifier} file digest changed: {relative}"
                )
    return payload


def enforce(mode: str, *, root: Path = ROOT) -> dict[str, object]:
    """Allow staging with recorded blockers and fail closed before public release."""
    payload = load_contract(root)
    components = payload["components"]
    blocked = [
        component
        for component in components
        if isinstance(component, dict) and component.get("status") == "blocked"
    ]
    if mode == "publish" and blocked:
        details = "; ".join(
            f"{item['id']}: {item['decision']}" for item in blocked if isinstance(item, dict)
        )
        raise DistributionAuthorizationError(f"public release is blocked: {details}")
    return {
        "mode": mode,
        "components": len(components),
        "blocked": [item["id"] for item in blocked if isinstance(item, dict)],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--mode", choices=("staging", "publish"), default="staging")
    args = parser.parse_args(argv)
    try:
        result = enforce(args.mode, root=args.root.resolve())
    except (OSError, ValueError, DistributionAuthorizationError) as error:
        print(f"distribution authorization check failed: {error}")
        return 1
    blocked = ", ".join(str(item) for item in result["blocked"]) or "none"
    print(
        f"checked {result['components']} distribution components in {result['mode']} mode; "
        f"blocked={blocked}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
