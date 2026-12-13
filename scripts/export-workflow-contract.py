#!/usr/bin/env python3
# Purpose: Export the active unified workflow registry into the package contract
# Created: 2026-12-01
# Creator: Quasimodo
# Last modified: 2026-12-09
"""Export the validated 12-workflow Web contract for offline package validation."""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from pathlib import Path

from glycornascout.runtime import activated_runtime, discover_runtime, workflow_from_engine


def _atomic_json(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n"
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def _sample_roles(template: dict[str, object], public_id: str) -> list[dict[str, object]]:
    rows = template.get("samples")
    if not isinstance(rows, list):
        raise ValueError("Native template samples must be a list")
    roles: dict[str, dict[str, object]] = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("Native template sample role must be an object")
        role = str(row["template_role"])
        value = {
            "template_role": role,
            "condition": str(row["condition"]),
            "assay": public_id,
            "library_structure": str(row.get("library_structure") or ""),
            "paired_end": bool(row.get("read2_keys")),
        }
        previous = roles.get(role)
        if previous is not None and previous != value:
            raise ValueError(f"Native sample role {role!r} has conflicting definitions")
        roles[role] = value
    return list(roles.values())


def export(runtime_root: str | Path | None, output: Path) -> dict[str, object]:
    """Read the active Web registry and write a deterministic contract document."""
    runtime = discover_runtime(runtime_root)
    with activated_runtime(runtime):
        from flask import Flask
        from glycoserver.parameter_contract import parameter_specs
        from glycoserver.workflow_selection import current_entry

        app = Flask("glycornascout-contract-export")
        app.config.update(
            UNIFIED_ROOT=str(runtime.unified_root),
            UNIFIED_REGISTRY=str(runtime.registry_directory or ""),
        )
        with app.app_context():
            entry = current_entry()
            if entry is None:
                raise ValueError("The active runtime has no unified workflow entry")
            snapshot = entry.registry.get("reference_snapshot")
            catalogue = entry.catalogue()
            public_specs = parameter_specs(entry.specs)
            workflows: dict[str, object] = {}
            for item in catalogue:
                native_key = str(item["id"])
                workflow = workflow_from_engine(native_key)
                example_species = str(item["example_species"][0])
                template = entry.template(
                    native_key,
                    example_species,
                    example=False,
                    include_downloads=False,
                )
                specs = public_specs[native_key]
                workflows[workflow.public_id] = {
                    "name": workflow.display_name,
                    "route": str(item["route"]),
                    "example_species": example_species,
                    "species": list(item["species"]),
                    "sample_roles": _sample_roles(template, workflow.public_id),
                    "parameter_defaults": {key: entry.defaults[native_key][key] for key in specs},
                    "parameters": specs,
                }
    selection = runtime.metadata().get("selection", {})
    if not isinstance(selection, dict):
        selection = {}
    payload: dict[str, object] = {
        "schema_version": 1,
        "reference_snapshot": snapshot,
        "registry_sha256": selection.get("registry_sha256"),
        "completion_sha256": selection.get("completion_sha256"),
        "workflows": workflows,
    }
    _atomic_json(output, payload)
    return payload


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for controlled contract refreshes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runtime", type=Path, help="GlycoRNA_webserver project root")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("src/glycornascout/resources/workflow-contract.json"),
    )
    args = parser.parse_args(argv)
    try:
        payload = export(args.runtime, args.output)
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    print(
        f"Exported {len(payload['workflows'])} workflows to {args.output} "
        f"for {payload['reference_snapshot']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
