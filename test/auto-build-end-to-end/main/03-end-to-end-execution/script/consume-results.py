#!/usr/bin/env python3
"""Purpose: Reopen completed GlycoRNAScout tasks through the installed public API.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import glycornascout
from glycornascout import GlycoRNAScout

TABLES = ("candidates", "evidence", "samples", "alignment")
ARTIFACTS = {
    "annotations": ".json",
    "distribution": ".json",
    "reproduction": ".json",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def optional_number(value: Any) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def safe_call(function: Any, default: Any) -> Any:
    try:
        return function()
    except Exception as error:  # noqa: BLE001
        return {"status": "unavailable", "error": f"{type(error).__name__}: {error}"}


def summarize_result(label: str, root: Path, export_root: Path) -> dict[str, Any]:
    receipt = json.loads((root / "glycornascout-run.json").read_text(encoding="utf-8"))
    effective_path = root / "effective.json"
    effective = (
        json.loads(effective_path.read_text(encoding="utf-8")) if effective_path.is_file() else {}
    )
    client = GlycoRNAScout()
    repository = client.results(root)
    candidates = repository.candidates()
    type_counts = Counter(row.get("rna_type", "") for row in candidates)
    ranked = sorted(
        candidates,
        key=lambda row: (
            optional_number(row.get("count")) is not None,
            optional_number(row.get("count")) or 0.0,
        ),
        reverse=True,
    )
    sections_raw = safe_call(repository.sections, {})
    section_summary: dict[str, Any] = {}
    if isinstance(sections_raw, dict):
        for name, payload in sections_raw.items():
            if isinstance(payload, dict):
                section_summary[name] = {
                    "total": payload.get("total"),
                    "keys": sorted(payload),
                }
            elif isinstance(payload, list):
                section_summary[name] = {"items": len(payload)}
            else:
                section_summary[name] = {"value": payload}
    else:
        section_summary = sections_raw
    distribution_raw = safe_call(repository.distribution, {})
    distribution = distribution_raw if isinstance(distribution_raw, dict) else {}
    distribution_summary = {
        "version": distribution.get("version"),
        "aligned_read_status": distribution.get("aligned_read_status"),
        "aligned_read_unit": distribution.get("aligned_read_unit"),
        "aligned_read_title": distribution.get("aligned_read_title"),
        "selected_total": distribution.get("selected_total"),
        "final_rna_categories": len(distribution.get("final_rna_categories") or []),
        "aligned_read_categories": len(distribution.get("aligned_read_categories") or []),
        "sample_count": len(distribution.get("samples") or []),
    }
    reproduction_raw = safe_call(repository.reproduction, {})
    reproduction = reproduction_raw if isinstance(reproduction_raw, dict) else {}
    export_dir = export_root / label
    export_dir.mkdir(parents=True, exist_ok=True)
    tables: dict[str, Any] = {}
    for table in TABLES:
        sealed = repository.result_dir / f"{table}.tsv"
        try:
            written = repository.export_table(table, export_dir / f"{table}.tsv")
            record: dict[str, Any] = {
                "status": "ok",
                "bytes": written.stat().st_size,
                "sha256": sha256(written),
            }
            if sealed.is_file():
                record["matches_sealed_bytes"] = sha256(written) == sha256(sealed)
            tables[table] = record
        except Exception as error:  # noqa: BLE001
            tables[table] = {
                "status": "unavailable",
                "error": f"{type(error).__name__}: {error}",
            }
    artifacts: dict[str, Any] = {}
    for artifact, suffix in ARTIFACTS.items():
        try:
            written = repository.export_artifact(
                artifact,
                export_dir / f"{artifact}{suffix}",  # type: ignore[arg-type]
            )
            artifacts[artifact] = {
                "status": "ok",
                "bytes": written.stat().st_size,
                "sha256": sha256(written),
            }
        except Exception as error:  # noqa: BLE001
            artifacts[artifact] = {
                "status": "unavailable",
                "error": f"{type(error).__name__}: {error}",
            }
    top_candidates = []
    for row in ranked[:5]:
        top_candidates.append(
            {
                "candidate_id": row.get("candidate_id"),
                "rna_id": row.get("rna_id"),
                "rna_name": row.get("rna_name"),
                "rna_type": row.get("rna_type"),
                "count": row.get("count"),
                "baseline_count": row.get("baseline_count"),
                "fold_change": row.get("fold_change"),
                "p_value": row.get("p_value"),
                "fdr": row.get("fdr"),
            }
        )
    reference_build = receipt.get("reference_build")
    reference_summary = (
        {
            key: reference_build.get(key)
            for key in (
                "schema_version",
                "workflow",
                "species",
                "assembly",
                "assembly_accession",
                "provider",
                "release",
                "selection_kind",
                "audit_status",
                "annotation_units",
            )
        }
        if isinstance(reference_build, dict)
        else {}
    )
    annotation_path = root / "analysis/public/candidate-annotations.json"
    annotations = (
        json.loads(annotation_path.read_text(encoding="utf-8"))
        if annotation_path.is_file()
        else {}
    )
    return {
        "label": label,
        "result_root": str(root),
        "python": sys.executable,
        "python_version": sys.version.split()[0],
        "package_file": str(Path(glycornascout.__file__)),
        "cwd": str(Path.cwd()),
        "receipt": {
            "schema_version": receipt.get("schema_version"),
            "status": receipt.get("status"),
            "workflow": receipt.get("workflow"),
            "workflow_name": receipt.get("workflow_name"),
            "species": receipt.get("species"),
            "requested_species": receipt.get("requested_species"),
            "route": receipt.get("route"),
            "reference_build": reference_summary,
            "artifact_kinds": sorted((receipt.get("artifacts") or {}).keys()),
        },
        "effective": {
            key: effective.get(key)
            for key in (
                "workflow",
                "species",
                "requested_species",
                "execution_version",
                "threads",
                "quantification_mode",
                "read_layout",
                "preprocessing_preset",
            )
        },
        "candidate_count": len(candidates),
        "rna_type_counts": dict(sorted(type_counts.items())),
        "annotation_quality": annotations.get("annotation_quality", {}),
        "top_candidates": top_candidates,
        "sections": section_summary,
        "distribution": distribution_summary,
        "reproduction": {
            "workflow": reproduction.get("workflow"),
            "workflow_name": reproduction.get("workflow_name"),
            "species": reproduction.get("species"),
            "assembly": reproduction.get("assembly"),
            "records": reproduction.get("records"),
        },
        "exports": {"tables": tables, "artifacts": artifacts},
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--export-root", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("results", nargs="+", help="LABEL=RESULT_DIRECTORY")
    args = parser.parse_args()
    summaries = []
    for entry in args.results:
        label, separator, path = entry.partition("=")
        if not separator or not label or not path:
            parser.error(f"invalid result argument: {entry}")
        summaries.append(summarize_result(label, Path(path), args.export_root))
    payload = {
        "python": sys.executable,
        "python_version": sys.version.split()[0],
        "package_file": str(Path(glycornascout.__file__)),
        "cwd": str(Path.cwd()),
        "results": summaries,
    }
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
