#!/usr/bin/env python3
"""Purpose: Compare two completed GlycoRNAScout task directories using public tables.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path
from typing import Any


def read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def optional_float(value: Any) -> float | None:
    if value in (None, ""):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def summarize(root: Path) -> dict[str, Any]:
    receipt = read_json(root / "glycornascout-run.json")
    effective = read_json(root / "effective.json")
    alignment = read_tsv(root / "analysis/public/alignment.tsv")
    candidates = read_tsv(root / "analysis/public/candidates.tsv")
    annotations = read_json(root / "analysis/public/candidate-annotations.json")
    distribution = read_json(root / "analysis/public/rna-distribution.json")
    stages: dict[str, Any] = {}
    details: dict[str, str] = {}
    for row in alignment:
        stage = row.get("stage", "")
        if stage and row.get("processed", "") != "":
            stages[stage] = {
                "processed": int(row["processed"]),
                "matched": int(row["matched"]),
                "not_matched": int(row["not_matched"]),
                "match_rate": optional_float(row.get("match_rate")),
                "unit": row.get("unit"),
            }
        elif row.get("status") == "counting_detail" and row.get("count"):
            details[row["count"]] = row.get("value", "")
    quality = annotations.get("annotation_quality", {})
    by_id = {
        row.get("rna_id") or row.get("feature_key") or row["candidate_id"]: row
        for row in candidates
        if row.get("candidate_id")
    }
    return {
        "root": str(root),
        "receipt": {
            "status": receipt.get("status"),
            "workflow": receipt.get("workflow"),
            "workflow_name": receipt.get("workflow_name"),
            "species": receipt.get("species"),
            "requested_species": receipt.get("requested_species"),
            "route": receipt.get("route"),
            "reference_build": {
                key: (receipt.get("reference_build") or {}).get(key)
                for key in (
                    "workflow",
                    "species",
                    "assembly",
                    "assembly_accession",
                    "provider",
                    "release",
                    "reference_snapshot",
                    "reference_revision",
                    "selection_kind",
                    "audit_status",
                    "annotation_units",
                )
            },
        },
        "effective": {
            key: effective.get(key)
            for key in (
                "workflow",
                "species",
                "requested_species",
                "quantification_mode",
                "read_layout",
                "preprocessing_preset",
                "execution_version",
                "threads",
                "parameters",
            )
        },
        "stages": stages,
        "counting_details": details,
        "candidate_count": len(candidates),
        "rna_type_counts": dict(
            sorted(Counter(row.get("rna_type", "") for row in candidates).items())
        ),
        "annotation_quality": quality,
        "distribution": {
            "version": distribution.get("version"),
            "aligned_read_status": distribution.get("aligned_read_status"),
            "aligned_read_unit": distribution.get("aligned_read_unit"),
            "selected_total": distribution.get("selected_total"),
            "final_rna_categories": len(distribution.get("final_rna_categories") or []),
            "aligned_read_categories": len(distribution.get("aligned_read_categories") or []),
        },
        "candidate_identities": sorted(by_id),
        "candidate_rows": by_id,
    }


def compare(left: dict[str, Any], right: dict[str, Any]) -> dict[str, Any]:
    left_ids = set(left.pop("candidate_identities"))
    right_ids = set(right.pop("candidate_identities"))
    left_rows = left.pop("candidate_rows")
    right_rows = right.pop("candidate_rows")
    common = sorted(left_ids & right_ids)
    shared_differences: list[dict[str, Any]] = []
    max_abs = 0.0
    for identity in common:
        left_row = left_rows[identity]
        right_row = right_rows[identity]
        for field in sorted(set(left_row) | set(right_row)):
            if field in {"candidate_id", "feature_key"}:
                continue
            a = left_row.get(field)
            b = right_row.get(field)
            if a == b:
                continue
            fa = optional_float(a)
            fb = optional_float(b)
            if fa is not None and fb is not None:
                delta = abs(fa - fb)
                max_abs = max(max_abs, delta)
                if delta <= 1e-8:
                    continue
            shared_differences.append(
                {"identity": identity, "field": field, "left": a, "right": b}
            )
    return {
        "left": left,
        "right": right,
        "candidate_comparison": {
            "left_count": len(left_ids),
            "right_count": len(right_ids),
            "intersection": len(common),
            "only_left": sorted(left_ids - right_ids),
            "only_right": sorted(right_ids - left_ids),
            "shared_field_difference_count": len(shared_differences),
            "shared_field_differences_sample": shared_differences[:20],
            "max_abs_float_difference_on_shared_numeric_fields": max_abs,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = compare(summarize(args.left), summarize(args.right))
    encoded = json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded, encoding="utf-8")
    print(encoded)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
