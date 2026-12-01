#!/usr/bin/env python3
# Purpose: Validate native Cell21 result-to-Motif input preparation
# Created: 2026-12-01
# Creator: Quasimodo
# Last modified: 2026-12-01
"""Prepare and parse motif inputs from an existing Cell21 task."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from glycornascout.runtime import activated_runtime, discover_runtime
from glycornascout.site_evidence import prepare_site_motif_inputs


def main() -> int:
    """Run real result export and native motif-window parsing."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--runtime", type=Path)
    parser.add_argument("--flank", type=int, default=25)
    parser.add_argument("--max-per-label", type=int, default=200)
    args = parser.parse_args()
    runtime = discover_runtime(args.runtime)
    prepared = prepare_site_motif_inputs(
        args.result,
        runtime=runtime,
        output_dir=args.out,
        cohort=args.cohort,
        flank=args.flank,
        max_per_label=args.max_per_label,
    )
    with activated_runtime(runtime):
        from glycoserver.motif_analysis import prepare_windows

        records, summary = prepare_windows(
            prepared.sequences.read_text(encoding="utf-8"),
            prepared.sites.read_text(encoding="utf-8"),
        )
    labels = {
        label: sum(row["label"] == label for row in records) for label in ("positive", "control")
    }
    result = {
        "prepared": prepared.as_dict(),
        "native_parser": summary,
        "window_records_by_label": labels,
        "window_nt": sorted({len(row["sequence"]) for row in records}),
        "center_position": sorted({row["position"] for row in records}),
    }
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
