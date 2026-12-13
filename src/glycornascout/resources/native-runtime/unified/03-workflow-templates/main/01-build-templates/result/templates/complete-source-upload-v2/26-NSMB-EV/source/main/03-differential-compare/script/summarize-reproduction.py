#!/usr/bin/env python
"""Collect Scheme 3 acceptance metrics into one JSON file.

Usage:
  summarize-reproduction.py --project-root DIR --out summary.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd


def load_json(path):
    with open(path) as handle:
        return json.load(handle)


def recovery_by_class(table_path, classes, name_to_class):
    table = pd.read_csv(table_path, sep="\t")
    table["class"] = table["RNA"].map(
        lambda x: name_to_class.get(
            x, "miRNA" if str(x).startswith("hsa-") else "other"
        )
    )
    result = {}
    for cls in classes:
        sub = table[table["class"] == cls]
        if len(sub) == 0:
            continue
        result[cls] = {
            "total": int(len(sub)),
            "recovered": int((sub["recovered"] == "yes").sum()),
            "not_recovered": int((sub["recovered"] == "no").sum()),
        }
    return result


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument(
        "--qc",
        default="main/02-align-count/result/full-qc-summary.tsv",
        help="QC table path relative to the project root",
    )
    ap.add_argument(
        "--result-prefix",
        default="",
        help="prefix for result directories, e.g. 'sequence-'",
    )
    args = ap.parse_args()
    root = args.project_root

    qc = pd.read_csv(os.path.join(root, args.qc), sep="\t")
    author_map = pd.read_csv(
        os.path.join(root, "main/config/author-gene-map.tsv"), sep="\t"
    )
    name_to_class = {}
    for _, row in author_map.iterrows():
        name_to_class.setdefault(row["gene_name"], row["feature_class"])

    universes = {}
    for universe in ("full", "author-shared", "author-normalized-shared"):
        base = os.path.join(
            root,
            f"main/03-differential-compare/result/{args.result_prefix}{universe}/comparison",
        )
        universes[universe] = {
            "count_comparison_per_sample": pd.read_csv(
                os.path.join(base, "count-comparison-per-sample.tsv"), sep="\t"
            ).to_dict(orient="records"),
            "count_comparison_per_class": pd.read_csv(
                os.path.join(base, "count-comparison-per-class.tsv"), sep="\t"
            ).to_dict(orient="records"),
            "de_comparison": load_json(
                os.path.join(base, "de-comparison-summary.json")
            ),
            "candidate_recovery_by_class": recovery_by_class(
                os.path.join(base, "author-candidate-recovery.tsv"),
                ("miRNA", "rRNA", "tRNA", "snRNA", "snoRNA", "piRNA"),
                name_to_class,
            ),
        }

    summary = {
        "qc_per_sample": qc.to_dict(orient="records"),
        "qc_checks": {
            "all_raw_reads_match_ena": bool(
                (qc["raw_reads_match_ena"] == "yes").all()
            ),
            "samples": int(len(qc)),
            "raw_reads_total": int(qc["raw_reads_observed"].sum()),
            "trimmed_reads_total": int(qc["trimmed_reads"].sum()),
            "assigned_counts_total": int(qc["assigned_total"].sum()),
        },
        "universes": universes,
    }
    with open(args.out, "w") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
