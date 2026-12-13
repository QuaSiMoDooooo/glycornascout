#!/usr/bin/env python
"""Collect key reproduction metrics from one or more DESeq2 runs and print a
markdown table (also written as JSON)."""
from __future__ import annotations

import argparse
import json
import os


def read_info(path: str) -> dict:
    out = {}
    f = os.path.join(path, "model-info.txt")
    if os.path.exists(f):
        for line in open(f):
            parts = line.strip().split(" ", 1)
            if len(parts) == 2:
                out[parts[0]] = parts[1]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", action="append", default=[],
                    help="LABEL=/path/to/result/dir (repeatable)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    runs = {}
    for spec in args.run:
        label, path = spec.split("=", 1)
        with open(os.path.join(path, "comparison", "metrics.json")) as fh:
            m = json.load(fh)
        m["model_info"] = read_info(path)
        runs[label] = m

    keys = [
        ("transcript_level", "log2FC_pI_spearman", "log2FC Spearman"),
        ("transcript_level", "log2FC_pI_pearson", "log2FC Pearson"),
        ("transcript_level", "log2FC_pI_median_abs_diff", "log2FC median |diff|"),
        ("transcript_level", "z_centered_spearman", "centred Z Spearman"),
        ("TP", "author", "author TP"),
        ("TP", "recovered", "TP recovered"),
        ("TP", "recall", "TP recall"),
        ("TP", "precision", "TP precision"),
        ("family_level", "n_reproduced", "families reproduced"),
        ("family_level", "family_recall", "family recall"),
        ("family_level", "combined_z_spearman", "family Z Spearman"),
        ("glycoRNA_overlap", "recovered_in_reproduced_families", "glycoRNA families recovered"),
    ]

    labels = list(runs)
    print("| metric | " + " | ".join(labels) + " |")
    print("| --- | " + " | ".join(["---:"] * len(labels)) + " |")
    for section, key, name in keys:
        vals = []
        for lab in labels:
            v = runs[lab].get(section, {}).get(key)
            if isinstance(v, float):
                vals.append(f"{v:.4g}")
            else:
                vals.append(str(v))
        print(f"| {name} | " + " | ".join(vals) + " |")

    with open(args.out, "w") as fh:
        json.dump(runs, fh, indent=2)
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
