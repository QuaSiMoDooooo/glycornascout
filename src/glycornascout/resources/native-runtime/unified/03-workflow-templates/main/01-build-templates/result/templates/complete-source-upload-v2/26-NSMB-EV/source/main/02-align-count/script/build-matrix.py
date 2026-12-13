#!/usr/bin/env python
"""Combine per-sample count tables into one feature x sample matrix.

Usage:
  build-matrix.py --samples samples.tsv --counts-dir DIR --features features.tsv \
      --out matrix.tsv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--counts-dir", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    samples = []
    with open(args.samples) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            samples.append(row["sample"])

    feature_ids = []
    with open(args.features) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = header.index("feature_id")
        for line in handle:
            feature_ids.append(line.rstrip("\n").split("\t")[idx])

    # A multi-locus miRNA contributes one feature_id row in features.tsv because
    # build-annotation.py writes one row per locus.  Collapse to unique IDs.
    seen = set()
    unique_ids = []
    for feature_id in feature_ids:
        if feature_id not in seen:
            seen.add(feature_id)
            unique_ids.append(feature_id)

    per_sample = {}
    all_ids = set(unique_ids)
    for sample in samples:
        path = os.path.join(args.counts_dir, f"{sample}.counts.tsv")
        counts = {}
        with open(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                counts[row["feature_id"]] = int(row["count"])
        per_sample[sample] = counts
        all_ids.update(counts)

    # Keep the annotation order first, then any extra counted features
    # (miRBase mature names) in sorted order.
    ordered_ids = list(unique_ids) + sorted(all_ids - set(unique_ids))

    with open(args.out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["feature_id"] + samples)
        for feature_id in ordered_ids:
            writer.writerow([feature_id] + [per_sample[s].get(feature_id, 0) for s in samples])

    print(f"wrote {args.out}: {len(ordered_ids)} features x {len(samples)} samples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
