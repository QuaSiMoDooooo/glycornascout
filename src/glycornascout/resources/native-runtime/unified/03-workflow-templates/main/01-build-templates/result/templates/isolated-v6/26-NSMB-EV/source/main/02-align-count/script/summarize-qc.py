#!/usr/bin/env python
"""Summarize trimming, alignment and counting QC into one table.

Usage:
  summarize-qc.py --samples samples.tsv --expected expected_reads.tsv \
      --trim-dir DIR --count-dir DIR --out qc.tsv
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys


def parse_bowtie2_log(path: str) -> dict:
    text = open(path).read()
    out = {"overall_alignment_rate": None, "aligned_exactly_1": None, "aligned_gt1": None}
    m = re.search(r"([\d.]+)% overall alignment rate", text)
    if m:
        out["overall_alignment_rate"] = float(m.group(1))
    m = re.search(r"(\d+) \([\d.]+%\) aligned exactly 1 time", text)
    if m:
        out["aligned_exactly_1"] = int(m.group(1))
    m = re.search(r"(\d+) \([\d.]+%\) aligned >1 times", text)
    if m:
        out["aligned_gt1"] = int(m.group(1))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--expected", required=True)
    ap.add_argument("--trim-dir", required=True)
    ap.add_argument("--count-dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    expected = {}
    with open(args.expected) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            expected[row["sample"]] = int(row["expected_reads"])

    with open(args.samples) as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))

    rows = []
    for sample_row in samples:
        sample = sample_row["sample"]
        with open(os.path.join(args.trim_dir, f"{sample}.cutadapt.json")) as handle:
            cutadapt = json.load(handle)
        read_counts = cutadapt.get("read_counts", {})
        raw_reads = read_counts.get("input")
        trimmed_reads = read_counts.get("written")
        if trimmed_reads is None:
            trimmed_reads = read_counts.get("output")

        bowtie = parse_bowtie2_log(os.path.join(args.count_dir, f"{sample}.genome.bowtie2.log"))
        with open(os.path.join(args.count_dir, f"{sample}.count-stats.json")) as handle:
            count_stats = json.load(handle)

        exp = expected.get(sample)
        by_class = count_stats.get("assigned_by_class", {})
        rows.append(
            {
                "sample": sample,
                "run": sample_row["run"],
                "condition": sample_row["condition"],
                "replicate": sample_row["replicate"],
                "library_structure": sample_row.get("library_structure", ""),
                "expected_reads_ena": exp,
                "raw_reads_observed": raw_reads,
                "raw_reads_match_ena": "yes" if exp == raw_reads else "no",
                "trimmed_reads": trimmed_reads,
                "trimmed_fraction": round(trimmed_reads / raw_reads, 6) if raw_reads else None,
                "aligned_pct": bowtie["overall_alignment_rate"],
                "aligned_exactly_1": bowtie["aligned_exactly_1"],
                "aligned_gt1": bowtie["aligned_gt1"],
                "reads_in_counting": count_stats.get("reads"),
                "xs_filtered": count_stats.get("xs_filtered"),
                "mature_assigned": count_stats.get("mature_assigned"),
                "assigned_total": count_stats.get("assigned"),
                "assigned_miRNA": by_class.get("miRNA", 0),
                "assigned_piRNA": by_class.get("piRNA", 0),
                "assigned_rRNA": by_class.get("rRNA", 0),
                "assigned_tRNA": by_class.get("tRNA", 0),
                "assigned_snRNA": by_class.get("snRNA", 0),
                "assigned_snoRNA": by_class.get("snoRNA", 0),
                "unassigned_after_ncrna": count_stats.get("unassigned_after_ncrna"),
                "features_with_counts": count_stats.get("features_with_counts"),
            }
        )

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
