#!/usr/bin/env python
"""Count reads by genome alignment position against raw RNAcentral 28 features.

This is the position-based scheme: each read is mapped to the genome once
(Bowtie2 default, one best alignment); the alignment interval is intersected
with the raw RNAcentral 28 annotation, and the read is assigned to one feature
by

    miRNA (miRBase) > rRNA > tRNA > snRNA > snoRNA.

piRNA is not annotated in this project.  No miRNA prefix matching is used: miRNA is annotated from the aligned position
of the miRBase-derived miRNA rows in the RNAcentral BED.  No XS/multi-mapping
filter is applied; multi-mapping reads use Bowtie2's single best alignment.

Usage:
  count-reads-position.py --genome-sam FILE --features BED --sample NAME \
      --out counts.tsv --stats stats.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from collections import Counter

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "count_reads", os.path.join(HERE, "count-reads.py")
)
count_reads = importlib.util.module_from_spec(spec)
spec.loader.exec_module(count_reads)
FeatureIndex = count_reads.FeatureIndex


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome-sam", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--strand-mode", choices=["same", "ignore"], default="same")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    args = ap.parse_args()

    index = FeatureIndex(args.features)
    counts = Counter()
    by_class = Counter()
    stats = Counter()

    with pysam.AlignmentFile(args.genome_sam, "r", check_sq=False) as sam:
        for rec in sam:
            stats["reads"] += 1
            if rec.is_unmapped:
                stats["unmapped"] += 1
                continue
            if rec.is_secondary or rec.is_supplementary:
                stats["secondary"] += 1
                continue
            if rec.is_qcfail or rec.is_duplicate:
                stats["qc_or_duplicate"] += 1
                continue
            if rec.mapping_quality < args.min_mapq:
                stats["low_mapq"] += 1
                continue

            start = rec.reference_start
            end = rec.reference_end
            strand = "-" if rec.is_reverse else "+"
            chosen = index.best_overlap(
                rec.reference_name, start, end, strand, args.strand_mode
            )
            if chosen is None:
                stats["unassigned"] += 1
                continue
            counts[chosen.feature_id] += 1
            by_class[chosen.feature_class] += 1
            stats["assigned"] += 1

    with open(args.out, "w") as handle:
        handle.write("feature_id\tcount\n")
        for feature_id, count in sorted(counts.items()):
            if count > 0:
                handle.write(f"{feature_id}\t{count}\n")

    summary = {
        "sample": args.sample,
        "method": "genome-position-raw-rnacentral",
        "min_mapq": args.min_mapq,
        "strand_mode": args.strand_mode,
        "reads": stats["reads"],
        "unmapped": stats["unmapped"],
        "secondary": stats["secondary"],
        "qc_or_duplicate": stats["qc_or_duplicate"],
        "low_mapq": stats["low_mapq"],
        "assigned": stats["assigned"],
        "unassigned_after_ncrna": stats["unassigned"],
        "assigned_by_class": dict(by_class),
        "features_with_counts": sum(1 for v in counts.values() if v > 0),
    }
    with open(args.stats, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
