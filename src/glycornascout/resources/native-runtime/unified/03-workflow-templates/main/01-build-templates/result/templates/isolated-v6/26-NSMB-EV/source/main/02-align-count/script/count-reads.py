#!/usr/bin/env python
"""Assign small-RNA reads to miRNAs and other annotated ncRNA genes.

Annotation follows the GEO sample description: known miRNA first, then the
other non-coding RNA classes in the priority order
miRNA > piRNA > rRNA > tRNA > snRNA > snoRNA > novel miRNA.  The scheme-3
annotation supplies piRNA, rRNA, tRNA, snRNA and snoRNA (scaRNA is scored as
snoRNA); no novel-miRNA prediction is performed.

miRNA assignment is sequence-first.  A read is called a known miRNA when its
5' end matches a miRBase 22.1 human mature sequence, allowing

  * up to --max-offset 5' bases of the mature sequence to be absent,
  * up to --max-extension non-templated 3' bases on the read,
  * up to --max-truncation 3' bases of the mature sequence to be absent,

with an exact match over the overlapping region and an overlap of at least
max(--min-overlap, ceil(0.8 * mature length)).  This rule reproduces the
published miRNA totals much better than a strict full-length Bowtie2
alignment: for example, 2.0M input-1 reads contain 1.69M reads starting with
the miR-21-5p mature sequence, matching the author's 1.71M count, while
full-length alignment recovers only 1.32M.

All remaining reads are assigned from their genome alignment.  With
--drop-xs (the scheme-3 primary analysis) reads carrying a Bowtie2 XS tag are
discarded, i.e. only alignments that are unique in the genome are counted.
Without --drop-xs every mapped read contributes one count at Bowtie2's best
position; that mode is retained for sensitivity analyses.

A read is assigned to at most one feature.  For overlapping features of the
same class the longest overlap wins; remaining ties are broken by genomic
start and feature ID so repeated runs are identical.

Usage:
  count-reads.py --genome-sam FILE --mature-fa mature.fa --features features.bed \
      --sample NAME --out counts.tsv --stats stats.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from bisect import bisect_right
from functools import lru_cache
from collections import Counter, defaultdict

import pysam


class Feature:
    __slots__ = (
        "chrom",
        "start",
        "end",
        "strand",
        "feature_id",
        "display_name",
        "feature_class",
        "priority",
    )

    def __init__(self, fields):
        self.chrom = fields[0]
        self.start = int(fields[1])
        self.end = int(fields[2])
        self.feature_id = fields[3]
        self.display_name = fields[4]
        self.feature_class = fields[5]
        self.strand = fields[6]
        self.priority = int(fields[7])


class FeatureIndex:
    def __init__(self, bed_path: str):
        by_chrom = defaultdict(list)
        with open(bed_path) as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                f = Feature(line.rstrip("\n").split("\t"))
                by_chrom[f.chrom].append(f)
        self.index = {}
        for chrom, feats in by_chrom.items():
            feats.sort(key=lambda x: (x.start, x.end, x.feature_id))
            starts = [f.start for f in feats]
            # Prefix maximum end: lets the backward scan stop as soon as no
            # earlier feature can reach the query start.  This matters for the
            # RNAcentral piRNA annotation (~350k intervals per genome).
            prefix_max_end = []
            running = -1
            for f in feats:
                running = max(running, f.end)
                prefix_max_end.append(running)
            self.index[chrom] = (feats, starts, prefix_max_end)
        self.feature_by_id = {}
        for feats, _, _ in self.index.values():
            for f in feats:
                self.feature_by_id.setdefault(f.feature_id, f)

    @lru_cache(maxsize=65536)
    def overlaps(self, chrom, start, end, strand, strand_mode):
        entry = self.index.get(chrom)
        if entry is None:
            return []
        feats, starts, _ = entry
        trees = getattr(self, "_web_overlap_trees", None)
        if trees is None:
            trees = self._web_overlap_trees = {}
        if chrom not in trees:
            size = 1 << (len(feats) - 1).bit_length()
            maximum = [float("-inf")] * (2 * size)
            for i, feature in enumerate(feats):
                maximum[size + i] = feature.end
            for i in range(size - 1, 0, -1):
                maximum[i] = max(maximum[2 * i], maximum[2 * i + 1])
            trees[chrom] = size, maximum
        size, maximum = trees[chrom]
        hi = bisect_right(starts, end)
        hits = []
        pending = [(1, 0, size)]
        while pending:
            node, left, right = pending.pop()
            if left >= hi or maximum[node] <= start:
                continue
            if right - left == 1:
                feature = feats[left]
                if strand_mode == "ignore" or feature.strand == strand:
                    hits.append(feature)
            else:
                middle = (left + right) // 2
                pending.append((2 * node, left, middle))
                pending.append((2 * node + 1, middle, right))
        return hits


    @lru_cache(maxsize=65536)
    def best_overlap(self, chrom, start, end, strand, strand_mode):
        hits = self.overlaps(chrom, start, end, strand, strand_mode)
        return min(hits, key=lambda f: (
            f.priority, -(min(end, f.end) - max(start, f.start)),
            f.start, f.feature_id), default=None)


class MatureAssigner:
    """Prefix-based mature-miRNA assignment."""

    def __init__(
        self,
        fasta_path: str,
        seed_len: int,
        max_offset: int,
        max_extension: int,
        max_truncation: int,
        min_overlap: int,
    ):
        self.seed_len = seed_len
        self.max_offset = max_offset
        self.max_extension = max_extension
        self.max_truncation = max_truncation
        self.min_overlap = min_overlap
        self.seq_by_name = {}
        current = None
        for line in open(fasta_path):
            if line.startswith(">"):
                name = line[1:].split()[0]
                current = name if name.startswith("hsa-") else None
                if current:
                    self.seq_by_name[current] = ""
            elif current:
                self.seq_by_name[current] += line.strip().replace("U", "T").upper()
        self.index = defaultdict(list)
        for name, seq in self.seq_by_name.items():
            for offset in range(max_offset + 1):
                if len(seq) >= offset + seed_len:
                    self.index[(offset, seq[offset : offset + seed_len])].append(
                        (name, seq, offset)
                    )

    def assign(self, read: str):
        if len(read) < self.seed_len:
            return None
        seed = read[: self.seed_len]
        best = []
        for offset in range(self.max_offset + 1):
            for name, seq, off in self.index.get((offset, seed), ()):
                mature = seq[off:]
                overlap = min(len(read), len(mature))
                required = max(self.min_overlap, math.ceil(0.8 * len(mature)))
                if overlap < required:
                    continue
                if read[:overlap] != mature[:overlap]:
                    continue
                if len(read) - len(mature) > self.max_extension:
                    continue
                if len(mature) - overlap > self.max_truncation:
                    continue
                best.append((-overlap, offset, name))
        if not best:
            return None
        best.sort()
        return best[0][2]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome-sam", required=True)
    ap.add_argument("--mature-fa", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument(
        "--drop-xs",
        action="store_true",
        help="drop genome alignments carrying a Bowtie2 XS (suboptimal) tag",
    )
    ap.add_argument("--strand-mode", choices=["same", "ignore"], default="same")
    ap.add_argument("--seed-len", type=int, default=15)
    ap.add_argument("--max-offset", type=int, default=2)
    ap.add_argument("--max-extension", type=int, default=3)
    ap.add_argument("--max-truncation", type=int, default=2)
    ap.add_argument("--min-overlap", type=int, default=17)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--locus-counts")
    args = ap.parse_args()

    index = FeatureIndex(args.features)
    assigner = MatureAssigner(
        args.mature_fa,
        args.seed_len,
        args.max_offset,
        args.max_extension,
        args.max_truncation,
        args.min_overlap,
    )
    counts = Counter()
    locus_counts = Counter()
    stats = Counter()

    with pysam.AlignmentFile(args.genome_sam, "r", check_sq=False) as sam:
        for rec in sam:
            stats["reads"] += 1
            # SAM stores SEQ reverse-complemented when the read aligns to the
            # reverse strand; miRNA matching must use the read as sequenced.
            seq = rec.get_forward_sequence()
            if seq is not None:
                mir = assigner.assign(seq.upper())
                if mir is not None:
                    counts[mir] += 1
                    stats["assigned_miRNA"] += 1
                    stats["mature_assigned"] += 1
                    continue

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
            # Scheme 2: retain only genuinely unique genome alignments.  Bowtie2
            # emits an XS tag whenever a suboptimal/secondary alignment exists;
            # absence of XS is equivalent to "aligned exactly 1 time".
            if args.drop_xs and rec.has_tag("XS"):
                stats["xs_filtered"] += 1
                continue

            start = rec.reference_start
            end = rec.reference_end
            strand = "-" if rec.is_reverse else "+"
            chrom = rec.reference_name
            hits = index.overlaps(chrom, start, end, strand, args.strand_mode)
            if not hits:
                stats["unassigned"] += 1
                continue

            scored = []
            for f in hits:
                overlap = min(end, f.end) - max(start, f.start)
                scored.append((f.priority, -overlap, f.start, f.feature_id, f))
            scored.sort(key=lambda x: x[:4])
            chosen = scored[0][4]

            counts[chosen.feature_id] += 1
            locus_counts[
                f"{chosen.feature_id}|{chrom}:{chosen.start}-{chosen.end}|{chosen.strand}"
            ] += 1
            stats["assigned_" + chosen.feature_class] += 1
            stats["assigned_ncrna"] += 1

    with open(args.out, "w") as handle:
        handle.write("feature_id\tcount\n")
        for feature_id in sorted(set(index.feature_by_id) | set(assigner.seq_by_name)):
            handle.write(f"{feature_id}\t{counts.get(feature_id, 0)}\n")

    if args.locus_counts:
        with open(args.locus_counts, "w") as handle:
            handle.write("feature_locus\tcount\n")
            for key, value in sorted(locus_counts.items()):
                handle.write(f"{key}\t{value}\n")

    assigned_by_class = {"miRNA": stats["assigned_miRNA"]}
    for key, value in stats.items():
        if key.startswith("assigned_") and key not in (
            "assigned_miRNA",
            "assigned_ncrna",
        ):
            assigned_by_class[key[len("assigned_") :]] = value

    summary = {
        "sample": args.sample,
        "min_mapq": args.min_mapq,
        "drop_xs": args.drop_xs,
        "strand_mode": args.strand_mode,
        "mature_rule": {
            "seed_len": args.seed_len,
            "max_offset": args.max_offset,
            "max_extension": args.max_extension,
            "max_truncation": args.max_truncation,
            "min_overlap": args.min_overlap,
        },
        "reads": stats["reads"],
        "unmapped": stats["unmapped"],
        "secondary": stats["secondary"],
        "qc_or_duplicate": stats["qc_or_duplicate"],
        "low_mapq": stats["low_mapq"],
        "xs_filtered": stats["xs_filtered"],
        "mature_assigned": stats["mature_assigned"],
        "unassigned_after_ncrna": stats["unassigned"],
        "assigned": stats["assigned_miRNA"] + stats["assigned_ncrna"],
        "assigned_by_class": assigned_by_class,
        "features_with_counts": sum(1 for v in counts.values() if v > 0),
    }
    with open(args.stats, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
