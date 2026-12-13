#!/usr/bin/env python
"""Build the position-based annotation from the raw RNAcentral 28 BED.

This is the annotation route requested for the genome-alignment scheme:
reads are mapped to the genome once; the alignment position is intersected
with RNAcentral 28 annotations.  miRNA positions come from the RNAcentral
BED rows whose source includes MIRBASE (mature miRBase entries); the
remaining classes come directly from the RNAcentral BED.  The default
priority is the GEO order

    miRNA (miRBase) > piRNA > rRNA > tRNA > snRNA > snoRNA

Other RNAcentral types (lncRNA, circRNA, misc_RNA, ...) are not in the GEO
priority list and are excluded.

Two switches change the feature layout:

  --drop-classes piRNA   exclude one or more classes before counting.  The
                         remaining classes are renumbered in GEO order.
  --no-merge             keep every RNAcentral row as an independent locus
                         instead of merging same-class intervals into
                         clusters.  This preserves per-copy/gene resolution
                         for multi-copy snoRNA, snRNA and rRNA families.

Usage:
  build-raw-annotation.py --bed RNAcentral.bed.gz --mirbase-tsv mirbase.tsv \
      --assembly-report GCF_..._assembly_report.txt --outdir DIR \
      [--drop-classes piRNA] [--no-merge]
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

CLASS_ORDER = ("miRNA", "piRNA", "rRNA", "tRNA", "snRNA", "snoRNA")
TYPE_TO_CLASS = {"scaRNA": "snoRNA"}


def load_assembly_report(path):
    ucsc_to_refseq = {}
    refseq_set = set()
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            refseq = fields[6]
            ucsc = fields[9]
            if refseq and refseq != "na":
                refseq_set.add(refseq)
            if ucsc and ucsc != "na" and refseq and refseq != "na":
                ucsc_to_refseq[ucsc] = refseq
    return ucsc_to_refseq, refseq_set


def normalize_chrom(chrom, ucsc_to_refseq, refseq_set):
    if chrom in refseq_set:
        return chrom
    return ucsc_to_refseq.get(chrom)


def load_mirbase(path):
    """Return URS (without _9606) -> hsa mature miRNA name."""
    mapping = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            urs, db, accession, taxid, rna_type, name = fields[:6]
            if db != "MIRBASE" or taxid != "9606" or rna_type != "miRNA":
                continue
            if not name.startswith("hsa-"):
                continue
            mapping[urs] = name
    return mapping


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--mirbase-tsv", required=True)
    ap.add_argument("--assembly-report", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument(
        "--drop-classes",
        default="",
        help="comma-separated classes to exclude (for example 'piRNA')",
    )
    ap.add_argument(
        "--no-merge",
        action="store_true",
        help="keep every RNAcentral row as an independent locus (no cluster merge)",
    )
    args = ap.parse_args()

    dropped = {c.strip() for c in args.drop_classes.split(",") if c.strip()}
    unknown = dropped - set(CLASS_ORDER)
    if unknown:
        ap.error(f"unknown class(es) in --drop-classes: {sorted(unknown)}")
    kept_classes = [c for c in CLASS_ORDER if c not in dropped]
    priority = {cls: rank + 1 for rank, cls in enumerate(kept_classes)}
    keep_types = set(kept_classes)

    os.makedirs(args.outdir, exist_ok=True)
    ucsc_to_refseq, refseq_set = load_assembly_report(args.assembly_report)
    mirbase = load_mirbase(args.mirbase_tsv)

    features = []
    stats = Counter()
    pirna_intervals = defaultdict(list)
    ncrna_intervals = defaultdict(list)
    opener = gzip.open if args.bed.endswith(".gz") else open
    with opener(args.bed, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 15:
                continue
            rna_type = fields[13]
            source = fields[14]
            cls = TYPE_TO_CLASS.get(rna_type, rna_type)
            if rna_type not in keep_types and cls not in keep_types:
                stats["skipped_" + rna_type] += 1
                continue
            if cls not in keep_types:
                stats["dropped_" + cls] += 1
                continue
            chrom = normalize_chrom(fields[0], ucsc_to_refseq, refseq_set)
            if chrom is None:
                stats["unmapped_contig_" + rna_type] += 1
                continue
            start = int(fields[1])
            end = int(fields[2])
            strand = fields[5] if fields[5] in ("+", "-") else "."
            urs = fields[3]

            if cls == "miRNA":
                if "MIRBASE" not in source:
                    stats["mirna_not_mirbase"] += 1
                    continue
                name = mirbase.get(urs.rsplit("_", 1)[0])
                if name is None:
                    stats["mirna_no_hsa_name"] += 1
                    continue
                feature_id = name
                display_name = name
                features.append(
                    {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature_id": feature_id,
                        "display_name": display_name,
                        "feature_class": cls,
                        "priority": priority[cls],
                        "source": source,
                        "urs": urs,
                    }
                )
                stats["kept_" + cls] += 1
                continue

            if args.no_merge:
                # One feature per RNAcentral row.  URS identifiers can occur
                # at several genomic loci, so the coordinates are part of the
                # feature ID to keep every locus addressable.
                feature_id = f"{cls}:{urs}:{chrom}_{start}_{end}_{strand}"
                features.append(
                    {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature_id": feature_id,
                        "display_name": feature_id,
                        "feature_class": cls,
                        "priority": priority[cls],
                        "source": source,
                        "urs": urs,
                    }
                )
                stats["kept_" + cls] += 1
                continue

            if cls == "piRNA":
                # Merge overlapping/bookended RNAcentral piRNA rows into
                # non-overlapping clusters.  This keeps position annotation
                # tractable while preserving the RNAcentral piRNA intervals.
                pirna_intervals[(chrom, strand)].append((start, end))
                stats["kept_piRNA"] += 1
                continue

            # Merge same-class overlapping RNAcentral rows into
            # non-overlapping locus clusters; this preserves the class
            # position while keeping interval queries tractable.
            ncrna_intervals[(cls, chrom, strand)].append((start, end))
            stats["kept_" + cls] += 1

    def merge_intervals(intervals):
        intervals.sort()
        cur_start, cur_end = intervals[0]
        clusters = []
        for start, end in intervals[1:]:
            if start <= cur_end:
                if end > cur_end:
                    cur_end = end
            else:
                clusters.append((cur_start, cur_end))
                cur_start, cur_end = start, end
        clusters.append((cur_start, cur_end))
        return clusters

    if args.no_merge:
        # The RNAcentral BED repeats some rows once per source database.
        # Collapse exact duplicate locus IDs (same class, URS, coordinates and
        # strand).  miRNA rows are kept per locus because counting is
        # positional and every mature-miRNA locus must stay addressable.
        seen = set()
        deduped = []
        for f in features:
            if f["feature_class"] == "miRNA":
                deduped.append(f)
                continue
            if f["feature_id"] in seen:
                stats["duplicate_rows_removed"] += 1
                continue
            seen.add(f["feature_id"])
            deduped.append(f)
        features = deduped

    if not args.no_merge:
        for (chrom, strand), intervals in pirna_intervals.items():
            for start, end in merge_intervals(intervals):
                feature_id = f"piRNA_{chrom}_{start}_{end}_{strand}"
                features.append(
                    {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature_id": feature_id,
                        "display_name": feature_id,
                        "feature_class": "piRNA",
                        "priority": priority["piRNA"],
                        "source": "rnacentral28-pirna-cluster",
                        "urs": "",
                    }
                )
                stats["piRNA_clusters"] += 1

        for (cls, chrom, strand), intervals in ncrna_intervals.items():
            for start, end in merge_intervals(intervals):
                feature_id = f"{cls}_cluster_{chrom}_{start}_{end}_{strand}"
                features.append(
                    {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature_id": feature_id,
                        "display_name": feature_id,
                        "feature_class": cls,
                        "priority": priority[cls],
                        "source": f"rnacentral28-{cls.lower()}-cluster",
                        "urs": "",
                    }
                )
                stats[cls + "_clusters"] += 1

    # Write the column layout expected by count-reads-position.py and
    # build-matrix.py.  The 8-column BED has no header.
    bed_path = os.path.join(args.outdir, "features.raw.bed")
    with open(bed_path, "w") as handle:
        for f in features:
            handle.write(
                "\t".join(
                    str(x)
                    for x in (
                        f["chrom"],
                        f["start"],
                        f["end"],
                        f["feature_id"],
                        f["display_name"],
                        f["feature_class"],
                        f["strand"],
                        f["priority"],
                    )
                )
                + "\n"
            )

    tsv_path = os.path.join(args.outdir, "features.raw.tsv")
    with open(tsv_path, "w") as handle:
        handle.write(
            "feature_id\tdisplay_name\tfeature_class\tpriority\tchrom\tstart\tend\tstrand\tsource\turs\n"
        )
        for f in features:
            handle.write(
                "\t".join(
                    str(f[k])
                    for k in (
                        "feature_id",
                        "display_name",
                        "feature_class",
                        "priority",
                        "chrom",
                        "start",
                        "end",
                        "strand",
                        "source",
                        "urs",
                    )
                )
                + "\n"
            )

    map_path = os.path.join(args.outdir, "feature-gene-map.raw.tsv")
    seen = set()
    with open(map_path, "w") as handle:
        handle.write("feature_id\tdisplay_name\tfeature_class\n")
        for f in features:
            key = (f["feature_id"], f["display_name"], f["feature_class"])
            if key in seen:
                continue
            seen.add(key)
            handle.write(f"{f['feature_id']}\t{f['display_name']}\t{f['feature_class']}\n")

    summary = {
        "features_total": len(features),
        "feature_class_counts": dict(Counter(f["feature_class"] for f in features)),
        "kept_classes": kept_classes,
        "dropped_classes": sorted(dropped),
        "merge_clusters": not args.no_merge,
        "stats": dict(stats),
        "mirbase_hsa_names": len(set(mirbase.values())),
    }
    with open(os.path.join(args.outdir, "annotation-summary.raw.json"), "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
