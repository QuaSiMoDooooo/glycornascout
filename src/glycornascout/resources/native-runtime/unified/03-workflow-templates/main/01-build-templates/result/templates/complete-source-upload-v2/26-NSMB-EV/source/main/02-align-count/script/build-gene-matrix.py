#!/usr/bin/env python
"""Aggregate RNAcentral transcript/cluster counts to gene-level rows.

RNAcentral features are first mapped to author Ensembl ncRNA genes by genomic
overlap (map-features-to-author.py).  Matched features contribute to an
`author:<ENSG>` row, so the comparison to the author count matrix is at the
same gene/locus level.  Unmatched features remain `rnacentral:<class>|name`
rows.  Sequence-reference piRNA IDs (`piRNA_URS...`) are kept as
`rnacentral:piRNA|...` rows with no author ID, so they never enter the
author-shared matrix.  miRNAs are counted directly by miRBase mature name.

Usage:
  build-gene-matrix.py --samples samples.tsv --counts-dir DIR \
      --feature-gene-map feature-gene-map.tsv \
      --feature-author-map feature-author-map.tsv \
      --out gene-matrix.tsv --out-map gene-key-map.tsv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict


def load_feature_map(path):
    mapping = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapping[row["feature_id"]] = (
                row["display_name"],
                row["feature_class"],
            )
    return mapping


def load_feature_author_map(path):
    mapping = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapping[row["feature_id"]] = (
                row["author_id"],
                row["author_name"],
                row["feature_class"],
            )
    return mapping


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--counts-dir", required=True)
    ap.add_argument("--feature-gene-map", required=True)
    ap.add_argument("--feature-author-map", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-map", required=True)
    ap.add_argument(
        "--out-author-shared",
        default=None,
        help="optional matrix restricted to rows mapped to an author gene/miRNA",
    )
    args = ap.parse_args()

    feature_map = load_feature_map(args.feature_gene_map)
    feature_author = load_feature_author_map(args.feature_author_map)
    samples = []
    with open(args.samples) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            samples.append(row["sample"])

    # gene_key -> (author_id, display_name, feature_class)
    gene_info = {}
    per_sample = {}
    for sample in samples:
        counts = defaultdict(int)
        path = os.path.join(args.counts_dir, f"{sample}.counts.tsv")
        with open(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                feature_id = row["feature_id"]
                count = int(row["count"])
                if count == 0:
                    continue
                if feature_id in feature_author:
                    author_id, author_name, feature_class = feature_author[feature_id]
                    gene_key = f"author:{author_id}"
                    gene_info[gene_key] = (author_id, author_name, feature_class)
                elif feature_id in feature_map:
                    display_name, feature_class = feature_map[feature_id]
                    if feature_class == "miRNA":
                        # Raw RNAcentral miRNA rows use the mature miRBase
                        # name as feature_id; keep them on the miRNA:<name>
                        # rows so they enter the author-shared matrix.
                        gene_key = f"miRNA:{display_name}"
                        gene_info[gene_key] = (display_name, display_name, "miRNA")
                    else:
                        gene_key = f"rnacentral:{feature_class}|{display_name}"
                        gene_info[gene_key] = ("", display_name, feature_class)
                elif feature_id.startswith("piRNA_"):
                    # Sequence-reference piRNA IDs (piRNA_URS...) are not in
                    # the genomic feature map; keep them out of author-shared
                    # rows, like the genomic piRNA clusters.
                    gene_key = f"rnacentral:piRNA|{feature_id}"
                    gene_info[gene_key] = ("", feature_id, "piRNA")
                else:
                    # count-reads.py adds miRBase mature names directly.
                    gene_key = f"miRNA:{feature_id}"
                    gene_info[gene_key] = (feature_id, feature_id, "miRNA")
                counts[gene_key] += count
        per_sample[sample] = counts

    all_keys = set()
    for counts in per_sample.values():
        all_keys.update(counts)
    ordered = sorted(all_keys)

    with open(args.out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["gene_key", "author_id", "display_name", "feature_class"] + samples
        )
        for key in ordered:
            author_id, display_name, feature_class = gene_info[key]
            writer.writerow(
                [key, author_id, display_name, feature_class]
                + [per_sample[s].get(key, 0) for s in samples]
            )

    with open(args.out_map, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene_key", "author_id", "display_name", "feature_class"])
        for key in ordered:
            author_id, display_name, feature_class = gene_info[key]
            writer.writerow([key, author_id, display_name, feature_class])

    if args.out_author_shared:
        with open(args.out_author_shared, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(
                ["gene_key", "author_id", "display_name", "feature_class"] + samples
            )
            for key in ordered:
                author_id, display_name, feature_class = gene_info[key]
                if not author_id:
                    continue
                writer.writerow(
                    [key, author_id, display_name, feature_class]
                    + [per_sample[s].get(key, 0) for s in samples]
                )

    class_counts = Counter(gene_info[k][2] for k in ordered)
    print(
        f"wrote {args.out}: {len(ordered)} gene-level rows "
        f"({dict(class_counts)}) x {len(samples)} samples"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
