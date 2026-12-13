#!/usr/bin/env python
"""Map RNAcentral features to author Ensembl ncRNA genes by genomic overlap.

The author count matrix is keyed by Ensembl Gene ID.  RNAcentral curated gene
names are often different (or use versioned ENSG IDs), so name matching alone
loses many snRNA/rRNA genes.  This script assigns each RNAcentral feature to
the author gene of the same class/strand with the largest genomic overlap.
Unmatched features remain RNAcentral-only rows.

Usage:
  map-features-to-author.py --author-gene-map TSV --ensembl-gtf GTF \
      --assembly-report TXT --features TSV --out TSV --summary JSON
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from bisect import bisect_right
from collections import Counter, defaultdict


def load_contig_map(path):
    mapping = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            refseq = fields[6]
            if not refseq or refseq == "na":
                continue
            for key in (fields[0], fields[4], fields[9]):
                if key and key != "na":
                    mapping.setdefault(key, refseq)
    return mapping


def load_author_genes(author_map_path, gtf_path, contig_map):
    author = {}
    import csv

    with open(author_map_path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            author[row["author_id"]] = {
                "author_id": row["author_id"],
                "gene_name": row["gene_name"],
                "feature_class": row["feature_class"],
            }
    genes = []
    with gzip.open(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            match = re.search(r'gene_id "([^"]+)"', fields[8])
            if not match or match.group(1) not in author:
                continue
            chrom = contig_map.get(fields[0])
            if chrom is None:
                continue
            info = author[match.group(1)]
            genes.append(
                {
                    "chrom": chrom,
                    "start": int(fields[3]) - 1,
                    "end": int(fields[4]),
                    "strand": fields[6],
                    "author_id": info["author_id"],
                    "gene_name": info["gene_name"],
                    "feature_class": info["feature_class"],
                }
            )
    by_chrom = defaultdict(list)
    for g in genes:
        by_chrom[g["chrom"]].append(g)
    index = {}
    for chrom, items in by_chrom.items():
        items.sort(key=lambda x: (x["start"], x["end"], x["author_id"]))
        starts = [x["start"] for x in items]
        prefix_max_end = []
        running = -1
        for x in items:
            running = max(running, x["end"])
            prefix_max_end.append(running)
        index[chrom] = (items, starts, prefix_max_end)
    return author, index


def query(index, chrom, start, end, strand):
    entry = index.get(chrom)
    if entry is None:
        return []
    items, starts, prefix_max_end = entry
    hi = bisect_right(starts, end)
    hits = []
    i = hi - 1
    while i >= 0 and prefix_max_end[i] > start:
        g = items[i]
        if g["end"] > start and (strand == "." or g["strand"] == strand):
            overlap = min(end, g["end"]) - max(start, g["start"])
            if overlap > 0:
                hits.append((overlap, -g["start"], g))
        i -= 1
    hits.sort(key=lambda x: (-x[0], -x[1]))
    return hits


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--author-gene-map", required=True)
    ap.add_argument("--ensembl-gtf", required=True)
    ap.add_argument("--assembly-report", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    contig_map = load_contig_map(args.assembly_report)
    author, index = load_author_genes(
        args.author_gene_map, args.ensembl_gtf, contig_map
    )

    mapped = []
    stats = Counter()
    author_with_feature = set()
    with open(args.features) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            feature_class = fields[idx["feature_class"]]
            if feature_class not in ("rRNA", "snRNA", "snoRNA"):
                stats["skipped_class_" + feature_class] += 1
                continue
            chrom = fields[idx["chrom"]]
            start = int(fields[idx["start"]])
            end = int(fields[idx["end"]])
            strand = fields[idx["strand"]]
            feature_id = fields[idx["feature_id"]]
            hits = query(index, chrom, start, end, strand)
            hits = [h for h in hits if h[2]["feature_class"] == feature_class]
            if not hits:
                stats["unmapped_feature_" + feature_class] += 1
                continue
            overlap, _, gene = hits[0]
            mapped.append(
                {
                    "feature_id": feature_id,
                    "author_id": gene["author_id"],
                    "author_name": gene["gene_name"],
                    "feature_class": feature_class,
                    "overlap": overlap,
                }
            )
            author_with_feature.add(gene["author_id"])
            stats["mapped_feature_" + feature_class] += 1

    with open(args.out, "w") as handle:
        handle.write(
            "feature_id\tauthor_id\tauthor_name\tfeature_class\toverlap\n"
        )
        for row in mapped:
            handle.write(
                f"{row['feature_id']}\t{row['author_id']}\t{row['author_name']}\t"
                f"{row['feature_class']}\t{row['overlap']}\n"
            )

    author_by_class = Counter()
    for gene in author.values():
        author_by_class[gene["feature_class"]] += 1
    author_mapped_by_class = Counter()
    for author_id in author_with_feature:
        author_mapped_by_class[author[author_id]["feature_class"]] += 1
    summary = {
        "author_genes": len(author),
        "author_genes_by_class": dict(author_by_class),
        "author_genes_with_feature": len(author_with_feature),
        "author_genes_with_feature_by_class": dict(author_mapped_by_class),
        "mapped_feature_rows": len(mapped),
        "stats": dict(stats),
    }
    with open(args.summary, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
