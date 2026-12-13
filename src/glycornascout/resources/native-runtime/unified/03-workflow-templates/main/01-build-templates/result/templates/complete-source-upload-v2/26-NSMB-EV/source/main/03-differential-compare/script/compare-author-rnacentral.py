#!/usr/bin/env python
"""Compare RNAcentral/GEO-route reproduction with the author's gene-level data.

Counts are compared by author Ensembl Gene ID (ncRNA) or miRBase mature name
(miRNA).  For the author Fig. 2b table, which is keyed by gene name, each name
is anchored to the author Ensembl copy with the largest total count; the
corresponding reproduced row is `author:<ENSG>` (or `miRNA:<name>`).

Usage:
  compare-author-rnacentral.py --reproduced-gene-matrix TSV \
      --reproduced-de TSV --gene-key-map TSV --author-counts TSV.GZ \
      --author-gene-map TSV --author-xlsx XLSX --author-candidates TSV \
      --column-map TSV --outdir DIR
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from collections import Counter

import numpy as np
import openpyxl
import pandas as pd


def load_author_counts(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        return pd.read_csv(handle, sep="\t", index_col=0)


def load_author_de(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb["Fig. 2b"]
    rows = []
    for row in ws.iter_rows(min_row=2, values_only=True):
        if row[0] is None:
            continue
        rows.append(
            {
                "feature_name": str(row[0]).strip(),
                "author_log2FoldChange": float(row[1]),
                "author_pvalue": float(row[2]),
                "author_regulation": str(row[3]).strip().lower(),
            }
        )
    return pd.DataFrame(rows).drop_duplicates("feature_name", keep="first")


def log2_cpm(counts):
    lib = counts.sum(axis=0)
    return np.log2(counts.divide(lib, axis=1) * 1e6 + 1)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reproduced-gene-matrix", required=True)
    ap.add_argument("--reproduced-de", required=True)
    ap.add_argument("--gene-key-map", required=True)
    ap.add_argument("--author-counts", required=True)
    ap.add_argument("--author-gene-map", required=True)
    ap.add_argument("--author-xlsx", required=True)
    ap.add_argument("--author-candidates", required=True)
    ap.add_argument("--column-map", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    gene = pd.read_csv(args.reproduced_gene_matrix, sep="\t", index_col=0)
    sample_cols = [
        c for c in gene.columns if c not in ("author_id", "display_name", "feature_class")
    ]
    gene_counts = gene[sample_cols]
    keymap = pd.read_csv(args.gene_key_map, sep="\t")
    key_to_author = dict(zip(keymap["gene_key"], keymap["author_id"].fillna("")))
    key_to_name = dict(zip(keymap["gene_key"], keymap["display_name"]))
    key_to_class = dict(zip(keymap["gene_key"], keymap["feature_class"]))
    author = load_author_counts(args.author_counts)
    author_map = pd.read_csv(args.author_gene_map, sep="\t")
    author_id_to_name = dict(zip(author_map["author_id"], author_map["gene_name"]))
    author_id_to_class = dict(zip(author_map["author_id"], author_map["feature_class"]))
    author_de = load_author_de(args.author_xlsx)
    candidates = pd.read_csv(args.author_candidates, sep="\t")

    colmap_df = pd.read_csv(args.column_map, sep="\t")
    colmap = dict(zip(colmap_df["author_column"], colmap_df["sample"]))
    pairs = [
        (author_col, colmap.get(author_col, author_col))
        for author_col in author.columns
        if colmap.get(author_col, author_col) in gene_counts.columns
    ]

    # Reproduced counts keyed by author ID (only author-mapped rows).
    our_rows = [k for k in gene_counts.index if key_to_author.get(k)]
    our_author = gene_counts.loc[our_rows].copy()
    our_author.index = [key_to_author[k] for k in our_rows]
    our_author = our_author.groupby(level=0).sum()

    shared_ids = our_author.index.intersection(author.index)
    our_cpm = log2_cpm(our_author)
    author_cpm = log2_cpm(author)

    per_sample = []
    per_class = []
    for author_col, sample in pairs:
        r = our_cpm.loc[shared_ids, sample]
        a = author_cpm.loc[shared_ids, author_col]
        per_sample.append(
            {
                "sample": sample,
                "author_column": author_col,
                "shared_author_ids": int(len(shared_ids)),
                "spearman_log2cpm": round(float(r.corr(a, method="spearman")), 6),
                "pearson_log2cpm": round(float(r.corr(a, method="pearson")), 6),
                "reproduced_shared_total": int(our_author.loc[shared_ids, sample].sum()),
                "reproduced_all_total": int(gene_counts[sample].sum()),
                "author_total": int(author[author_col].sum()),
            }
        )
        for cls in ("miRNA", "rRNA", "tRNA", "snRNA", "snoRNA", "piRNA"):
            repro_ids = [
                k
                for k in gene_counts.index
                if key_to_class.get(k) == cls
            ]
            shared_cls = [
                i for i in shared_ids if author_id_to_class.get(i) == cls
            ]
            author_ids = [
                i for i in author.index if author_id_to_class.get(i) == cls
            ]
            per_class.append(
                {
                    "sample": sample,
                    "author_column": author_col,
                    "class": cls,
                    "n_reproduced_rows": len(repro_ids),
                    "n_author_ids": len(author_ids),
                    "n_shared_ids": len(shared_cls),
                    "reproduced_all_total": int(gene_counts.loc[repro_ids, sample].sum())
                    if repro_ids
                    else 0,
                    "reproduced_shared_total": int(
                        our_author.loc[shared_cls, sample].sum()
                    )
                    if shared_cls
                    else 0,
                    "author_total": int(author.loc[author_ids, author_col].sum())
                    if author_ids
                    else 0,
                    "spearman_shared": round(
                        float(
                            our_cpm.loc[shared_cls, sample].corr(
                                author_cpm.loc[shared_cls, author_col],
                                method="spearman",
                            )
                        ),
                        6,
                    )
                    if len(shared_cls) > 1
                    else None,
                }
            )

    pd.DataFrame(per_sample).to_csv(
        os.path.join(args.outdir, "count-comparison-per-sample.tsv"),
        sep="\t",
        index=False,
    )
    pd.DataFrame(per_class).to_csv(
        os.path.join(args.outdir, "count-comparison-per-class.tsv"),
        sep="\t",
        index=False,
    )

    # Dominant author Ensembl copy per gene name (largest total count).
    author_total = author.sum(axis=1)
    name_to_dominant = {}
    for author_id in author.index:
        name = author_id_to_name.get(author_id, author_id)
        current = name_to_dominant.get(name)
        if current is None or author_total[author_id] > author_total[current]:
            name_to_dominant[name] = author_id
    name_to_ids = {}
    for author_id in author.index:
        name = author_id_to_name.get(author_id, author_id)
        name_to_ids.setdefault(name, []).append(author_id)

    # Reproduced DE rows keyed by gene_key.
    de = pd.read_csv(args.reproduced_de, sep="\t")
    de["author_id"] = de["feature_id"].map(lambda x: key_to_author.get(x, ""))
    de["display_name"] = de["feature_id"].map(lambda x: key_to_name.get(x, x))
    de["feature_class"] = de["feature_id"].map(lambda x: key_to_class.get(x, "other"))
    de_by_key = de.set_index("feature_id")
    # Fallback index: best reproduced row per gene name.
    de_by_name = (
        de.sort_values("logCPM", ascending=False)
        .drop_duplicates("display_name", keep="first")
        .set_index("display_name")
    )

    rows = []
    for _, a in author_de.iterrows():
        name = a["feature_name"]
        repo = None
        match_type = "none"
        chosen_id = None
        candidate_rows = []
        for author_id in name_to_ids.get(name, []):
            key = f"author:{author_id}"
            if key in de_by_key.index:
                candidate_rows.append((author_id, de_by_key.loc[key]))
        if candidate_rows:
            chosen_id, repo = max(candidate_rows, key=lambda x: x[1]["logCPM"])
            match_type = "author_id"
        if repo is None and name in de_by_name.index:
            repo = de_by_name.loc[name]
            match_type = "name_fallback"
        if repo is None and name.startswith("hsa-"):
            key = f"miRNA:{name}"
            if key in de_by_key.index:
                repo = de_by_key.loc[key]
                match_type = "mirna"
        rows.append(
            {
                "feature_name": name,
                "author_regulation": a["author_regulation"],
                "author_log2FoldChange": a["author_log2FoldChange"],
                "author_pvalue": a["author_pvalue"],
                "dominant_author_id": chosen_id
                if chosen_id is not None
                else name_to_dominant.get(name),
                "match_type": match_type,
                "reproduced_gene_key": repo.name if repo is not None else None,
                "reproduced_log2FoldChange": repo["log2FoldChange"]
                if repo is not None
                else None,
                "reproduced_pvalue": repo["pvalue"] if repo is not None else None,
                "reproduced_FDR": repo["FDR"] if repo is not None else None,
                "reproduced_logCPM": repo["logCPM"] if repo is not None else None,
                "reproduced_regulation": repo["Regulation"]
                if repo is not None
                else "not_detected",
                "feature_class": repo["feature_class"] if repo is not None else None,
            }
        )
    merged = pd.DataFrame(rows)
    merged["log2FC_diff"] = (
        merged["reproduced_log2FoldChange"] - merged["author_log2FoldChange"]
    )
    merged.to_csv(
        os.path.join(args.outdir, "author-vs-reproduced-de.tsv"),
        sep="\t",
        index=False,
    )

    matched = merged.dropna(subset=["reproduced_log2FoldChange"])
    summary = {
        "author_rows": int(len(author_de)),
        "author_rows_matched": int(len(matched)),
        "author_rows_unmatched": int(len(author_de) - len(matched)),
        "match_type_counts": dict(Counter(merged["match_type"])),
        "log2fc_pearson": round(
            float(
                matched["author_log2FoldChange"].corr(
                    matched["reproduced_log2FoldChange"]
                )
            ),
            6,
        ),
        "log2fc_spearman": round(
            float(
                matched["author_log2FoldChange"].corr(
                    matched["reproduced_log2FoldChange"], method="spearman"
                )
            ),
            6,
        ),
        "log2fc_median_abs_diff": round(float(matched["log2FC_diff"].abs().median()), 6),
        "log2fc_max_abs_diff": round(float(matched["log2FC_diff"].abs().max()), 6),
        "pvalue_spearman": round(
            float(
                matched["author_pvalue"].corr(
                    matched["reproduced_pvalue"], method="spearman"
                )
            ),
            6,
        ),
        "classification_agreement": round(
            float(
                (
                    matched["author_regulation"].str.lower()
                    == matched["reproduced_regulation"].str.lower()
                ).mean()
            ),
            6,
        ),
        "author_regulation_counts": dict(Counter(matched["author_regulation"])),
        "reproduced_regulation_counts": dict(
            Counter(matched["reproduced_regulation"].str.lower())
        ),
    }
    confusion = pd.crosstab(
        matched["reproduced_regulation"].str.lower(),
        matched["author_regulation"].str.lower(),
    )
    summary["confusion_reproduced_rows_by_author_columns"] = {
        str(i): {str(c): int(confusion.loc[i, c]) for c in confusion.columns}
        for i in confusion.index
    }

    author_up = set(
        author_de.loc[author_de["author_regulation"] == "up", "feature_name"]
    )
    repro_up = set(
        merged.loc[merged["reproduced_regulation"] == "Up", "feature_name"]
    )
    recovered = author_up & repro_up
    repro_up_in_author = repro_up & set(author_de["feature_name"])
    summary["candidate_comparison"] = {
        "author_up": len(author_up),
        "reproduced_up_names": len(repro_up),
        "reproduced_up_names_in_author_table": len(repro_up_in_author),
        "recovered_author_up": len(recovered),
        "author_up_recall": round(len(recovered) / len(author_up), 6),
        "reproduced_up_precision_within_author_table": round(
            len(recovered) / len(repro_up_in_author), 6
        )
        if repro_up_in_author
        else None,
        "jaccard": round(len(recovered) / len(author_up | repro_up), 6),
    }
    with open(os.path.join(args.outdir, "de-comparison-summary.json"), "w") as handle:
        json.dump(summary, handle, indent=2)

    # Candidate recovery table.
    rec_rows = []
    for _, c in candidates.iterrows():
        name = c["RNA"]
        m = merged[merged["feature_name"] == name]
        if len(m) == 0:
            rec_rows.append(
                {
                    "RNA": name,
                    "author_log2FoldChange": c["log2FoldChange"],
                    "author_pvalue": c["pvalue"],
                    "reproduced_log2FoldChange": None,
                    "reproduced_pvalue": None,
                    "reproduced_regulation": "not_detected",
                    "recovered": "no",
                }
            )
        else:
            r = m.iloc[0]
            rec_rows.append(
                {
                    "RNA": name,
                    "author_log2FoldChange": c["log2FoldChange"],
                    "author_pvalue": c["pvalue"],
                    "reproduced_log2FoldChange": r["reproduced_log2FoldChange"],
                    "reproduced_pvalue": r["reproduced_pvalue"],
                    "reproduced_regulation": r["reproduced_regulation"],
                    "recovered": "yes"
                    if r["reproduced_regulation"] == "Up"
                    else "no",
                }
            )
    pd.DataFrame(rec_rows).to_csv(
        os.path.join(args.outdir, "author-candidate-recovery.tsv"),
        sep="\t",
        index=False,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
