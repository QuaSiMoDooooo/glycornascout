#!/usr/bin/env python
"""Compare reproduced transcript- and family-level RIP results with the
author's Supplementary Table 2 / GEO processed workbook."""
from __future__ import annotations

import argparse
import json
import math
import os

import numpy as np
import pandas as pd
from scipy import stats


def read_author(path: str) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name="All mapped RNAs, by transcript")
    df = df.dropna(subset=["transcript_id"]).copy()
    df["TP_author"] = df["Significance"].eq("TP")
    df["DESeqFilter_author"] = df["DESeqFilter"].astype(bool)
    df = df.drop(columns=["DESeqFilter"])
    return df


def safe_spearman(x, y) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3:
        return float("nan")
    return float(stats.spearmanr(x[m], y[m]).statistic)


def safe_pearson(x, y) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3:
        return float("nan")
    return float(stats.pearsonr(x[m], y[m])[0])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reproduced", required=True, help="deseq2-combined.tsv")
    ap.add_argument("--reproduced-families", required=True)
    ap.add_argument("--transcripts", required=True)
    ap.add_argument("--author-xlsx", required=True)
    ap.add_argument("--author-families", required=True)
    ap.add_argument("--author-glyco", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    ours = pd.read_csv(args.reproduced, sep="\t")
    ours["TP_repro"] = ours["TP"].astype(bool)
    ours["DESeqFilter_repro"] = ours["DESeqFilter"].astype(bool)
    ours = ours.drop(columns=["TP", "DESeqFilter"])
    tx = pd.read_csv(args.transcripts, sep="\t")
    ours = ours.merge(tx[["transcript_id", "type", "product"]], on="transcript_id", how="left")

    author = read_author(args.author_xlsx)
    m = author.merge(ours, on="transcript_id", how="left", suffixes=("_author", "_repro"))
    m.to_csv(os.path.join(args.outdir, "transcript-comparison.tsv"), sep="\t", index=False)

    common = m.dropna(subset=["log2FoldChange_pI_repro"])
    metrics = {
        "transcript_level": {
            "n_author": int(len(author)),
            "n_reproduced_reference": int(len(ours)),
            "n_common": int(len(common)),
            "log2FC_pI_pearson": safe_pearson(common["log2FoldChange_pI_author"], common["log2FoldChange_pI_repro"]),
            "log2FC_pI_spearman": safe_spearman(common["log2FoldChange_pI_author"], common["log2FoldChange_pI_repro"]),
            "log2FC_pI_median_abs_diff": float(np.nanmedian(np.abs(common["log2FoldChange_pI_author"] - common["log2FoldChange_pI_repro"]))),
            "log2FC_pI_mean_signed_diff": float(np.nanmean(common["log2FoldChange_pI_repro"] - common["log2FoldChange_pI_author"])),
            "log2FC_pI_max_abs_diff": float(np.nanmax(np.abs(common["log2FoldChange_pI_author"] - common["log2FoldChange_pI_repro"]))),
            "neglog10padj_pI_spearman": safe_spearman(-np.log10(common["padj_pI_author"].clip(lower=1e-300)), -np.log10(common["padj_pI_repro"].clip(lower=1e-300))),
            "z_centered_spearman": safe_spearman(common["z_centered_author"], common["z_centered_repro"]),
            "baseMean_log2_spearman": safe_spearman(np.log2(common["baseMean_pI_author"] + 1), np.log2(common["baseMean_pI_repro"] + 1)),
        }
    }

    # TP / filter agreement among the 1071 author transcripts.
    a_tp = set(m.loc[m["TP_author"], "transcript_id"])
    r_tp = set(common.loc[common["TP_repro"], "transcript_id"])
    inter = a_tp & r_tp
    union = a_tp | r_tp
    metrics["TP"] = {
        "author": len(a_tp),
        "reproduced": int(len(r_tp)),
        "recovered": len(inter),
        "recall": len(inter) / len(a_tp) if a_tp else float("nan"),
        "precision": len(inter) / len(r_tp) if r_tp else float("nan"),
        "jaccard": len(inter) / len(union) if union else float("nan"),
    }
    a_f = set(m.loc[m["DESeqFilter_author"], "transcript_id"])
    r_f = set(common.loc[common["DESeqFilter_repro"], "transcript_id"])
    metrics["DESeqFilter"] = {
        "author": len(a_f), "reproduced": len(r_f), "recovered": len(a_f & r_f),
        "recall": len(a_f & r_f) / len(a_f) if a_f else float("nan"),
        "precision": len(a_f & r_f) / len(r_f) if r_f else float("nan"),
    }

    # Per-type recovery of the author's TP transcripts.
    rows = []
    for typ, sub in common.groupby("type"):
        a = set(sub.loc[sub["TP_author"], "transcript_id"])
        r = set(sub.loc[sub["TP_repro"], "transcript_id"])
        rows.append({
            "type": typ, "author_TP": len(a), "recovered": len(a & r),
            "recall": len(a & r) / len(a) if a else float("nan"),
            "reproduced_TP": len(r),
        })
    pd.DataFrame(rows).sort_values("author_TP", ascending=False).to_csv(
        os.path.join(args.outdir, "per-type-recovery.tsv"), sep="\t", index=False)

    # Family-level comparison.
    af = pd.read_csv(args.author_families, sep="\t")
    rf = pd.read_csv(args.reproduced_families, sep="\t")
    fm = af.merge(rf, on="family", how="outer", suffixes=("_author", "_repro"))
    fm.to_csv(os.path.join(args.outdir, "family-comparison.tsv"), sep="\t", index=False)
    fcommon = fm.dropna(subset=["avg_log2FC_pI_repro", "avg_log2FC_pI_author"])
    metrics["family_level"] = {
        "n_author": int(len(af)),
        "n_reproduced": int(len(rf)),
        "n_common": int(len(fcommon)),
        "avg_log2FC_pearson": safe_pearson(fcommon["avg_log2FC_pI_author"], fcommon["avg_log2FC_pI_repro"]),
        "avg_log2FC_spearman": safe_spearman(fcommon["avg_log2FC_pI_author"], fcommon["avg_log2FC_pI_repro"]),
        "avg_log2FC_median_abs_diff": float(np.nanmedian(np.abs(fcommon["avg_log2FC_pI_author"] - fcommon["avg_log2FC_pI_repro"]))),
        "avg_log10padj_spearman": safe_spearman(fcommon["avg_log10padj_author"], fcommon["avg_log10padj_repro"]),
        "combined_z_spearman": safe_spearman(fcommon["combined_zscore_author"], fcommon["combined_zscore_repro"]),
        "family_recall": len(set(af["family"]) & set(rf["family"])) / len(af) if len(af) else float("nan"),
        "family_precision": len(set(af["family"]) & set(rf["family"])) / len(rf) if len(rf) else float("nan"),
        "family_jaccard": len(set(af["family"]) & set(rf["family"])) / len(set(af["family"]) | set(rf["family"])) if len(rf) else float("nan"),
    }

    # glycoRNA overlap: the 34 author families and their status in reproduction.
    gly = pd.read_csv(args.author_glyco, sep="\t")
    gly["in_reproduced_families"] = gly["family"].isin(set(rf["family"]))
    score = dict(zip(rf["family"], rf["combined_zscore"]))
    gly["reproduced_combined_zscore"] = gly["family"].map(score)
    gly.to_csv(os.path.join(args.outdir, "glycoRNA-overlap-comparison.tsv"), sep="\t", index=False)
    metrics["glycoRNA_overlap"] = {
        "author_families": int(len(gly)),
        "recovered_in_reproduced_families": int(gly["in_reproduced_families"].sum()),
        "recall": float(gly["in_reproduced_families"].mean()),
    }

    with open(os.path.join(args.outdir, "metrics.json"), "w") as fh:
        json.dump(metrics, fh, indent=2)
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
