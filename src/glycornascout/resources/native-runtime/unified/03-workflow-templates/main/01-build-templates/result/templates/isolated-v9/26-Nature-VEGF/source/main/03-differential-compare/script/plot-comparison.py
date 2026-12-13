#!/usr/bin/env python
"""Figures for the VEGF RIP reproduction: QC flow, transcript-level and
family-level concordance, and per-type recovery."""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

PURPLE = "#83639f"
ORANGE = "#ea7827"
RED = "#c22f2f"
GREEN = "#449945"
BLUE = "#1f70a9"
GREY = "#8a8a8a"


def scatter(ax, x, y, xlabel, ylabel, title, color=PURPLE, annotate=True):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[ok], np.asarray(y)[ok]
    ax.scatter(x, y, s=8, alpha=0.45, color=color, edgecolors="none")
    lo = min(np.percentile(x, 0.5), np.percentile(y, 0.5))
    hi = max(np.percentile(x, 99.5), np.percentile(y, 99.5))
    ax.plot([lo, hi], [lo, hi], color=GREY, lw=0.8, ls="--")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", fontsize=10)
    if annotate and ok.sum() > 2:
        rho = stats.spearmanr(x, y).statistic
        ax.text(0.03, 0.97, f"Spearman r = {rho:.3f}\nn = {ok.sum():,}",
                transform=ax.transAxes, va="top", fontsize=8)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--transcript-comparison", required=True)
    ap.add_argument("--family-comparison", required=True)
    ap.add_argument("--per-type", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # ---- QC flow ----
    qc = pd.read_csv(args.qc, sep="\t")
    order = ["input-1", "input-2", "input-3", "vegf-1", "vegf-2", "vegf-3",
             "control-1", "control-2", "control-3"]
    qc = qc.set_index("sample_id").loc[[s for s in order if s in qc["sample_id"].values]]
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    x = np.arange(len(qc))
    width = 0.2
    qc["bowtie2_aligned"] = qc["bowtie2_reads"] - qc["bowtie2_aligned_0"]
    stages = [
        ("expected_reads", "raw reads", BLUE),
        ("cutadapt_written", "after cutadapt", GREEN),
        ("bowtie2_aligned", "aligned", ORANGE),
        ("count_total", "deduplicated counts", PURPLE),
    ]
    for i, (col, label, color) in enumerate(stages):
        vals = qc[col].fillna(0).astype(float).values
        ax.bar(x + (i - 1.5) * width, vals, width, label=label, color=color)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(qc.index, rotation=45, ha="right")
    ax.set_ylabel("reads / counts (log10)")
    ax.set_title("GSE279647 read flow", loc="left")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "qc-read-flow.png"), dpi=300)
    plt.close(fig)

    # ---- transcript log2FC ----
    tc = pd.read_csv(args.transcript_comparison, sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
    scatter(axes[0],
            tc["log2FoldChange_pI_author"], tc["log2FoldChange_pI_repro"],
            "author log2FC (VEGF IP / input)", "reproduced log2FC",
            "Transcript log2FC, pI", PURPLE)
    scatter(axes[1],
            tc["z_centered_author"], tc["z_centered_repro"],
            "author centred Z", "reproduced centred Z",
            "Centred Z-score", BLUE)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "transcript-concordance.png"), dpi=300)
    plt.close(fig)

    # ---- family combined Z ----
    fc = pd.read_csv(args.family_comparison, sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
    scatter(axes[0],
            fc["avg_log2FC_pI_author"], fc["avg_log2FC_pI_repro"],
            "author family avg log2FC", "reproduced family avg log2FC",
            "Family average log2FC", ORANGE)
    scatter(axes[1],
            fc["combined_zscore_author"], fc["combined_zscore_repro"],
            "author combined Z", "reproduced combined Z",
            "Family combined Z-score", GREEN)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "family-concordance.png"), dpi=300)
    plt.close(fig)

    # ---- per-type recovery ----
    pt = pd.read_csv(args.per_type, sep="\t").sort_values("author_TP", ascending=False)
    pt = pt.head(15)
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    x = np.arange(len(pt))
    ax.bar(x, pt["author_TP"], color=GREY, label="author TP")
    ax.bar(x, pt["recovered"], color=PURPLE, label="recovered")
    ax.set_xticks(x)
    ax.set_xticklabels(pt["type"], rotation=45, ha="right")
    ax.set_ylabel("transcripts")
    ax.set_title("Author RIP hits recovered by RNA type", loc="left")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "per-type-recovery.png"), dpi=300)
    plt.close(fig)

    print("figures written to", args.outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
