#!/usr/bin/env python
"""Figures for RNA-type composition and per-type agreement."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
FIG = f"{WL}/figure"
CT = ["B", "T", "HSPC", "NK", "Monocyte"]
COL = {"author": "#6b6b6b", "repro": "#83639f"}
MAJOR = ["protein_coding", "lncRNA", "snRNA", "snoRNA", "rRNA", "Mt_rRNA",
         "miRNA", "Mt_tRNA", "misc_RNA", "pseudogene", "TEC", "IG/TR_gene"]

dist = pd.read_csv(f"{WL}/result/rna_type_distribution.tsv", sep="\t")
comp = pd.read_csv(f"{WL}/result/rna_type_comparison.tsv", sep="\t")

# Fig 7: per-cell-type grouped bars (author vs repro), top 8 types by author+repro
fig, axes = plt.subplots(1, 5, figsize=(17, 4.2), sharey=False)
for ax, ct in zip(axes, CT):
    d = dist[dist.cell_type == ct]
    piv = d.pivot_table(index="gene_type", columns="source", values="n_positive", fill_value=0)
    piv["total"] = piv.sum(axis=1)
    piv = piv.sort_values("total", ascending=False).head(8).iloc[::-1]
    y = np.arange(len(piv))
    ax.barh(y + 0.2, piv["author"], 0.38, color=COL["author"], label="Author")
    ax.barh(y - 0.2, piv["repro"], 0.38, color=COL["repro"], label="Reproduced")
    ax.set_yticks(y); ax.set_yticklabels(piv.index, fontsize=8)
    ax.set_title(f"{ct} (author n={int(d[d.source=='author'].n_positive.sum())}, repro n={int(d[d.source=='repro'].n_positive.sum())})", fontsize=9)
    ax.set_xlabel("Positive transcripts (any-rep TPM>50)")
    for yi, (a, r) in enumerate(zip(piv["author"], piv["repro"])):
        ax.text(max(a, r) + 2, yi, f"{int(a)}/{int(r)}", va="center", fontsize=6, color="#444444")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
axes[0].legend(frameon=False, fontsize=7, loc="lower right")
fig.tight_layout(); fig.savefig(f"{FIG}/fig7_rna_type_composition.png", dpi=300); plt.close(fig)

# Fig 8: F1 heatmap cell type x gene type, annotated F1 (a/r counts)
piv = comp.pivot_table(index="gene_type", columns="cell_type", values="f1")
piv = piv.reindex([m for m in MAJOR if m in piv.index])
fig, ax = plt.subplots(figsize=(7.2, 5.2))
im = ax.imshow(piv.values, vmin=0, vmax=1, cmap="Purples", aspect="auto")
ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns)
ax.set_yticks(range(len(piv))); ax.set_yticklabels(piv.index)
for i, gt in enumerate(piv.index):
    for j, ct in enumerate(piv.columns):
        row = comp[(comp.gene_type == gt) & (comp.cell_type == ct)]
        if len(row):
            r = row.iloc[0]
            ax.text(j, i, f"{r.f1:.2f}\n{int(r.author_n)}/{int(r.repro_n)}", ha="center", va="center",
                    fontsize=6, color="white" if r.f1 > 0.6 else "black")
ax.set_title("Per-RNA-type F1 (author n / reproduced n)", fontsize=10)
fig.colorbar(im, ax=ax, shrink=0.8, label="F1")
fig.tight_layout(); fig.savefig(f"{FIG}/fig8_rna_type_f1_heatmap.png", dpi=300); plt.close(fig)
print("figures done")
