#!/usr/bin/env python
"""RNA-type distribution of reproduced vs author positive surface-RNA sets.

Positive definition (paper): TPM > 50 in at least one of the three biological replicates.
Universe: the author's per-cell-type TPM table (102,168 transcripts for B/T/HSPC/NK,
149,488 for Monocyte). Reproduced positives outside that universe are counted separately.
Gene class: GENCODE vM33 `gene_type` (transcript-level gene_type attribute), collapsed
into the major RNA classes used in the paper's figures.
"""
import os
import numpy as np
import pandas as pd

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
RAW = "/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR"
FILES = {"B": "B", "T": "T", "HSPC": "H", "NK": "NK", "Monocyte": "Mono"}
CT_ORDER = ["B", "T", "HSPC", "NK", "Monocyte"]

# gene_type per transcript (GENCODE vM33 transcript feature)
tx_type = pd.read_csv(f"{WL}/data/reference/m33_tx_type.tsv", sep="\t", header=None,
                      names=["transcript_id", "gene_type"]).set_index("transcript_id")["gene_type"]

def collapse(gt):
    if not isinstance(gt, str):
        return "other"
    if gt == "protein_coding" or gt.startswith("protein_coding"):
        return "protein_coding"
    if gt in ("lncRNA", "lincRNA"):
        return "lncRNA"
    if gt in ("snRNA", "snoRNA", "scaRNA", "rRNA", "Mt_rRNA", "miRNA", "Mt_tRNA", "misc_RNA"):
        return gt
    if "pseudogene" in gt:
        return "pseudogene"
    if gt.startswith("IG_") or gt.startswith("TR_"):
        return "IG/TR_gene"
    if gt == "TEC":
        return "TEC"
    return "other"

smap = pd.read_csv(f"{WL}/metadata/sample-map.tsv", sep="\t")
repro = pd.read_csv(f"{WL}/result/reproduced_tpm_matrix.tsv.gz", sep="\t", index_col=0)
repro.index.name = "transcript_id"

rows, comp_rows, repr_rows = [], [], []
REPRESENTATIVES = ["Rny1", "Rny3", "Rnu1a1", "Rnu2-1", "Rnu4-1", "Rnu5g", "Rnu6",
                   "Vaultrc5", "mt-Rnr1", "mt-Rnr2", "mt-Ta", "mt-Tn", "Xist",
                   "Lars2", "Rn18s-rs5", "Rn7s1", "Rn7s2"]

for ct in CT_ORDER:
    au = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_{FILES[ct]}_TPM.txt.gz", sep="\t").set_index("transcript_id")
    acols = list(au.columns[:3])
    rcols = [f"{ct}_{i}" for i in range(1, 4)]
    a_pos = set(au.index[(au[acols] > 50).any(axis=1)])
    universe = set(au.index)
    r_pos_all = set(repro.index[(repro[rcols] > 50).any(axis=1)])
    r_pos = r_pos_all & universe
    outside = r_pos_all - universe
    gt = tx_type.reindex(au.index)
    # fallback for the 167 author-only IDs: use the author's transcript type
    miss = gt.isna()
    if miss.any():
        gt.loc[miss] = au.loc[miss.index[miss], "gene type"].map(collapse)
    gt = gt.map(collapse)

    # distribution
    for source, pos in [("author", a_pos), ("repro", r_pos)]:
        s = gt.loc[list(pos)].value_counts()
        for gtype, n in s.items():
            rows.append({"cell_type": ct, "source": source, "gene_type": gtype,
                         "n_positive": int(n), "pct_of_positives": n / len(pos) * 100})
    # comparison by gene type
    for gtype in sorted(set(gt.dropna())):
        A = a_pos & set(gt.index[gt == gtype])
        R = r_pos & set(gt.index[gt == gtype])
        inter = A & R
        if len(A) + len(R) == 0:
            continue
        comp_rows.append({
            "cell_type": ct, "gene_type": gtype,
            "author_n": len(A), "repro_n": len(R), "overlap": len(inter),
            "precision": len(inter) / len(R) if R else np.nan,
            "recall": len(inter) / len(A) if A else np.nan,
            "f1": 2 * len(inter) / (len(A) + len(R)) if (A or R) else np.nan,
            "delta_n": len(R) - len(A),
        })
    # representative genes: gene-level TPM (sum of transcript TPM), mean of 3 reps
    a_gene = au[acols].astype(float).groupby(au["gene_name"]).sum().mean(axis=1)
    # map repro transcripts to gene_name via the author annotation
    name_map = au["gene_name"]
    rg = repro[rcols].copy(); rg["gene_name"] = rg.index.map(lambda x: name_map.get(x))
    r_gene = rg.dropna(subset=["gene_name"]).groupby("gene_name")[rcols].sum().mean(axis=1)
    for g in REPRESENTATIVES:
        if g in a_gene.index or g in r_gene.index:
            repr_rows.append({"cell_type": ct, "gene_name": g,
                              "author_tpm": float(a_gene.get(g, 0.0)),
                              "repro_tpm": float(r_gene.get(g, 0.0))})

dist = pd.DataFrame(rows)
comp = pd.DataFrame(comp_rows)
rep = pd.DataFrame(repr_rows)
dist.to_csv(f"{WL}/result/rna_type_distribution.tsv", sep="\t", index=False)
comp.to_csv(f"{WL}/result/rna_type_comparison.tsv", sep="\t", index=False)
rep.to_csv(f"{WL}/result/representative_rna_tpm.tsv", sep="\t", index=False)

# console summary
print("=== reproduced RNA-type composition (any-rep TPM>50) ===")
for ct in CT_ORDER:
    d = dist[(dist.cell_type == ct) & (dist.source == "repro")].sort_values("n_positive", ascending=False)
    print(ct, "total", int(d.n_positive.sum()), dict(zip(d.gene_type.head(8), d.n_positive.head(8))))
print("\n=== per-type F1 (author vs repro) ===")
print(comp.pivot_table(index="gene_type", columns="cell_type", values="f1").round(2).to_string())
print("\n=== representative genes (author/repro mean TPM) ===")
print(rep.pivot_table(index="gene_name", columns="cell_type", values=["author_tpm", "repro_tpm"]).round(1).to_string())
print("\nrepro positives outside author table:")
for ct in CT_ORDER:
    au = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_{FILES[ct]}_TPM.txt.gz", sep="\t").set_index("transcript_id")
    rcols = [f"{ct}_{i}" for i in range(1, 4)]
    outside = set(repro.index[(repro[rcols] > 50).any(axis=1)]) - set(au.index)
    print(" ", ct, len(outside))
