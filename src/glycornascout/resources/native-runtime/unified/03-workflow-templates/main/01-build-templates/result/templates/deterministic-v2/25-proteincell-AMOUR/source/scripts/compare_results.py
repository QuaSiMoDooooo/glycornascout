#!/usr/bin/env python
"""Compare reproduced AMOUR mouse surface-RNA TPM with the author's original results.

Inputs
  metadata/sample-map.tsv
  data/kallisto/<SRR>/abundance.tsv
  rawdata .../geo/GSE252429/GSE252429_mouse_surface_{B,T,H,NK,Mono}_TPM.txt.gz
  rawdata .../supplements/extracted/Table S3.xlsx

Outputs (result/, figure/)
  per-sample metrics, cell-type metrics, replicate reproducibility,
  positive-hit sets, correlation matrices, summary.json, figures.
"""
import os, json, argparse
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, linregress

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
RAW = "/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR"
RES = f"{WL}/result"
FIG = f"{WL}/figure"
os.makedirs(RES, exist_ok=True); os.makedirs(FIG, exist_ok=True)

COL = {"purple": "#83639f", "orange": "#ea7827", "red": "#c22f2f",
       "green": "#449945", "blue": "#1f70a9", "grey": "#6b6b6b"}
CT_ORDER = ["B", "T", "HSPC", "NK", "Monocyte"]
CT_COL = dict(zip(CT_ORDER, [COL["blue"], COL["orange"], COL["purple"], COL["green"], COL["red"]]))
AUTHOR_FILE = {"B": "B", "T": "T", "HSPC": "H", "NK": "NK", "Monocyte": "Mono"}
AUTHOR_SHEET = {"B": "mouse_Surface RNA_Bcell", "T": "mouse_Surface RNA_Tcell",
                "HSPC": "mouse_Surface RNA_Hspc", "NK": "mouse_SurfaceRNA_NK",
                "Monocyte": "mouse_Surface RNA_monocyte"}

S3_CACHE = {}
def s3_ids(ct):
    if ct not in S3_CACHE:
        t = pd.read_excel(f"{RAW}/supplements/extracted/Table S3.xlsx", sheet_name=AUTHOR_SHEET[ct])
        S3_CACHE[ct] = set(t.iloc[:, 0])
    return S3_CACHE[ct]

ap = argparse.ArgumentParser()
ap.add_argument("--method", default="tg")
ap.add_argument("--require-all", action="store_true", help="fail if any of the 15 samples is missing")
args = ap.parse_args()

smap = pd.read_csv(f"{WL}/metadata/sample-map.tsv", sep="\t")
smap["key"] = smap["cell_type"] + "_" + smap["rep"].astype(str)

# ---------- author matrices ----------
author_cols, author_tables = {}, {}
for ct, f in AUTHOR_FILE.items():
    df = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_{f}_TPM.txt.gz", sep="\t")
    author_tables[ct] = df
    for i in range(3):
        author_cols[(ct, i + 1)] = df.columns[1 + i]
author = None
for ct, df in author_tables.items():
    sub = df.set_index("transcript_id").iloc[:, :3]
    sub.columns = [f"{ct}_{i+1}" for i in range(3)]
    author = sub if author is None else author.join(sub, how="outer")
gene_id = {}
for df in author_tables.values():
    for tid, gid in zip(df["transcript_id"], df["gene_id"]):
        gene_id.setdefault(tid, gid)
gene_id = pd.Series(gene_id, name="gene_id")

# ---------- reproduced matrix ----------
repro_cols, missing = {}, []
for _, r in smap.iterrows():
    f = f"{WL}/data/kallisto/{r.srr}/abundance.tsv"
    if not os.path.exists(f):
        missing.append(r.srr); continue
    k = pd.read_csv(f, sep="\t")
    k["tid"] = k["target_id"].str.split("|").str[0]
    repro_cols[f"{r.cell_type}_{r.rep}"] = k.set_index("tid")["tpm"].astype(float)
if missing:
    print("WARNING missing samples:", missing)
    if args.require_all:
        raise SystemExit("missing samples: " + ",".join(missing))
repro = pd.DataFrame(repro_cols)

# ---------- per-sample metrics ----------
rows = []
for _, r in smap.iterrows():
    key = f"{r.cell_type}_{r.rep}"
    if key not in repro.columns:
        continue
    a = author[key]; b = repro[key]
    j = pd.DataFrame({"a": a, "b": b}).dropna()
    pos_a = set(j[j.a > 50].index); pos_b = set(j[j.b > 50].index)
    inter = pos_a & pos_b
    s3ids = s3_ids(r.cell_type)
    lr = linregress(np.log2(j.a + 1), np.log2(j.b + 1))
    gj = j.join(gene_id).groupby("gene_id")[["a", "b"]].sum()
    rows.append({
        "sample": key, "srr": r.srr, "cell_type": r.cell_type, "rep": r.rep,
        "n_shared": len(j),
        "pearson_log2": pearsonr(np.log2(j.a + 1), np.log2(j.b + 1))[0],
        "pearson_raw": pearsonr(j.a, j.b)[0],
        "spearman": spearmanr(j.a, j.b)[0],
        "slope_log2": lr.slope, "intercept_log2": lr.intercept,
        "median_ratio": float(np.median((j.b + 0.01) / (j.a + 0.01))),
        "author_pos_any50_sample": len(pos_a), "repro_pos_any50_sample": len(pos_b),
        "pos_overlap": len(inter),
        "pos_precision": len(inter) / max(1, len(pos_b)),
        "pos_recall": len(inter) / max(1, len(pos_a)),
        "pos_f1": 2 * len(inter) / max(1, len(pos_a) + len(pos_b)),
        "pos_jaccard": len(inter) / max(1, len(pos_a | pos_b)),
        "s3_size": len(s3ids),
        "repro_in_s3": len(pos_b & s3ids),
        "s3_recall": len(pos_b & s3ids) / max(1, len(s3ids)),
        "top100_overlap": len(set(j.nlargest(100, "a").index) & set(j.nlargest(100, "b").index)),
        "gene_pearson_log2": pearsonr(np.log2(gj.a + 1), np.log2(gj.b + 1))[0],
        "gene_spearman": spearmanr(gj.a, gj.b)[0],
    })
per_sample = pd.DataFrame(rows)
per_sample.to_csv(f"{RES}/per_sample_metrics.tsv", sep="\t", index=False)

# ---------- cell-type level ----------
ct_rows, means_repro, means_author, hits = [], {}, {}, []
for ct in CT_ORDER:
    cols = [f"{ct}_{i}" for i in range(1, 4)]
    if not all(c in repro.columns for c in cols):
        continue
    aa = author[cols].mean(axis=1)
    bb = repro[cols].mean(axis=1)
    j = pd.DataFrame({"a": aa, "b": bb}).dropna()
    pos_a = set(author.index[(author[cols] > 50).any(axis=1)]) & set(j.index)
    pos_b = set(repro.index[(repro[cols] > 50).any(axis=1)]) & set(j.index)
    s3ids = s3_ids(ct)
    inter = pos_a & pos_b
    ct_rows.append({
        "cell_type": ct, "n_shared": len(j),
        "pearson_log2_mean": pearsonr(np.log2(j.a + 1), np.log2(j.b + 1))[0],
        "spearman_mean": spearmanr(j.a, j.b)[0],
        "author_any50": len(pos_a), "repro_any50": len(pos_b),
        "author_mean50": int((j.a > 50).sum()), "repro_mean50": int((j.b > 50).sum()),
        "overlap_any50": len(inter),
        "precision": len(inter) / max(1, len(pos_b)),
        "recall": len(inter) / max(1, len(pos_a)),
        "f1": 2 * len(inter) / max(1, len(pos_a) + len(pos_b)),
        "tableS3_size": len(s3ids),
        "repro_in_s3": len(pos_b & s3ids),
        "tableS3_recall": len(pos_b & s3ids) / max(1, len(s3ids)),
        "s3_in_repro": len(s3ids & pos_b),
        "top150_overlap": len(set(j.nlargest(150, "a").index) & set(j.nlargest(150, "b").index)),
    })
    means_repro[ct] = bb; means_author[ct] = aa
    for c in cols:
        hits.append(pd.DataFrame({"cell_type": ct, "reproduced": True, "sample": c,
                                  "transcript_id": repro.index, "tpm": repro[c].values}))
    hits.append(pd.DataFrame({"cell_type": ct, "reproduced": False, "sample": cols[0],
                              "transcript_id": author.index, "tpm": aa.values}))
cell_metrics = pd.DataFrame(ct_rows)
cell_metrics.to_csv(f"{RES}/celltype_metrics.tsv", sep="\t", index=False)

# ---------- replicate reproducibility ----------
rep_rows = []
for ct in CT_ORDER:
    for src, mat in [("repro", repro), ("author", author)]:
        cols = [f"{ct}_{i}" for i in range(1, 4) if f"{ct}_{i}" in mat.columns]
        for i in range(len(cols)):
            for j2 in range(i + 1, len(cols)):
                x = pd.DataFrame({"x": mat[cols[i]], "y": mat[cols[j2]]}).dropna()
                rep_rows.append({"cell_type": ct, "source": src,
                                 "pair": f"{cols[i]}-{cols[j2]}",
                                 "pearson_raw": pearsonr(x.x, x.y)[0],
                                 "pearson_log2": pearsonr(np.log2(x.x + 1), np.log2(x.y + 1))[0],
                                 "spearman": spearmanr(x.x, x.y)[0]})
rep_df = pd.DataFrame(rep_rows)
rep_df.to_csv(f"{RES}/replicate_metrics.tsv", sep="\t", index=False)

# ---------- 15-sample correlation matrices ----------
def corr_matrix(mat):
    cols = [c for c in mat.columns if c.split("_")[0] in CT_ORDER]
    return mat[cols].corr(method="pearson")
corr_repro = corr_matrix(np.log2(repro + 1))
corr_author = corr_matrix(np.log2(author + 1))
corr_repro.to_csv(f"{RES}/correlation_matrix_repro.tsv", sep="\t")
corr_author.to_csv(f"{RES}/correlation_matrix_author.tsv", sep="\t")

# ---------- save matrices and hits ----------
repro_out = repro.copy(); repro_out.index.name = "transcript_id"
repro_out.to_csv(f"{RES}/reproduced_tpm_matrix.tsv.gz", sep="\t", compression="gzip")
author_out = author.copy(); author_out.index.name = "transcript_id"
author_out.to_csv(f"{RES}/author_tpm_matrix.tsv.gz", sep="\t", compression="gzip")
if hits:
    pd.concat(hits, ignore_index=True).to_csv(f"{RES}/positive_hits_long.tsv.gz", sep="\t", compression="gzip", index=False)

# ---------- summary ----------
summary = {
    "method": args.method,
    "samples_reproduced": int(len(repro.columns)),
    "samples_missing": missing,
    "reference": "GENCODE mouse vM33 (GRCm39), gencode.vM33.transcripts.fa",
    "per_sample_pearson_log2_median": float(per_sample.pearson_log2.median()),
    "per_sample_pearson_log2_min": float(per_sample.pearson_log2.min()),
    "per_sample_pearson_log2_max": float(per_sample.pearson_log2.max()),
    "per_sample_spearman_median": float(per_sample.spearman.median()),
    "per_sample_pos_f1_median": float(per_sample.pos_f1.median()),
    "per_sample_s3_recall_median": float(per_sample.s3_recall.median()),
    "celltype_f1_median": float(cell_metrics.f1.median()) if len(cell_metrics) else None,
    "celltype_pearson_log2_median": float(cell_metrics.pearson_log2_mean.median()) if len(cell_metrics) else None,
    "repro_replicate_pearson_raw_min": float(rep_df[rep_df.source == "repro"].pearson_raw.min()),
    "repro_replicate_pearson_raw_max": float(rep_df[rep_df.source == "repro"].pearson_raw.max()),
    "author_replicate_pearson_raw_min": float(rep_df[rep_df.source == "author"].pearson_raw.min()),
    "author_replicate_pearson_raw_max": float(rep_df[rep_df.source == "author"].pearson_raw.max()),
}
json.dump(summary, open(f"{RES}/summary.json", "w"), indent=2)
print(json.dumps(summary, indent=2))

# ---------- figures ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.dpi": 300, "pdf.fonttype": 42})

# Fig 1: per cell-type scatter (rep1)
fig, axes = plt.subplots(1, 5, figsize=(15, 3.2))
for ax, ct in zip(axes, CT_ORDER):
    c = f"{ct}_1"
    if c not in repro.columns:
        ax.set_visible(False); continue
    j = pd.DataFrame({"a": author[c], "b": repro[c]}).dropna()
    ax.hexbin(np.log10(j.a + 1), np.log10(j.b + 1), gridsize=60, cmap="Purples", mincnt=1, linewidths=0)
    lim = max(np.log10(j.a + 1).max(), np.log10(j.b + 1).max())
    ax.plot([0, lim], [0, lim], ls="--", lw=0.8, color=COL["orange"])
    r = pearsonr(np.log2(j.a + 1), np.log2(j.b + 1))[0]
    ax.set_title(f"{ct} rep1\nlog2 Pearson = {r:.3f}", fontsize=9)
    ax.set_xlabel("Author TPM (log10)"); ax.set_ylabel("Reproduced TPM (log10)")
fig.tight_layout(); fig.savefig(f"{FIG}/fig1_tpm_scatter_rep1.png"); plt.close(fig)

# Fig 2: per-sample metrics
fig, ax = plt.subplots(figsize=(9, 3.2))
ps = per_sample.copy()
x = np.arange(len(ps))
ax.bar(x - 0.2, ps.pearson_log2, 0.4, color=COL["blue"], label="Pearson log2(TPM+1)")
ax.bar(x + 0.2, ps.spearman, 0.4, color=COL["orange"], label="Spearman")
ax.set_xticks(x); ax.set_xticklabels(ps["sample"], rotation=60, ha="right", fontsize=7)
ax.set_ylim(0, 1); ax.set_ylabel("Correlation"); ax.legend(frameon=False, fontsize=7, ncol=2)
for i, v in enumerate(ps.pos_f1):
    ax.text(i, 0.02, f"F1={v:.2f}", rotation=90, fontsize=6, color=COL["grey"], ha="center")
fig.tight_layout(); fig.savefig(f"{FIG}/fig2_per_sample_metrics.png"); plt.close(fig)

# Fig 3: replicate correlation heatmaps
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for ax, mat, title in [(axes[0], corr_repro, "Reproduced"), (axes[1], corr_author, "Author")]:
    im = ax.imshow(mat.values, vmin=0.7, vmax=1, cmap="Purples")
    ax.set_xticks(range(len(mat.columns))); ax.set_yticks(range(len(mat.columns)))
    ax.set_xticklabels(mat.columns, rotation=90, fontsize=6); ax.set_yticklabels(mat.columns, fontsize=6)
    ax.set_title(title)
    for i in range(len(mat)):
        for j2 in range(len(mat)):
            ax.text(j2, i, f"{mat.values[i, j2]:.2f}", ha="center", va="center", fontsize=4.5)
fig.colorbar(im, ax=axes, shrink=0.7, label="Pearson log2(TPM+1)")
fig.savefig(f"{FIG}/fig3_replicate_correlation_heatmap.png", bbox_inches="tight"); plt.close(fig)

# Fig 4: positive-hit overlap per cell type
if len(cell_metrics):
    fig, ax = plt.subplots(figsize=(6, 3.2))
    x = np.arange(len(cell_metrics))
    ax.bar(x - 0.25, cell_metrics.author_any50, 0.5, color=COL["grey"], label="Author any-rep TPM>50")
    ax.bar(x + 0.25, cell_metrics.repro_any50, 0.5, color=COL["purple"], label="Reproduced any-rep TPM>50")
    ax.bar(x + 0.25, cell_metrics.overlap_any50, 0.5, color=COL["orange"], label="Overlap")
    ax.set_xticks(x); ax.set_xticklabels(cell_metrics.cell_type)
    ax.set_ylabel("Transcripts"); ax.legend(frameon=False, fontsize=7)
    for i, r in cell_metrics.iterrows():
        ax.text(i, max(r.author_any50, r.repro_any50) * 1.02, f"F1={r.f1:.2f}", ha="center", fontsize=7)
    fig.tight_layout(); fig.savefig(f"{FIG}/fig4_positive_overlap.png"); plt.close(fig)

# Fig 5: cell-type mean-profile PCA (repro vs author)
if len(means_repro) >= 2:
    def pca(mat):
        X = np.log2(np.array([mat[c].values for c in CT_ORDER if c in mat]) + 1).T
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
        X = X - X.mean(0); U, S, Vt = np.linalg.svd(X, full_matrices=False)
        return U[:, :2] * S[:2], S
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, mat, title in [(axes[0], means_repro, "Reproduced"), (axes[1], means_author, "Author")]:
        coords, S = pca(mat)
        for i, ct in enumerate([c for c in CT_ORDER if c in mat]):
            ax.scatter(coords[i, 0], coords[i, 1], s=60, color=CT_COL[ct], label=ct)
            ax.annotate(ct, coords[i], xytext=(4, 4), textcoords="offset points", fontsize=8)
        ax.set_title(f"{title} (cell-type mean TPM)"); ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(f"{FIG}/fig5_celltype_pca.png"); plt.close(fig)

print("done")
