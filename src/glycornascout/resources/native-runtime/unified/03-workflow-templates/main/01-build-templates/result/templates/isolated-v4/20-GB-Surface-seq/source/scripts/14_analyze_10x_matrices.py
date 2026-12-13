#!/usr/bin/env python3
"""Cell-level summary of the GSE150237 isFISH 10x matrices.

The paper used Cell Ranger + Seurat + SingleCellNet. Cell Ranger and the
SingleCellNet training data are not available in the glycorna environment, so
this script verifies the deposited matrices (cell numbers, UMI content and
marker expression) rather than re-running the single-cell classification.

Usage: 14_analyze_10x_matrices.py <author_processed_dir> <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def load_group(indir, prefix):
    mtx = indir / f"{prefix}_matrix.mtx.gz"
    barcodes = indir / f"{prefix}_barcodes.tsv.gz"
    features = indir / f"{prefix}_features.tsv.gz"
    mat = scipy.io.mmread(mtx)  # genes x cells
    if not sp.issparse(mat):
        mat = sp.csr_matrix(mat)
    mat = mat.tocsr()
    bc = pd.read_csv(barcodes, header=None)[0].astype(str).values
    ft = pd.read_csv(features, header=None, sep="\t")
    if mat.shape != (ft.shape[0], bc.shape[0]):
        raise SystemExit(f"dimension mismatch for {prefix}: {mat.shape}")
    return mat.T.tocsr(), bc, ft


def summarize(mat, bc, ft, label, markers, mono_markers, lymph_markers):
    """mat: cells x genes CSR."""
    total = np.asarray(mat.sum(axis=1)).ravel()
    ngene = np.asarray((mat > 0).sum(axis=1)).ravel()
    symbols = ft[1].astype(str).values
    rec = {
        "group": label,
        "n_cells": mat.shape[0],
        "n_genes_features": mat.shape[1],
        "total_umis": int(total.sum()),
        "median_umis_per_cell": float(np.median(total)),
        "mean_umis_per_cell": float(total.mean()),
        "median_genes_per_cell": float(np.median(ngene)),
        "cells_ge_200_genes": int((ngene >= 200).sum()),
        "cells_ge_500_genes": int((ngene >= 500).sum()),
        "cells_ge_500_umis": int((total >= 500).sum()),
        "cells_ge_1000_umis": int((total >= 1000).sum()),
    }
    scale = 1e4 / np.maximum(total, 1)
    for sym in markers:
        idx = np.where(symbols == sym)[0]
        if len(idx) == 0:
            rec[f"{sym}_pct_cells_gt0"] = np.nan
            rec[f"{sym}_mean_log1p_cpm10k"] = np.nan
            continue
        col = np.asarray(mat[:, idx[0]].todense()).ravel()
        col = np.log1p(col * scale)
        rec[f"{sym}_pct_cells_gt0"] = float(100 * (col > 0).mean())
        rec[f"{sym}_mean_log1p_cpm10k"] = float(col.mean())

    def module_score(genes):
        idx = [np.where(symbols == g)[0][0] for g in genes if (symbols == g).any()]
        if not idx:
            return np.zeros(mat.shape[0])
        sub = np.asarray(mat[:, idx].todense(), dtype=float)
        sub = np.log1p(sub * scale[:, None])
        return sub.mean(axis=1)

    mono_score = module_score(mono_markers)
    lymph_score = module_score(lymph_markers)
    max_score = np.maximum(mono_score, lymph_score)
    cls = np.where(max_score < 0.2, "other",
                   np.where(mono_score >= lymph_score, "monocyte", "lymphocyte"))
    for name in ("monocyte", "lymphocyte", "other"):
        rec[f"pct_{name}"] = float(100 * (cls == name).mean())
    for thr in (0.5, 1.0, 2.0):
        rec[f"pct_monocyte_score_gt_{thr}"] = float(
            100 * ((mono_score > thr) & (mono_score >= lymph_score)).mean())
    rec["mean_monocyte_score"] = float(mono_score.mean())
    rec["mean_lymphocyte_score"] = float(lymph_score.mean())
    return rec, total, ngene


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    indir, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    markers = ["CD14", "LYZ", "CD3E", "CD8A", "NKG7", "MS4A1", "FCGR3A", "FCER1A"]
    mono_markers = ["CD14", "LYZ", "FCGR3A", "FCER1A", "S100A8", "S100A9", "CTSS", "HLA-DRA"]
    lymph_markers = ["CD3D", "CD3E", "CD8A", "NKG7", "GNLY", "MS4A1", "CD79A", "CD19"]
    rows = []
    for prefix, label in [("GSM4543831_FlowPositive", "isFISH_positive"),
                          ("GSM4543832_FlowNegative", "isFISH_negative")]:
        mat, bc, ft = load_group(indir, prefix)
        rec, total, ngene = summarize(mat, bc, ft, label, markers,
                                      mono_markers, lymph_markers)
        rows.append(rec)
        pd.DataFrame({"barcode": bc, "total_umis": total, "genes_detected": ngene}
                     ).to_csv(outdir / f"{label}_cell_stats.tsv", sep="\t", index=False)
    summary = pd.DataFrame(rows)
    summary.to_csv(outdir / "10x_cell_summary.tsv", sep="\t", index=False)
    print(summary.T.to_string())


if __name__ == "__main__":
    main()
