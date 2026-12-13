#!/usr/bin/env python
"""Compare per-sample reproduced counts with the counts implied by the
author's baseMean and log2FC.

For a two-group DESeq2 model with equal group sizes, if the normalized input
count is x and the IP/input ratio is r = 2^log2FC, then
baseMean = x(1+r)/2, so x = 2*baseMean/(1+r). This gives condition-specific
expected counts on the author's normalized scale. Correlations are
scale-invariant and therefore directly comparable to our raw UMI counts.
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy import stats


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--author-xlsx", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    counts = pd.read_csv(args.counts, sep="\t", index_col=0)
    samples = pd.read_csv(args.samples, sep="\t")
    auth = pd.read_excel(args.author_xlsx, sheet_name="All mapped RNAs, by transcript")
    auth = auth.dropna(subset=["transcript_id"]).set_index("transcript_id")

    rows = []
    for _, s in samples.iterrows():
        sid, cond = s["sample_id"], s["condition"]
        if cond == "input":
            bm, lfc = auth["baseMean_pI"], auth["log2FoldChange_pI"]
            r = 2 ** lfc
            exp = 2 * bm / (1 + r)
        elif cond == "vegf":
            bm, lfc = auth["baseMean_pI"], auth["log2FoldChange_pI"]
            r = 2 ** lfc
            exp = 2 * bm * r / (1 + r)
        else:
            bm, lfc = auth["baseMean_cI"], auth["log2FoldChange_cI"]
            r = 2 ** lfc
            exp = 2 * bm * r / (1 + r)

        ids = [t for t in exp.index if t in counts.index]
        ours = counts.loc[ids, sid].astype(float).values
        e = exp.loc[ids].astype(float).values
        ok = (ours > 0) & np.isfinite(e) & (e > 0)
        x, y = np.log2(ours[ok]), np.log2(e[ok])
        rows.append({
            "sample_id": sid,
            "condition": cond,
            "n": int(ok.sum()),
            "spearman": float(stats.spearmanr(x, y).statistic),
            "pearson": float(stats.pearsonr(x, y)[0]),
            "median_log2_ratio": float(np.median(x - y)),
        })

    out = pd.DataFrame(rows)
    out.to_csv(args.out, sep="\t", index=False)
    print(out.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
