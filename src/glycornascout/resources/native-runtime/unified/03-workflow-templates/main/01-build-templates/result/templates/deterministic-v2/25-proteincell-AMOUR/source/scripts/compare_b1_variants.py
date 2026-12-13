#!/usr/bin/env python
"""Compare full-depth B1 processing variants against the author's B rep1 TPM."""
import os, glob, json
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
RAW = "/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR"
au = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_B_TPM.txt.gz", sep="\t")
au = au.set_index("transcript_id")["mouse B cell rep1"].astype(float)
s3 = pd.read_excel(f"{RAW}/supplements/extracted/Table S3.xlsx", sheet_name="mouse_Surface RNA_Bcell")
s3ids = set(s3.iloc[:, 0])

rows = []
for d in sorted(glob.glob(f"{WL}/data/fulltest/k_*")):
    name = os.path.basename(d)[2:]
    f = f"{d}/abundance.tsv"
    if not os.path.exists(f):
        rows.append({"variant": name, "status": "missing"}); continue
    k = pd.read_csv(f, sep="\t")
    k["tid"] = k["target_id"].str.split("|").str[0]
    k = k.set_index("tid")["tpm"].astype(float)
    j = pd.DataFrame({"a": au, "b": k}).dropna()
    if len(j) < 100:
        rows.append({"variant": name, "status": "no_overlap"}); continue
    pos_a = set(j[j.a > 50].index); pos_b = set(j[j.b > 50].index)
    inter = pos_a & pos_b
    ri = json.load(open(f"{d}/run_info.json")) if os.path.exists(f"{d}/run_info.json") else {}
    rows.append({
        "variant": name, "status": "ok", "n_shared": len(j),
        "n_reads": ri.get("n_processed"),
        "pct_mapped": ri.get("p_pseudoaligned"),
        "pearson_log2": pearsonr(np.log2(j.a + 1), np.log2(j.b + 1))[0],
        "pearson_raw": pearsonr(j.a, j.b)[0],
        "spearman": spearmanr(j.a, j.b)[0],
        "author_pos": len(pos_a), "repro_pos": len(pos_b),
        "overlap": len(inter),
        "precision": len(inter) / max(1, len(pos_b)),
        "recall": len(inter) / max(1, len(pos_a)),
        "f1": 2 * len(inter) / max(1, len(pos_a) + len(pos_b)),
        "s3_overlap": len(pos_b & s3ids),
        "s3_recall": len(pos_b & s3ids) / max(1, len(s3ids)),
        "top100_overlap": len(set(j.nlargest(100, "a").index) & set(j.nlargest(100, "b").index)),
    })
out = pd.DataFrame(rows)
out.to_csv(f"{WL}/result/b1_variant_metrics.tsv", sep="\t", index=False)
print(out.to_string(index=False))
