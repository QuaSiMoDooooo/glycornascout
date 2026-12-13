#!/usr/bin/env python
"""Per-gene-type agreement between reproduced and author mouse surface TPM (cell-type mean)."""
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
RAW = "/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR"
FILES = {"B": "B", "T": "T", "HSPC": "H", "NK": "NK", "Monocyte": "Mono"}
smap = pd.read_csv(f"{WL}/metadata/sample-map.tsv", sep="\t")

rows = []
for ct, f in FILES.items():
    au = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_{f}_TPM.txt.gz", sep="\t").set_index("transcript_id")
    a = au.iloc[:, :3].astype(float).mean(axis=1)
    gtype = au["gene type"]
    srr = smap.loc[smap.cell_type == ct, "srr"].tolist()
    cols = []
    for s in srr:
        k = pd.read_csv(f"{WL}/data/kallisto/{s}/abundance.tsv", sep="\t")
        k["tid"] = k["target_id"].str.split("|").str[0]
        cols.append(k.set_index("tid")["tpm"].astype(float))
    b = pd.concat(cols, axis=1).mean(axis=1)
    j = pd.DataFrame({"a": a, "b": b}).dropna()
    j["gtype"] = gtype.reindex(j.index)
    for gt, sub in j.groupby("gtype"):
        if len(sub) < 20:
            continue
        rows.append({"cell_type": ct, "gene_type": gt, "n": len(sub),
                     "pearson_log2": pearsonr(np.log2(sub.a + 1), np.log2(sub.b + 1))[0],
                     "spearman": spearmanr(sub.a, sub.b)[0],
                     "median_ratio": float(np.median((sub.b + 0.01) / (sub.a + 0.01)))})
out = pd.DataFrame(rows)
out.to_csv(f"{WL}/result/gene_type_metrics.tsv", sep="\t", index=False)
print(out.sort_values(["cell_type", "n"], ascending=[True, False]).head(40).to_string(index=False))
