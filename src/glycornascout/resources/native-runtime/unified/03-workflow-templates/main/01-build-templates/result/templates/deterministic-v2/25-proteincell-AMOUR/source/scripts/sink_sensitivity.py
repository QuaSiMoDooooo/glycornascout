#!/usr/bin/env python
"""Sensitivity of the comparison to adapter-sink pseudogenes (Gm19220/Gm12895/Gm12896/AY036118).

The raw kallisto TPM is the primary result. This script recomputes per-sample metrics after
dropping the four sink transcripts and renormalising each sample to 1e6 TPM, to show how much
of the residual difference is attributable to this one artefact.
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
RAW = "/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR"
SINKS = {"ENSMUST00000222682.2", "ENSMUST00000118430.2", "ENSMUST00000122214.2", "ENSMUST00000205406.2"}
FILES = {"B": "B", "T": "T", "HSPC": "H", "NK": "NK", "Monocyte": "Mono"}
smap = pd.read_csv(f"{WL}/metadata/sample-map.tsv", sep="\t")
rows = []
for _, r in smap.iterrows():
    au = pd.read_csv(f"{RAW}/geo/GSE252429/GSE252429_mouse_surface_{FILES[r.cell_type]}_TPM.txt.gz", sep="\t").set_index("transcript_id")
    a = au[r.cell_type if r.cell_type != "Monocyte" else "monocyte"].copy() if False else None
    # column name from the sample map rep
    cols = {"B": "mouse B cell rep", "T": "mouse T cell rep", "HSPC": "mouse HSPC rep",
            "NK": "mouse NK rep", "Monocyte": "monocyte"}[r.cell_type]
    col = f"{cols}{r.rep}" if r.cell_type != "Monocyte" else f"monocyte{r.rep}"
    a = au[col].astype(float)
    if not os.path.exists(f"{WL}/data/kallisto/{r.srr}/abundance.tsv"):
        continue
    k = pd.read_csv(f"{WL}/data/kallisto/{r.srr}/abundance.tsv", sep="\t")
    k["tid"] = k["target_id"].str.split("|").str[0]
    b = k.set_index("tid")["tpm"].astype(float)
    j = pd.DataFrame({"a": a, "b": b}).dropna()
    j_ns = j.drop(index=[x for x in SINKS if x in j.index])
    b_ns = j_ns.b / j_ns.b.sum() * 1e6
    for label, bb, idx in [("raw", j.b, j), ("drop_sink", b_ns, j_ns)]:
        pa = set(idx.index[idx.a > 50]); pb = set(idx.index[bb > 50]); inter = pa & pb
        rows.append({"sample": f"{r.cell_type}_{r.rep}", "srr": r.srr, "variant": label,
                     "pearson_log2": pearsonr(np.log2(idx.a + 1), np.log2(bb + 1))[0],
                     "spearman": spearmanr(idx.a, bb)[0],
                     "author_pos": len(pa), "repro_pos": len(pb), "overlap": len(inter),
                     "precision": len(inter) / max(1, len(pb)),
                     "recall": len(inter) / max(1, len(pa)),
                     "f1": 2 * len(inter) / max(1, len(pa) + len(pb)),
                     "sink_tpm_sum": float(j.b.reindex(list(SINKS)).sum())})
out = pd.DataFrame(rows)
out.to_csv(f"{WL}/result/sink_exclusion_sensitivity.tsv", sep="\t", index=False)
piv = out.pivot_table(index="sample", columns="variant", values=["pearson_log2", "f1", "recall", "precision"])
print(piv.round(3).to_string())
print("\nmedian F1 raw=", round(out[out.variant == "raw"].f1.median(), 3),
      " drop_sink=", round(out[out.variant == "drop_sink"].f1.median(), 3))
