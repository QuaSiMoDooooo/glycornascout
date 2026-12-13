#!/usr/bin/env python
"""Summarise reads, dedup rate and pseudoalignment for the 15 reproduced samples."""
import json, re, os
import pandas as pd

WL = "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
smap = pd.read_csv(f"{WL}/metadata/sample-map.tsv", sep="\t")
design = pd.read_csv("/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/metadata/sample-design.tsv", sep="\t")
read_count = dict(zip(design["run"], design["read_count"]))
rows = []
for _, r in smap.iterrows():
    k = f"{WL}/data/kallisto/{r.srr}"
    f = f"{k}/run_info.json"
    if not os.path.exists(f):
        rows.append({"cell_type": r.cell_type, "rep": r.rep, "srr": r.srr,
                     "instrument": r.instrument, "status": "missing"}); continue
    info = json.load(open(f))
    log = f"{WL}/logs/{r.srr}.final.log"
    reads_in = reads_out = None
    if os.path.exists(log):
        txt = open(log, errors="ignore").read()
        m = re.search(r"Reads In:\s+(\d+)", txt)
        if m: reads_in = int(m.group(1))
        m = re.search(r"Reads Out:\s+(\d+)", txt)
        if m: reads_out = int(m.group(1))
    if reads_in is None:
        reads_in = read_count.get(r.srr, info.get("n_processed"))
    if reads_out is None:
        reads_out = info.get("n_processed")
    rows.append({
        "cell_type": r.cell_type, "rep": r.rep, "srr": r.srr, "instrument": r.instrument,
        "status": "ok",
        "input_reads": reads_in, "dedup_reads": reads_out,
        "dedup_rate": (1 - reads_out / reads_in) if reads_in and reads_out else None,
        "pseudoaligned_reads": info.get("n_pseudoaligned"),
        "pct_pseudoaligned": info.get("p_pseudoaligned"),
        "abundance_rows": sum(1 for _ in open(f"{k}/abundance.tsv")) - 1,
    })
out = pd.DataFrame(rows)
out.to_csv(f"{WL}/result/sample_summary.tsv", sep="\t", index=False)
print(out.to_string(index=False))
