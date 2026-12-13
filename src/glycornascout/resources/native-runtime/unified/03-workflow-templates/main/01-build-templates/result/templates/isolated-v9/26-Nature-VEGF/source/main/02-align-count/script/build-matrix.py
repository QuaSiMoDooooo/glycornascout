#!/usr/bin/env python
"""Merge per-sample deduplicated counts into a transcript x sample matrix and
collect per-sample QC from the cutadapt/bowtie2 logs."""
from __future__ import annotations

import argparse
import os
import re

import pandas as pd


def parse_cutadapt(path: str) -> dict:
    out = {}
    if not os.path.exists(path):
        return out
    text = open(path, errors="replace").read()
    patterns = {
        "cutadapt_total_reads": r"Total reads processed:\s+([\d,]+)",
        "cutadapt_reads_with_adapter": r"Reads with adapters:\s+([\d,]+)",
        "cutadapt_too_short": r"Reads that were too short:\s+([\d,]+)",
        "cutadapt_written": r"Reads written \(passing filters\):\s+([\d,]+)",
    }
    for key, pat in patterns.items():
        m = re.search(pat, text)
        if m:
            out[key] = int(m.group(1).replace(",", ""))
    return out


def parse_bowtie2(path: str) -> dict:
    out = {}
    if not os.path.exists(path):
        return out
    text = open(path, errors="replace").read()
    patterns = {
        "bowtie2_reads": r"^\s*([\d,]+) reads; of these:",
        "bowtie2_aligned_0": r"([\d,]+) \([\d.]+%\) aligned 0 times",
        "bowtie2_aligned_1": r"([\d,]+) \([\d.]+%\) aligned exactly 1 time",
        "bowtie2_aligned_multi": r"([\d,]+) \([\d.]+%\) aligned >1 times",
        "bowtie2_overall_rate": r"([\d.]+)% overall alignment rate",
    }
    for key, pat in patterns.items():
        m = re.search(pat, text, re.MULTILINE)
        if m:
            v = m.group(1).replace(",", "")
            out[key] = float(v) if key.endswith("rate") else int(v)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--counts-dir", required=True)
    ap.add_argument("--mode", default="end")
    ap.add_argument("--transcripts", required=True)
    ap.add_argument("--log-dir", required=True)
    ap.add_argument("--expected-reads", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--qc-out", required=True)
    args = ap.parse_args()

    samples = pd.read_csv(args.samples, sep="\t")
    tx = pd.read_csv(args.transcripts, sep="\t")
    ids = tx["transcript_id"].tolist()

    mat = pd.DataFrame(0, index=ids, columns=samples["sample_id"].tolist(), dtype="int64")
    qc_rows = []
    expected = pd.read_csv(args.expected_reads, sep="\t").set_index("run_accession")["expected_reads"]

    for _, s in samples.iterrows():
        sid = s["sample_id"]
        path = os.path.join(args.counts_dir, f"{sid}.{args.mode}.counts.tsv")
        counts = {}
        if os.path.exists(path):
            df = pd.read_csv(path, sep="\t", header=None, names=["transcript_id", "count"])
            counts = dict(zip(df["transcript_id"], df["count"]))
        unknown = [k for k in counts if k not in mat.index]
        if unknown:
            raise SystemExit(f"{sid}: {len(unknown)} transcripts not in reference, e.g. {unknown[:3]}")
        for k, v in counts.items():
            mat.at[k, sid] = int(v)

        row = {
            "sample_id": sid,
            "condition": s["condition"],
            "replicate": s["replicate"],
            "run_accession": s["run_accession"],
            "expected_reads": int(expected.get(s["run_accession"], 0)),
            "count_total": int(mat[sid].sum()),
            "transcripts_detected": int((mat[sid] > 0).sum()),
        }
        ca_log = os.path.join(args.log_dir, f"{sid}.{args.mode}.cutadapt.log")
        if not os.path.exists(ca_log):
            ca_log = os.path.join(args.log_dir, f"{sid}.cutadapt.log")
        row.update(parse_cutadapt(ca_log))
        row.update(parse_bowtie2(os.path.join(args.log_dir, f"{sid}.{args.mode}.bowtie2.log")))
        qc_rows.append(row)

    mat.reset_index(names="transcript_id").to_csv(args.out, sep="\t", index=False)
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(args.qc_out, sep="\t", index=False)
    print(f"matrix: {mat.shape[0]} transcripts x {mat.shape[1]} samples -> {args.out}")
    print(f"QC -> {args.qc_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
