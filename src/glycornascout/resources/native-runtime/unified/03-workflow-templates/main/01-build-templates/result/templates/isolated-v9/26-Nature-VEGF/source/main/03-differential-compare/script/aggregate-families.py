#!/usr/bin/env python
"""Aggregate transcript-level RIP results into ncRNA families.

The family labels are normalised from the `product` attribute of the custom
m6A-SACseq reference; the rules below reproduce exactly the 235 family names of
the author's "RIP hits, by ncRNA family" table when applied to the author's own
transcript-level statistics (see README, section on family aggregation).

A family's summary uses only transcripts that are transcript-level RIP hits
(TP) with padj_pI < 0.05, weighted by baseMean_pI:

    avg_log2FC_pI   = sum(w * log2FC_pI) / sum(w)
    avg_log10padj   = sum(w * -log10(padj_pI)) / sum(w)
    combined_zscore = sum(w * z_centered) / sqrt(sum(w^2))
"""
from __future__ import annotations

import argparse
import math
import re

import pandas as pd


def parse_header(header: str) -> dict:
    def attr(key: str) -> str:
        m = re.search(rf"{key}=([^;\]]+)", header)
        return m.group(1) if m else ""

    return {
        "transcript_id": header.split()[0],
        "type": attr("type"),
        "gene_name": attr("geneName"),
        "product": attr("product"),
        "location": attr("location"),
    }


def read_reference(path: str) -> pd.DataFrame:
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                rows.append(parse_header(line[1:].strip()))
    return pd.DataFrame(rows)


def family_name(row) -> str:
    p = row["product"]
    g = row["gene_name"]
    t = row["type"]
    loc = row["location"]

    if not p:
        return ""

    if t == "tRNA":
        if "NC_012920" in loc:  # mitochondrial contig
            return "mt-" + p
        m = re.match(r"TR[A-Z]-(.+?)\d+$", g or "")
        return f"{p}-{m.group(1)}" if m else p

    if p.startswith("RNA, "):
        q = p[5:]
        m = re.match(r"^(U4atac|U6atac) small nuclear", q)
        if m:
            return f"{m.group(1)} small nuclear (U12-dependent splicing) RNA"
        m = re.match(r"^(?:variant )?(U\d+[A-Za-z]*) small nuclear(?: .*)?$", q)
        if m:
            return f"{m.group(1)} small nuclear RNA"
        m = re.match(r"^(U\d+[A-Za-z]*) small nucleolar$", q)
        if m:
            if m.group(1) in ("U3", "U13"):
                return f"small nucleolar RNA {m.group(1)}"
            return f"{m.group(1)} small nucleolar RNA"
        m = re.match(r"^(5\.8S|5S) ribosomal(?: RNA)?(?: .*)?$", q)
        if m:
            return f"{m.group(1)} ribosomal RNA"
        return p

    m = re.match(r"^(U\d+[A-Za-z]*) spliceosomal RNA$", p)
    if m:
        return f"{m.group(1)} small nuclear RNA"
    m = re.match(r"^(U3|U13) small nucleolar RNA$", p)
    if m:
        return f"small nucleolar RNA {m.group(1)}"
    m = re.match(r"^(U4atac|U6atac) small nuclear RNA$", p)
    if m:
        return f"{m.group(1)} small nuclear (U12-dependent splicing) RNA"
    m = re.match(r"^microRNA (\d+)(?:-\d+)?$", p)
    if m:
        return f"microRNA {m.group(1)}"
    m = re.match(r"^(.*?)7SL\d+$", p)
    if m:
        return f"{m.group(1)}7SL"
    if p.startswith("small nucleolar RNA, ") and " box " in p:
        m = re.match(r"^(small nucleolar RNA, (?:C/D|H/ACA) box \S+?)-\d+$", p)
        if m:
            return m.group(1)
    return p


def aggregate(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["weight"] = df["baseMean_pI"]
    df["neglog10padj"] = -df["padj_pI"].apply(math.log10)
    df["w_lfc"] = df["weight"] * df["log2FoldChange_pI"]
    df["w_padj"] = df["weight"] * df["neglog10padj"]
    df["w_z"] = df["weight"] * df["z_centered"]
    df["w2"] = df["weight"] ** 2
    g = df.groupby("family", sort=False)
    out = pd.DataFrame({
        "n_transcripts": g.size(),
        "sum_w": g["weight"].sum(),
        "sum_w2": g["w2"].sum(),
    })
    out["avg_log2FC_pI"] = g["w_lfc"].sum() / out["sum_w"]
    out["avg_log10padj"] = g["w_padj"].sum() / out["sum_w"]
    out["combined_zscore"] = g["w_z"].sum() / out["sum_w2"].apply(math.sqrt)
    out = out.drop(columns=["sum_w", "sum_w2"]).reset_index()
    out = out.sort_values("combined_zscore", ascending=False)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference", required=True, help="reference FASTA")
    ap.add_argument("--combined", required=True, help="deseq2-combined.tsv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    ref = read_reference(args.reference)
    ref["family"] = ref.apply(family_name, axis=1)

    res = pd.read_csv(args.combined, sep="\t")
    df = res.merge(ref[["transcript_id", "type", "product", "family"]],
                   on="transcript_id", how="left")

    # The paper excludes long rRNAs (18S, 28S, 45S) from normalization; the
    # author's family table also contains 5S/5.8S but no long-rRNA families.
    long_rrna = df["product"].str.contains("18S|28S|45S", case=False, na=False)
    df = df[~long_rrna].copy()

    tp = df[(df["TP"] == True) & (df["padj_pI"] < 0.05)].copy()  # noqa: E712
    fam = aggregate(tp)

    import os
    os.makedirs(args.outdir, exist_ok=True)
    df.to_csv(os.path.join(args.outdir, "transcript-family-map.tsv"),
              sep="\t", index=False)
    fam.to_csv(os.path.join(args.outdir, "family-hits.tsv"),
               sep="\t", index=False)
    print(f"TP transcripts with padj_pI<0.05: {len(tp)}")
    print(f"families: {len(fam)} -> {args.outdir}/family-hits.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
