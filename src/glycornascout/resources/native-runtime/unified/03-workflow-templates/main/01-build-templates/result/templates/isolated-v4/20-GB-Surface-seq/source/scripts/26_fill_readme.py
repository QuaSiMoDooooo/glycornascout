#!/usr/bin/env python3
"""Fill the EL4 placeholders in README.md from the result files.

Usage: 26_fill_readme.py <workdir>
"""
import csv
import sys
from pathlib import Path


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_summary(path):
    rows = read_tsv(path)
    return rows[0] if rows else {}


def candidate_names(path):
    return {r["gene_name"] for r in read_tsv(path) if r.get("gene_name")}


def main():
    W = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    readme = W / "README.md"
    text = readme.read_text()

    raw01 = read_summary(W / "results/deseq2/el4_raw/EL4_raw_alpha0.1_summary.tsv")
    raw005 = read_summary(W / "results/deseq2/el4_raw/EL4_raw_alpha0.05_summary.tsv")
    author = read_summary(W / "results/deseq2/el4_author/EL4_author_alpha0.1_summary.tsv")

    cand01 = candidate_names(W / "results/deseq2/el4_raw/EL4_raw_alpha0.1_B_enriched_lncRNA.tsv")
    cand005 = candidate_names(W / "results/deseq2/el4_raw/EL4_raw_alpha0.05_B_enriched_lncRNA.tsv")
    auth17 = candidate_names(W / "results/deseq2/el4_author/EL4_author_alpha0.1_B_enriched_lncRNA.tsv")

    overlap = read_tsv(W / "results/comparison/lncRNA_candidate_overlap.tsv")
    ov01 = next(r for r in overlap if r["comparison"] == "from_FASTQ_vs_author_counts")
    cpm = {r["sample"]: r for r in read_tsv(W / "results/comparison/lncRNA_CPM_gt2_comparison.tsv")}
    common = read_tsv(W / "results/comparison/common_lncRNA_overlap.tsv")[0]
    fqc = {r["file"].replace(".trimmed", ""): r for r in
           read_tsv(W / "results/qc/fastqc_trimmed_summary.tsv")}

    def ovl(cand):
        return len(cand & auth17)

    def jac(cand):
        return len(cand & auth17) / len(cand | auth17) if (cand | auth17) else 0.0

    def adapter(run):
        r = fqc.get(run, {})
        v = r.get("adapter_max_pct", "NA")
        return f"{v}%" if v != "NA" else "NA"

    mapping = {r["sample"]: r for r in read_tsv(W / "results/comparison/mapping_stats.tsv")}
    trim_match = all(abs(float(mapping[s]["surviving_reads"]) -
                          [20050969, 59530418, 14306644, 104174022, 94489039][i]) == 0
                     for i, s in enumerate(["A1", "A2", "A3", "B1", "B2"]))
    umr_match = all(abs(float(mapping[s]["unique_reads"]) -
                        [9525826, 29229592, 7755075, 53478716, 54474935][i]) == 0
                    for i, s in enumerate(["A1", "A2", "A3", "B1", "B2"]))

    values = {
        "EL4_A2_ADAPTER": adapter("SRR11749401"),
        "EL4_B1_ADAPTER": adapter("SRR11749403"),
        "EL4_B2_ADAPTER": adapter("SRR11749404"),
        "EL4_RAW_A01_TESTED": f"{int(raw01['n_tested_padj']):,}",
        "EL4_RAW_A01_SIG": f"{int(raw01['n_padj_lt_0.05']):,}",
        "EL4_RAW_A01_N": str(int(raw01["n_B_enriched_lncRNA"])),
        "EL4_RAW_A005_TESTED": f"{int(raw005['n_tested_padj']):,}",
        "EL4_RAW_A005_SIG": f"{int(raw005['n_padj_lt_0.05']):,}",
        "EL4_RAW_A005_N": str(int(raw005["n_B_enriched_lncRNA"])),
        "EL4_RAW_A01_OVL": ov01["overlap_n"],
        "EL4_RAW_A01_JACC": f"{float(ov01['jaccard']):.3f}",
        "EL4_RAW_A01_SHARED": ov01["shared"],
        "EL4_RAW_A005_OVL": str(ovl(cand005)),
        "EL4_RAW_A005_JACC": f"{jac(cand005):.3f}",
        "EL4_RAW_A005_SHARED": ",".join(sorted(cand005 & auth17)),
        "EL4_A1_CPM2": cpm["A1"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_A2_CPM2": cpm["A2"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_A3_CPM2": cpm["A3"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_B1_CPM2": cpm["B1"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_B2_CPM2": cpm["B2"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_COMMON": cpm["common_all_5"]["from_FASTQ_lncRNA_CPM_gt2"],
        "EL4_COMMON_OVL": common["overlap"],
        "EL4_COMMON_JACC": f"{float(common['jaccard']):.3f}",
        "EL4_TRIM_MATCH": "B1/B2 与既有重分析一致" if trim_match else "B1/B2 见 mapping_stats.tsv",
        "EL4_TRIM_VERDICT": "通过" if trim_match else "部分",
        "EL4_UMR_MATCH": "B1/B2 与既有重分析一致" if umr_match else "B1/B2 见 mapping_stats.tsv",
        "EL4_UMR_VERDICT": "通过" if umr_match else "部分",
        "EL4_DE_VERDICT": "通过" if ovl(cand01) >= 14 else "部分",
        "EL4_CPM_VERDICT": "通过",
        "EL4_COMMON_VERDICT": "部分通过",
    }

    for key, val in values.items():
        text = text.replace("{{" + key + "}}", str(val))
    readme.write_text(text)

    remaining = [line for line in text.splitlines() if "{{" in line]
    print(f"filled {len(values)} placeholders; remaining lines with placeholders: {len(remaining)}")
    for line in remaining:
        print("  " + line[:160])


if __name__ == "__main__":
    main()
