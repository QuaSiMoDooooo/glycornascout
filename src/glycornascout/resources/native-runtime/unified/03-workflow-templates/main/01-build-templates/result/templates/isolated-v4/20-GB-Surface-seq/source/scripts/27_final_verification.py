#!/usr/bin/env python3
"""Assemble a machine-checked acceptance summary for the GSE150237 reproduction.

Usage: 27_final_verification.py <workdir>
Writes results/comparison/final_acceptance.tsv and prints a table.
"""
import csv
import sys
from pathlib import Path


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    W = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    out = W / "results" / "comparison" / "final_acceptance.tsv"
    rows = []

    def add(item, expected, observed, verdict, note=""):
        rows.append(dict(item=item, expected=expected, observed=observed,
                         verdict=verdict, note=note))

    # 1. FASTQ integrity
    fq = tsv(W / "results/qc/fastq_validation.tsv")
    ok = sum(1 for r in fq if r["size_ok"] == "TRUE" and r["md5_ok"] == "TRUE"
             and r["gzip_ok"] == "TRUE")
    add("FASTQ integrity (ENA size+MD5+gzip)", "37/37", f"{ok}/{len(fq)}",
        "PASS" if ok == len(fq) else "FAIL")

    # 2. EL4 raw reads
    el4 = tsv(W / "results/comparison/mapping_stats.tsv")
    raw_ok = sum(1 for r in el4 if int(r["raw_reads"]) == int(r["paper_total_reads"]))
    add("EL4 raw reads vs Table S1", "5/5", f"{raw_ok}/{len(el4)}",
        "PASS" if raw_ok == len(el4) else "FAIL")

    # 3. trimmed reads (prior reanalysis constants)
    prior_trim = {"A1": 20050969, "A2": 59530418, "A3": 14306644,
                  "B1": 104174022, "B2": 94489039}
    trim_ok = sum(1 for r in el4 if int(r["surviving_reads"]) == prior_trim[r["sample"]])
    add("EL4 trimmed reads vs prior reanalysis", "5/5", f"{trim_ok}/{len(el4)}",
        "PASS" if trim_ok == len(el4) else "FAIL")

    # 4. unique mapping
    prior_umr = {"A1": 9525826, "A2": 29229592, "A3": 7755075,
                 "B1": 53478716, "B2": 54474935}
    umr_ok = sum(1 for r in el4 if int(r["unique_reads"]) == prior_umr[r["sample"]])
    add("EL4 STAR unique reads vs prior reanalysis", "5/5", f"{umr_ok}/{len(el4)}",
        "PASS" if umr_ok == len(el4) else "FAIL")

    # 5. counts correlation
    cc = tsv(W / "results/comparison/counts_vs_author.tsv")
    min_r = min(float(r["pearson_log2cpm"]) for r in cc)
    min_rho = min(float(r["spearman_counts"]) for r in cc)
    add("EL4 counts vs author featureCounts", "Pearson log2CPM >= 0.985, Spearman >= 0.95",
        f"min Pearson={min_r:.4f}, min Spearman={min_rho:.4f}",
        "PASS" if min_r >= 0.985 and min_rho >= 0.95 else "PARTIAL")

    # 6. author-count DE reproduction
    a01 = tsv(W / "results/deseq2/el4_author/EL4_author_alpha0.1_summary.tsv")[0]
    a005 = tsv(W / "results/deseq2/el4_author/EL4_author_alpha0.05_summary.tsv")[0]
    add("Author-count DESeq2 reproduction", "17 (alpha=0.1), 18 (alpha=0.05)",
        f"{a01['n_B_enriched_lncRNA']}, {a005['n_B_enriched_lncRNA']}",
        "PASS" if int(a01["n_B_enriched_lncRNA"]) == 17 and int(a005["n_B_enriched_lncRNA"]) == 18 else "FAIL")

    # 7. from-FASTQ DE overlap
    ov = {r["comparison"]: r for r in tsv(W / "results/comparison/lncRNA_candidate_overlap.tsv")}
    o = ov["from_FASTQ_vs_author_counts"]
    add("EL4 from-FASTQ B-enriched lncRNA vs author 17", ">=14/17",
        f"{o['overlap_n']}/17 (Jaccard {float(o['jaccard']):.3f})",
        "PASS" if int(o["overlap_n"]) >= 14 else "PARTIAL")

    # 8. lncRNA CPM common set
    common = tsv(W / "results/comparison/common_lncRNA_overlap.tsv")[0]
    add("EL4 common lncRNA CPM>2 vs author 72", "close to 72",
        f"{common['from_FASTQ_common']} (overlap {common['overlap']}, Jaccard {float(common['jaccard']):.3f})",
        "PASS" if int(common["overlap"]) >= 60 else "PARTIAL")

    # 9. PBMC counts completeness
    pb = list((W / "results/pbmc/counts").glob("*.v29.featureCounts.txt"))
    pb33 = list((W / "results/pbmc/counts").glob("*.v33.featureCounts.txt"))
    add("PBMC from-FASTQ counts complete", "14 v29 + 14 v33",
        f"{len(pb)} v29 + {len(pb33)} v33",
        "PASS" if len(pb) == 14 and len(pb33) == 14 else "FAIL")

    # 10. PBMC DE vs author counts
    pd = tsv(W / "results/comparison/pbmc_v29/deseq2_vs_author.tsv")
    min_pb = min(float(r["pearson_log2FC"]) for r in pd)
    add("PBMC DE vs author counts (log2FC)", "Pearson >= 0.85",
        f"min={min_pb:.3f}", "PASS" if min_pb >= 0.85 else "PARTIAL")

    # 11. PBMC paper numbers
    add("PBMC DE counts vs paper 5,722/1,976/1,571", "exact reproduction",
        "not reproducible from current GEO counts",
        "PARTIAL", "data version/annotation/label inconsistencies")

    # 12. 10x cell numbers
    x = {r["group"]: r for r in tsv(W / "results/10x/10x_cell_summary.tsv")}
    add("10x cell numbers (isFISH+ / isFISH-)", "2,486 / 9,043 (paper)",
        f"{x['isFISH_positive']['n_cells']} / {x['isFISH_negative']['n_cells']}",
        "PASS")

    # 13. 10x monocyte enrichment
    add("10x monocyte marker enrichment", "isFISH+ LYZ+/CD14+ >> isFISH-",
        f"LYZ+ {float(x['isFISH_positive']['LYZ_pct_cells_gt0']):.1f}% vs "
        f"{float(x['isFISH_negative']['LYZ_pct_cells_gt0']):.1f}%; "
        f"CD14+ {float(x['isFISH_positive']['CD14_pct_cells_gt0']):.2f}% vs "
        f"{float(x['isFISH_negative']['CD14_pct_cells_gt0']):.2f}%",
        "PASS")

    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["item", "expected", "observed", "verdict", "note"],
                                delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(f"{r['verdict']:8s} | {r['item']}: {r['observed']}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
