#!/usr/bin/env python3
# Purpose: Produce RNA enrichment candidates from mapped sites and selected comparisons
# Created: 2026-10-05
# Creator: Quasimodo
# Last modified: 2026-10-12
"""Apply source-derived count, Fisher, BH, and RNA aggregation rules."""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom


PROJECT = Path(__file__).resolve().parents[2]
CONFIG = PROJECT / "config/statistics.json"
FILTERED = PROJECT / "work/current/result/filtered-site-matrix.tsv.gz"
FINAL = PROJECT / "work/current/result/glycorna-sites.tsv"
RNA_FINAL = PROJECT / "work/current/result/glycorna-rna.tsv"
SUMMARY = PROJECT / "work/current/result/summary.json"
LOG = logging.getLogger(__name__)


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    if not len(pvalues):
        return pvalues.copy()
    order = np.argsort(pvalues, kind="stable")
    ranked = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
    corrected = np.minimum.accumulate(ranked[::-1])[::-1].clip(0, 1)
    result = np.empty_like(corrected)
    result[order] = corrected
    return result


def load_filtered_sites(connection: sqlite3.Connection, accessions: list[str], threshold: int,
                        minimum_length: int, count_filter_scope: str = "pooled_site") -> pd.DataFrame:
    if count_filter_scope not in {"pooled_site", "per_sample_site"}:
        raise ValueError(f"Unknown count filter scope: {count_filter_scope}")
    query = """SELECT branch,RNAname,RNAtype,ReadSeq,Start,End,ReverseStrand,ReadLength,accession,count
               FROM site_counts ORDER BY branch,RNAname,ReadSeq,Start,End,ReverseStrand,accession"""
    records = []
    current_key = None
    counts = {}

    def retain(key: tuple, sample_counts: dict[str, int]) -> None:
        if key[7] < minimum_length:
            return
        if count_filter_scope == "per_sample_site":
            selected = [sample_counts.get(sample, 0) if sample_counts.get(sample, 0) > threshold else 0
                        for sample in accessions]
            if not any(selected):
                return
        else:
            selected = [sample_counts.get(sample, 0) for sample in accessions]
            if sum(selected) <= threshold:
                return
        records.append((*key, *selected, sum(selected)))

    for branch, name, kind, sequence, start, end, reverse, length, accession, count in connection.execute(query):
        key = (branch, name, kind, sequence, start, end, reverse, length)
        if current_key is not None and key != current_key:
            retain(current_key, counts)
            counts = {}
        current_key = key
        if accession in counts:
            raise ValueError(f"Duplicate accession count for {accession}, {key}")
        counts[accession] = count
    if current_key is not None:
        retain(current_key, counts)
    columns = ["branch", "RNAname", "RNAtype", "ReadSeq", "Start", "End", "ReverseStrand", "ReadLength", *accessions, "TotalCount"]
    return pd.DataFrame.from_records(records, columns=columns)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CONFIG)
    parser.add_argument("--filtered", type=Path, default=FILTERED)
    parser.add_argument("--final", type=Path, default=FINAL)
    parser.add_argument("--rna-final", type=Path, default=RNA_FINAL)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    parser.add_argument("--accounting", type=Path)
    parser.add_argument("--database", type=Path)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    count_filter_scope = config.get("count_filter_scope", "pooled_site")
    if count_filter_scope not in {"pooled_site", "per_sample_site"}:
        raise ValueError(f"Unsupported count_filter_scope: {count_filter_scope}")
    samples = config["samples"]
    accessions = list(samples.values())
    comparisons = config["comparisons"]
    if len(samples) < 2 or len(set(accessions)) != len(samples) or not comparisons:
        raise ValueError("Expected at least two distinct samples and one comparison")
    if any(len(pair) != 2 or pair[0] not in samples or pair[1] not in samples for pair in comparisons):
        raise ValueError("Comparison references an unknown sample")
    if len({f"{left}_vs_{right}" for left, right in comparisons}) != len(comparisons):
        raise ValueError("Comparison labels collide")
    accounting_path = args.accounting or PROJECT / config["accounting"]
    database_path = args.database or PROJECT / config["site_database"]
    with accounting_path.open(encoding="utf-8", newline="") as handle:
        accounting = list(csv.DictReader(handle, delimiter="\t"))
    expected_rows = len(samples) * int(config.get("stages_per_sample", 10))
    if len(accounting) != expected_rows or any(row["conservation_ok"] != "True" for row in accounting):
        raise ValueError(f"Expected {expected_rows} conserved stage accounting rows")
    denominators = {sample: sum(int(row["weighted_mapped_reads"]) for row in accounting if row["accession"] == accession) for sample, accession in samples.items()}
    if any(value <= 0 for value in denominators.values()):
        raise ValueError("Cannot calculate RPM: every sample needs a positive mapped-read denominator")
    connection = sqlite3.connect(database_path)
    completed = set(connection.execute("SELECT accession,stage FROM completed"))
    expected = {(row["accession"], row["stage"]) for row in accounting}
    if completed != expected:
        raise ValueError(f"Site database incomplete: {len(completed)}/{len(expected)} sample-stage pairs")
    for row in accounting:
        observed = connection.execute("SELECT mapped_reads,weighted_reads FROM completed WHERE accession=? AND stage=?", (row["accession"], row["stage"])).fetchone()
        mapped_reads = int(row["mapped_reads"]) if "mapped_reads" in row else int(row["aligned_once_reads"]) + int(row["aligned_multiple_reads"])
        if observed != (mapped_reads, int(row["weighted_mapped_reads"])):
            raise ValueError(f"Site database accounting mismatch: {row['accession']}/{row['stage']}")
    if count_filter_scope == "per_sample_site":
        repeated = connection.execute("""SELECT accession,ReadSeq FROM site_counts
            GROUP BY accession,ReadSeq HAVING COUNT(*) > 1 LIMIT 1""").fetchone()
        if repeated is not None:
            raise ValueError("A sample's ReadSeq maps to multiple sites; per-sample site and sequence filters differ")
    frame = load_filtered_sites(connection, accessions, config["total_count_strictly_greater_than"],
                                config["minimum_length"], count_filter_scope)
    connection.close()
    if count_filter_scope == "per_sample_site":
        values = frame[accessions].to_numpy(dtype=np.int64)
        if np.any((values > 0) & (values <= config["total_count_strictly_greater_than"])):
            raise ValueError("A positive per-sample count did not pass the strict threshold")
    for sample, accession in samples.items():
        frame[sample + ".count"] = frame[accession].astype(np.int64)
        frame[sample + ".RPM"] = frame[accession] / denominators[sample] * 1_000_000
    for enriched, input_sample in comparisons:
        prefix = f"{enriched}_vs_{input_sample}"
        enriched_count = frame[samples[enriched]].to_numpy(dtype=np.int64)
        input_count = frame[samples[input_sample]].to_numpy(dtype=np.int64)
        total = denominators[enriched] + denominators[input_sample]
        alternative = config.get("fisher_alternative", "greater")
        if alternative == "greater":
            pvalue = hypergeom.sf(enriched_count - 1, total, denominators[enriched], enriched_count + input_count)
        elif alternative == "two-sided":
            pvalue = np.fromiter(
                (fisher_exact([[int(a), denominators[enriched] - int(a)],
                               [int(b), denominators[input_sample] - int(b)]],
                              alternative="two-sided").pvalue
                 for a, b in zip(enriched_count, input_count)),
                dtype=np.float64, count=len(enriched_count),
            )
        else:
            raise ValueError(f"Unsupported fisher alternative: {alternative}")
        fdr = bh_adjust(pvalue)
        frame[prefix + ".p_value"] = pvalue
        frame[prefix + ".FDR"] = fdr
        frame[prefix + ".enriched"] = (fdr < config["fdr_cutoff"]) & (frame[enriched + ".RPM"].to_numpy() >= config["minimum_rpm_fold"] * frame[input_sample + ".RPM"].to_numpy())
    enriched_columns = [f"{a}_vs_{b}.enriched" for a, b in comparisons]
    frame["any_enriched"] = frame[enriched_columns].any(axis=1)
    positive_counts = frame[accessions].replace(0, np.nan).min().min()
    minimum_positive_sample_count = int(positive_counts) if pd.notna(positive_counts) else None
    frame.drop(columns=accessions, inplace=True)
    args.filtered.parent.mkdir(parents=True, exist_ok=True)
    args.final.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.filtered, sep="\t", index=False, compression="gzip", float_format="%.12g")
    final = frame.loc[frame["any_enriched"]].copy()
    final.to_csv(args.final, sep="\t", index=False, float_format="%.12g")
    rna_sites = final.loc[(final["branch"] == "ncRNA") & (final["RNAname"] != "rRNA__45S_rRNA_NR046233")]
    sum_columns = [sample + ".RPM" for sample in samples] + [sample + ".count" for sample in samples]
    aggregation = {column: "sum" for column in sum_columns}
    aggregation.update({column: "any" for column in enriched_columns})
    aggregation["RNAtype"] = "first"
    rna_columns = ["RNAname", "RNAtype", "supporting_site_rows", *[sample + ".count" for sample in samples],
                   *[sample + ".RPM" for sample in samples], *enriched_columns]
    if rna_sites.empty:
        rna_final = pd.DataFrame(columns=rna_columns)
    else:
        rna_final = rna_sites.groupby("RNAname", sort=True, as_index=False).agg(aggregation)
        site_counts = rna_sites.groupby("RNAname", sort=True).size()
        rna_final["supporting_site_rows"] = rna_final["RNAname"].map(site_counts).astype(int)
        rna_final[[sample + ".RPM" for sample in samples]] = rna_final[[sample + ".RPM" for sample in samples]].round(2)
        rna_final = rna_final[rna_columns]
    rna_final.to_csv(args.rna_final, sep="\t", index=False, float_format="%.12g")
    summary = {
        "schema_version": 1,
        "count_filter_scope": count_filter_scope,
        "fisher_alternative": config.get("fisher_alternative", "greater"),
        "minimum_positive_sample_count": minimum_positive_sample_count,
        "filtered_rows": len(frame),
        "final_enriched_rows": len(final),
        "rna_level_candidate_rows": len(rna_final),
        "rna_level_input_site_rows": len(rna_sites),
        "by_branch": {str(k): int(v) for k, v in final.groupby("branch").size().items()},
        "denominators": denominators,
        "comparisons": {column: int(final[column].sum()) for column in enriched_columns},
        "reference_config": str(args.config.resolve()),
        "comparison_note": "Current candidate results; historical coordinates and raw matrix are unavailable",
    }
    args.summary.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    LOG.info("Filtered rows=%d, enriched candidate rows=%d", len(frame), len(final))


if __name__ == "__main__":
    main()
