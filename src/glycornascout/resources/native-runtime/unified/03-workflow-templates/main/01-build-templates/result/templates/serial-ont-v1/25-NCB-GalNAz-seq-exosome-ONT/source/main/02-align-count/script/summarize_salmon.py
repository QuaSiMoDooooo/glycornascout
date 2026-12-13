#!/usr/bin/env python3
# Purpose: Aggregate Salmon transcript estimates into transparent gene and transcript matrices
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


ATTRIBUTE = re.compile(r'([A-Za-z_]+) "([^"]+)"')


def gtf_metadata(path: Path) -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    transcripts: dict[str, tuple[str, str]] = {}
    genes: dict[str, tuple[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            attrs = dict(ATTRIBUTE.findall(fields[8]))
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            if fields[2] == "gene" and gene_id:
                genes[gene_id] = (gene_name, attrs.get("gene_type", attrs.get("gene_biotype", "")))
            transcript_id = attrs.get("transcript_id")
            if transcript_id and gene_id:
                transcripts[transcript_id] = (gene_id, gene_name)
    return transcripts, genes


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True, help="sample sheet with run_accession")
    parser.add_argument("--quant-dir", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    with args.samples.open(newline="", encoding="utf-8") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    transcript_meta, gene_meta = gtf_metadata(args.gtf)
    transcript_counts: dict[str, dict[str, float]] = defaultdict(dict)
    transcript_tpm: dict[str, dict[str, float]] = defaultdict(dict)
    for sample in samples:
        run = sample["run_accession"]
        quant = args.quant_dir / run / "quant.sf"
        if not quant.is_file():
            raise SystemExit(f"Missing Salmon quantification file: {quant}")
        with quant.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                name = row["Name"].split("|")[0]
                transcript_counts[name][run] = float(row["NumReads"])
                transcript_tpm[name][run] = float(row["TPM"])

    missing = set(transcript_counts) - set(transcript_meta)
    if missing:
        raise ValueError(f"Transcripts absent from GENCODE GTF: {sorted(missing)[:5]}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    runs = [sample["run_accession"] for sample in samples]

    def write_matrix(
        path: Path,
        metadata_columns: list[str],
        identifiers: dict[str, tuple[str, ...]],
        matrix: dict[str, dict[str, float]],
    ) -> None:
        fields = ["feature_id", *metadata_columns, *runs]
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            for feature in sorted(matrix):
                writer.writerow([feature, *identifiers[feature], *[f"{matrix[feature].get(run, 0.0):.6f}" for run in runs]])

    transcript_ids = {
        transcript: (transcript_meta.get(transcript, ("", ""))[0], transcript_meta.get(transcript, ("", ""))[1])
        for transcript in transcript_counts
    }
    write_matrix(args.output_dir / "transcript_numreads.tsv", ["gene_id", "gene_name"], transcript_ids, transcript_counts)
    write_matrix(args.output_dir / "transcript_tpm.tsv", ["gene_id", "gene_name"], transcript_ids, transcript_tpm)

    gene_counts: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    gene_tpm: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    gene_names: dict[str, str] = {gene_id: values[0] for gene_id, values in gene_meta.items()}
    for transcript, per_run in transcript_counts.items():
        meta = transcript_meta.get(transcript)
        if not meta:
            continue
        gene_id, gene_name = meta
        gene_names.setdefault(gene_id, gene_name)
        for run, value in per_run.items():
            gene_counts[gene_id][run] += value
    for transcript, per_run in transcript_tpm.items():
        meta = transcript_meta.get(transcript)
        if not meta:
            continue
        gene_id, gene_name = meta
        gene_names.setdefault(gene_id, gene_name)
        for run, value in per_run.items():
            gene_tpm[gene_id][run] += value
    gene_ids = {gene: (gene_names.get(gene, gene),) for gene in gene_counts}
    write_matrix(args.output_dir / "gene_numreads.tsv", ["gene_name"], gene_ids, gene_counts)
    write_matrix(args.output_dir / "gene_tpm_sum.tsv", ["gene_name"], gene_ids, gene_tpm)
    label_counts: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    for gene, per_run in gene_counts.items():
        label = gene_names.get(gene, gene.split(".")[0])
        for run, value in per_run.items():
            label_counts[label][run] += value
    label_ids = {label: (label,) for label in label_counts}
    write_matrix(args.output_dir / "label_numreads.tsv", ["gene_name"], label_ids, label_counts)
    with (args.output_dir / "gene_metadata.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "stable_gene_id", "gene_name", "gene_type"])
        for gene in sorted(gene_counts):
            writer.writerow([gene, gene.split(".")[0], gene_names[gene], gene_meta.get(gene, ("", ""))[1]])



if __name__ == "__main__":
    main()
