#!/usr/bin/env python3
"""Purpose: Trace saved bat non-zero counts to the saved RefSeq GTF and genome.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any


def _normalize_feature_id(value: str) -> str:
    return value.strip().strip('"').strip("'").strip()


def _open_member(archive: zipfile.ZipFile, member: str, compressed: bool) -> Any:
    raw = archive.open(member)
    stream = gzip.GzipFile(fileobj=raw) if compressed else raw
    return io.TextIOWrapper(stream, encoding="utf-8", newline="")


def _parse_gtf(
    archive: zipfile.ZipFile,
    member: str,
    compressed: bool,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    attribute = re.compile(r'(\S+)\s+"([^"]*)"')
    genes: dict[str, dict[str, Any]] = {}
    stats: dict[str, Any] = {
        "rows": 0,
        "exon_rows": 0,
        "gene_rows": 0,
        "sequence_ids": set(),
        "gene_ids": set(),
        "gene_names": set(),
        "gene_id_gene_name_mismatches": [],
        "conflicting_or_invalid_locus": set(),
    }
    with _open_member(archive, member, compressed) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            stats["rows"] += 1
            seqid, _, feature, start_text, end_text, _, strand, _, attributes = fields[:9]
            parsed = dict(attribute.findall(attributes))
            gene_id = parsed.get("gene_id", "").strip()
            gene_name = parsed.get("gene", "").strip()
            if not gene_id:
                continue
            stats["sequence_ids"].add(seqid)
            stats["gene_ids"].add(gene_id)
            if gene_name:
                stats["gene_names"].add(gene_name)
                if gene_name != gene_id and len(stats["gene_id_gene_name_mismatches"]) < 20:
                    stats["gene_id_gene_name_mismatches"].append(
                        {"gene_id": gene_id, "gene_name": gene_name}
                    )
            if feature == "exon":
                stats["exon_rows"] += 1
            elif feature == "gene":
                stats["gene_rows"] += 1
            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError:
                stats["conflicting_or_invalid_locus"].add(gene_id)
                continue
            if start < 1 or end < start or strand not in {"+", "-"}:
                stats["conflicting_or_invalid_locus"].add(gene_id)
                continue
            record = {
                "seqid": seqid,
                "strand": strand,
                "start_1": start,
                "end_1": end,
                "gene_name": gene_name,
                "exons": 1 if feature == "exon" else 0,
            }
            existing = genes.get(gene_id)
            if existing is None:
                genes[gene_id] = record
                continue
            if existing["seqid"] != record["seqid"] or existing["strand"] != record["strand"]:
                stats["conflicting_or_invalid_locus"].add(gene_id)
                continue
            existing["start_1"] = min(existing["start_1"], record["start_1"])
            existing["end_1"] = max(existing["end_1"], record["end_1"])
            existing["exons"] += record["exons"]
            if not existing["gene_name"] and record["gene_name"]:
                existing["gene_name"] = record["gene_name"]
    return genes, stats


def _parse_genome_ids(
    archive: zipfile.ZipFile,
    member: str,
    compressed: bool,
) -> list[str]:
    ids: list[str] = []
    with _open_member(archive, member, compressed) as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-zip", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with zipfile.ZipFile(args.reference_zip) as archive:
        manifest = json.loads(archive.read("web-reference.json").decode("utf-8"))
        root = str(manifest.get("reference_root") or "reference").rstrip("/")
        roles = {
            str(item.get("role")): item
            for item in manifest.get("files") or []
            if isinstance(item, dict)
        }
        genome_item = roles["genome"]
        gtf_item = roles["gtf"]
        genome_member = f"{root}/{genome_item['path']}"
        gtf_member = f"{root}/{gtf_item['path']}"
        genome_ids = _parse_genome_ids(
            archive,
            genome_member,
            str(genome_item.get("format") or "").endswith(".GZ") or genome_member.endswith(".gz"),
        )
        genes, gtf_stats = _parse_gtf(
            archive,
            gtf_member,
            str(gtf_item.get("format") or "").endswith(".GZ") or gtf_member.endswith(".gz"),
        )
    genome_set = set(genome_ids)
    missing_gtf_sequences = sorted(set(gtf_stats["sequence_ids"]) - genome_set)
    counts_path = args.result_dir / "analysis/native/cohort/custom.counts.tsv"
    with counts_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    header = rows[0]
    sample_columns = header[1:]
    nonzero_rows: list[dict[str, Any]] = []
    raw_ids: list[str] = []
    normalized_ids: list[str] = []
    unmatched: list[str] = []
    quote_wrapped = 0
    for row in rows[1:]:
        if len(row) != len(header):
            continue
        raw_id = row[0]
        normalized = _normalize_feature_id(raw_id)
        values = [float(value) for value in row[1:]]
        if not any(value > 0 for value in values):
            continue
        raw_ids.append(raw_id)
        normalized_ids.append(normalized)
        if raw_id != normalized:
            quote_wrapped += 1
        record = genes.get(normalized)
        if record is None:
            unmatched.append(normalized)
            continue
        nonzero_rows.append(
            {
                "raw_feature_id": raw_id,
                "feature_id": normalized,
                "gene_name": record["gene_name"] or normalized,
                "seqid": record["seqid"],
                "start_0": record["start_1"] - 1,
                "end_exclusive": record["end_1"],
                "strand": record["strand"],
                "exon_rows": record["exons"],
                "counts": dict(zip(sample_columns, values, strict=True)),
                "total_count": sum(values),
            }
        )
    nonzero_rows.sort(key=lambda item: (-item["total_count"], item["feature_id"]))
    duplicate_nonzero_ids = sorted(
        key for key, count in Counter(normalized_ids).items() if count > 1
    )
    payload = {
        "schema_version": 1,
        "reference": {
            "assembly": manifest.get("assembly"),
            "source_species": manifest.get("source_species"),
            "species": manifest.get("species"),
            "pipeline_id": manifest.get("pipeline_id"),
            "genome_sequences": len(genome_ids),
            "gtf_sequence_ids": len(gtf_stats["sequence_ids"]),
            "gtf_sequence_ids_missing_from_genome": missing_gtf_sequences,
            "gtf_rows": gtf_stats["rows"],
            "gtf_exon_rows": gtf_stats["exon_rows"],
            "gtf_gene_rows": gtf_stats["gene_rows"],
            "gtf_gene_ids": len(genes),
            "gtf_gene_names": len(gtf_stats["gene_names"]),
            "gtf_gene_id_gene_name_mismatches": gtf_stats[
                "gene_id_gene_name_mismatches"
            ],
            "gtf_genes_with_conflicting_or_invalid_locus": sorted(
                gtf_stats["conflicting_or_invalid_locus"]
            ),
        },
        "saved_counts": {
            "path": str(counts_path),
            "sample_columns": sample_columns,
            "rows": len(rows) - 1,
            "nonzero_feature_ids": len(nonzero_rows),
            "raw_feature_ids_with_quotes": quote_wrapped,
            "matched_to_gtf_gene_id": len(nonzero_rows),
            "unmatched_to_gtf_gene_id": sorted(set(unmatched)),
            "duplicate_normalized_nonzero_ids": duplicate_nonzero_ids,
            "matched_with_coordinate": sum(
                1 for row in nonzero_rows if row["seqid"] in genome_set
            ),
            "matched_missing_genome_sequence": sorted(
                {row["seqid"] for row in nonzero_rows if row["seqid"] not in genome_set}
            ),
            "top_nonzero_features": nonzero_rows[:20],
        },
        "public_candidate_annotations": {
            "path": str(args.result_dir / "analysis/public/candidate-annotations.json"),
            "candidate_count": 0,
            "scope": "empty because the two-library descriptive comparison has no P/FDR candidates",
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
