#!/usr/bin/env python3
"""Purpose: Audit whole-library coordinate coverage from public reference ZIPs.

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


def _read_tsv(archive: zipfile.ZipFile, manifest: dict[str, Any], role: str) -> list[dict[str, str]]:
    root = str(manifest.get("reference_root") or "reference").rstrip("/")
    for item in manifest.get("files") or []:
        if isinstance(item, dict) and item.get("role") == role:
            member = f"{root}/{item['path']}"
            with archive.open(member) as raw:
                text = io.TextIOWrapper(raw, encoding="utf-8", newline="")
                return list(csv.DictReader(text, delimiter="\t"))
    raise SystemExit(f"reference ZIP is missing required role: {role}")


def _valid_interval(row: dict[str, str], start_key: str, end_key: str) -> bool:
    try:
        start = int(row[start_key])
        end = int(row[end_key])
    except (TypeError, ValueError):
        return False
    return start >= 0 and end > start and bool(row.get("chrom", "").strip())


def _audit_general(archive: zipfile.ZipFile, manifest: dict[str, Any]) -> dict[str, Any]:
    catalog = _read_tsv(archive, manifest, "rna_catalog")
    coordinates = _read_tsv(archive, manifest, "rna_coordinates")
    metadata = _read_tsv(archive, manifest, "rna_metadata")
    assembly = str(manifest.get("assembly") or "")
    catalog_ids = [row["reference_id"] for row in catalog]
    coordinate_ids = [row["reference_id"] for row in coordinates]
    catalog_set = set(catalog_ids)
    coordinate_set = set(coordinate_ids)
    coordinate_by_id: dict[str, list[dict[str, str]]] = {}
    for row in coordinates:
        coordinate_by_id.setdefault(row["reference_id"], []).append(row)
    no_valid_with_reason: list[str] = []
    no_valid_without_reason: list[str] = []
    location_kinds: Counter[str] = Counter()
    assembly_mismatches: list[str] = []
    for row in coordinates:
        kind = row.get("location_kind", "")
        location_kinds[kind] += 1
        if row.get("assembly", "") != assembly:
            assembly_mismatches.append(row["reference_id"])
    for reference_id in catalog_ids:
        rows = coordinate_by_id.get(reference_id, [])
        valid = [
            row
            for row in rows
            if row.get("location_kind") == "genomic"
            and _valid_interval(row, "start_0", "end_exclusive")
            and row.get("strand") in {"+", "-"}
        ]
        if valid:
            continue
        reasons = [row.get("reason", "").strip() for row in rows if row.get("reason", "").strip()]
        if reasons:
            no_valid_with_reason.append(reference_id)
        else:
            no_valid_without_reason.append(reference_id)
    return {
        "assembly": assembly,
        "catalog_no_valid_genomic_occurrence": len(no_valid_with_reason) + len(no_valid_without_reason),
        "catalog_no_valid_genomic_occurrence_with_reason": len(no_valid_with_reason),
        "catalog_no_valid_genomic_occurrence_without_reason": len(no_valid_without_reason),
        "catalog_rows": len(catalog),
        "catalog_unique_ids": len(catalog_set),
        "coordinate_assembly_mismatches": sorted(set(assembly_mismatches)),
        "coordinate_rows": len(coordinates),
        "coordinate_rows_without_catalog": sorted(coordinate_set - catalog_set),
        "coordinate_unique_ids": len(coordinate_set),
        "ids_without_coordinate_row": sorted(catalog_set - coordinate_set),
        "location_kinds": dict(sorted(location_kinds.items())),
        "metadata_rows": len(metadata),
        "web_reference": manifest,
    }


def _audit_rt_stop(archive: zipfile.ZipFile, manifest: dict[str, Any]) -> dict[str, Any]:
    catalog = _read_tsv(archive, manifest, "reference_catalog")
    metadata = _read_tsv(archive, manifest, "metadata")
    loci = _read_tsv(archive, manifest, "reference_loci")
    catalog_ids = [row["reference_id"] for row in catalog]
    catalog_primary_ids = {
        row.get("primary_rna_id", "").strip() or row["reference_id"] for row in catalog
    }
    metadata_ids = {row["primary_rna_id"] for row in metadata}
    locus_ids = (
        {row["reference_id"] for row in loci}
        | {row["primary_rna_id"] for row in loci}
        | {row.get("unified_reference_id", "") for row in loci}
    )
    no_valid_with_reason: list[str] = []
    no_valid_without_reason: list[str] = []
    reason_by_primary: dict[str, str] = {}
    for row in catalog:
        primary = row.get("primary_rna_id", "").strip() or row["reference_id"]
        reason_by_primary[primary] = row.get("projection_reason", "").strip()
        try:
            occurrences = int(row.get("valid_genomic_occurrences") or 0)
        except ValueError:
            occurrences = 0
        if occurrences > 0:
            continue
        if row.get("projection_reason", "").strip():
            no_valid_with_reason.append(row["reference_id"])
        else:
            no_valid_without_reason.append(row["reference_id"])
    valid_metadata = [
        row
        for row in metadata
        if row.get("genome_compatible") == "True"
        and _valid_interval(row, "start", "end")
        and row.get("strand") in {"+", "-"}
    ]
    valid_loci = [
        row
        for row in loci
        if row.get("genome_compatible") == "True"
        and _valid_interval(row, "start", "end")
        and row.get("strand") in {"+", "-"}
    ]
    without_annotation = catalog_primary_ids - metadata_ids - locus_ids
    without_annotation_with_reason = [
        reference_id for reference_id in sorted(without_annotation) if reason_by_primary.get(reference_id)
    ]
    without_annotation_without_reason = [
        reference_id
        for reference_id in sorted(without_annotation)
        if not reason_by_primary.get(reference_id)
    ]
    loci_without_valid_or_reason = [
        row["reference_id"]
        for row in loci
        if not (
            row.get("genome_compatible") == "True"
            and _valid_interval(row, "start", "end")
            and row.get("strand") in {"+", "-"}
        )
        and not row.get("projection_reason", "").strip()
    ]
    return {
        "assembly": str(manifest.get("assembly") or ""),
        "catalog_no_valid_genomic_occurrence": len(no_valid_with_reason) + len(no_valid_without_reason),
        "catalog_no_valid_genomic_occurrence_with_reason": len(no_valid_with_reason),
        "catalog_no_valid_genomic_occurrence_without_reason": len(no_valid_without_reason),
        "catalog_rows": len(catalog),
        "catalog_unique_ids": len(set(catalog_ids)),
        "locus_rows": len(loci),
        "metadata_rows": len(metadata),
        "valid_genomic_locus_rows": len(valid_loci),
        "valid_genomic_metadata_rows": len(valid_metadata),
        "catalog_without_metadata_or_locus_with_reason": len(without_annotation_with_reason),
        "catalog_without_metadata_or_locus_without_reason": without_annotation_without_reason,
        "loci_without_valid_genomic_or_reason": sorted(set(loci_without_valid_or_reason)),
        "web_reference": manifest,
    }


def _read_member_lines(
    archive: zipfile.ZipFile,
    member: str,
    *,
    compressed: bool,
) -> Any:
    raw = archive.open(member)
    stream = gzip.GzipFile(fileobj=raw) if compressed else raw
    return io.TextIOWrapper(stream, encoding="utf-8", newline="")


def _audit_prepared_roles(archive: zipfile.ZipFile, manifest: dict[str, Any]) -> dict[str, Any]:
    root = str(manifest.get("reference_root") or "reference").rstrip("/")
    roles = {
        str(item.get("role")): item
        for item in manifest.get("files") or []
        if isinstance(item, dict)
    }
    for role in ("genome", "gtf"):
        if role not in roles:
            raise SystemExit(f"prepared-role reference ZIP is missing required role: {role}")
    genome_item = roles["genome"]
    gtf_item = roles["gtf"]
    genome_member = f"{root}/{genome_item['path']}"
    gtf_member = f"{root}/{gtf_item['path']}"
    genome_ids: list[str] = []
    with _read_member_lines(
        archive,
        genome_member,
        compressed=str(genome_item.get("format") or "").endswith(".GZ")
        or genome_member.endswith(".gz"),
    ) as handle:
        for line in handle:
            if line.startswith(">"):
                genome_ids.append(line[1:].split()[0])
    genome_set = set(genome_ids)
    attribute = re.compile(r'(\S+)\s+"([^"]*)"')
    gtf_seqids: set[str] = set()
    gene_loci: dict[str, dict[str, Any]] = {}
    gtf_rows = 0
    gtf_exon_rows = 0
    gtf_gene_rows = 0
    conflicting: set[str] = set()
    with _read_member_lines(
        archive,
        gtf_member,
        compressed=str(gtf_item.get("format") or "").endswith(".GZ") or gtf_member.endswith(".gz"),
    ) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            gtf_rows += 1
            seqid, _, feature, start_text, end_text, _, strand, _, attributes = fields[:9]
            gtf_seqids.add(seqid)
            parsed = dict(attribute.findall(attributes))
            gene_id = parsed.get("gene_id", "").strip()
            if not gene_id:
                continue
            if feature == "exon":
                gtf_exon_rows += 1
            elif feature == "gene":
                gtf_gene_rows += 1
            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError:
                conflicting.add(gene_id)
                continue
            if start < 1 or end < start or strand not in {"+", "-"}:
                conflicting.add(gene_id)
                continue
            record = {
                "seqid": seqid,
                "strand": strand,
                "start_1": start,
                "end_1": end,
                "gene_name": parsed.get("gene", "").strip(),
                "exons": 1 if feature == "exon" else 0,
            }
            existing = gene_loci.get(gene_id)
            if existing is None:
                gene_loci[gene_id] = record
                continue
            if (
                existing["seqid"] != record["seqid"]
                or existing["strand"] != record["strand"]
            ):
                conflicting.add(gene_id)
                continue
            existing["start_1"] = min(existing["start_1"], record["start_1"])
            existing["end_1"] = max(existing["end_1"], record["end_1"])
            existing["exons"] += record["exons"]
            if not existing["gene_name"] and record["gene_name"]:
                existing["gene_name"] = record["gene_name"]
    return {
        "contract": "prepared-role",
        "assembly": str(manifest.get("assembly") or ""),
        "pipeline_id": manifest.get("pipeline_id"),
        "roles": sorted(roles),
        "source_species": manifest.get("source_species"),
        "species": manifest.get("species"),
        "genome_sequences": len(genome_ids),
        "genome_duplicate_sequence_ids": sorted(
            key for key, count in Counter(genome_ids).items() if count > 1
        ),
        "gtf_rows": gtf_rows,
        "gtf_exon_rows": gtf_exon_rows,
        "gtf_gene_rows": gtf_gene_rows,
        "gtf_genes": len(gene_loci),
        "gtf_genes_with_gene_name": sum(
            1 for record in gene_loci.values() if record["gene_name"]
        ),
        "gtf_genes_without_exon": sorted(
            gene_id for gene_id, record in gene_loci.items() if record["exons"] == 0
        ),
        "gtf_genes_with_conflicting_or_invalid_locus": sorted(conflicting),
        "gtf_sequence_ids": len(gtf_seqids),
        "gtf_sequence_ids_missing_from_genome": sorted(gtf_seqids - genome_set),
        "genome_sequences_without_gtf": sorted(genome_set - gtf_seqids),
        "web_reference": manifest,
    }


def _audit(label: str, zip_path: Path) -> dict[str, Any]:
    with zipfile.ZipFile(zip_path) as archive:
        manifest = json.loads(archive.read("web-reference.json").decode("utf-8"))
        roles = {
            str(item.get("role"))
            for item in manifest.get("files") or []
            if isinstance(item, dict)
        }
        if "rna_catalog" in roles:
            payload = _audit_general(archive, manifest)
        elif "reference_catalog" in roles:
            payload = _audit_rt_stop(archive, manifest)
        elif {"genome", "gtf"}.issubset(roles):
            payload = _audit_prepared_roles(archive, manifest)
        else:
            raise SystemExit(f"unsupported reference contract in {zip_path}")
    payload.update(
        {
            "label": label,
            "zip": str(zip_path),
            "zip_bytes": zip_path.stat().st_size,
        }
    )
    return payload


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("references", nargs="+", help="LABEL=PATH_TO_REFERENCE_ZIP")
    args = parser.parse_args()
    audits = []
    for item in args.references:
        label, separator, value = item.partition("=")
        if not separator or not label or not value:
            parser.error(f"invalid reference argument: {item}")
        audits.append(_audit(label, Path(value)))
    payload = {"schema_version": 1, "audits": audits}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
