#!/usr/bin/env python3
# Purpose: Compare package full-FASTQ candidates and evidence with a saved Web baseline
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Compare representative result tables and report row/field-level differences."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from decimal import Decimal
from pathlib import Path
from typing import Any

CELL24_NATIVE_KEY = ("species", "sequence", "cohort", "comparison")
CELL24_ANNOTATION_FIELDS = {"RNAname", "RNAtype", "stage"}


def sha256(path: Path) -> str:
    """Hash one scientific result file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a TSV result table."""
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def compare_table(package: Path, baseline: Path) -> dict[str, object]:
    """Compare heading, row count and exact row hashes."""
    package_fields, package_rows = rows(package)
    baseline_fields, baseline_rows = rows(baseline)
    keys = [field for field in ("candidate_id", "rna_id") if field in package_fields]

    def order(row: dict[str, str]) -> tuple[str, ...]:
        return tuple(row.get(key, "") for key in keys + package_fields)

    package_order = sorted(package_rows, key=order) if keys else package_rows
    baseline_order = sorted(baseline_rows, key=order) if keys else baseline_rows
    return {
        "package_bytes_sha256": sha256(package),
        "baseline_bytes_sha256": sha256(baseline),
        "package_rows": len(package_rows),
        "baseline_rows": len(baseline_rows),
        "same_header": package_fields == baseline_fields,
        "same_rows_ordered": package_rows == baseline_rows,
        "same_rows_keyed": package_order == baseline_order,
        "key_columns": keys,
    }


def _rows_by_key(
    path: Path,
    keys: tuple[str, ...],
) -> tuple[list[str], dict[tuple[str, ...], dict[str, str]]]:
    """Read one TSV and enforce unique scientific row keys."""
    fields, values = rows(path)
    missing = set(keys) - set(fields)
    if missing:
        raise ValueError(f"{path} lacks key columns: {sorted(missing)}")
    result: dict[tuple[str, ...], dict[str, str]] = {}
    for row in values:
        key = tuple(row[field] for field in keys)
        if key in result:
            raise ValueError(f"{path} contains duplicate key: {key}")
        result[key] = row
    return fields, result


def _cell24_id(species: str, sequence: str) -> str:
    """Reproduce the package Cell24 exact-sequence public identifier."""
    return "SEQ_" + hashlib.sha256(f"{species}|{sequence}".encode()).hexdigest()[:24]


def _id_digest(values: set[str]) -> str:
    """Hash an identifier set without exposing every key in the receipt."""
    payload = "\n".join(sorted(values)).encode()
    return hashlib.sha256(payload).hexdigest()


def _field_differences(
    package: dict[tuple[str, ...], dict[str, str]],
    baseline: dict[tuple[str, ...], dict[str, str]],
    ignored_fields: set[str],
) -> dict[str, dict[str, object]]:
    """Count and exemplify differences after annotation-only fields are removed."""
    differences: dict[str, dict[str, object]] = {}
    keys = package.keys() | baseline.keys()
    fields = set().union(*(set(row) for row in [*package.values(), *baseline.values()]))
    for field in sorted(fields - ignored_fields):
        count = 0
        examples: list[dict[str, object]] = []
        for key in keys:
            package_value = package.get(key, {}).get(field, "<missing>")
            baseline_value = baseline.get(key, {}).get(field, "<missing>")
            if package_value == baseline_value:
                continue
            count += 1
            if len(examples) < 3:
                examples.append(
                    {
                        "key": list(key),
                        "baseline": baseline_value,
                        "package": package_value,
                    }
                )
        if count:
            differences[field] = {"count": count, "examples": examples}
    return differences


def _cell24_statistics_audit(
    tests_path: Path,
    candidate_rows: list[dict[str, str]],
    effective_config: Path,
) -> dict[str, object]:
    """Recompute the native Cell24 right-tail Fisher and within-comparison BH family."""
    try:
        import numpy as np
        from scipy.stats import hypergeom
    except ImportError as error:  # pragma: no cover - acceptance environment installs workflows
        raise RuntimeError("Cell24 audit requires numpy and scipy") from error

    fields, test_rows = rows(tests_path)
    required = {
        "species",
        "sequence",
        "cohort",
        "comparison",
        "purified_count",
        "input_count",
        "purified_mapped",
        "input_mapped",
        "purified_RPM",
        "input_RPM",
        "fold",
        "pvalue",
        "FDR",
        "enriched",
    }
    missing = required - set(fields)
    if missing:
        raise ValueError(f"{tests_path} lacks fields: {sorted(missing)}")

    effective = json.loads(effective_config.read_text(encoding="utf-8"))
    parameters = effective.get("parameters", {})
    identification = effective.get("cell24_identification", {})
    fdr_threshold = float(
        parameters.get(
            "fdr",
            identification.get("FDR_strictly_less_than", 0.05),
        )
    )
    fold_threshold = float(
        parameters.get(
            "rpm_fold",
            identification.get("RPM_fold_at_least", 4),
        )
    )

    groups: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in test_rows:
        groups.setdefault((row["cohort"], row["comparison"]), []).append(row)

    max_errors = {"purified_RPM": 0.0, "input_RPM": 0.0, "fold": 0.0, "pvalue": 0.0, "FDR": 0.0}
    selected: set[tuple[str, str, str, str]] = set()
    for rows_in_group in groups.values():
        purified = np.asarray(
            [int(row["purified_count"]) for row in rows_in_group],
            dtype=np.int64,
        )
        control = np.asarray(
            [int(row["input_count"]) for row in rows_in_group],
            dtype=np.int64,
        )
        purified_total = int(rows_in_group[0]["purified_mapped"])
        input_total = int(rows_in_group[0]["input_mapped"])
        if any(
            int(row["purified_mapped"]) != purified_total or int(row["input_mapped"]) != input_total
            for row in rows_in_group
        ):
            raise ValueError(f"{tests_path}: mapped denominator differs within comparison")

        args = (
            purified - 1,
            purified_total + input_total,
            purified + control,
            purified_total,
        )
        with np.errstate(divide="ignore"):
            log_p = np.log(hypergeom.sf(*args))
        tiny = log_p < -650
        if tiny.any():
            log_p[tiny] = hypergeom.logsf(args[0][tiny], args[1], args[2][tiny], args[3])
        order = np.argsort(log_p, kind="stable")
        adjusted = np.empty(len(log_p))
        ranked = log_p[order] + np.log(len(log_p) / np.arange(1, len(log_p) + 1))
        adjusted[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 0)
        expected_purified_rpm = purified / purified_total * 1e6
        expected_input_rpm = control / input_total * 1e6
        expected_fold = np.divide(
            expected_purified_rpm,
            expected_input_rpm,
            out=np.full(len(purified), np.inf),
            where=expected_input_rpm != 0,
        )
        expected_fold[(purified == 0) & (control == 0)] = np.nan

        modern_folds = "fold_change_status" in fields
        stored_fold = expected_fold.copy()
        if modern_folds:
            states = np.where(
                purified == 0,
                np.where(control == 0, "undefined", "unbounded_decrease"),
                np.where(control == 0, "unbounded_increase", "finite"),
            )
            if list(states) != [row["fold_change_status"] for row in rows_in_group]:
                raise ValueError(f"{tests_path}: zero-state ratio mismatch")
            stored_fold[states == "unbounded_increase"] = np.nan

        observed = {
            "purified_RPM": np.asarray([float(row["purified_RPM"]) for row in rows_in_group]),
            "input_RPM": np.asarray([float(row["input_RPM"]) for row in rows_in_group]),
            "fold": np.asarray([float(row["fold"] or "nan") for row in rows_in_group]),
        }
        expected = {
            "purified_RPM": expected_purified_rpm,
            "input_RPM": expected_input_rpm,
            "fold": stored_fold,
        }
        for field, expected_values in expected.items():
            observed_values = observed[field]
            finite = np.isfinite(expected_values) & np.isfinite(observed_values)
            if not np.array_equal(
                np.isfinite(expected_values),
                np.isfinite(observed_values),
            ):
                raise ValueError(f"{tests_path}: finite/non-finite mismatch in {field}")
            if finite.any():
                relative = np.abs(observed_values[finite] - expected_values[finite]) / np.maximum(
                    np.abs(expected_values[finite]),
                    1e-300,
                )
                max_errors[field] = max(max_errors[field], float(relative.max()))
            infinities = np.isinf(expected_values)
            if not np.array_equal(
                expected_values[infinities],
                observed_values[infinities],
            ):
                raise ValueError(f"{tests_path}: infinity mismatch in {field}")

        for field, expected_log in (("pvalue", log_p), ("FDR", adjusted)):
            probs = [Decimal(row[field]) for row in rows_in_group]
            if any(not value.is_finite() or not 0 <= value <= 1 for value in probs):
                raise ValueError(f"{tests_path}: invalid probability in {field}")
            zero = np.asarray([value.is_zero() for value in probs])
            if np.any(zero & (modern_folds | (expected_log > np.log(np.nextafter(0.0, 1.0))))):
                raise ValueError(f"{tests_path}: unexpected zero probability in {field}")
            actual_log = np.asarray([float(value.ln()) for value in probs if not value.is_zero()])
            with np.errstate(over="ignore"):
                relative = np.abs(np.expm1(actual_log - expected_log[~zero]))
            max_errors[field] = max(max_errors[field], float(relative.max(initial=0)))

        expected_enriched = (adjusted < np.log(fdr_threshold)) & (expected_fold >= fold_threshold)
        observed_enriched = np.asarray(
            [row["enriched"].casefold() == "true" for row in rows_in_group]
        )
        if not np.array_equal(expected_enriched, observed_enriched):
            raise ValueError(f"{tests_path}: enriched decisions differ from Fisher/BH")
        for row, enriched in zip(rows_in_group, expected_enriched, strict=True):
            if enriched:
                selected.add(
                    (
                        row["species"],
                        row["sequence"],
                        row["cohort"],
                        row["comparison"],
                    )
                )

    candidate_keys = {
        (
            row["species"],
            row["sequence"],
            row["cohort"],
            row["comparison"],
        )
        for row in candidate_rows
    }
    if selected != candidate_keys:
        raise ValueError("Cell24 candidates differ from the enriched native test rows")
    # The independent log survival evaluator can differ at tiny probabilities.
    tolerances = {"pvalue": 1e-6, "FDR": 1e-6}
    return {
        "passed": all(value <= tolerances.get(field, 1e-10) for field, value in max_errors.items()),
        "tested_rows": len(test_rows),
        "comparisons": len(groups),
        "candidate_rows": len(candidate_keys),
        "fdr_threshold": fdr_threshold,
        "fold_threshold": fold_threshold,
        "max_relative_errors": max_errors,
    }


def compare_cell24_unified_reference(
    package_result: Path,
    baseline_job: Path,
) -> dict[str, object]:
    """Audit annotation-independent statistics and unified-reference reclassification."""
    package_native = package_result / "analysis/native/cohort/glycorna-candidates.tsv"
    baseline_native = baseline_job / "analysis/native/cohort/glycorna-candidates.tsv"
    package_tests = package_result / "analysis/native/cohort/small-rna-tests.tsv"
    baseline_tests = baseline_job / "analysis/native/cohort/small-rna-tests.tsv"
    package_effective = package_result / "analysis/native/config/effective.json"
    baseline_effective = baseline_job / "analysis/native/config/effective.json"
    package_native_fields, package_native_rows = _rows_by_key(
        package_native,
        CELL24_NATIVE_KEY,
    )
    baseline_native_fields, baseline_native_rows = _rows_by_key(
        baseline_native,
        CELL24_NATIVE_KEY,
    )
    if package_native_fields != baseline_native_fields:
        raise ValueError("Cell24 native candidate headers differ")

    package_candidates = package_result / "analysis/result/candidates.tsv"
    baseline_candidates = baseline_job / "analysis/result/candidates.tsv"
    package_candidate_fields, package_candidate_rows = rows(package_candidates)
    baseline_candidate_fields, baseline_candidate_rows = rows(baseline_candidates)
    if package_candidate_fields != baseline_candidate_fields:
        raise ValueError("Cell24 public candidate headers differ")

    package_evidence = package_result / "analysis/result/evidence.tsv"
    package_evidence_fields, package_evidence_rows = rows(package_evidence)
    package_evidence_ids = {
        row["candidate_id"] for row in package_evidence_rows if row["candidate_id"]
    }

    package_web_ids = {row["candidate_id"] for row in package_candidate_rows}
    baseline_web_ids = {row["candidate_id"] for row in baseline_candidate_rows}
    package_expected_ids = {
        _cell24_id(row["species"], row["sequence"])
        for row in package_native_rows.values()
        if row["RNAtype"].strip().casefold() != "genome"
    }
    baseline_expected_ids = {
        _cell24_id(row["species"], row["sequence"])
        for row in baseline_native_rows.values()
        if row["RNAtype"].strip().casefold() != "genome"
    }

    baseline_genome = {
        key
        for key, row in baseline_native_rows.items()
        if row["RNAtype"].strip().casefold() == "genome"
    }
    package_genome = {
        key
        for key, row in package_native_rows.items()
        if row["RNAtype"].strip().casefold() == "genome"
    }
    reclassified = {
        key
        for key in package_native_rows
        if key in baseline_genome and key in package_native_rows and key not in package_genome
    }
    type_counts = Counter(row["rna_type"] for row in package_candidate_rows)

    annotations_path = package_result / "analysis/result/candidate-annotations.json"
    annotations = json.loads(annotations_path.read_text(encoding="utf-8"))
    annotation_candidates = annotations.get("candidates", {})
    annotation_keys = (
        set(annotation_candidates) if isinstance(annotation_candidates, dict) else set()
    )
    annotation_quality = annotations.get("annotation_quality", {})
    native_field_differences = _field_differences(
        package_native_rows,
        baseline_native_rows,
        CELL24_ANNOTATION_FIELDS,
    )
    candidate_count_fields = {
        "species",
        "sequence",
        "cohort",
        "comparison",
        "input_sample",
        "purified_count",
        "input_count",
        "enriched",
    }
    package_candidate_counts = {
        key: {field: value for field, value in row.items() if field in candidate_count_fields}
        for key, row in package_native_rows.items()
    }
    baseline_candidate_counts = {
        key: {field: value for field, value in row.items() if field in candidate_count_fields}
        for key, row in baseline_native_rows.items()
    }
    package_statistics_audit = _cell24_statistics_audit(
        package_tests,
        list(package_native_rows.values()),
        package_effective,
    )
    baseline_statistics_audit = _cell24_statistics_audit(
        baseline_tests,
        list(baseline_native_rows.values()),
        baseline_effective,
    )

    checks = {
        "native_headers_match": True,
        "native_candidate_counts_match": package_candidate_counts == baseline_candidate_counts,
        "package_statistics_recompute": bool(package_statistics_audit["passed"]),
        "baseline_statistics_recompute": bool(baseline_statistics_audit["passed"]),
        "baseline_web_matches_native_non_genome": baseline_web_ids == baseline_expected_ids,
        "package_web_matches_native_non_genome": package_web_ids == package_expected_ids,
        "evidence_ids_match_candidates": package_evidence_ids == package_web_ids,
        "candidate_rows_unique": len(package_web_ids) == len(package_candidate_rows),
        "baseline_candidates_retained": baseline_web_ids <= package_web_ids,
        "annotation_keys_match_candidates": annotation_keys == package_web_ids,
        "annotation_quality_total": annotation_quality.get("total") == len(package_candidate_rows),
        "annotation_locations_complete": (
            int(annotation_quality.get("with_genomic_location", -1))
            + int(annotation_quality.get("with_rna_reference_only", -1))
            + int(annotation_quality.get("without_location", -1))
            == len(package_candidate_rows)
        ),
    }
    receipt: dict[str, Any] = {
        "mode": "cell24-unified-reference",
        "status": "matched" if all(checks.values()) else "mismatch",
        "checks": checks,
        "native_candidates": {
            "baseline_rows": len(baseline_native_rows),
            "package_rows": len(package_native_rows),
            "baseline_non_genome": len(baseline_expected_ids),
            "package_non_genome": len(package_expected_ids),
            "baseline_genome": len(baseline_genome),
            "package_genome": len(package_genome),
            "genome_reclassified": len(reclassified),
            "mapping_denominators_changed": any(
                package_native_rows[key]["purified_mapped"]
                != baseline_native_rows[key]["purified_mapped"]
                or package_native_rows[key]["input_mapped"]
                != baseline_native_rows[key]["input_mapped"]
                for key in package_native_rows
            ),
            "statistics_audit": {
                "baseline": baseline_statistics_audit,
                "package": package_statistics_audit,
            },
            "field_differences": native_field_differences,
        },
        "public_candidates": {
            "baseline_rows": len(baseline_candidate_rows),
            "package_rows": len(package_candidate_rows),
            "baseline_ids_sha256": _id_digest(baseline_web_ids),
            "package_ids_sha256": _id_digest(package_web_ids),
            "new_under_unified_reference": len(package_web_ids - baseline_web_ids),
            "rna_type_counts": dict(sorted(type_counts.items())),
            "nonzero_non_genome_types": len(type_counts),
        },
        "evidence": {
            "rows": len(package_evidence_rows),
            "candidate_ids": len(package_evidence_ids),
            "header_present": "candidate_id" in package_evidence_fields,
        },
        "annotations": {
            "candidate_keys": len(annotation_keys),
            "quality": annotation_quality,
        },
    }
    return receipt


def _cell21_candidate_id(site_id: str, projection_id: str, entity_key: str) -> str:
    """Reproduce the Cell21 public candidate identifier."""
    value = f"{site_id}|{projection_id}|{entity_key}".encode()
    return hashlib.sha256(value).hexdigest()[:24]


def _read_gzip_tsv(path: Path) -> list[dict[str, str]]:
    """Read one gzipped TSV audit table."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _effect_state(value: str) -> str:
    """Classify a saved log2 effect exactly as the public evidence projection does."""
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return "undefined"
    if math.isfinite(number):
        return "finite"
    return "unbounded_increase" if number > 0 else "unbounded_decrease"


def compare_cell21_unified_reference(
    package_result: Path,
    baseline_job: Path,
) -> dict[str, object]:
    """Audit the unified Cell21 source-site and annotation-expansion contracts."""
    native = package_result / "analysis/native/cohort"
    human = native / "human"
    result = package_result / "analysis/result"
    baseline_result = baseline_job / "analysis/result"

    all_sites_path = human / "all-rtstop-sites.tsv"
    enriched_sites_path = human / "enriched-source-sites.tsv"
    assignment_path = human / "source-site-assignment.tsv"
    entities_path = human / "rna-coordinate-entities.tsv"
    stable_ids_path = human / "rna-stable-ids.tsv"
    projected_path = human / "projected-enriched-sites.tsv"
    annotation_evidence_path = human / "annotation-evidence.tsv"
    candidates_path = result / "candidates.tsv"
    evidence_path = result / "evidence.tsv"
    annotations_path = result / "candidate-annotations.json"
    summary_path = native / "identification-summary.json"
    baseline_candidates_path = baseline_result / "candidates.tsv"
    statistics_path = result / "rt-stop-statistics.tsv.gz"

    site_fields, all_sites = rows(all_sites_path)
    enriched_fields, enriched_sites = rows(enriched_sites_path)
    assignment_fields, assignments = rows(assignment_path)
    _entity_fields, entities = rows(entities_path)
    _stable_fields, stable_ids = rows(stable_ids_path)
    _projected_fields, projected = rows(projected_path)
    _annotation_evidence_fields, annotation_evidence = rows(annotation_evidence_path)
    candidate_fields, candidate_rows = rows(candidates_path)
    _public_evidence_fields, public_evidence = rows(evidence_path)
    baseline_fields, baseline_candidates = rows(baseline_candidates_path)

    if site_fields != enriched_fields:
        raise ValueError("Cell21 all-site and enriched-site headers differ")
    if not set(enriched_fields) <= set(assignment_fields) or set(assignment_fields) - set(
        enriched_fields
    ) != {"assignment_status"}:
        raise ValueError("Cell21 assignment headers differ from the enriched-site contract")
    if candidate_fields != baseline_fields:
        raise ValueError("Cell21 public candidate headers differ from the paper baseline")

    site_by_id = {row["site_id"]: row for row in enriched_sites}
    if len(site_by_id) != len(enriched_sites):
        raise ValueError("Cell21 enriched source sites contain duplicate identifiers")
    entity_by_key = {row["entity_key"]: row for row in entities}
    if len(entity_by_key) != len(entities):
        raise ValueError("Cell21 coordinate entities contain duplicate keys")
    stable_id_set = {row["primary_rna_id"] for row in stable_ids}
    if len(stable_id_set) != len(stable_ids):
        raise ValueError("Cell21 stable RNA identifiers contain duplicates")

    statistics_rows = _read_gzip_tsv(statistics_path) if statistics_path.is_file() else []
    statistics_by_site = {(row["group_id"], row["feature_id"]): row for row in statistics_rows}
    statistics_count = Counter(row["group_id"] for row in statistics_rows)
    has_site_statistics = bool(statistics_rows)

    candidate_by_id = {row["candidate_id"]: row for row in candidate_rows}
    if len(candidate_by_id) != len(candidate_rows):
        raise ValueError("Cell21 public candidates contain duplicate identifiers")
    public_evidence_by_id = {row["candidate_id"]: row for row in public_evidence}
    if len(public_evidence_by_id) != len(public_evidence):
        raise ValueError("Cell21 public evidence contains duplicate candidate identifiers")

    expected_candidate_ids: set[str] = set()
    expected_evidence_ids: set[str] = set()
    site_closure = True
    entity_closure = True
    stable_id_closure = True
    candidate_field_mismatches = 0
    evidence_field_mismatches = 0
    candidate_examples: list[dict[str, object]] = []
    evidence_examples: list[dict[str, object]] = []
    for row in annotation_evidence:
        site = site_by_id.get(row["site_id"])
        entity = entity_by_key.get(row["entity_key"])
        site_closure = site_closure and site is not None
        entity_closure = entity_closure and entity is not None
        stable_id_closure = stable_id_closure and row["primary_rna_id"] in stable_id_set
        if site is None or entity is None:
            continue
        candidate_id = _cell21_candidate_id(
            row["site_id"],
            row["projection_id"],
            row["entity_key"],
        )
        expected_candidate_ids.add(candidate_id)
        expected_evidence_ids.add(candidate_id)
        expected_candidate = {
            "candidate_id": candidate_id,
            "evidence_level": "site",
            "locus": f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})",
            "rna_id": row["primary_rna_id"],
            "rna_type": row["rna_type"],
            "annotation_locus": (
                f"{entity['chrom']}:{entity['start']}-{entity['end']}({entity['strand']})"
            ),
            "description": entity["description"],
            "evidence_state": "candidate_without_chemical_validation",
            "sources": row["branch"],
            "source_site_id": row["site_id"],
            "source_reference": row["reference_id"],
            "source_position": site["reference_position"],
            "projection_locus_count": row["projection_locus_count"],
            "projection_source": row["projection_source"],
        }
        observed = candidate_by_id.get(candidate_id)
        if observed != expected_candidate:
            candidate_field_mismatches += 1
            if len(candidate_examples) < 2:
                candidate_examples.append(
                    {
                        "candidate_id": candidate_id,
                        "expected": expected_candidate,
                        "observed": observed,
                    }
                )

        expected_public_evidence = {
            "candidate_id": candidate_id,
            "evidence_level": "site",
            "group_id": row["cohort"],
            "sample_id": "",
            "site": f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})",
            "log2fc": site["log2FC"],
            "p_value": "",
            "fdr": "",
            "reads_input": site["reads_input"],
            "reads_enriched": site["reads_enriched"],
            "rpm_input": site["RPM_input"],
            "rpm_enriched": site["RPM_enriched"],
            "branch": row["branch"],
            "evidence_state": "candidate_without_chemical_validation",
        }
        if has_site_statistics:
            feature_id = (
                f"{site['branch']}|{site['strand']}|"
                f"{site['reference_id']}:{site['reference_position']}"
            )
            statistics = statistics_by_site.get((row["cohort"], feature_id))
            expected_public_evidence.update(
                {
                    "fold_change_status": _effect_state(site["log2FC"]),
                    "p_value": statistics["p_value"] if statistics else "",
                    "fdr": statistics["fdr"] if statistics else "",
                    "statistics_status": "tested" if statistics else "not_calculated",
                    "statistics_method": statistics["statistics_method"] if statistics else "",
                    "statistics_depth": statistics["statistics_depth"] if statistics else "",
                    "model_log2fc": statistics["model_log2fc"] if statistics else "",
                    "tested_source_sites": (
                        str(statistics_count[row["cohort"]]) if statistics else ""
                    ),
                }
            )
        observed_evidence = public_evidence_by_id.get(candidate_id)
        if observed_evidence != expected_public_evidence:
            evidence_field_mismatches += 1
            if len(evidence_examples) < 2:
                evidence_examples.append(
                    {
                        "candidate_id": candidate_id,
                        "expected": expected_public_evidence,
                        "observed": observed_evidence,
                    }
                )

    annotations = json.loads(annotations_path.read_text(encoding="utf-8"))
    annotation_candidates = annotations.get("candidates", {})
    annotation_keys = (
        set(annotation_candidates) if isinstance(annotation_candidates, dict) else set()
    )
    quality = annotations.get("annotation_quality", {})
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    species_summary = {row["species"]: row for row in summary.get("species", [])}["human"]
    assignment_counts = Counter(row["assignment_status"] for row in assignments)
    assignment_total = sum(assignment_counts.values())

    checks = {
        "candidate_header_matches_baseline": True,
        "candidate_rows_equal_annotation_evidence": len(candidate_rows) == len(annotation_evidence),
        "evidence_rows_equal_candidates": len(public_evidence) == len(candidate_rows),
        "candidate_ids_match_annotation_evidence": set(candidate_by_id) == expected_candidate_ids,
        "evidence_ids_match_annotation_evidence": set(public_evidence_by_id)
        == expected_evidence_ids,
        "candidate_fields_match_annotation_evidence": candidate_field_mismatches == 0,
        "evidence_fields_match_annotation_evidence": evidence_field_mismatches == 0,
        "all_annotation_sites_are_enriched": site_closure,
        "all_entity_keys_are_registered": entity_closure,
        "all_primary_ids_are_stable": stable_id_closure,
        "assignment_rows_equal_enriched_sites": len(assignments) == len(enriched_sites),
        "assignment_total_matches": assignment_total == len(assignments),
        "annotation_keys_match_stable_ids": annotation_keys == stable_id_set,
        "annotation_quality_total": quality.get("total") == len(stable_id_set),
        "annotation_locations_complete": (
            int(quality.get("with_genomic_location", -1))
            + int(quality.get("with_rna_reference_only", -1))
            + int(quality.get("without_location", -1))
            == len(stable_id_set)
        ),
        "summary_site_count": species_summary["source_sites"] == len(all_sites),
        "summary_enriched_site_count": species_summary["enriched_source_sites"]
        == len(enriched_sites),
        "summary_entity_count": species_summary["coordinate_entities"] == len(entities),
        "summary_stable_id_count": species_summary["stable_ids"] == len(stable_id_set),
        "summary_projected_locus_count": species_summary["projected_locus_rows"] == len(projected),
        "summary_assignment_counts": species_summary["assignment_counts"]
        == dict(assignment_counts),
        "site_statistics_cover_all_annotation_evidence": (
            not has_site_statistics
            or all(
                (
                    row["cohort"],
                    f"{site_by_id[row['site_id']]['branch']}|"
                    f"{site_by_id[row['site_id']]['strand']}|"
                    f"{site_by_id[row['site_id']]['reference_id']}:"
                    f"{site_by_id[row['site_id']]['reference_position']}",
                )
                in statistics_by_site
                for row in annotation_evidence
            )
        ),
    }
    receipt: dict[str, Any] = {
        "mode": "cell21-unified-reference",
        "status": "matched" if all(checks.values()) else "mismatch",
        "checks": checks,
        "native": {
            "all_rtstop_sites": len(all_sites),
            "enriched_source_sites": len(enriched_sites),
            "assignments": len(assignments),
            "assignment_counts": dict(sorted(assignment_counts.items())),
            "coordinate_entities": len(entities),
            "stable_ids": len(stable_ids),
            "projected_loci": len(projected),
            "annotation_evidence_rows": len(annotation_evidence),
            "summary": species_summary,
        },
        "public": {
            "candidate_rows": len(candidate_rows),
            "evidence_rows": len(public_evidence),
            "unique_candidates": len(candidate_by_id),
            "annotation_candidates": len(annotation_keys),
            "site_statistics_rows": len(statistics_rows),
            "site_statistics_groups": dict(sorted(statistics_count.items())),
            "site_statistics_contract": (
                "included" if has_site_statistics else "not_available_in_saved_result"
            ),
            "annotation_quality": quality,
            "rna_type_counts": dict(
                sorted(Counter(row["rna_type"] for row in candidate_rows).items())
            ),
            "candidate_field_mismatches": candidate_field_mismatches,
            "evidence_field_mismatches": evidence_field_mismatches,
            "candidate_mismatch_examples": candidate_examples,
            "evidence_mismatch_examples": evidence_examples,
        },
        "paper_baseline": {
            "candidate_rows": len(baseline_candidates),
            "role": (
                "historical reference-specific candidate expansion; "
                "not a unified-reference constant"
            ),
        },
        "reference_delta": {
            "all_rtstop_sites_changed": len(all_sites) != 52931,
            "enriched_source_sites_changed": len(enriched_sites) != 17302,
            "annotation_expansion_changed": len(annotation_evidence) != 20825,
        },
    }
    return receipt


def main() -> int:
    """Write a comparison receipt and fail when scientific tables differ."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-result", required=True, type=Path)
    parser.add_argument("--baseline-job", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--wga-glycorna-unified-reference",
        dest="cell24_unified_reference",
        action="store_true",
        help=(
            "Require identical WGA glycoRNA profiling statistics while accepting annotation "
            "reclassification from the selected unified reference."
        ),
    )
    parser.add_argument(
        "--rt-stop-mapping-unified-reference",
        dest="cell21_unified_reference",
        action="store_true",
        help=(
            "Audit unified RT-stop source-site and annotation expansion while "
            "retaining paper-baseline counts only as historical context."
        ),
    )
    args = parser.parse_args()
    if args.cell21_unified_reference:
        receipt = compare_cell21_unified_reference(
            args.package_result,
            args.baseline_job,
        )
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        print(json.dumps(receipt, indent=2))
        return 0 if receipt["status"] == "matched" else 1
    if args.cell24_unified_reference:
        receipt = compare_cell24_unified_reference(
            args.package_result,
            args.baseline_job,
        )
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        print(json.dumps(receipt, indent=2))
        return 0 if receipt["status"] == "matched" else 1

    comparison = {}
    for name in ("candidates.tsv", "evidence.tsv"):
        comparison[name] = compare_table(
            args.package_result / "analysis/result" / name,
            args.baseline_job / "analysis/result" / name,
        )
    passed = all(
        value["same_header"]
        and value["same_rows_keyed"]
        and value["package_rows"] == value["baseline_rows"]
        for value in comparison.values()
    )
    receipt = {
        "mode": "strict-web-tables",
        "status": "matched" if passed else "mismatch",
        "tables": comparison,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(receipt, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
