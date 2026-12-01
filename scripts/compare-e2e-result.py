#!/usr/bin/env python3
# Purpose: Compare package full-FASTQ candidates and evidence with a saved Web baseline
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Compare representative result tables and report row/field-level differences."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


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


def main() -> int:
    """Write a comparison receipt and fail when scientific tables differ."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-result", required=True, type=Path)
    parser.add_argument("--baseline-job", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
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
    receipt = {"status": "matched" if passed else "mismatch", "tables": comparison}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(receipt, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
