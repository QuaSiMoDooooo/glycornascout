#!/usr/bin/env python3
# Purpose: Verify supplied ONT FASTQ checksums and record-level integrity
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import statistics
from pathlib import Path


def inspect_fastq(path: Path) -> tuple[int, int, int, float, int, int, str]:
    md5 = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            md5.update(block)
    lengths: list[int] = []
    with gzip.open(path, "rt", encoding="ascii") as handle:
        while True:
            name = handle.readline()
            if not name:
                break
            sequence = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            quality = handle.readline().rstrip("\r\n")
            if not sequence or not plus or not quality:
                raise ValueError(f"Incomplete FASTQ record in {path}")
            if not name.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record in {path}: {name[:80]!r}")
            if len(sequence) != len(quality):
                raise ValueError(f"Sequence/quality length mismatch in {path}: {name[:80]!r}")
            lengths.append(len(sequence))
    if not lengths:
        raise ValueError(f"No reads found in {path}")
    return (
        len(lengths),
        sum(lengths),
        min(lengths),
        statistics.mean(lengths),
        int(statistics.median(lengths)),
        max(lengths),
        md5.hexdigest(),
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fastq-dir", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    with args.manifest.open(newline="", encoding="utf-8") as handle:
        manifest = {row["run_accession"]: row for row in csv.DictReader(handle, delimiter="\t")}
    fastqs = sorted(args.fastq_dir.glob("SRR*_1.fastq.gz"))
    if not fastqs:
        raise SystemExit(f"No SRR*_1.fastq.gz files found in {args.fastq_dir}")
    if {p.name.removesuffix("_1.fastq.gz") for p in fastqs} != set(manifest):
        raise SystemExit("FASTQ accessions do not exactly match the run manifest")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "run_accession", "local_file", "bytes", "expected_bytes", "md5", "expected_md5",
            "read_count", "expected_read_count", "base_count", "expected_base_count",
            "length_min", "length_mean", "length_median", "length_max", "status",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for path in fastqs:
            run = path.name.removesuffix("_1.fastq.gz")
            expected = manifest[run]
            n, bases, min_len, mean_len, median_len, max_len, md5 = inspect_fastq(path)
            observed = {
                "bytes": path.stat().st_size,
                "md5": md5,
                "read_count": n,
                "base_count": bases,
            }
            expected_values = {
                "bytes": int(expected["fastq_bytes"]),
                "md5": expected["fastq_md5"].lower(),
                "read_count": int(expected["read_count"]),
                "base_count": int(expected["base_count"]),
            }
            status = "PASS" if observed == expected_values else "FAIL"
            writer.writerow({
                "run_accession": run,
                "local_file": path.name,
                "bytes": observed["bytes"],
                "expected_bytes": expected_values["bytes"],
                "md5": md5,
                "expected_md5": expected_values["md5"],
                "read_count": n,
                "expected_read_count": expected_values["read_count"],
                "base_count": bases,
                "expected_base_count": expected_values["base_count"],
                "length_min": min_len,
                "length_mean": f"{mean_len:.3f}",
                "length_median": median_len,
                "length_max": max_len,
                "status": status,
            })
            if status != "PASS":
                raise SystemExit(f"Input validation failed for {run}: {observed} != {expected_values}")


if __name__ == "__main__":
    main()
