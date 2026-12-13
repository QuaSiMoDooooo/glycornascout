#!/usr/bin/env python3
# Purpose: Count primary Bowtie2 alignments for the archived mouse workflow
# Created: 2026-10-09
# Creator: Quasimodo
# Last modified: 2026-10-11
"""Count one primary location per collapsed read and audit secondary alignments."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import re
import sqlite3
import subprocess
from collections import Counter
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[2]
STAGE = PROJECT
DEFAULT_CONFIG = STAGE / "config/mouse-mapper-parameter-controls.json"
DEFAULT_OUT = STAGE / "data/work/mouse-mapper-parameter-controls"
WEIGHT = re.compile(r"_x([0-9]+)$")
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
LOG = logging.getLogger(__name__)


def project_path(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else PROJECT / path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_weight(name: str) -> int:
    match = WEIGHT.search(name)
    if not match:
        raise ValueError(f"Read ID lacks collapse weight: {name}")
    return int(match.group(1))


def reference_span(cigar: str) -> int:
    parts = CIGAR.findall(cigar)
    if not parts or "".join(f"{n}{op}" for n, op in parts) != cigar:
        raise ValueError(f"Invalid mapped CIGAR: {cigar}")
    return sum(int(n) for n, op in parts if op in "MDN=X")


def read_baseline(path: Path) -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    first = {row["accession"]: row for row in rows if row["stage_number"] == "1"}
    if len(rows) != 90 or len(first) != 9:
        raise ValueError("Baseline must contain 90 sample-stage rows")
    return first


def prepare_database(path: Path) -> sqlite3.Connection:
    path.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(path)
    connection.execute("PRAGMA journal_mode=WAL")
    connection.execute("PRAGMA synchronous=NORMAL")
    connection.execute("CREATE TABLE IF NOT EXISTS site_counts (branch TEXT NOT NULL, RNAname TEXT NOT NULL, RNAtype TEXT NOT NULL, ReadSeq TEXT NOT NULL, Start INTEGER NOT NULL, End INTEGER NOT NULL, ReverseStrand INTEGER NOT NULL, ReadLength INTEGER NOT NULL, accession TEXT NOT NULL, count INTEGER NOT NULL, PRIMARY KEY (branch,RNAname,ReadSeq,Start,End,ReverseStrand,accession)) WITHOUT ROWID")
    connection.execute("CREATE TABLE IF NOT EXISTS completed (accession TEXT NOT NULL, stage TEXT NOT NULL, mapped_reads INTEGER NOT NULL, weighted_reads INTEGER NOT NULL, PRIMARY KEY(accession,stage))")
    connection.execute("CREATE TABLE IF NOT EXISTS stage_accounting (accession TEXT NOT NULL, stage_number INTEGER NOT NULL, stage TEXT NOT NULL, input_reads INTEGER NOT NULL, unaligned_reads INTEGER NOT NULL, mapped_reads INTEGER NOT NULL, weighted_mapped_reads INTEGER NOT NULL, secondary_alignments INTEGER NOT NULL, reverse_primary_alignments INTEGER NOT NULL, nm_zero_primary INTEGER NOT NULL, nm_nonzero_primary INTEGER NOT NULL, input_sha256 TEXT NOT NULL, PRIMARY KEY(accession,stage))")
    return connection


def flush_counts(connection: sqlite3.Connection, counts: Counter[tuple]) -> None:
    if counts:
        connection.executemany("INSERT INTO site_counts VALUES (?,?,?,?,?,?,?,?,?,?) ON CONFLICT (branch,RNAname,ReadSeq,Start,End,ReverseStrand,accession) DO UPDATE SET count=count+excluded.count", ((*key, value) for key, value in counts.items()))
        counts.clear()


def run_stage(connection: sqlite3.Connection, accession: str, number: int, stage: str,
              input_fastq: Path, output_dir: Path, index: Path, aligner_args: list[str],
              threads: int, input_reads: int, input_hash: str) -> dict[str, int | str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    unaligned = output_dir / f"{number:02d}-{stage}.unaligned.fastq.gz"
    partial = output_dir / f"{number:02d}-{stage}.unaligned.part.fastq.gz"
    stderr_path = output_dir / f"{number:02d}-{stage}.bowtie2.log"
    command = ["bowtie2", *aligner_args, "-p", str(threads), "-x", str(index), "-U", str(input_fastq)]
    if stage != "genome":
        command += ["--un-gz", str(partial)]
    counters: Counter[str] = Counter()
    site_counts: Counter[tuple] = Counter()
    branch = "Genome" if stage == "genome" else "ncRNA"
    try:
        with stderr_path.open("w", encoding="utf-8") as error_handle, connection:
            process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=error_handle,
                                       text=True, encoding="ascii", errors="replace")
            try:
                assert process.stdout is not None
                for line in process.stdout:
                    if line.startswith("@"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 11:
                        raise ValueError(f"Malformed SAM row in {accession}/{stage}")
                    flag = int(fields[1])
                    if flag & 0x100 or flag & 0x800:
                        counters["secondary_alignments"] += 1
                        continue
                    weight = read_weight(fields[0])
                    if flag & 0x4:
                        counters["unaligned_reads"] += 1
                        continue
                    counters["mapped_reads"] += 1
                    counters["weighted_mapped_reads"] += weight
                    if flag & 0x10:
                        counters["reverse_primary_alignments"] += 1
                    tags = {item.split(":", 2)[0]: item.split(":", 2)[2]
                            for item in fields[11:] if item.count(":") >= 2}
                    if "NM" not in tags:
                        raise ValueError(f"Missing NM tag in {accession}/{stage}")
                    counters["nm_zero_primary" if int(tags["NM"]) == 0 else "nm_nonzero_primary"] += 1
                    start = int(fields[3])
                    sequence = fields[9]
                    end = start + reference_span(fields[5]) - 1
                    name = fields[2]
                    kind = "Genome" if stage == "genome" else name.split("__", 1)[0]
                    site_counts[(branch, name, kind, sequence, start, end,
                                 int(bool(flag & 0x10)), len(sequence), accession)] += weight
                    if len(site_counts) >= 50000:
                        flush_counts(connection, site_counts)
                return_code = process.wait()
                if return_code:
                    raise RuntimeError(f"Bowtie2 exit {return_code}: {accession}/{stage}; see {stderr_path}")
            finally:
                if process.poll() is None:
                    process.kill()
                    process.wait()
            flush_counts(connection, site_counts)
            if counters["mapped_reads"] + counters["unaligned_reads"] != input_reads:
                raise ValueError(f"Read conservation failed: {accession}/{stage}, {dict(counters)} vs {input_reads}")
            if stage != "genome":
                if not partial.is_file():
                    raise ValueError(f"Missing unaligned FASTQ: {partial}")
                partial.replace(unaligned)
            row = (accession, number, stage, input_reads, counters["unaligned_reads"],
                   counters["mapped_reads"], counters["weighted_mapped_reads"],
                   counters["secondary_alignments"], counters["reverse_primary_alignments"],
                   counters["nm_zero_primary"], counters["nm_nonzero_primary"], input_hash)
            connection.execute("INSERT INTO stage_accounting VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", row)
            connection.execute("INSERT INTO completed VALUES (?,?,?,?)", (accession, stage,
                               counters["mapped_reads"], counters["weighted_mapped_reads"]))
        LOG.info("%s %s: mapped=%d weighted=%d secondary=%d NM>0=%d", accession, stage,
                 counters["mapped_reads"], counters["weighted_mapped_reads"],
                 counters["secondary_alignments"], counters["nm_nonzero_primary"])
        return {"unaligned_reads": counters["unaligned_reads"]}
    except Exception:
        partial.unlink(missing_ok=True)
        raise


def export_accounting(connection: sqlite3.Connection, path: Path, stages: list[str],
                      accessions: list[str]) -> None:
    connection.row_factory = sqlite3.Row
    rows = [dict(row) for row in connection.execute("SELECT * FROM stage_accounting ORDER BY accession,stage_number")]
    if len(rows) != len(stages) * len(accessions):
        raise ValueError(f"Incomplete accounting: {len(rows)}/{len(stages) * len(accessions)}")
    for accession in accessions:
        sample_rows = [row for row in rows if row["accession"] == accession]
        if [row["stage"] for row in sample_rows] != stages:
            raise ValueError(f"Incorrect stage order: {accession}")
        if any(a["unaligned_reads"] != b["input_reads"] for a, b in zip(sample_rows, sample_rows[1:])):
            raise ValueError(f"Stage handoff failed: {accession}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) + ["conservation_ok", "max_reads"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({**row, "conservation_ok": "True", "max_reads": "ALL"} for row in rows)
