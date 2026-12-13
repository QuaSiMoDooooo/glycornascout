#!/usr/bin/env python3
# Purpose: Run archived mouse preprocessing, two-stage mapping, and count merging
# Created: 2026-10-11
# Creator: Quasimodo
# Last modified: 2026-10-12
"""Archive-local entry points for the PDF/meisq mouse analysis chain."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import sqlite3
import subprocess
from pathlib import Path

from mapper_core import prepare_database, read_weight, run_stage


BASE = Path(__file__).resolve().parents[2]
SCRIPT = Path(__file__).resolve().parent
LOG = logging.getLogger(__name__)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def count_fastq(path: Path, minimum_length: int) -> tuple[int, int]:
    opener = gzip.open if path.suffix == ".gz" else open
    unique = weighted = 0
    with opener(path, "rt", encoding="ascii") as handle:
        while (header := handle.readline()):
            sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
            if not quality or not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record in {path}")
            if len(sequence.rstrip("\n")) != len(quality.rstrip("\n")):
                raise ValueError(f"Sequence/quality length mismatch in {path}")
            if len(sequence.rstrip("\n")) < minimum_length:
                raise ValueError(f"Read shorter than {minimum_length} nt in {path}")
            weighted += read_weight(header[1:].strip().split()[0])
            unique += 1
    if unique == 0:
        raise ValueError(f"No FASTQ records in {path}")
    return unique, weighted


def check_references(args: argparse.Namespace) -> None:
    import subprocess

    names = ("1", "2", "3", "4", "rev.1", "rev.2")
    for prefix in (args.ncrna_index, args.genome_index):
        if not any(all(Path(f"{prefix}.{name}.{extension}").is_file() and
                       Path(f"{prefix}.{name}.{extension}").stat().st_size > 0 for name in names)
                   for extension in ('bt2', 'bt2l')):
            raise FileNotFoundError(f'Incomplete Bowtie2 index: {prefix}')
    if sha256(args.ncrna_fasta) != args.ncrna_sha256:
        raise ValueError("Selected ncRNA FASTA checksum does not match the task configuration")
    version = subprocess.run(["bowtie2", "--version"], check=True, capture_output=True, text=True).stdout.splitlines()[0]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"ncrna_fasta_sha256": sha256(args.ncrna_fasta),
                                       "bowtie2_version": version,
                                       "ncrna_index": str(args.ncrna_index),
                                       "genome_index": str(args.genome_index)}, indent=2) + "\n")


def preprocess(args: argparse.Namespace) -> None:
    """Replay the recovered YaleLuLab mode-2 adapter clip/collapse order."""
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    source_fasta = args.output.with_suffix(".source.fa.part")
    clipped_fasta = args.output.with_suffix(".clipped.fa.part")
    collapsed_fasta = args.output.with_suffix(".collapsed.fa.part")
    output_part = args.output.with_name(args.output.name + ".part")
    if any(p.exists() for p in (source_fasta, clipped_fasta, collapsed_fasta, output_part)):
        raise FileExistsError("Remove or inspect an incomplete preprocessing file before rerun")
    opener = gzip.open if args.input.suffix == ".gz" else open
    try:
        with opener(args.input, "rt", encoding="ascii") as source, source_fasta.open("w", encoding="ascii") as dest:
            while (header := source.readline()):
                sequence, plus, quality = source.readline(), source.readline(), source.readline()
                if not quality or not header.startswith("@") or not plus.startswith("+"):
                    raise ValueError(f"Malformed raw FASTQ in {args.input}")
                sequence = sequence.rstrip("\n")
                if len(sequence) != len(quality.rstrip("\n")):
                    raise ValueError(f"Raw FASTQ sequence/quality mismatch in {args.input}")
                dest.write(f">{header[1:].strip().split()[0]}\n{sequence}\n")
        subprocess.run(["perl", str(SCRIPT / "DeepSeq_clip_adaptors.pl"), "-f", str(source_fasta),
                        "-o", str(clipped_fasta), "-A", args.adapter, "-M", "2"], check=True)
        with collapsed_fasta.open("w", encoding="ascii") as dest:
            subprocess.run(["perl", str(SCRIPT / "DeepSeq_collapse_reads.pl"),
                            str(clipped_fasta), args.prefix], stdout=dest, check=True)
        unique = weighted = 0
        with collapsed_fasta.open(encoding="ascii") as source, gzip.open(output_part, "wt", encoding="ascii", compresslevel=3) as dest:
            while (header := source.readline()):
                sequence = source.readline().rstrip("\n")
                if not header.startswith(">") or not sequence:
                    raise ValueError(f"Malformed collapsed FASTA in {collapsed_fasta}")
                if len(sequence) >= args.minimum_length:
                    name = header[1:].strip()
                    dest.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")
                    unique += 1
                    weighted += read_weight(name)
        if not unique:
            raise ValueError("No reads after length filter")
        output_part.replace(args.output)
        LOG.info("%s: %d collapsed reads, weight %d", args.input, unique, weighted)
    finally:
        for path in (source_fasta, clipped_fasta, collapsed_fasta):
            path.unlink(missing_ok=True)
        output_part.unlink(missing_ok=True)


def map_sample(args: argparse.Namespace) -> None:
    if args.output.exists():
        raise FileExistsError(args.output)
    unique, weighted = count_fastq(args.input, args.minimum_length)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    db_part = args.output.with_name(args.output.name + ".part")
    if db_part.exists():
        raise FileExistsError(db_part)
    connection = prepare_database(db_part)
    input_hash = sha256(args.input)
    rows = []
    try:
        if args.aligner_config:
            options = json.loads(args.aligner_config)
            first_args = options["ncRNA"]
            second_args = options["genome"]
        else:
            # Queued jobs created before configurable parameters have no aligner_args.
            common = ["-D", "20", "-R", "3", "-N", "0", "-L", "18", "-i", "S,1,0.50"]
            first_args = [*common, "-k", "3", "--score-min", "L,0,-0.6", "--norc"]
            second_args = [*common, "-k", "10", "--score-min", "L,0,-0.6", "--norc"]
        outdir = args.output.parent
        result = run_stage(connection, args.sample, 1, "ncRNA", args.input, outdir,
                           args.ncrna_index, first_args, args.threads, unique, input_hash)
        remaining = int(result["unaligned_reads"])
        nc_unaligned = outdir / "01-ncRNA.unaligned.fastq.gz"
        run_stage(connection, args.sample, 2, "genome", nc_unaligned, outdir,
                  args.genome_index, second_args, args.threads, remaining, input_hash)
        connection.row_factory = sqlite3.Row
        rows = [dict(row) for row in connection.execute(
            "SELECT * FROM stage_accounting WHERE accession=? ORDER BY stage_number", (args.sample,))]
        if len(rows) != 2 or rows[0]["weighted_mapped_reads"] + rows[1]["weighted_mapped_reads"] > weighted:
            raise ValueError("Invalid stage accounting")
        observed = connection.execute("SELECT SUM(count) FROM site_counts WHERE accession=?", (args.sample,)).fetchone()[0]
        if observed != sum(row["weighted_mapped_reads"] for row in rows):
            raise ValueError(f"Site weights do not equal mapped weights: {args.sample}")
        connection.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    finally:
        connection.close()
    db_part.replace(args.output)
    with args.accounting.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*rows[0], "conservation_ok", "max_reads"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({**row, "conservation_ok": "True", "max_reads": "ALL"} for row in rows)


def merge(args: argparse.Namespace) -> None:
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    part = args.output.with_name(args.output.name + ".part")
    if part.exists():
        raise FileExistsError(part)
    connection = prepare_database(part)
    accounting = []
    try:
        for sample, db in zip(args.samples, args.databases, strict=True):
            with sqlite3.connect(db) as source:
                source.row_factory = sqlite3.Row
                rows = [dict(row) for row in source.execute(
                    "SELECT * FROM stage_accounting WHERE accession=? ORDER BY stage_number", (sample,))]
                if len(rows) != 2 or [row["stage"] for row in rows] != ["ncRNA", "genome"]:
                    raise ValueError(f"Incomplete or out-of-order sample: {sample}")
                if rows[0]["unaligned_reads"] != rows[1]["input_reads"]:
                    raise ValueError(f"Stage handoff mismatch: {sample}")
                accounting.extend(rows)
                with connection:
                    connection.executemany("INSERT INTO stage_accounting VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                                           source.execute("SELECT * FROM stage_accounting WHERE accession=?", (sample,)))
                    connection.executemany("INSERT INTO completed VALUES (?,?,?,?)",
                                           source.execute("SELECT * FROM completed WHERE accession=?", (sample,)))
                    cursor = source.execute("SELECT * FROM site_counts WHERE accession=?", (sample,))
                    while (batch := cursor.fetchmany(50_000)):
                        connection.executemany("INSERT INTO site_counts VALUES (?,?,?,?,?,?,?,?,?,?)", batch)
                observed = connection.execute("SELECT SUM(count) FROM site_counts WHERE accession=?", (sample,)).fetchone()[0]
                if observed != sum(row["weighted_mapped_reads"] for row in rows):
                    raise ValueError(f"Merged site weights differ: {sample}")
        connection.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    finally:
        connection.close()
    part.replace(args.output)
    args.accounting.parent.mkdir(parents=True, exist_ok=True)
    with args.accounting.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*accounting[0], "conservation_ok", "max_reads"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({**row, "conservation_ok": "True", "max_reads": "ALL"} for row in accounting)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    check = sub.add_parser("check-references")
    check.add_argument("--ncrna-fasta", type=Path, required=True)
    check.add_argument("--ncrna-sha256", required=True)
    check.add_argument("--ncrna-index", type=Path, required=True)
    check.add_argument("--genome-index", type=Path, required=True)
    check.add_argument("--output", type=Path, required=True)
    prep = sub.add_parser("preprocess")
    prep.add_argument("--input", type=Path, required=True)
    prep.add_argument("--output", type=Path, required=True)
    prep.add_argument("--prefix", required=True)
    prep.add_argument("--adapter", required=True)
    prep.add_argument("--minimum-length", type=int, required=True)
    mapping = sub.add_parser("map-sample")
    mapping.add_argument("--sample", required=True)
    mapping.add_argument("--input", type=Path, required=True)
    mapping.add_argument("--ncrna-index", type=Path, required=True)
    mapping.add_argument("--genome-index", type=Path, required=True)
    mapping.add_argument("--minimum-length", type=int, required=True)
    mapping.add_argument("--aligner-config")
    mapping.add_argument("--threads", type=int, required=True)
    mapping.add_argument("--output", type=Path, required=True)
    mapping.add_argument("--accounting", type=Path, required=True)
    group = sub.add_parser("merge")
    group.add_argument("--samples", nargs="+", required=True)
    group.add_argument("--databases", nargs="+", type=Path, required=True)
    group.add_argument("--output", type=Path, required=True)
    group.add_argument("--accounting", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.command == "check-references":
        check_references(args)
    elif args.command == "preprocess":
        preprocess(args)
    elif args.command == "map-sample":
        map_sample(args)
    else:
        merge(args)


if __name__ == "__main__":
    main()
