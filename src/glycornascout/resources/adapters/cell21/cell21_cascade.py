# Native Cell21 stage helpers, isolated from the legacy CLI.
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from functools import lru_cache
from collections import Counter
from pathlib import Path
import numpy as np

MAPQ_VALUES = (30, 42)
TAG_FILTERS = ("unique", "perfect_unique")


def load_repeat_segments(path):
    if not path:
        return {}
    segments = {}
    seen = set()
    with Path(path).open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            reference_id = row["reference_id"] if "reference_id" in row else "Repeat_regions"
            member_id = row["source_reference_id"]
            start = int(row["segment_start_0"])
            end = int(row["segment_end_0"])
            if member_id in seen:
                raise ValueError(f"Duplicate repeat member: {member_id}")
            if start < 0 or end <= start:
                raise ValueError(f"Invalid repeat window: {member_id}")
            seen.add(member_id)
            segments.setdefault(reference_id, []).append((member_id, start, end))
    for rows in segments.values():
        rows.sort(key=lambda item: item[1])
        for left, right in zip(rows, rows[1:]):
            if right[1] < left[2]:
                raise ValueError("Overlapping repeat segment windows")
    return segments


def repeat_signal_key(stage_name, chrom, position, segments):
    raw_key = f"{chrom}:{position}"
    if stage_name != "repeat" or not segments:
        return raw_key
    if chrom not in segments:
        raise ValueError(f"Repeat segment table lacks container: {chrom}")
    for member_id, start, end in segments[chrom]:
        if start <= position < end:
            return f"{member_id}:{position - start}"
    return raw_key


@lru_cache(maxsize=None)
def bowtie2_version(executable: str) -> tuple[int, int, int] | None:
    completed = subprocess.run([executable, "--version"], capture_output=True, text=True, check=True)
    match = re.search(r"version\s+(\d+)\.(\d+)\.(\d+)", completed.stdout)
    return tuple(map(int, match.groups())) if match else None


def requires_legacy_unaligned_workaround(executable: str) -> bool:
    return bowtie2_version(executable) == (2, 1, 0)


def index_exists(prefix: Path) -> bool:
    suffixes = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
    large_suffixes = tuple(suffix.replace(".bt2", ".bt2l") for suffix in suffixes)
    return all(Path(f"{prefix}{suffix}").is_file() for suffix in suffixes) or all(
        Path(f"{prefix}{suffix}").is_file() for suffix in large_suffixes
    )


def cigar_reference_span(cigar: str) -> int:
    return sum(int(length) for length, operation in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if operation in "MDN=X")


def rtstop_position(start: int, end: int, strand: str, rule: str) -> int:
    coordinates = {
        "plus=start-1;minus=end+1": {"+": start - 1, "-": end + 1},
        "recovered_main_pipeline_start_minus1_end_plus1": {"+": start - 1, "-": end + 1},
        "recovered_correlateCLIP_start_end": {"+": start, "-": end},
        "read_5_prime": {"+": start, "-": end - 1},
        "read_5prime_base_start_endminus1": {"+": start, "-": end - 1},
        "rtstop_immediately_outside_read_startminus1_end": {"+": start - 1, "-": end},
        "one_base_inside_read_startplus1_endminus2": {"+": start + 1, "-": end - 2},
        "read_3prime_base_endminus1_start": {"+": end - 1, "-": start},
        "read_3prime_toward_5prime_endminus2_startplus1": {"+": end - 2, "-": start + 1},
        "read_3prime_toward_3prime_end_startminus1": {"+": end, "-": start - 1},
    }
    try:
        return coordinates[rule][strand]
    except KeyError as error:
        raise ValueError(f"Unsupported RT-stop rule or strand: {rule}/{strand}") from error


def sam_alignment_filters(mapq_value: int, optional_fields: list[str]) -> list[str]:
    filters = [str(threshold) for threshold in MAPQ_VALUES if mapq_value >= threshold]
    unique = not any(field.startswith("XS:") for field in optional_fields)
    if unique:
        filters.append("unique")
        if any(field == "NM:i:0" for field in optional_fields):
            filters.append("perfect_unique")
    return filters


def parse_bowtie_log(path: Path) -> dict[str, int | float]:
    text = path.read_text(encoding="utf-8", errors="replace")
    patterns = {
        "input_reads": r"^\s*(\d+) reads; of these:$",
        "unaligned_reads": r"^\s*(\d+) \([^\n]+\) aligned 0 times$",
        "aligned_once_reads": r"^\s*(\d+) \([^\n]+\) aligned exactly 1 time$",
        "aligned_multiple_reads": r"^\s*(\d+) \([^\n]+\) aligned >1 times$",
        "overall_alignment_rate_percent": r"^([0-9.]+)% overall alignment rate$",
    }
    values: dict[str, int | float] = {}
    for field, pattern in patterns.items():
        match = re.search(pattern, text, flags=re.MULTILINE)
        if not match:
            raise RuntimeError(f"Bowtie2 log lacks {field}: {path}")
        values[field] = float(match.group(1)) if field.endswith("percent") else int(match.group(1))
    return values


def canonical_chrom(name: str) -> str:
    if name in {"MT", "chrM"}:
        return "chrMT"
    if name.startswith("chr"):
        return name
    return f"chr{name}"


class RepeatMaskIndex:
    """Compact strand-specific interval overlap index."""

    def __init__(self, path: Path):
        raw: dict[tuple[str, str], list[tuple[int, int]]] = {}
        with path.open(encoding="ascii") as handle:
            for line in handle:
                chrom, start, end, _, _, strand = line.rstrip("\n").split("\t")
                raw.setdefault((canonical_chrom(chrom), strand), []).append((int(start), int(end)))
        self.intervals: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}
        for key, rows in raw.items():
            rows.sort()
            starts = np.fromiter((row[0] for row in rows), dtype=np.int64)
            prefix_max_ends = np.maximum.accumulate(np.fromiter((row[1] for row in rows), dtype=np.int64))
            self.intervals[key] = starts, prefix_max_ends

    def overlaps(self, chrom: str, start: int, end: int, strand: str) -> bool:
        values = self.intervals.get((canonical_chrom(chrom), strand))
        if values is None:
            return False
        starts, prefix_max_ends = values
        index = int(np.searchsorted(starts, end, side="left")) - 1
        return index >= 0 and int(prefix_max_ends[index]) > start

def write_json_gz(path: Path, payload: dict) -> None:
    temporary = path.with_suffix(".json.gz.part")
    with gzip.open(temporary, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"), sort_keys=True)
    temporary.replace(path)


def run_stage(
    stage_name: str,
    index: Path,
    input_fastq: Path,
    output_unaligned: Path | None,
    log_path: Path,
    threads: int,
    max_reads: int | None,
    masker: RepeatMaskIndex | None,
    bowtie2: str,
    unaligned_format: str,
    aligner_args: list[str] | None = None,
    signal_weight: str = "molecule",
    rtstop_rule: str = "plus=start-1;minus=end+1",
    repeat_segments=None,
) -> tuple[dict, dict]:
    segments = load_repeat_segments(repeat_segments)
    command = [bowtie2]
    if unaligned_format == "gzip" and not requires_legacy_unaligned_workaround(bowtie2):
        command.append("--no-unal")
    command.extend(aligner_args or [])
    command.extend(
        [
        "-p",
        str(threads),
        "-x",
        str(index),
        "-U",
        str(input_fastq),
        ]
    )
    temporary_unaligned = None
    if output_unaligned is not None:
        part_suffix = ".part.fastq.gz" if unaligned_format == "gzip" else ".part.fastq"
        temporary_unaligned = output_unaligned.with_name(output_unaligned.stem + part_suffix)
        command.extend(["--un-gz" if unaligned_format == "gzip" else "--un", str(temporary_unaligned)])
    if max_reads is not None:
        command.extend(["-u", str(max_reads)])
    # Bowtie2 2.1.0 treats ``-S -`` as a literal file named ``-``.  Omitting
    # ``-S`` writes SAM to stdout in both the historical and current releases.

    filter_names = tuple(str(mapq) for mapq in MAPQ_VALUES) + TAG_FILTERS
    reference_counts = {name: Counter() for name in filter_names}
    rtstops = {name: {"+": Counter(), "-": Counter()} for name in filter_names}
    rtstops_unmasked = {name: {"+": Counter(), "-": Counter()} for name in filter_names}
    mapped_primary = 0
    mapped_read_names: set[str] = set()
    weighted_mapped_reads = 0
    with log_path.open("w", encoding="utf-8") as stderr:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=stderr, text=True, encoding="ascii", errors="replace")
        assert process.stdout is not None
        for line in process.stdout:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            flag = int(fields[1])
            if flag & (4 | 256 | 2048):
                continue
            mapped_primary += 1
            read_weight = 1
            if signal_weight == "collapsed_count":
                match = re.search(r"_x(\d+)$", fields[0])
                read_weight = int(match.group(1)) if match else 1
            if fields[0] not in mapped_read_names:
                mapped_read_names.add(fields[0])
                weighted_mapped_reads += read_weight
            mapq_value = int(fields[4])
            chrom = fields[2]
            start = int(fields[3]) - 1
            end = start + cigar_reference_span(fields[5])
            strand = "-" if flag & 16 else "+"
            position = rtstop_position(start, end, strand, rtstop_rule)
            for key in sam_alignment_filters(mapq_value, fields[11:]):
                reference_counts[key][chrom] += read_weight
                if position < 0:
                    continue
                signal_key = repeat_signal_key(stage_name, chrom, position, segments)
                if stage_name.endswith("genome"):
                    signal_key = f"{canonical_chrom(chrom)}:{position}"
                rtstops_unmasked[key][strand][signal_key] += read_weight
                if masker is None or not masker.overlaps(chrom, start, end, strand):
                    rtstops[key][strand][signal_key] += read_weight
        return_code = process.wait()
    if return_code:
        raise subprocess.CalledProcessError(return_code, command)
    if temporary_unaligned is not None:
        temporary_unaligned.replace(output_unaligned)

    stats = parse_bowtie_log(log_path)
    stats["mapped_primary_sam_records"] = mapped_primary
    stats["mapped_distinct_read_records"] = len(mapped_read_names)
    stats["weighted_mapped_reads"] = weighted_mapped_reads
    stats["conservation_ok"] = (
        stats["input_reads"]
        == stats["unaligned_reads"] + stats["aligned_once_reads"] + stats["aligned_multiple_reads"]
    )
    for key in filter_names:
        stats_prefix = f"mapq{key}" if key.isdigit() else key
        stats[f"{stats_prefix}_alignments"] = sum(reference_counts[key].values())
        stats[f"{stats_prefix}_rtstops_after_mask"] = sum(
            sum(counter.values()) for counter in rtstops[key].values()
        )
        stats[f"{stats_prefix}_rtstops_before_mask"] = sum(
            sum(counter.values()) for counter in rtstops_unmasked[key].values()
        )
    signal = {
        "reference_counts": {key: dict(value) for key, value in reference_counts.items()},
        "rtstops": {
            key: {strand: dict(counter) for strand, counter in strands.items()} for key, strands in rtstops.items()
        },
        "rtstops_unmasked": {
            key: {strand: dict(counter) for strand, counter in strands.items()}
            for key, strands in rtstops_unmasked.items()
        },
    }
    return stats, signal
