#!/usr/bin/env python3
"""Purpose: Build a deterministic synthetic FASTQ technical positive from one reference transcript.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import zipfile
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def transcript_sequence(archive_path: Path, transcript_id: str) -> str:
    with zipfile.ZipFile(archive_path) as archive:
        members = [name for name in archive.namelist() if name.endswith("transcripts.fa")]
        if len(members) != 1:
            raise ValueError(f"expected one transcripts.fa member, found {len(members)}")
        with archive.open(members[0]) as raw:
            stream = io.TextIOWrapper(raw, encoding="utf-8")
            current: str | None = None
            sequence: list[str] = []
            for line in stream:
                if line.startswith(">"):
                    if current == transcript_id:
                        break
                    if current is not None:
                        sequence = []
                    current = line[1:].split()[0]
                elif current == transcript_id:
                    sequence.append(line.strip())
            if current != transcript_id or not sequence:
                raise ValueError(f"transcript not found in reference archive: {transcript_id}")
            return "".join(sequence)


def deterministic_offsets(sequence_length: int, read_length: int, read_count: int) -> list[int]:
    maximum = sequence_length - read_length
    if maximum < 0:
        raise ValueError("read length exceeds transcript length")
    if read_count < 1:
        raise ValueError("read count must be positive")
    if read_count == 1:
        return [0]
    offsets = [round(index * maximum / (read_count - 1)) for index in range(read_count)]
    if len(set(offsets)) != read_count:
        raise ValueError("requested read count does not produce unique offsets")
    return offsets


def write_fastq(
    path: Path,
    transcript_id: str,
    sequence: str,
    offsets: list[int],
    read_length: int,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as stream,
    ):
        for index, offset in enumerate(offsets, start=1):
            read = sequence[offset : offset + read_length]
            header = (
                f"@chicken-amour-synthetic.{index:04d} "
                f"transcript={transcript_id} start={offset} strand=+"
            )
            record = f"{header}\n{read}\n+\n{'I' * read_length}\n"
            stream.write(record.encode("ascii"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-zip", type=Path, required=True)
    parser.add_argument("--transcript-id", default="ENSGALT00010000007.1")
    parser.add_argument("--read-length", type=int, default=50)
    parser.add_argument("--read-count", type=int, default=120)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    sequence = transcript_sequence(args.reference_zip, args.transcript_id)
    offsets = deterministic_offsets(len(sequence), args.read_length, args.read_count)
    reads = [sequence[offset : offset + args.read_length] for offset in offsets]
    if len(set(reads)) != len(reads):
        raise ValueError("synthetic reads are not unique")
    write_fastq(args.output, args.transcript_id, sequence, offsets, args.read_length)
    summary = {
        "reference_zip": str(args.reference_zip),
        "reference_zip_sha256": sha256(args.reference_zip),
        "transcript_id": args.transcript_id,
        "transcript_length": len(sequence),
        "read_length": args.read_length,
        "read_count": args.read_count,
        "unique_sequences": len(set(reads)),
        "first_offset": offsets[0],
        "last_offset": offsets[-1],
        "fastq": str(args.output),
        "fastq_bytes": args.output.stat().st_size,
        "fastq_sha256": sha256(args.output),
    }
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
