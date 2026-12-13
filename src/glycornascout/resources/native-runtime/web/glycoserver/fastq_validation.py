"""Bounded FASTQ preflight and streaming full-file integrity checks."""
from __future__ import annotations

import gzip
import hashlib
import io
import re
import time
import zlib
from pathlib import Path

MAX_LINE = 1024 * 1024
QUICK_READS = 2000
SEQUENCE = re.compile(rb"[ACGTUNacgtun]+\Z")
QUALITY = re.compile(rb"[\x21-\x7e]*\Z")


class HashingReader(io.RawIOBase):
    def __init__(self, source):
        self.source = source
        self.digest = hashlib.sha256()

    def readable(self):
        return True

    def read(self, size=-1):
        data = self.source.read(size)
        self.digest.update(data)
        return data

    def readinto(self, buffer):
        data = self.read(len(buffer))
        buffer[:len(data)] = data
        return len(data)


def inspect_fastq(path, *, full=False, expected_sha256=None, max_reads=QUICK_READS):
    """Return read count, elapsed time and (on full check) compressed-file SHA-256.

    Quick mode deliberately does not verify the gzip trailer or reads past max_reads.
    """
    path = Path(path)
    started = time.monotonic()
    if not path.name.endswith(('.fastq', '.fastq.gz', '.fq', '.fq.gz')):
        raise ValueError(f'{path.name}: expected .fq, .fq.gz, .fastq or .fastq.gz')
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'{path.name}: FASTQ file is missing or empty')
    compressed = path.name.endswith('.gz')
    try:
        with path.open('rb') as source:
            if compressed and source.read(2) != b'\x1f\x8b':
                raise ValueError(f'{path.name}: invalid gzip magic bytes')
            source.seek(0)
            reader = HashingReader(source) if full else source
            stream = gzip.GzipFile(fileobj=reader) if compressed else io.BufferedReader(reader)
            with stream:
                records = 0
                while full or records < max_reads:
                    header = stream.readline(MAX_LINE + 1)
                    if not header:
                        break
                    sequence = stream.readline(MAX_LINE + 1)
                    separator = stream.readline(MAX_LINE + 1)
                    quality = stream.readline(MAX_LINE + 1)
                    records += 1
                    if (any(len(line) > MAX_LINE or not line.endswith(b'\n') for line in
                            (header, sequence, separator, quality)) or
                            not header.startswith(b'@') or len(header) <= 2 or
                            not separator.startswith(b'+') or not SEQUENCE.fullmatch(sequence.rstrip(b'\r\n')) or
                            len(sequence.rstrip(b'\r\n')) != len(quality.rstrip(b'\r\n')) or
                            not QUALITY.fullmatch(quality.rstrip(b'\r\n'))):
                        raise ValueError(f'{path.name}: invalid FASTQ record {records}')
                if not records:
                    raise ValueError(f'{path.name}: empty FASTQ')
            digest = reader.digest.hexdigest() if full else None
            if expected_sha256 and digest != expected_sha256:
                raise ValueError(f'{path.name}: SHA-256 changed after upload')
            return dict(reads=records, seconds=round(time.monotonic() - started, 3),
                        sha256=digest, validation='fully_verified' if full else 'quick_validated')
    except (OSError, EOFError, UnicodeError, zlib.error) as error:
        raise ValueError(f'{path.name}: FASTQ or gzip read failed: {error}') from error
