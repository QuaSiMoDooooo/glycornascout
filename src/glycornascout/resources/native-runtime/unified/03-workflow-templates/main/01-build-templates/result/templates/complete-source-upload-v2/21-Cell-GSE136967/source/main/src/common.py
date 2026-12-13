#!/usr/bin/env python3
# Purpose: Provide explicit paths, provenance, sequence IO and coordinate helpers for GSE136967
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parents[1]
ARCHIVE = PROJECT / 'test/replication_26_09_24/archived/human'
VEGF = PROJECT / 'test/reference-rebuild/26 Nature VEGF/human-official'
RAW = VEGF / 'main/01-download/data/raw/rnacentral-28.0'
POLICY = ROOT / 'main/config/analysis.json'
CONFIG = json.loads(POLICY.read_text())
SAMPLES = ROOT / 'main/config/samples.tsv'
BOWTIE = ARCHIVE / 'resources/software/bowtie2-2.4.4-linux-x86_64/bowtie2'
REF = ROOT / 'main/01-reference-build'
READS = ROOT / 'main/02-read-processing'
CALLS = ROOT / 'main/03-rna-identification'
COMPARE = ROOT / 'main/04-result-comparison'


def read(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows, columns=None):
    rows = list(rows)
    columns = columns or list(rows[0])
    with Path(path).open('w') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def save_json(path, payload):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.part')
    if path.suffix == '.gz':
        with gzip.open(temporary, 'wt') as handle:
            json.dump(payload, handle, separators=(',', ':'))
    else:
        temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n')
    temporary.replace(path)


def fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        header, parts = None, []
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(parts).upper().replace('U', 'T')
                header, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
        if header is not None:
            yield header, ''.join(parts).upper().replace('U', 'T')


def chrom(value):
    return 'MT' if value in {'MT', 'M', 'chrM', 'chrMT'} else value.removeprefix('chr')


def project(position, strand, blocks):
    length = sum(end-start for start, end in blocks)
    if not 0 <= position < length:
        return None
    offset = position if strand == '+' else length-1-position
    for start, end in blocks:
        if offset < end-start:
            return start+offset
        offset -= end-start
    raise ValueError('Invalid transcript blocks')
