#!/usr/bin/env python3
# Purpose: Validate FASTQ and collapse identical reads without changing abundance
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import argparse
import collections
import gzip
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fastq', type=Path)
    parser.add_argument('prefix', type=Path)
    args = parser.parse_args()
    counts = collections.Counter()
    lengths = collections.Counter()
    total = 0
    q20 = q30 = bases = 0
    with gzip.open(args.fastq, 'rt', encoding='ascii') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            plus = handle.readline()
            qual = handle.readline().strip()
            if not header.startswith('@') or not plus.startswith('+') or len(seq) != len(qual):
                raise ValueError(f'Invalid FASTQ record {total + 1}: {args.fastq}')
            counts[seq] += 1
            lengths[len(seq)] += 1
            total += 1
            bases += len(seq)
            q20 += sum(c >= '5' for c in qual)
            q30 += sum(c >= '?' for c in qual)
    args.prefix.parent.mkdir(parents=True, exist_ok=True)
    with Path(str(args.prefix) + '.fa').open('w') as fasta, Path(str(args.prefix) + '.weights.tsv').open('w') as weights:
        weights.write('query_id\tcount\tsequence\n')
        for i, (seq, count) in enumerate(sorted(counts.items()), 1):
            name = f'q{i:09d}'
            fasta.write(f'>{name}\n{seq}\n')
            weights.write(f'{name}\t{count}\t{seq}\n')
    with Path(str(args.prefix) + '.json').open('w') as out:
        json.dump(dict(input=str(args.fastq), reads=total, bases=bases, unique_sequences=len(counts),
                       q20_bases=q20, q30_bases=q30, lengths=dict(sorted(lengths.items())),
                       top_sequences=counts.most_common(20)), out, indent=2)


if __name__ == '__main__':
    main()
