#!/usr/bin/env python3
# Purpose: Build the independent ncRNA database and prepare pinned human miRNA references
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
import collections
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def fasta(handle):
    header = None
    seq = []
    for line in handle:
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(seq).upper().replace('U', 'T')
            header = line[1:].strip()
            seq = []
        else:
            seq.append(line.strip())
    if header is not None:
        yield header, ''.join(seq).upper().replace('U', 'T')


def family_blocks():
    meta = {}
    seqs = collections.defaultdict(str)
    with gzip.open(ROOT / 'reference/Rfam-14.0.seed.gz', 'rt', encoding='latin1') as handle:
        for line in handle:
            if line.startswith('#=GF '):
                key, _, value = line[5:].strip().partition(' ')
                if key in {'AC', 'ID', 'TP'}:
                    meta[key] = value.strip()
            elif line.startswith('//'):
                yield meta, dict(seqs)
                meta = {}
                seqs = collections.defaultdict(str)
            elif line.strip() and not line.startswith('#'):
                name, seq = line.split()
                seqs[name] += seq.replace('.', '').replace('-', '').upper().replace('U', 'T')


def main():
    blocks = list(family_blocks())
    meta = {m['AC']: m for m, _ in blocks}
    paths = sorted((ROOT / 'reference/rfam-full').glob('RF*.fa.gz'))
    if len(paths) != 2791:
        raise ValueError(f'Incomplete Rfam full-family download: {len(paths)}')
    seen = {}
    total = collections.Counter()
    aliases = []
    with (ROOT / 'reference/ncrna.fa').open('w') as out, (ROOT / 'reference/ncrna-metadata.tsv').open('w') as mfile:
        writer = csv.writer(mfile, delimiter='\t')
        writer.writerow(['subject_id', 'canonical_id', 'rna_class', 'source', 'family', 'length'])

        def add(name, seq, kind, source, family):
            key = (name, seq)
            if key in seen:
                return
            sid = f'r{len(seen) + 1:09d}'
            seen[key] = sid
            out.write(f'>{sid}\n{seq}\n')
            writer.writerow([sid, name, kind, source, family, len(seq)])
            total[kind] += 1

        def classify(m):
            tp = m.get('TP', '')
            if 'snoRNA' in tp:
                return 'snoRNA'
            if 'tRNA;' in tp:
                return 'tRNA'
            if 'miRNA;' in tp:
                return 'miRNA'
            return 'other'

        for path in paths:
            family = path.name.split('.')[0]
            m = meta[family]
            with gzip.open(path, 'rt', encoding='latin1') as handle:
                for header, seq in fasta(handle):
                    add(header.split()[0], seq, classify(m), 'Rfam14.0-full', family)
        for m, seqs in blocks:
            for name, seq in seqs.items():
                add(name, seq, classify(m), 'Rfam14.0-seed', m['AC'])
        with gzip.open(ROOT / 'reference/Homo_sapiens.GRCh38.112.ncrna.fa.gz', 'rt') as handle:
            for header, seq in fasta(handle):
                kind = re.search(r'transcript_biotype:(\S+)', header)[1]
                kind = 'tRNA' if kind == 'Mt_tRNA' else kind
                kind = kind if kind in {'snoRNA', 'tRNA', 'miRNA'} else 'other'
                add(header.split()[0], seq, kind, 'Ensembl112', '')
    (ROOT / 'result/reference-summary.json').write_text(json.dumps(total, indent=2) + '\n')
    subprocess.run([sys.executable, str(ROOT / 'script/prepare-mirna-reference.py')], check=True)


if __name__ == '__main__':
    main()
