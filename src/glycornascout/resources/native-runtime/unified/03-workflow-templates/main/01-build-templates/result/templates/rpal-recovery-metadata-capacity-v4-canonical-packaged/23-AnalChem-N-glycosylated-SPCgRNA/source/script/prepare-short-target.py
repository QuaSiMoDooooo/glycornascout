#!/usr/bin/env python3
# Purpose: Build an author-ID-targeted snoRNA/tRNA reference for short-read sensitivity analysis
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import argparse
import csv
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def fasta(handle):
    header = None
    sequence = []
    for line in handle:
        line = line.strip()
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(sequence).upper().replace('U', 'T')
            header = line[1:].split()[0]
            sequence = []
        elif line:
            sequence.append(line)
    if header is not None:
        yield header, ''.join(sequence).upper().replace('U', 'T')


def author_ids(author_root):
    ids = {}
    sequences = {}
    for kind, key in [('snoRNA', 'snoRNA_ID'), ('tRNA', 'tRNA_ID')]:
        for path in sorted(author_root.glob(f'*{kind}.csv.gz')):
            with gzip.open(path, 'rt', encoding='utf-8-sig') as handle:
                for row in csv.DictReader(handle):
                    name = row[key]
                    sequence = row['Sequence'].upper().replace('U', 'T')
                    previous = sequences.get((kind, name))
                    if previous is not None and previous != sequence:
                        raise ValueError(f'Inconsistent author sequence: {kind} {name}')
                    ids[name] = kind
                    sequences[(kind, name)] = sequence
    return ids, sequences


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--metadata', default='reference/ncrna-metadata.tsv')
    parser.add_argument('--fasta', default='reference/ncrna.fa')
    parser.add_argument('--author-root', default='/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697/processed')
    parser.add_argument('--output-fasta', default='reference/short-target.fa')
    parser.add_argument('--output-metadata', default='reference/short-target-metadata.tsv')
    parser.add_argument('--manifest', default='reference/short-target-manifest.json')
    args = parser.parse_args()
    resolve = lambda value: Path(value) if Path(value).is_absolute() else ROOT / value
    metadata_path, fasta_path, author_root = map(resolve, [args.metadata, args.fasta, args.author_root])
    output_fasta, output_metadata, manifest = map(resolve, [args.output_fasta, args.output_metadata, args.manifest])
    expected, author_sequences = author_ids(author_root)
    selected = {}
    with metadata_path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            kind = expected.get(row['canonical_id'])
            if kind is not None:
                row = dict(row)
                # One Ensembl transcript is classified as `other` in the independent
                # database although the GEO author table labels it as tRNA.
                row['rna_class'] = kind
                selected[row['subject_id']] = row
    if set(expected) - {row['canonical_id'] for row in selected.values()}:
        missing = sorted(set(expected) - {row['canonical_id'] for row in selected.values()})
        raise ValueError(f'Author IDs absent from reference metadata: {missing[:5]}')
    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    output_metadata.parent.mkdir(parents=True, exist_ok=True)
    found = set()
    with output_fasta.open('w') as fasta_out, output_metadata.open('w') as metadata_out:
        writer = csv.DictWriter(metadata_out,
                                fieldnames=['subject_id', 'canonical_id', 'rna_class', 'source', 'family', 'length'],
                                delimiter='\t')
        writer.writeheader()
        for subject_id, sequence in fasta(open(fasta_path)):
            row = selected.get(subject_id)
            if row is None:
                continue
            if len(sequence) != int(row['length']):
                raise ValueError(f'Length mismatch for {subject_id}: FASTA {len(sequence)} vs metadata {row["length"]}')
            fasta_out.write(f'>{subject_id}\n{sequence}\n')
            writer.writerow(row)
            found.add(subject_id)
    if found != set(selected):
        missing = sorted(set(selected) - found)
        raise ValueError(f'Sequences absent from reference FASTA: {missing[:5]}')
    counts = {}
    for row in selected.values():
        counts[row['rna_class']] = counts.get(row['rna_class'], 0) + 1
    result = {
        'description': 'Targeted sensitivity reference: author snoRNA/tRNA IDs only',
        'source_metadata': str(metadata_path),
        'source_fasta': str(fasta_path),
        'author_root': str(author_root),
        'sequence_count': len(found),
        'class_counts': counts,
        'author_sequence_fallbacks': 0,
    }
    manifest.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
