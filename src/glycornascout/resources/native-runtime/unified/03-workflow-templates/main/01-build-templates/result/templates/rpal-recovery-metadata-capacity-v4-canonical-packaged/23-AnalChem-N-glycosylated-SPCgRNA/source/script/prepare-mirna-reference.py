#!/usr/bin/env python3
# Purpose: Prepare version-pinned human miRNA references and audit author ID lengths
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import gzip
import hashlib
import json
import logging
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AUTHOR = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697/processed')


def fasta(path):
    name = None
    sequence = []
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(sequence).upper().replace('U', 'T')
                name = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
    if name is not None:
        yield name, ''.join(sequence).upper().replace('U', 'T')


def main():
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    config = json.loads((ROOT / 'config/mirna-reference.json').read_text(encoding='utf-8'))
    manifest = {'release': config['release'], 'source_files': {}, 'human_files': {}}
    mature = {}
    for kind in ('mature', 'hairpin'):
        entry = config['sources'][kind]
        source = ROOT / entry['path']
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        if digest != entry['sha256']:
            raise ValueError(f'Reference checksum mismatch: {source}')
        parsed = list(fasta(source))
        records = dict(parsed)
        if len(records) != len(parsed):
            raise ValueError(f'Duplicate FASTA identifiers: {source}')
        human = {name: sequence for name, sequence in records.items() if name.startswith('hsa-')}
        if not human or any(not sequence for sequence in human.values()):
            raise ValueError(f'Empty human reference: {source}')
        output = ROOT / f'reference/hsa-{kind}.fa'
        temporary = output.with_suffix('.fa.partial')
        with temporary.open('w', encoding='utf-8') as handle:
            for name, sequence in human.items():
                handle.write(f'>{name}\n{sequence}\n')
        temporary.replace(output)
        manifest['source_files'][kind] = entry
        manifest['human_files'][kind] = {
            'path': str(output.relative_to(ROOT)), 'records': len(human),
            'sha256': hashlib.sha256(output.read_bytes()).hexdigest(),
        }
        if kind == 'mature':
            mature = {name.removeprefix('hsa-'): sequence for name, sequence in human.items()}
    rows = []
    for sample, label in [('GSM8527815', 'CA-N'), ('GSM8527816', 'PCA-N')]:
        path = AUTHOR / f'{sample}_{label}-miRNA.csv.gz'
        with gzip.open(path, 'rt', encoding='utf-8-sig') as handle:
            for row in csv.DictReader(handle):
                name = row['Gene'].removeprefix('hsa-')
                sequence = mature.get(name)
                length = len(sequence) if sequence is not None else None
                rows.append({
                    'sample': sample, 'label': label, 'rna_id': name,
                    'author_length': int(row['Length']), 'reference_length': length,
                    'name_found': int(sequence is not None),
                    'length_matches': int(length == int(row['Length'])),
                })
    audit = ROOT / f"result/mirbase-{config['release']}-author-length-audit.tsv"
    with audit.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    manifest['author_rows'] = len(rows)
    manifest['author_name_length_matches'] = sum(row['length_matches'] for row in rows)
    (ROOT / 'reference/mirna-reference-manifest.json').write_text(
        json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    if manifest['author_name_length_matches'] != len(rows):
        raise ValueError(f'Author name/length mismatch: inspect {audit}')
    logging.info('miRBase %s: %s; all %d author rows match names and lengths',
                 config['release'], manifest['human_files'], len(rows))


if __name__ == '__main__':
    main()
