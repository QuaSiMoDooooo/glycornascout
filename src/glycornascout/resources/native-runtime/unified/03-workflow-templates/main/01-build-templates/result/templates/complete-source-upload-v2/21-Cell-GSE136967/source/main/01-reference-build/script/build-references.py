#!/usr/bin/env python3
# Purpose: Build independent RNAcentral/GtRNAdb references and a scope-limited GRCh38 annotation with one rRNA policy
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import argparse
import csv
import gzip
import hashlib
import json
import logging
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import ARCHIVE, BOWTIE, CONFIG, POLICY, RAW, REF, VEGF, chrom, fasta, read, save_json, sha, write

DATA, OUT = REF / 'data', REF / 'result'
RRNA_TEXT = re.compile(r'\brRNA\b|\bribosomal\s+RNA\b|\bribosomal\s+ribonucleic\s+acid\b', re.I)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--threads', type=int, default=16)
    args = parser.parse_args()
    save_json(OUT / 'reference-complete.json', {'status': 'RUNNING', 'policy_sha256': sha(POLICY)})
    allowed = set(CONFIG['allowed_rna_types'])
    repeat_types = set(CONFIG['repeat_types'])-{'rRNA'}
    curated = VEGF / 'main/02-build/data/reference/curated'
    canonical_rows = [row for row in read(curated / 'transcripts.tsv') if row['type'] == 'rRNA']
    canonical = {row['urs_ids']+'_9606': row for row in canonical_rows}
    assert len(canonical) == len(canonical_rows) == 20
    assert all(',' not in row['urs_ids'] for row in canonical_rows)
    curated_sequences = {head.split()[0]: seq for head, seq in fasta(curated / 'Homo_sapiens.GRCh38.sncRNA.curated.fa')}
    names = {'homo_sapiens.fasta.gz', 'homo_sapiens.GRCh38.bed.gz', 'homo_sapiens.GRCh38.gff3.gz',
             'gtrnadb.tsv', 'hgnc.tsv', 'refseq.tsv', 'rfam.tsv', 'snodb.tsv', 'snopy.tsv', 'snornadb.tsv', 'release_notes.txt'}
    provenance = []
    for row in read(RAW.parents[2] / 'result/download-manifest.tsv'):
        path = RAW / Path(row['local_path']).name
        if path.name in names:
            assert path.stat().st_size == int(row['bytes']) and sha(path) == row['sha256'], path
            provenance.append({**row, 'resolved_path': str(path)})
    assert len(provenance) == len(names)
    write(OUT / 'database-source-manifest.tsv', provenance)
    policy_sources = [POLICY, curated / 'transcripts.tsv', curated / 'Homo_sapiens.GRCh38.sncRNA.curated.fa',
                      VEGF / 'main/config/curation-rules.tsv', VEGF / 'main/config/canonical-genes.tsv',
                      VEGF / 'main/02-build/script/reference_build.py']
    write(OUT / 'policy-source-manifest.tsv', [{'path': str(path), 'bytes': path.stat().st_size, 'sha256': sha(path)} for path in policy_sources])
    logging.info('Verified %s database files and frozen rRNA policy', len(provenance))
    typed, databases, genes = defaultdict(set), defaultdict(set), defaultdict(set)
    gt, rRNA_identity = set(), set(canonical)
    crossrefs = []
    for name in sorted(names):
        if not name.endswith('.tsv'):
            continue
        with (RAW / name).open() as handle:
            for row in csv.reader(handle, delimiter='\t'):
                if len(row) < 6 or row[3] != '9606':
                    continue
                uid = row[0]+'_9606'
                if row[4] == 'rRNA':
                    rRNA_identity.add(uid)
                if row[4] not in repeat_types|{'rRNA', 'tRNA'}:
                    continue
                typed[uid].add(row[4]); databases[uid].add(row[1]); genes[uid].add(row[5])
                if name == 'gtrnadb.tsv' and row[1] == 'GTRNADB' and row[4] == 'tRNA':
                    gt.add(uid)
                crossrefs.append({'primary_rna_id': uid, 'database': row[1], 'accession': row[2],
                                  'rna_type': row[4], 'gene_name': row[5]})
    descriptions, rRNA_descriptions = {}, set()
    with gzip.open(RAW / 'homo_sapiens.GRCh38.gff3.gz', 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            row = line.rstrip('\n').split('\t')
            if row[2] != 'transcript':
                continue
            attrs = dict(part.split('=', 1) for part in row[8].split(';') if '=' in part)
            uid, description = attrs.get('Name', ''), unquote(attrs.get('description', ''))
            descriptions.setdefault(uid, description)
            if RRNA_TEXT.search(description):
                rRNA_descriptions.add(uid)
    logging.info('Loaded official descriptions and rRNA identity evidence')
    selected = {uid for uid, types in typed.items() if types & repeat_types and uid not in rRNA_identity}|gt|set(canonical)
    annotation_rows, source_loci, invalid = [], [], []
    excluded = Counter()
    source_type_ids, source_type_entities = defaultdict(set), defaultdict(set)
    exclusion_rows = []
    with gzip.open(RAW / 'homo_sapiens.GRCh38.bed.gz', 'rt') as handle:
        for index, row in enumerate(csv.reader(handle, delimiter='\t')):
            uid, kind = row[3], row[13]
            source_type_ids[kind].add(uid)
            coord = f'{chrom(row[0])}:{row[1]}-{row[2]}({row[5]})'
            source_type_entities[kind].add(uid+'|'+coord)
            sizes = list(map(int, row[10].rstrip(',').split(',')))
            starts = list(map(int, row[11].rstrip(',').split(',')))
            valid = len(sizes) == len(starts) == int(row[9]) and int(row[1]) < int(row[2]) and all(
                start >= 0 and size > 0 and int(row[1])+start+size <= int(row[2]) for start, size in zip(starts, sizes))
            # A generic ncRNA label may hide 12S/16S fragments. A specific
            # SRP_RNA label takes precedence over legacy '7S ribosomal RNA' wording.
            if kind == 'rRNA' or (kind == 'ncRNA' and uid in rRNA_descriptions):
                rRNA_identity.add(uid)
            if kind in repeat_types and uid not in rRNA_identity:
                selected.add(uid); typed[uid].add(kind); databases[uid].update(row[14].split(','))
            if uid in selected and valid:
                source_loci.append({'primary_rna_id': uid, 'chrom': chrom(row[0]), 'start': row[1], 'end': row[2],
                                    'strand': row[5], 'block_sizes': ','.join(map(str, sizes)),
                                    'block_starts': ','.join(map(str, starts))})
            if not valid:
                invalid.append({'source_line': index+1, 'primary_rna_id': uid, 'coordinate': coord,
                                'block_sizes': row[10], 'block_starts': row[11], 'reason': 'invalid_BED12_blocks'})
            effective = 'rRNA' if uid in canonical else kind
            reason = ('type_outside_user_scope' if effective not in allowed else
                      'noncanonical_rRNA_identity' if uid in rRNA_identity and uid not in canonical else
                      'invalid_BED12_blocks' if not valid else
                      'tRNA_without_GtRNAdb_or_Ensembl' if effective == 'tRNA' and not any(
                          token in row[14].lower() for token in ['gtrnadb', 'ensembl']) else '')
            if reason:
                excluded[(kind, reason)] += 1
                if reason == 'noncanonical_rRNA_identity' and kind != 'rRNA':
                    exclusion_rows.append({'primary_rna_id': uid, 'source_rna_type': kind, 'coordinate': coord,
                                           'description': descriptions.get(uid, ''), 'reason': reason})
                continue
            annotation_rows.append({'annotation_record_id': 'ANN_'+str(index), 'primary_rna_id': uid,
                'chrom': chrom(row[0]), 'start': row[1], 'end': row[2], 'strand': row[5], 'rna_type': effective,
                'source_rna_type': kind, 'databases': row[14], 'description': descriptions.get(uid, ''),
                'block_sizes': ','.join(map(str, sizes)), 'block_starts': ','.join(map(str, starts)),
                'annotation_coordinate': coord})
    write(OUT / 'annotation-exclusion-summary.tsv', [{'source_rna_type': key[0], 'reason': key[1], 'records': value} for key, value in sorted(excluded.items())])
    write(OUT / 'rRNA-identity-exclusions-under-other-types.tsv', exclusion_rows,
          ['primary_rna_id', 'source_rna_type', 'coordinate', 'description', 'reason'])
    write(OUT / 'invalid-annotation-intervals.tsv', invalid)
    write(OUT / 'official-annotation-type-counts.tsv', [{'rna_type': kind, 'official_stable_ids': len(source_type_ids[kind]),
          'official_coordinate_entities': len(source_type_entities[kind]), 'in_user_scope': kind in allowed} for kind in sorted(source_type_ids)])
    write(OUT / 'annotation-metadata.tsv', annotation_rows)
    write(OUT / 'annotation-type-reclassifications.tsv',
          [row for row in annotation_rows if row['source_rna_type'] != row['rna_type']],
          list(annotation_rows[0]))
    with (DATA / 'annotation.bed').open('w') as handle:
        for row in annotation_rows:
            handle.write('\t'.join([row['chrom'], row['start'], row['end'], row['annotation_record_id'], '0', row['strand'],
                row['start'], row['end'], '0', str(len(row['block_sizes'].split(','))), row['block_sizes'], row['block_starts']])+'\n')
    logging.info('Scope-limited annotation: %s records', len(annotation_rows))
    # Apply identity evidence discovered from every official BED record before sequence selection.
    selected -= rRNA_identity-set(canonical)
    selected |= gt
    sequences, members, bad = {}, [], []
    found = set()
    for header, sequence in fasta(RAW / 'homo_sapiens.fasta.gz'):
        uid = header.split()[0]
        if uid not in selected:
            continue
        found.add(uid)
        if not sequence or set(sequence)-set('ACGTN'):
            bad.append({'primary_rna_id': uid, 'length': len(sequence), 'reason': 'empty_or_non_ACGTN'})
            continue
        if uid in canonical:
            row = canonical[uid]
            assert sequence == curated_sequences[row['transcript_id']] and len(sequence) == int(row['length'])
        branch = 'trna' if uid in gt else 'repeat'
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        rid = ('TRNA_' if branch == 'trna' else 'REP_')+digest
        kind = 'tRNA' if uid in gt else 'rRNA' if uid in canonical else ','.join(sorted(typed[uid] & repeat_types))
        assert kind and set(kind.split(',')) <= allowed
        sequences[rid] = sequence
        members.append({'branch': branch, 'reference_id': rid, 'primary_rna_id': uid, 'rna_type': kind,
                        'length': len(sequence), 'sha256': digest, 'databases': ','.join(sorted(databases[uid])),
                        'genes': canonical[uid]['gene_name'] if uid in canonical else ','.join(sorted(genes[uid])),
                        'description': header.partition(' ')[2]})
    assert set(canonical) <= found and gt <= {row['primary_rna_id'] for row in members}
    write(OUT / 'excluded-reference-sequences.tsv', bad, ['primary_rna_id', 'length', 'reason'])
    write(OUT / 'missing-reference-sequences.tsv', [{'primary_rna_id': uid} for uid in sorted(selected-found)], ['primary_rna_id'])
    write(OUT / 'reference-members.tsv', members)
    by_ref = defaultdict(list)
    for row in members:
        by_ref[row['reference_id']].append(row)
    refs = [{'reference_id': rid, 'branch': rows[0]['branch'], 'length': len(sequences[rid]),
             'sha256': hashlib.sha256(sequences[rid].encode()).hexdigest(),
             'primary_rna_ids': ','.join(sorted(row['primary_rna_id'] for row in rows)),
             'rna_types': ','.join(sorted({kind for row in rows for kind in row['rna_type'].split(',')})),
             'source_id_count': len(rows)} for rid, rows in sorted(by_ref.items())]
    write(OUT / 'reference-sequences.tsv', refs)
    for branch in ['repeat', 'trna']:
        with (DATA / (branch+'.fa')).open('w') as handle:
            for row in refs:
                if row['branch'] != branch:
                    continue
                sequence = sequences[row['reference_id']]
                handle.write('>'+row['reference_id']+'\n')
                handle.write('\n'.join(sequence[i:i+80] for i in range(0, len(sequence), 80))+'\n')
    canonical_ids = {row['reference_id'] for row in members if row['primary_rna_id'] in canonical}
    with (DATA / 'canonical-rRNA.fa').open('w') as handle:
        for rid in sorted(canonical_ids):
            handle.write('>'+rid+'\n'+sequences[rid]+'\n')
    uid_ref = {row['primary_rna_id']: row['reference_id'] for row in members}
    loci = []
    for row in source_loci:
        if row['primary_rna_id'] not in uid_ref:
            continue
        rid = uid_ref[row['primary_rna_id']]
        size = sum(map(int, row['block_sizes'].split(',')))
        loci.append({**row, 'reference_id': rid, 'spliced_length': size, 'sequence_length': len(sequences[rid]),
                     'projection_eligible': size == len(sequences[rid]) and row['strand'] in {'+', '-'},
                     'projection_reason': 'RNAcentral28_supplied_full_transcript_map' if size == len(sequences[rid]) else 'spliced_length_differs_from_reference'})
    write(OUT / 'reference-loci.tsv', loci)
    write(OUT / 'canonical-rRNA.tsv', [{**row, 'primary_rna_id': uid, 'reference_id': uid_ref[uid],
          'sha256': hashlib.sha256(sequences[uid_ref[uid]].encode()).hexdigest()} for uid, row in canonical.items()])
    write(OUT / 'reference-crossreferences.tsv', [row for row in crossrefs if row['primary_rna_id'] in uid_ref])
    reference_counts = []
    for kind in CONFIG['allowed_rna_types']:
        own = [row for row in members if kind in row['rna_type'].split(',')]
        ann = [row for row in annotation_rows if row['rna_type'] == kind]
        reference_counts.append({'rna_type': kind, 'reference_stable_ids': len({row['primary_rna_id'] for row in own}),
             'reference_unique_sequences': len({row['reference_id'] for row in own}),
             'annotation_stable_ids': len({row['primary_rna_id'] for row in ann}),
             'annotation_coordinate_entities': len({(row['primary_rna_id'], row['annotation_coordinate']) for row in ann})})
    write(OUT / 'reference-and-annotation-type-counts.tsv', reference_counts)
    branches = {branch: {'unique_sequences': sum(row['branch'] == branch for row in refs),
                         'source_ids': sum(row['branch'] == branch for row in members),
                         'bases': sum(row['length'] for row in refs if row['branch'] == branch),
                         'fasta_sha256': sha(DATA / (branch+'.fa'))} for branch in ['repeat', 'trna']}
    logging.info('Independent multi-record references: %s', branches)
    indexes = DATA / 'index'
    indexes.mkdir(exist_ok=True)
    for branch in ['repeat', 'trna']:
        with (OUT / (branch+'.index-build.log')).open('w') as handle:
            subprocess.run([str(BOWTIE)+'-build', '--threads', str(args.threads), str(DATA / (branch+'.fa')),
                            str(indexes / branch)], stdout=handle, stderr=handle, check=True)
    components = list(indexes.glob('*.bt2'))
    for prefix in ['viral/DV', 'viral/ZV', 'viral/HCV_JFH1', 'GRCh38/retroviral/retro_spaced', 'GRCh38/GRCh38_bowtie/GRCh38']:
        index = ARCHIVE / 'resources/references' / prefix
        components.extend(Path(str(index)+suffix) for suffix in ['.1.bt2', '.2.bt2', '.3.bt2', '.4.bt2', '.rev.1.bt2', '.rev.2.bt2'])
    write(OUT / 'index-manifest.tsv', [{'path': str(path), 'bytes': path.stat().st_size, 'sha256': sha(path)} for path in sorted(components)])
    save_json(OUT / 'reference-complete.json', {'status': 'PASS', 'policy_sha256': sha(POLICY), 'branches': branches,
              'annotation_records': len(annotation_rows), 'invalid_source_BED_records': len(invalid),
              'annotation_types': sorted({row['rna_type'] for row in annotation_rows}), 'canonical_rRNA_IDs': len(canonical),
              'same_rRNA_policy_for_reference_and_annotation': True, 'reference_records_not_concatenated': True,
              'genome_mask': False})


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    main()
