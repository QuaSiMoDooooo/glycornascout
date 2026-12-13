#!/usr/bin/env python3
# Purpose: Compare frozen independent RNA identification with official references and historical RNA results
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import ARCHIVE, BOWTIE, CALLS, COMPARE, CONFIG, POLICY, PROJECT, REF, chrom, fasta, read, save_json, sha, write

OUT, DATA = COMPARE / 'result', COMPARE / 'data'


def intervals(coordinate):
    match = re.fullmatch(r'(.+):(\d+)-(\d+)\(([+.-])\)', coordinate)
    assert match, coordinate
    contig, start, end, strand = match.groups()
    return chrom(contig), int(start), int(end), strand


def recall_tables(label, old, final):
    """Group by historical type; count each historical ID/entity at most once."""
    by_id = defaultdict(list)
    for row in final:
        by_id[row['primary_rna_id']].append(row)
    details = []
    seen = set()
    for row in old:
        uid, kind = row['primary_rna_id'], row['rna_type']
        interval = intervals(row['coordinate'])
        key = (uid, interval, kind)
        if key in seen:
            continue
        seen.add(key)
        targets = by_id[uid]
        matches = []
        for target in targets:
            other = intervals(target['annotation_coordinate'])
            if (interval[0] == other[0] and interval[3] == other[3] and
                    max(interval[1], other[1]) < min(interval[2], other[2])):
                matches.append(target)
        details.append({'baseline': label, 'baseline_rna_type': kind, 'primary_rna_id': uid,
                        'baseline_coordinate': row['coordinate'],
                        'id_recalled': bool(targets),
                        'id_recalled_same_type': any(target['rna_type'] == kind for target in targets),
                        'current_types': ','.join(sorted({target['rna_type'] for target in targets})),
                        'entity_overlap_recalled': bool(matches),
                        'entity_overlap_recalled_same_type': any(target['rna_type'] == kind for target in matches),
                        'entity_exact_recalled': any(intervals(target['annotation_coordinate']) == interval for target in targets),
                        'overlap_current_coordinates': ';'.join(sorted({target['annotation_coordinate'] for target in matches}))})
    rows = []
    for kind in [*sorted(set(CONFIG['allowed_rna_types']) | {row['rna_type'] for row in old}), 'ALL']:
        own = [row for row in details if kind == 'ALL' or row['baseline_rna_type'] == kind]
        ids = {row['primary_rna_id'] for row in own}
        entities = {(row['primary_rna_id'], intervals(row['baseline_coordinate'])) for row in own}
        result = {'baseline': label, 'baseline_rna_type': kind, 'baseline_ids': len(ids), 'baseline_entities': len(entities)}
        for flag, denominator, unit in [('id_recalled', ids, 'id'), ('id_recalled_same_type', ids, 'id'),
                                        ('entity_overlap_recalled', entities, 'entity'),
                                        ('entity_overlap_recalled_same_type', entities, 'entity'),
                                        ('entity_exact_recalled', entities, 'entity')]:
            recalled = {row['primary_rna_id'] if unit == 'id' else
                        (row['primary_rna_id'], intervals(row['baseline_coordinate'])) for row in own if row[flag]}
            result[flag] = len(recalled)
            result[flag+'_percent'] = round(100*len(recalled)/len(denominator), 2) if denominator else ''
        rows.append(result)
    return rows, details


def main():
    frozen = CALLS / 'result/identification-complete.json'
    frozen_state = json.loads(frozen.read_text())
    assert frozen_state['status'] == 'PASS' and frozen_state['policy_sha256'] == sha(POLICY)
    assert sha(CALLS / 'result/validation.json') == frozen_state['independent_validation_sha256']
    for path, digest in frozen_state['outputs_sha256'].items():
        assert sha(path) == digest
    started = datetime.now(timezone.utc).isoformat()
    assert started > frozen_state['frozen_utc']
    final = read(CALLS / 'result/rna-coordinate-entities.tsv')
    versions = {'predecessor589': ARCHIVE / 'resources/validation/historical-final-589.tsv',
                'archivedGenome569': ARCHIVE / 'resources/validation/expected-reproduced-final-569.tsv'}
    version_rows, type_rows, change_rows, details, interval_rows = [], [], [], [], []
    recall_rows, recall_details = [], []
    ids = {row['primary_rna_id'] for row in final}
    entities = {row['entity_key'] for row in final}
    current_by_id = defaultdict(list)
    for row in final:
        current_by_id[row['primary_rna_id']].append(intervals(row['annotation_coordinate']))
    for label, path in versions.items():
        with path.open() as handle:
            original = list(csv.reader(handle, delimiter='\t'))
        assert all(len(row) == 15 for row in original)
        old = [{'primary_rna_id': row[3], 'coordinate': row[0], 'rna_type': row[5]} for row in original]
        summary, evidence = recall_tables(label, old, final)
        recall_rows.extend(summary); recall_details.extend(evidence)
        old_ids = {row['primary_rna_id'] for row in old}
        old_keys = {row['primary_rna_id']+'|'+chrom(row['coordinate'].split(':')[0])+':'+row['coordinate'].split(':', 1)[1] for row in old}
        version_rows.append({'version': label, 'stable_ids': len(old_ids), 'coordinate_entities': len(old_keys),
                             'in_scope_ids_by_original_label': len({row['primary_rna_id'] for row in old if row['rna_type'] in CONFIG['allowed_rna_types']}),
                             'source': str(path)})
        for kind in sorted(set(CONFIG['allowed_rna_types'])|{row['rna_type'] for row in old}):
            before = {row['primary_rna_id'] for row in old if row['rna_type'] == kind}
            after = {row['primary_rna_id'] for row in final if row['rna_type'] == kind}
            type_rows.append({'baseline': label, 'rna_type': kind, 'baseline_ids': len(before),
                              'baseline_entities': sum(row['rna_type'] == kind for row in old), 'current_ids': len(after),
                              'current_entities': sum(row['rna_type'] == kind for row in final),
                              'shared_ids_same_type': len(before & after), 'gained_ids_same_type': len(after-before),
                              'lost_ids_same_type': len(before-after), 'in_current_scope': kind in CONFIG['allowed_rna_types']})
        for unit, before, after in [('stable_id', old_ids, ids), ('exact_coordinate_entity', old_keys, entities)]:
            change_rows.append({'baseline': label, 'unit': unit, 'before': len(before), 'after': len(after),
                                'shared': len(before & after), 'gained': len(after-before), 'lost': len(before-after)})
            details.extend({'baseline': label, 'unit': unit, 'key': key,
                            'status': 'shared' if key in before & after else 'current_only' if key in after else 'baseline_only'} for key in sorted(before | after))
        pairs = set()
        for row in old:
            old_interval = intervals(row['coordinate'])
            for target in current_by_id[row['primary_rna_id']]:
                if old_interval[0] == target[0] and old_interval[3] == target[3] and max(old_interval[1], target[1]) < min(old_interval[2], target[2]):
                    pairs.add(((row['primary_rna_id'], *old_interval), (row['primary_rna_id'], *target)))
        interval_rows.append({'baseline': label, 'baseline_entities_with_same_ID_interval_overlap': len({a for a, b in pairs}),
                              'current_entities_with_same_ID_interval_overlap': len({b for a, b in pairs}), 'overlap_pairs': len(pairs)})
        transitions = []
        byuid = defaultdict(set)
        for row in final:
            byuid[row['primary_rna_id']].add(row['rna_type'])
        for row in old:
            if row['primary_rna_id'] in byuid and row['rna_type'] not in byuid[row['primary_rna_id']]:
                transitions.append({'primary_rna_id': row['primary_rna_id'], 'baseline_type': row['rna_type'],
                                    'current_types': ','.join(sorted(byuid[row['primary_rna_id']]))})
        write(OUT / (label+'.type-transitions.tsv'), transitions, ['primary_rna_id', 'baseline_type', 'current_types'])
    version_rows.append({'version': 'current', 'stable_ids': len(ids), 'coordinate_entities': len(entities),
                         'in_scope_ids_by_original_label': len(ids), 'source': str(CALLS / 'result/rna-coordinate-entities.tsv')})
    write(OUT / 'version-counts.tsv', version_rows)
    write(OUT / 'rna-type-comparison.tsv', type_rows)
    write(OUT / 'result-set-changes.tsv', change_rows)
    write(OUT / 'result-set-details.tsv', details)
    write(OUT / 'interval-overlap-comparison.tsv', interval_rows)
    write(OUT / 'historical-type-recall.tsv', recall_rows)
    write(OUT / 'historical-type-recall-details.tsv', recall_details)
    current_types = read(CALLS / 'result/rna-type-counts.tsv')
    official = {row['rna_type']: row for row in read(REF / 'result/official-annotation-type-counts.tsv')}
    refs = {row['rna_type']: row for row in read(REF / 'result/reference-and-annotation-type-counts.tsv')}
    write(OUT / 'official-reference-type-comparison.tsv', [{**refs[row['rna_type']],
        'official_RNAcentral_stable_ids': official.get(row['rna_type'], {}).get('official_stable_ids', 0),
        'official_RNAcentral_entities': official.get(row['rna_type'], {}).get('official_coordinate_entities', 0),
        'identified_stable_ids': row['stable_ids'], 'identified_entities': row['coordinate_entities']} for row in current_types])
    # Historical FAST-iCLIP reference comparison occurs after identification freeze.
    original_docs = PROJECT / 'test/replication_26_09_24/data/work/original-docs/GRCh38'
    layout = original_docs / 'repeat/Hs_repeatIndex_spaced_positions.txt'
    source_fasta = original_docs / 'repeat/repeatRNA_spaced.fa'
    long_sequence = list(fasta(source_fasta))
    assert len(long_sequence) == 1
    new_refs = read(REF / 'result/reference-sequences.tsv')
    sequences = {**dict(fasta(REF / 'data/repeat.fa')), **dict(fasta(REF / 'data/trna.fa'))}
    seq_by_type = defaultdict(set)
    for row in new_refs:
        for kind in row['rna_types'].split(','):
            seq_by_type[kind].add(sequences[row['reference_id']])
    old_reference = []
    for family, length, start, end in csv.reader(layout.open(), delimiter='\t'):
        sequence = long_sequence[0][1][int(start)-1:int(start)-1+int(length)]
        assert len(sequence) == int(length) and 'N' not in sequence
        kind = ('snoRNA' if family == 'U3A' else 'snRNA' if family.startswith('U') else
                'SRP_RNA' if family == '7SL-SRP' else 'lncRNA' if family == '7SK' else
                'Y_RNA' if family.startswith('Y_') else 'rRNA')
        old_reference.append({'family_or_reference': family, 'rna_type': kind, 'length': len(sequence),
                              'sequence_sha256': hashlib.sha256(sequence.encode()).hexdigest(),
                              'exact_sequence_present_in_rebuilt_type': sequence in seq_by_type[kind],
                              'in_current_scope': kind in CONFIG['allowed_rna_types']})
    trna_index = ARCHIVE / 'resources/references/GRCh38/trna/tRNA_hg19'
    old_trna = DATA / 'original-tRNA.fa'
    with old_trna.open('w') as handle:
        subprocess.run([str(BOWTIE)+'-inspect', str(trna_index)], stdout=handle, check=True)
    for header, sequence in fasta(old_trna):
        old_reference.append({'family_or_reference': header, 'rna_type': 'tRNA', 'length': len(sequence),
                              'sequence_sha256': hashlib.sha256(sequence.encode()).hexdigest(),
                              'exact_sequence_present_in_rebuilt_type': sequence in seq_by_type['tRNA'], 'in_current_scope': True})
    write(OUT / 'original-reference-sequence-coverage.tsv', old_reference)
    write(OUT / 'original-reference-type-comparison.tsv', [{'rna_type': kind,
         'original_reference_records': sum(row['rna_type'] == kind for row in old_reference),
         'original_records_exactly_present_in_rebuilt': sum(row['rna_type'] == kind and row['exact_sequence_present_in_rebuilt_type'] for row in old_reference),
         'rebuilt_unique_sequences': len(seq_by_type[kind]), 'in_current_scope': kind in CONFIG['allowed_rna_types']}
         for kind in sorted(set(CONFIG['allowed_rna_types'])|{'lncRNA'})])
    reference_paths = [*versions.values(), layout, source_fasta, old_trna, frozen]
    write(OUT / 'comparison-input-manifest.tsv', [{'path': str(path), 'bytes': path.stat().st_size, 'sha256': sha(path)} for path in reference_paths])
    counts = Counter(row['rna_type'] for row in final)
    save_json(OUT / 'comparison-complete.json', {'status': 'PASS', 'started_utc': started,
              'identification_frozen_utc': frozen_state['frozen_utc'], 'identification_freeze_sha256': sha(frozen),
              'comparison_after_identification': True, 'current_ids': len(ids), 'current_entities': len(entities),
              'type_entity_counts': dict(counts), 'policy_sha256': sha(POLICY)})


if __name__ == '__main__':
    main()
