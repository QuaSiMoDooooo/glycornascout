#!/usr/bin/env python3
# Purpose: Independently verify reference scope, all RT-stop arithmetic, transcript projection and exon-overlap candidates
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import argparse
import bisect
import csv
import gzip
import json
import math
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import BOWTIE, CALLS, CONFIG, POLICY, RAW, READS, REF, SAMPLES, VEGF, chrom, fasta, read, save_json, sha


def validate_references():
    checks = []
    for row in read(REF / 'result/database-source-manifest.tsv'):
        path = Path(row['resolved_path'])
        assert sha(path) == row['sha256'] and path.stat().st_size == int(row['bytes'])
    for name in ['policy-source-manifest.tsv', 'index-manifest.tsv']:
        for row in read(REF / 'result' / name):
            assert sha(row['path']) == row['sha256']
    canonical = {row['urs_ids']+'_9606': row for row in read(VEGF / 'main/02-build/data/reference/curated/transcripts.tsv') if row['type'] == 'rRNA'}
    gt = set()
    with (RAW / 'gtrnadb.tsv').open() as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if row[3] == '9606' and row[1] == 'GTRNADB' and row[4] == 'tRNA':
                gt.add(row[0]+'_9606')
    members = read(REF / 'result/reference-members.tsv')
    assert {row['primary_rna_id'] for row in members if row['branch'] == 'trna'} == gt
    assert {row['primary_rna_id'] for row in members if row['rna_type'] == 'rRNA'} == set(canonical)
    assert all(set(row['rna_type'].split(',')) <= set(CONFIG['allowed_rna_types']) for row in members)
    member_ids = {row['primary_rna_id'] for row in members}
    source = {head.split()[0]: sequence for head, sequence in fasta(RAW / 'homo_sapiens.fasta.gz')
              if head.split()[0] in member_ids}
    for branch in ['repeat', 'trna']:
        sequences = dict(fasta(REF / 'data' / (branch+'.fa')))
        own = [row for row in members if row['branch'] == branch]
        assert set(sequences) == {row['reference_id'] for row in own}
        assert len(set(sequences.values())) == len(sequences), 'exact duplicate FASTA sequence'
        for row in own:
            assert sequences[row['reference_id']] == source[row['primary_rna_id']]
        with tempfile.TemporaryDirectory(dir=REF / 'data') as temporary:
            path = Path(temporary) / 'inspect.fa'
            with path.open('w') as handle:
                subprocess.run([str(BOWTIE)+'-inspect', str(REF / 'data/index' / branch)], stdout=handle, check=True)
            assert dict(fasta(path)) == sequences, 'Bowtie2 index roundtrip mismatch'
    annotations = read(REF / 'result/annotation-metadata.tsv')
    assert {row['primary_rna_id'] for row in annotations if row['rna_type'] == 'rRNA'} == set(canonical)
    assert all(row['rna_type'] in CONFIG['allowed_rna_types'] for row in annotations)
    assert all(row['rna_type'] == 'rRNA' for row in annotations if row['primary_rna_id'] in canonical)
    reclassified = [row for row in annotations if row['source_rna_type'] != row['rna_type']]
    assert all(row['primary_rna_id'] in canonical and row['rna_type'] == 'rRNA' for row in reclassified)
    assert read(REF / 'result/annotation-type-reclassifications.tsv') == reclassified
    metadata = {row['annotation_record_id']: row for row in annotations}
    with (REF / 'data/annotation.bed').open() as handle:
        for row in csv.reader(handle, delimiter='\t'):
            assert len(row) == 12 and row[3] in metadata
            own = metadata[row[3]]
            assert row[0] == own['chrom'] and row[1:3] == [own['start'], own['end']]
            assert row[10:12] == [own['block_sizes'], own['block_starts']]
    checks.append({'check': 'immutable_sources_scope_GtRNAdb_rRNA20_and_index_sequence_roundtrip', 'status': 'PASS',
                   'reference_sequences': len({row['reference_id'] for row in members}), 'annotation_records': len(annotations)})
    result = {'status': 'PASS', 'checks': checks, 'policy_sha256': sha(POLICY)}
    save_json(REF / 'result/validation.json', result)
    return checks


def validate_calls(checks):
    out = CALLS / 'result'
    calculated = json.loads((out / 'identification-complete.json').read_text())
    assert calculated['status'] in {'CALCULATED_AWAITING_INDEPENDENT_VALIDATION', 'PASS'}
    for name, digest in calculated['outputs_sha256'].items():
        assert sha(name) == digest
    assert calculated['policy_sha256'] == sha(POLICY) and calculated['historical_result_files_read'] is False
    samples = read(SAMPLES)
    preps = {row['run']: row for row in read(READS / 'result/preprocessing-counts.tsv')}
    for sample in samples:
        folder = READS / 'data/preprocess' / sample['run']
        state = json.loads((folder / 'complete.json').read_text())
        assert state['status'] == 'PASS' and sha(folder / 'f18.fastq') == state['output_sha256']
        assert state['processed_records'] == int(preps[sample['run']]['processed_records'])
    accounting = read(READS / 'result/cascade-accounting.tsv')
    assert len(accounting) == 56 and all(row['conservation_ok'] == 'True' for row in accounting)
    order = ['DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome']
    for sample in samples:
        previous = int(preps[sample['run']]['processed_records'])
        for branch in order:
            row = next(row for row in accounting if row['run'] == sample['run'] and row['stage'] == branch)
            assert int(row['input_reads']) == previous
            assert int(row['input_reads']) == int(row['unaligned_reads'])+int(row['aligned_once_reads'])+int(row['aligned_multiple_reads'])
            assert row['mapq30_rtstops_before_mask'] == row['mapq30_rtstops_after_mask']
            previous = int(row['unaligned_reads'])
    checks.append({'check': 'fresh_preprocessing_checksums_and_all_56_stage_accounting', 'status': 'PASS'})
    groups = defaultdict(list)
    for sample in samples:
        groups[(sample['cell'], sample['condition'])].append(sample['run'])
    merged = {}
    for branch in ['repeat', 'trna', 'genome']:
        for (cell, condition), runs in groups.items():
            values = []
            for run in sorted(runs):
                with gzip.open(READS / 'data/mapping' / run / (branch+'.signal.json.gz'), 'rt') as handle:
                    values.append(json.load(handle)['signal']['rtstops_unmasked']['30'])
            for strand in ['+', '-']:
                first, second = values[0][strand], values[1][strand]
                merged[(branch, cell, condition, strand)] = {key: value+second[key] for key, value in first.items()
                    if value >= 1 and second.get(key, 0) >= 1}
    totals = {}
    for branch, cell, condition, strand in merged:
        sides = [strand] if branch == 'genome' else ['+', '-']
        totals[(branch, cell, condition, strand)] = sum(sum(merged[(branch, cell, condition, side)].values()) for side in sides)
    rows = read(out / 'all-rtstop-sites.tsv')
    actual_keys = set()
    for row in rows:
        branch, cell, strand = row['branch'], row['cell'], row['strand']
        key = row['reference_id']+':'+row['reference_position']
        actual_keys.add((branch, cell, strand, key))
        rpms = {}
        for condition, suffix in [('Input', 'input'), ('Enriched', 'enriched')]:
            counts = merged[(branch, cell, condition, strand)]
            total = totals[(branch, cell, condition, strand)]
            count = counts.get(key, 0)
            rpms[suffix] = round(count*1e6/total, 2)
            assert count == int(row['reads_'+suffix]) and rpms[suffix] == float(row['RPM_'+suffix])
        fold = round(math.log2((rpms['enriched']+0.001)/(rpms['input']+0.001)), 2)
        assert fold == float(row['log2FC']) and (fold > 1) == (row['site_enriched'] == 'True')
    expected_keys = {(branch, cell, strand, key) for (branch, cell, condition, strand), counts in merged.items() for key in counts}
    assert actual_keys == expected_keys and len(rows) == len(actual_keys)
    denominator_rows = read(out / 'normalization-denominators.tsv')
    expected_denominators = {(branch, cell, condition, strand if branch == 'genome' else 'both', total)
                             for (branch, cell, condition, strand), total in totals.items()}
    observed_denominators = {(row['branch'], row['cell'], row['condition'], row['strand'], int(row['denominator']))
                             for row in denominator_rows}
    assert observed_denominators == expected_denominators and len(denominator_rows) == len(expected_denominators)
    sources = {row['site_id']: row for row in rows if row['site_enriched'] == 'True'}
    assert sources == {row['site_id']: row for row in read(out / 'enriched-source-sites.tsv')}
    checks.append({'check': 'all_site_counts_both_run_merge_RPM_rounding_and_strict_enrichment', 'status': 'PASS', 'sites': len(rows)})
    # Independently expand BED blocks to per-base maps, using original source
    # BED rather than the production reference-locus audit.
    members = read(REF / 'result/reference-members.tsv')
    uid_refs = defaultdict(set)
    lengths = {}
    for row in members:
        uid_refs[row['primary_rna_id']].add(row['reference_id'])
        lengths[row['reference_id']] = int(row['length'])
    maps = defaultdict(dict)
    valid_annotations = {row['annotation_record_id']: row for row in read(REF / 'result/annotation-metadata.tsv')}
    by_position = defaultdict(lambda: defaultdict(set))
    projected = read(out / 'projected-enriched-sites.tsv')
    for index, row in enumerate(projected):
        assert int(row['projection_id']) == index and int(row['end']) == int(row['start'])+1
        by_position[(row['chrom'], row['strand'])][int(row['start'])].add(index)
    keys = {key: sorted(values) for key, values in by_position.items()}
    expected_pairs = set()
    with gzip.open(RAW / 'homo_sapiens.GRCh38.bed.gz', 'rt') as handle:
        for index, row in enumerate(csv.reader(handle, delimiter='\t')):
            begin, end = int(row[1]), int(row[2])
            sizes = list(map(int, row[10].rstrip(',').split(',')))
            starts = list(map(int, row[11].rstrip(',').split(',')))
            if (len(starts) != len(sizes) or len(sizes) != int(row[9]) or begin >= end or
                    not all(start >= 0 and size > 0 and begin+start+size <= end for start, size in zip(starts, sizes))):
                continue
            uid = row[3]
            if uid in uid_refs and row[5] in {'+', '-'}:
                bases = [position for offset, size in zip(starts, sizes) for position in range(begin+offset, begin+offset+size)]
                if row[5] == '-':
                    bases.reverse()
                for rid in uid_refs[uid]:
                    if len(bases) == lengths[rid]:
                        blocks = tuple((begin+offset, begin+offset+size) for offset, size in zip(starts, sizes))
                        maps[rid][(chrom(row[0]), row[5], blocks)] = bases
            annotation = valid_annotations.get('ANN_'+str(index))
            if annotation is None:
                continue
            entity = uid+'|'+annotation['annotation_coordinate']
            for strand in (['+', '-'] if row[5] == '.' else [row[5]]):
                key = (chrom(row[0]), strand)
                query = keys.get(key, [])
                for offset, size in zip(starts, sizes):
                    lo, hi = begin+offset, begin+offset+size
                    for position in query[bisect.bisect_left(query, lo):bisect.bisect_left(query, hi)]:
                        expected_pairs.update((i, entity) for i in by_position[key][position])
    observed_projection = defaultdict(set)
    for row in projected:
        observed_projection[row['site_id']].add((row['chrom'], int(row['start']), row['strand']))
        source = sources[row['site_id']]
        loci_count = 1 if source['branch'] == 'genome' else len(maps[source['reference_id']])
        assert int(row['projection_locus_count']) == loci_count
        assert (row['shared_alternative_locus'] == 'True') == (loci_count > 1)
    for sid, source in sources.items():
        if source['branch'] == 'genome':
            expected = {(chrom(source['reference_id']), int(source['reference_position']), source['strand'])}
        else:
            position = int(source['reference_position'])
            expected = set()
            if 0 <= position < lengths[source['reference_id']]:
                for (contig, direction, blocks), bases in maps[source['reference_id']].items():
                    strand = direction if source['strand'] == '+' else ('+' if direction == '-' else '-')
                    expected.add((contig, bases[position], strand))
        assert observed_projection[sid] == expected, sid
    actual_pairs = {(int(row['projection_id']), row['entity_key']) for row in read(out / 'annotation-evidence.tsv')}
    assert actual_pairs == expected_pairs, (len(actual_pairs-expected_pairs), len(expected_pairs-actual_pairs))
    entities = read(out / 'rna-coordinate-entities.tsv')
    by_entity = defaultdict(list)
    for index, entity in expected_pairs:
        by_entity[entity].append(projected[index])
    assert len(entities) == len(by_entity) and {row['entity_key'] for row in entities} == set(by_entity)
    for row in entities:
        assert row['annotation_coordinate'] and row['annotation_coordinate'] != 'NA' and row['rna_type'] in CONFIG['allowed_rna_types']
        points = by_entity[row['entity_key']]
        assert int(row['enriched_source_site_count']) == len({point['site_id'] for point in points})
        for cell in ['H9', 'HeLa']:
            position_keys = lambda ps: {(p['chrom'], p['start'], p['strand']) for p in ps}
            own = [point for point in points if point['cell'] == cell]
            assert int(row[cell+'_sites']) == len(position_keys(own))
            for branch in ['repeat', 'trna', 'genome']:
                assert int(row[branch+'_'+cell+'_sites']) == len(position_keys([point for point in own if point['branch'] == branch]))
    statuses = read(out / 'source-site-assignment.tsv')
    assert len(statuses) == len(sources) and {row['site_id'] for row in statuses} == set(sources)
    assigned = {projected[index]['site_id'] for index, entity in expected_pairs}
    assert {row['site_id'] for row in statuses if row['assignment_status'] == 'annotated_candidate'} == assigned
    assert {row['site_id'] for row in read(out / 'unassigned-source-evidence.tsv')} == set(sources)-assigned
    for row in read(out / 'rna-type-counts.tsv'):
        own = [e for e in entities if e['rna_type'] == row['rna_type']]
        assert len(own) == int(row['coordinate_entities']) and len({e['primary_rna_id'] for e in own}) == int(row['stable_ids'])
    id_rows = read(out / 'rna-stable-ids.tsv')
    assert len(id_rows) == len({row['primary_rna_id'] for row in id_rows}) == calculated['stable_ids']
    assert {row['primary_rna_id'] for row in id_rows} == {row['primary_rna_id'] for row in entities}
    entities_by_id = defaultdict(list)
    for entity in entities:
        entities_by_id[entity['primary_rna_id']].append(entity)
    for row in id_rows:
        own = entities_by_id[row['primary_rna_id']]
        assert int(row['coordinate_entities']) == len(own)
        assert set(row['rna_types'].split(',')) == {entity['rna_type'] for entity in own}
        assert set(row['candidate_sources'].split(',')) == {branch for entity in own for branch in entity['candidate_sources'].split(',')}
        for cell in ['H9', 'HeLa']:
            assert (row[cell+'_supported'] == 'True') == any(int(entity[cell+'_sites']) > 0 for entity in own)
    checks.append({'check': 'all_source_BED_projections_and_same_strand_exon_overlap_pairs_independently_recomputed',
                   'status': 'PASS', 'pairs': len(expected_pairs), 'coordinate_entities': len(entities)})
    save_json(out / 'validation.json', {'status': 'PASS', 'checks': checks, 'policy_sha256': sha(POLICY),
                                       'historical_results_used_in_identification': False})
    calculated['status'] = 'PASS'
    calculated['independent_validation_sha256'] = sha(out / 'validation.json')
    calculated['frozen_utc'] = datetime.now(timezone.utc).isoformat()
    save_json(out / 'identification-complete.json', calculated)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--references-only', action='store_true')
    args = parser.parse_args()
    checks = validate_references()
    if not args.references_only:
        validate_calls(checks)
    print(json.dumps({'status': 'PASS', 'checks': checks}, ensure_ascii=False))


if __name__ == '__main__':
    main()
