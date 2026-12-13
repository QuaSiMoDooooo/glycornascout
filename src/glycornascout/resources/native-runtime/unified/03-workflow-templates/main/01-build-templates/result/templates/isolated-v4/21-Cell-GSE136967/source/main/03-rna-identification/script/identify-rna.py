#!/usr/bin/env python3
# Purpose: Quantify three-branch RT-stops and identify scope-limited RNA annotations by genomic exon overlap
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import gzip
import json
import logging
import math
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import CALLS, CONFIG, POLICY, READS, REF, SAMPLES, chrom, project, read, save_json, sha, write

OUT, DATA = CALLS / 'result', CALLS / 'data'
BRANCHES = ['repeat', 'trna', 'genome']
CELLS = ['H9', 'HeLa']
STRANDS = ['+', '-']


def quantify():
    samples = read(SAMPLES)
    groups = defaultdict(list)
    for sample in samples:
        groups[(sample['cell'], sample['condition'])].append(sample['run'])
    merged, manifests = {}, []
    for branch in BRANCHES:
        for (cell, condition), runs in sorted(groups.items()):
            counters = []
            for run in sorted(runs):
                path = READS / 'data/mapping' / run / (branch+'.signal.json.gz')
                manifests.append({'path': str(path), 'bytes': path.stat().st_size, 'sha256': sha(path)})
                with gzip.open(path, 'rt') as handle:
                    payload = json.load(handle)
                assert payload['stats']['conservation_ok']
                counters.append(payload['signal']['rtstops_unmasked']['30'])
            for strand in STRANDS:
                left, right = counters[0][strand], counters[1][strand]
                merged[(branch, cell, condition, strand)] = {
                    key: left[key]+right[key] for key in left.keys() & right.keys()
                    if left[key] >= 1 and right[key] >= 1}
    write(OUT / 'signal-input-manifest.tsv', manifests)
    rows, enriched, denominators = [], [], []
    lengths = {row['reference_id']: int(row['length']) for row in read(REF / 'result/reference-sequences.tsv')}
    for branch in BRANCHES:
        for cell in CELLS:
            totals = {}
            for condition in ['Input', 'Enriched']:
                for strand in STRANDS:
                    strands = [strand] if branch == 'genome' else STRANDS
                    total = sum(sum(merged[(branch, cell, condition, side)].values()) for side in strands)
                    assert total > 0
                    totals[(condition, strand)] = total
                    denominators.append({'branch': branch, 'cell': cell, 'condition': condition,
                                         'strand': strand if branch == 'genome' else 'both', 'denominator': total})
            for strand in STRANDS:
                inputs = merged[(branch, cell, 'Input', strand)]
                enrichments = merged[(branch, cell, 'Enriched', strand)]
                for key in sorted(inputs.keys() | enrichments.keys()):
                    rid, position = key.rsplit(':', 1)
                    position = int(position)
                    input_rpm = round(inputs.get(key, 0)*1e6/totals[('Input', strand)], 2)
                    enriched_rpm = round(enrichments.get(key, 0)*1e6/totals[('Enriched', strand)], 2)
                    fold = round(math.log2((enriched_rpm+CONFIG['pseudocount'])/(input_rpm+CONFIG['pseudocount'])), 2)
                    row = {'site_id': 'SITE_'+str(len(rows)).zfill(8), 'branch': branch, 'cell': cell,
                           'reference_id': rid, 'reference_position': position, 'strand': strand,
                           'reads_input': inputs.get(key, 0), 'RPM_input': input_rpm,
                           'reads_enriched': enrichments.get(key, 0), 'RPM_enriched': enriched_rpm,
                           'log2FC': fold, 'site_enriched': fold > CONFIG['log2fc_strict_threshold'],
                           'outside_reference_base': branch != 'genome' and not 0 <= position < lengths[rid]}
                    rows.append(row)
                    if row['site_enriched']:
                        enriched.append(row)
    write(OUT / 'all-rtstop-sites.tsv', rows)
    write(OUT / 'enriched-source-sites.tsv', enriched, list(rows[0]))
    write(OUT / 'normalization-denominators.tsv', [dict(zip(('branch', 'cell', 'condition', 'strand', 'denominator'), row))
          for row in sorted({tuple(row.values()) for row in denominators})])
    return enriched


def project_sites(sites):
    loci = defaultdict(dict)
    for row in read(REF / 'result/reference-loci.tsv'):
        if row['projection_eligible'] != 'True':
            continue
        blocks = tuple((int(row['start'])+int(offset), int(row['start'])+int(offset)+int(size))
                       for offset, size in zip(row['block_starts'].split(','), row['block_sizes'].split(',')))
        key = (row['chrom'], row['strand'], blocks)
        loci[row['reference_id']][key] = row
    projected, failed = [], []
    for site in sites:
        if site['branch'] == 'genome':
            projected.append({'projection_id': len(projected), 'site_id': site['site_id'], 'branch': 'genome',
                              'cell': site['cell'], 'reference_id': site['reference_id'],
                              'reference_position': site['reference_position'], 'chrom': chrom(site['reference_id']),
                              'start': site['reference_position'], 'end': site['reference_position']+1,
                              'strand': site['strand'], 'projection_locus_count': 1, 'shared_alternative_locus': False,
                              'projection_source': 'direct_genome_alignment'})
            continue
        eligible = loci[site['reference_id']]
        if site['outside_reference_base'] or not eligible:
            failed.append({**site, 'failure_reason': 'RTstop_outside_reference_bases' if site['outside_reference_base']
                           else 'no_length_compatible_RNAcentral28_transcript_map'})
            continue
        for (contig, direction, blocks) in sorted(eligible):
            position = project(site['reference_position'], direction, blocks)
            assert position is not None
            strand = direction if site['strand'] == '+' else ('-' if direction == '+' else '+')
            projected.append({'projection_id': len(projected), 'site_id': site['site_id'], 'branch': site['branch'],
                              'cell': site['cell'], 'reference_id': site['reference_id'],
                              'reference_position': site['reference_position'], 'chrom': contig,
                              'start': position, 'end': position+1, 'strand': strand,
                              'projection_locus_count': len(eligible), 'shared_alternative_locus': len(eligible)>1,
                              'projection_source': 'RNAcentral28_supplied_BED12_transcript_map'})
    write(OUT / 'projected-enriched-sites.tsv', projected)
    write(OUT / 'unprojectable-source-sites.tsv', failed, list(sites[0])+['failure_reason'])
    with (DATA / 'projected-sites.bed').open('w') as handle:
        for row in projected:
            handle.write('\t'.join(map(str, [row['chrom'], row['start'], row['end'], row['projection_id'], '0', row['strand']]))+'\n')
    return projected, failed


def annotate(projected):
    annotations = {row['annotation_record_id']: row for row in read(REF / 'result/annotation-metadata.tsv')}
    raw_path = DATA / 'site-annotation-overlap.tsv'
    with raw_path.open('w') as out, (OUT / 'bedtools.log').open('w') as log:
        subprocess.run([str(Path(sys.executable).parent / 'bedtools'), 'intersect',
                        '-a', str(DATA / 'projected-sites.bed'), '-b', str(REF / 'data/annotation.bed'),
                        '-wa', '-wb', '-split'], stdout=out, stderr=log, check=True)
    entities, seen, assigned = {}, set(), set()
    columns = ['projection_id', 'site_id', 'branch', 'cell', 'source_reference_id', 'chrom', 'position', 'strand',
               'primary_rna_id', 'annotation_coordinate', 'rna_type', 'entity_key', 'projection_locus_count']
    with raw_path.open() as raw, (OUT / 'annotation-evidence.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in csv.reader(raw, delimiter='\t'):
            assert len(row) == 18
            point = projected[int(row[3])]
            annotation = annotations[row[9]]
            if annotation['strand'] != '.' and annotation['strand'] != point['strand']:
                continue
            key = annotation['primary_rna_id']+'|'+annotation['annotation_coordinate']
            pair = (int(row[3]), key)
            if pair in seen:
                continue
            seen.add(pair); assigned.add(point['site_id'])
            writer.writerow({'projection_id': row[3], 'site_id': point['site_id'], 'branch': point['branch'],
                             'cell': point['cell'], 'source_reference_id': point['reference_id'],
                             'chrom': point['chrom'], 'position': point['start'], 'strand': point['strand'],
                             'primary_rna_id': annotation['primary_rna_id'], 'annotation_coordinate': annotation['annotation_coordinate'],
                             'rna_type': annotation['rna_type'], 'entity_key': key,
                             'projection_locus_count': point['projection_locus_count']})
            if key not in entities:
                entities[key] = {'annotation': annotation, 'points': {}, 'branches': set(), 'references': set()}
            entity = entities[key]
            assert entity['annotation']['rna_type'] == annotation['rna_type'], key
            entity['points'][point['projection_id']] = point
            entity['branches'].add(point['branch']); entity['references'].add(point['reference_id'])
    rows = []
    for key, entity in sorted(entities.items()):
        points = list(entity['points'].values())
        annotation = entity['annotation']
        rows.append({**{name: annotation[name] for name in ['primary_rna_id', 'annotation_coordinate', 'chrom', 'start', 'end',
                                                          'strand', 'rna_type', 'databases', 'description']},
                     'entity_key': key, 'candidate_sources': ','.join(sorted(entity['branches'])),
                     'reference_ids': ','.join(sorted(entity['references'])),
                     'enriched_source_site_count': len({point['site_id'] for point in points}),
                     'distinct_projected_cell_sites': len({(point['cell'], point['chrom'], point['start'], point['strand']) for point in points}),
                     'shared_alternative_locus_source_sites': len({point['site_id'] for point in points if point['shared_alternative_locus']}),
                     **{branch+'_'+cell+'_sites': len({(point['chrom'], point['start'], point['strand']) for point in points
                                                     if point['branch'] == branch and point['cell'] == cell})
                        for branch in BRANCHES for cell in CELLS},
                     **{cell+'_sites': len({(point['chrom'], point['start'], point['strand']) for point in points if point['cell'] == cell}) for cell in CELLS}})
    write(OUT / 'rna-coordinate-entities.tsv', rows)
    ids = defaultdict(list)
    for row in rows:
        ids[row['primary_rna_id']].append(row)
    idrows = [{'primary_rna_id': uid, 'rna_types': ','.join(sorted({row['rna_type'] for row in own})),
               'coordinate_entities': len(own), 'candidate_sources': ','.join(sorted({branch for row in own for branch in row['candidate_sources'].split(',')})),
               'H9_supported': any(row['H9_sites'] > 0 for row in own), 'HeLa_supported': any(row['HeLa_sites'] > 0 for row in own)}
              for uid, own in sorted(ids.items())]
    write(OUT / 'rna-stable-ids.tsv', idrows)
    type_rows = []
    for kind in CONFIG['allowed_rna_types']:
        own = [row for row in rows if row['rna_type'] == kind]
        type_rows.append({'rna_type': kind, 'stable_ids': len({row['primary_rna_id'] for row in own}), 'coordinate_entities': len(own),
                          **{cell+'_stable_ids': len({row['primary_rna_id'] for row in own if row[cell+'_sites'] > 0}) for cell in CELLS},
                          **{branch+'_supported_ids': len({row['primary_rna_id'] for row in own if branch in row['candidate_sources'].split(',')}) for branch in BRANCHES}})
    write(OUT / 'rna-type-counts.tsv', type_rows)
    return rows, idrows, assigned, len(seen)


def main():
    assert json.loads((READS / 'result/mapping-complete.json').read_text())['status'] == 'PASS'
    save_json(OUT / 'identification-complete.json', {'status': 'RUNNING', 'policy_sha256': sha(POLICY)})
    sites = quantify()
    logging.info('Quantified %s enriched source sites', len(sites))
    projected, failures = project_sites(sites)
    rows, ids, assigned, pairs = annotate(projected)
    failed = {row['site_id']: row['failure_reason'] for row in failures}
    statuses = [{**row, 'assignment_status': 'annotated_candidate' if row['site_id'] in assigned else
                 'not_projectable' if row['site_id'] in failed else 'no_same_strand_exon_overlap',
                 'failure_reason': failed.get(row['site_id'], '')} for row in sites]
    write(OUT / 'source-site-assignment.tsv', statuses)
    write(OUT / 'unassigned-source-evidence.tsv', [row for row in statuses if row['assignment_status'] != 'annotated_candidate'], list(statuses[0]))
    targets = defaultdict(set)
    with (OUT / 'annotation-evidence.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['branch'] != 'genome':
                targets[row['source_reference_id']].add((row['primary_rna_id'], row['annotation_coordinate'], row['rna_type']))
    enriched_by_ref = defaultdict(list)
    for row in sites:
        if row['branch'] != 'genome':
            enriched_by_ref[row['reference_id']].append(row)
    reference_outcomes = []
    for row in read(REF / 'result/reference-members.tsv'):
        rid = row['reference_id']
        own = enriched_by_ref[rid]
        reference_outcomes.append({**row, 'enriched_source_sites': len(own),
                'assigned_source_sites': sum(point['site_id'] in assigned for point in own),
                'overlap_target_ids': len({target[0] for target in targets[rid]}),
                'overlap_target_entities': len(targets[rid]), 'overlap_target_types': ','.join(sorted({target[2] for target in targets[rid]}))})
    write(OUT / 'reference-identification-outcomes.tsv', reference_outcomes)
    paths = [OUT / name for name in ['rna-coordinate-entities.tsv', 'rna-stable-ids.tsv', 'rna-type-counts.tsv',
             'enriched-source-sites.tsv', 'projected-enriched-sites.tsv', 'annotation-evidence.tsv', 'unassigned-source-evidence.tsv']]
    save_json(OUT / 'identification-complete.json', {'status': 'CALCULATED_AWAITING_INDEPENDENT_VALIDATION',
              'policy_sha256': sha(POLICY), 'completed_utc': datetime.now(timezone.utc).isoformat(),
              'stable_ids': len(ids), 'coordinate_entities': len(rows), 'enriched_source_sites': len(sites),
              'projected_locus_rows': len(projected), 'overlap_pairs': pairs,
              'source_site_assignment': dict(Counter(row['assignment_status'] for row in statuses)),
              'source_site_assignment_by_branch': {branch: dict(Counter(row['assignment_status'] for row in statuses if row['branch'] == branch)) for branch in BRANCHES},
              'historical_result_files_read': False, 'outputs_sha256': {str(path): sha(path) for path in paths}})
    logging.info('RNA identification calculated: %s IDs, %s entities', len(ids), len(rows))


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    main()
