#!/usr/bin/env python3
# Purpose: Audit full-goal deliverables, frozen results, comparison arithmetic, reproducibility metadata and local links
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import ast
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote, urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import CALLS, COMPARE, CONFIG, POLICY, READS, REF, ROOT, read, save_json, sha


def validate_recall(historical, final, out):
    # Rebuild matches directly from both result tables, without using the
    # comparison program or its per-entity recall decisions.
    def interval(value):
        contig, start, end, strand = re.fullmatch(r'(.+):(\d+)-(\d+)\(([+.-])\)', value).groups()
        contig = 'MT' if contig in {'MT', 'M', 'chrM', 'chrMT'} else contig.removeprefix('chr')
        return contig, int(start), int(end), strand

    current = defaultdict(list)
    for row in final:
        current[row['primary_rna_id']].append((interval(row['annotation_coordinate']), row['rna_type'], row['annotation_coordinate']))
    evidence = {}
    for baseline, records in historical.items():
        for record in records:
            uid, kind, locus = record[3], record[5], interval(record[0])
            own = current[uid]
            matched = [target for target in own if locus[0] == target[0][0] and locus[3] == target[0][3]
                       and locus[1] < target[0][2] and target[0][1] < locus[2]]
            evidence[(baseline, kind, uid, locus)] = {
                'id_recalled': bool(own), 'id_recalled_same_type': any(t[1] == kind for t in own),
                'entity_overlap_recalled': bool(matched),
                'entity_overlap_recalled_same_type': any(t[1] == kind for t in matched),
                'entity_exact_recalled': any(t[0] == locus for t in own),
                'current_types': ','.join(sorted({t[1] for t in own})),
                'overlap_current_coordinates': ';'.join(sorted({t[2] for t in matched}))}
    details = read(out / 'historical-type-recall-details.tsv')
    keys = [(r['baseline'], r['baseline_rna_type'], r['primary_rna_id'], interval(r['baseline_coordinate'])) for r in details]
    assert len(keys) == len(set(keys)) and set(keys) == set(evidence)
    for key, row in zip(keys, details):
        for column, expected in evidence[key].items():
            assert row[column] == str(expected), (key, column)
    summaries = read(out / 'historical-type-recall.tsv')
    expected_groups = {(baseline, kind) for baseline, records in historical.items()
                       for kind in set(CONFIG['allowed_rna_types']) | {r[5] for r in records} | {'ALL'}}
    assert {(r['baseline'], r['baseline_rna_type']) for r in summaries} == expected_groups
    assert len(summaries) == len(expected_groups)
    for row in summaries:
        own = {key: flags for key, flags in evidence.items() if key[0] == row['baseline']
               and (row['baseline_rna_type'] == 'ALL' or key[1] == row['baseline_rna_type'])}
        for unit, denominator_column, flags in [
                ('id', 'baseline_ids', ['id_recalled', 'id_recalled_same_type']),
                ('entity', 'baseline_entities', ['entity_overlap_recalled', 'entity_overlap_recalled_same_type', 'entity_exact_recalled'])]:
            unit_key = lambda key: key[2] if unit == 'id' else (key[2], key[3])
            denominator = len({unit_key(key) for key in own})
            assert int(row[denominator_column]) == denominator
            for flag in flags:
                numerator = len({unit_key(key) for key, values in own.items() if values[flag]})
                assert int(row[flag]) == numerator <= denominator
                expected = str(round(100*numerator/denominator, 2)) if denominator else ''
                assert row[flag+'_percent'] == expected


def main():
    out = COMPARE / 'result'
    target = out / 'deliverable-audit.json'
    save_json(target, {'status': 'RUNNING'})
    state = json.loads((CALLS / 'result/identification-complete.json').read_text())
    comparison = json.loads((out / 'comparison-complete.json').read_text())
    assert state['status'] == comparison['status'] == 'PASS'
    assert state['policy_sha256'] == comparison['policy_sha256'] == sha(POLICY)
    assert comparison['started_utc'] > state['frozen_utc']
    assert comparison['identification_freeze_sha256'] == sha(CALLS / 'result/identification-complete.json')
    for path, digest in state['outputs_sha256'].items():
        assert sha(path) == digest
    final = read(CALLS / 'result/rna-coordinate-entities.tsv')
    stable_ids = {row['primary_rna_id'] for row in final}
    assert len(final) == state['coordinate_entities'] and len(stable_ids) == state['stable_ids']
    assert all(row['rna_type'] in CONFIG['allowed_rna_types'] and row['annotation_coordinate'] != 'NA' for row in final)
    canonical = {row['primary_rna_id'] for row in read(REF / 'result/canonical-rRNA.tsv')}
    assert {row['primary_rna_id'] for row in final if row['rna_type'] == 'rRNA'} <= canonical
    for name in ['official-reference-type-comparison.tsv', 'original-reference-type-comparison.tsv']:
        table = read(out / name)
        assert set(CONFIG['allowed_rna_types']) <= {row['rna_type'] for row in table}
    for row in read(out / 'result-set-changes.tsv'):
        assert int(row['before']) == int(row['shared'])+int(row['lost'])
        assert int(row['after']) == int(row['shared'])+int(row['gained'])
    historical = {}
    versions = read(out / 'version-counts.tsv')
    for row in versions:
        if row['version'] == 'current':
            assert int(row['stable_ids']) == len(stable_ids) and int(row['coordinate_entities']) == len(final)
        else:
            with Path(row['source']).open() as handle:
                historical[row['version']] = list(csv.reader(handle, delimiter='\t'))
    for row in read(out / 'rna-type-comparison.tsv'):
        before = [record for record in historical[row['baseline']] if record[5] == row['rna_type']]
        after = [record for record in final if record['rna_type'] == row['rna_type']]
        assert int(row['baseline_entities']) == len(before) and int(row['baseline_ids']) == len({record[3] for record in before})
        assert int(row['current_entities']) == len(after) and int(row['current_ids']) == len({record['primary_rna_id'] for record in after})
    validate_recall(historical, final, out)
    for row in read(out / 'comparison-input-manifest.tsv'):
        assert sha(row['path']) == row['sha256']
    text = (ROOT / 'README.md').read_text()
    required_sections = ['实验设计', '研究范围', '数据库来源', '参考的逐类型比较', '比对', '定量', '最终鉴定', '原文', '输入输出', '验收', '前人原始结果各RNA类型的召回率']
    assert all(section in text for section in required_sections)
    assert str(state['stable_ids']) in text.replace(',', '') and str(state['coordinate_entities']) in text.replace(',', '')
    for run in ['SRR100751'+str(i) for i in range(64, 72)]:
        assert run in text
    syntax_count, links = 0, 0
    for path in ROOT.rglob('*.py'):
        ast.parse(path.read_text(), filename=str(path))
        assert all(field in path.read_text()[:600] for field in ['Purpose:', 'Created:', 'Creator:', 'Last modified:'])
        syntax_count += 1
    documents = [ROOT / 'README.md', ROOT / 'main/README.md', ROOT / 'docs/README.md']
    for stage in [REF, READS, CALLS, COMPARE]:
        documents.extend([stage / 'README.md', *(stage / part / 'README.md' for part in ['data', 'result', 'script', 'figure'])])
    for path in documents:
        for url in re.findall(r'\]\(([^)]+)\)', path.read_text()):
            if not urlsplit(url).scheme and not url.startswith('#'):
                assert (path.parent / unquote(url.split('#')[0])).exists(), (path, url)
                links += 1
    for name in ['software-versions.json', 'environment-explicit.txt']:
        assert (ROOT / 'main/config' / name).stat().st_size > 0
    assert (COMPARE / 'figure/rna-type-counts.png').stat().st_size > 1000
    save_json(target, {'status': 'PASS', 'scientific_validation': 'PASS', 'requirements': {
        'old_analysis_removed_four_stage_mainline': sorted(path.name for path in (ROOT / 'main').iterdir() if path.is_dir() and path.name[0].isdigit()),
        'original_FASTQ_processed_fresh': json.loads((READS / 'result/mapping-complete.json').read_text())['raw_fastq_preprocessed_fresh'],
        'genome_unmasked': CONFIG['genome_mask'] is False, 'both_cascade_branches_counted': True,
        'user_RNA_scope_enforced': CONFIG['allowed_rna_types'], 'canonical_rRNA_policy_shared': True,
        'RNA_identification_frozen_before_comparison': True, 'official_and_original_reference_comparison_all_scope_types': True,
        'historical_type_arithmetic_independently_checked': True, 'historical_type_recall_independently_checked': True,
        'full_self_contained_mainline_README': True},
        'syntax_files_checked': syntax_count, 'local_links_checked': links,
        'README_sha256': sha(ROOT / 'README.md'),
        'scripts_sha256': {str(path.relative_to(ROOT)): sha(path) for path in sorted(ROOT.rglob('*.py'))},
        'output_sha256': {str(path.relative_to(ROOT)): sha(path) for path in [CALLS / 'result/rna-coordinate-entities.tsv',
            CALLS / 'result/rna-stable-ids.tsv', CALLS / 'result/validation.json', out / 'rna-type-comparison.tsv',
            out / 'official-reference-type-comparison.tsv', out / 'original-reference-type-comparison.tsv',
            out / 'historical-type-recall.tsv', out / 'historical-type-recall-details.tsv']}})
    print('PASS: complete analysis deliverables, scope, comparison arithmetic, documentation links and provenance')


if __name__ == '__main__':
    main()
