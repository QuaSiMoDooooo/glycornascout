#!/usr/bin/env python3
# Purpose: Compare blastn-short unique assignments with GEO snoRNA and tRNA tables
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import collections
import csv
import gzip
import json
import math
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[1]
AUTHOR = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697/processed')
SAMPLES = [('SRR30750802', 'GSM8527815', 'CA-N'), ('SRR30750801', 'GSM8527816', 'PCA-N')]


def read_author(sample, label, kind):
    path = AUTHOR / f'{sample}_{label}-{kind}.csv.gz'
    key = {'snoRNA': 'snoRNA_ID', 'tRNA': 'tRNA_ID'}[kind]
    with gzip.open(path, 'rt', encoding='utf-8-sig') as handle:
        records = {}
        for row in csv.DictReader(handle):
            name = row[key]
            if name in records:
                raise ValueError(f'Duplicate author ID: {path}, {name}')
            records[name] = dict(count=float(row['Counts']), tpm=float(row['TPM']),
                                 length=int(row['length']))
        return records


def correlation(x, y, method):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float('nan')
    return float(method(x, y).statistic)


def read_assignments(run_id, branch, output_root, result_root, result_prefix):
    prefix = run_id + ('.adapter' if branch == 'adapter' else '')
    directory = output_root / prefix
    paths = sorted(directory.glob('chunk-*.assignment.tsv'))
    if not paths:
        raise ValueError(f'No unique assignments found: {directory}')
    counts = collections.Counter()
    assignments = {}
    diagnostics = collections.Counter()
    for path in paths:
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                query = row['query_id']
                if query in assignments:
                    raise ValueError(f'Duplicate unique assignment: {query}')
                assignments[query] = row
                key = (row['rna_class'], row['canonical_id'])
                counts[key] += int(row['count'])
                diagnostics['assigned_reads'] += int(row['count'])
                diagnostics['assigned_queries'] += 1
                diagnostics['ranked_subjects_pident_sum'] += float(row['pident'])
    weights_path = ROOT / 'data' / f'{prefix}.weights.tsv'
    with weights_path.open() as handle:
        total_reads = sum(int(row['count']) for row in csv.DictReader(handle, delimiter='\t'))
    diagnostics['input_reads'] = total_reads
    diagnostics['unassigned_reads'] = total_reads - diagnostics['assigned_reads']
    diagnostics['assignment_rate'] = diagnostics['assigned_reads'] / total_reads
    (result_root / f'{result_prefix}-{prefix}.diagnostics.json').write_text(json.dumps(diagnostics, indent=2) + '\n')
    return counts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--metadata', default='reference/short-target-metadata.tsv')
    parser.add_argument('--output-root', default='data/blast-short-unique-target')
    parser.add_argument('--result-root', default='result')
    parser.add_argument('--result-prefix', default='short-unique-target')
    parser.add_argument('--branches', nargs='+', choices=['literal', 'adapter'],
                        default=['adapter'])
    args = parser.parse_args()
    metadata_path = Path(args.metadata)
    if not metadata_path.is_absolute():
        metadata_path = ROOT / metadata_path
    output_root = Path(args.output_root)
    if not output_root.is_absolute():
        output_root = ROOT / output_root
    result_root = Path(args.result_root)
    if not result_root.is_absolute():
        result_root = ROOT / result_root
    result_root.mkdir(parents=True, exist_ok=True)
    with metadata_path.open() as handle:
        metadata = list(csv.DictReader(handle, delimiter='\t'))
    universe = collections.defaultdict(set)
    lengths = {}
    for row in metadata:
        universe[row['rna_class']].add(row['canonical_id'])
        lengths[row['rna_class'], row['canonical_id']] = int(row['length'])
    summaries = []
    for run_id, sample, label in SAMPLES:
        for branch in args.branches:
            observed_all = read_assignments(run_id, branch, output_root, result_root, args.result_prefix)
            for kind in ['snoRNA', 'tRNA']:
                author = read_author(sample, label, kind)
                observed = {name: value for (rna_class, name), value in observed_all.items()
                            if rna_class == kind and value > 0}
                by_stable = collections.defaultdict(list)
                for name in universe[kind]:
                    if name.startswith('ENST'):
                        by_stable[name.split('.')[0]].append(name)
                rename = {}
                for name in author:
                    if name not in universe[kind] and name.startswith('ENST'):
                        candidates = by_stable[name.split('.')[0]]
                        if len(candidates) == 1:
                            rename[candidates[0]] = name
                        elif len(candidates) > 1:
                            raise ValueError(f'Ambiguous transcript mapping for {name}: {candidates}')
                original_name = {rename.get(name, name): name for name in universe[kind]}
                observed = {rename.get(name, name): value for name, value in observed.items()}
                compared_universe = {rename.get(name, name) for name in universe[kind]}
                get_length = lambda name: lengths[kind, original_name.get(name, name)]
                ids = sorted(author)
                original = np.array([author[name]['count'] for name in ids])
                estimated = np.array([observed.get(name, 0) for name in ids])
                common = set(author) & set(observed)
                relative = np.abs(estimated - original) / original
                rpk_total = sum(count / get_length(name) for name, count in observed.items())
                count_total = sum(observed.values())
                metrics = dict(method='blastn-short+unique', branch=branch, run=run_id,
                               sample=sample, rna_class=kind, author_ids=len(author),
                               reference_author_ids=len(set(author) & compared_universe),
                               detected_ids=len(observed), overlap_ids=len(common),
                               recall=len(common) / len(author),
                               precision=len(common) / len(observed) if observed else 0,
                               jaccard=len(common) / len(set(author) | set(observed)),
                               spearman=correlation(original, estimated, spearmanr),
                               pearson_log1p=correlation(np.log1p(original), np.log1p(estimated), pearsonr),
                               fraction_counts_exact=float(np.mean(original == estimated)),
                               fraction_counts_within_5pct=float(np.mean(relative <= 0.05)),
                               author_count_sum=float(sum(original)),
                               reproduced_count_sum=float(count_total),
                               author_tpm_sum=sum(row['tpm'] for row in author.values()),
                               assigned_class_rpkm=sum(count / get_length(name) for name, count in observed.items()),
                               unique_assignment='one subject per query')
                metrics['numerical_acceptance'] = 'PASS' if metrics['recall'] >= 0.9 and metrics['spearman'] >= 0.9 and metrics['fraction_counts_within_5pct'] >= 0.9 else 'FAIL'
                summaries.append(metrics)
                output = result_root / f'{args.result_prefix}-{run_id}.{branch}.{kind}.comparison.tsv'
                with output.open('w') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(['rna_id', 'reference_rna_id', 'id_match_mode', 'author_present',
                                     'reference_present', 'author_count', 'reproduced_count',
                                     'author_tpm', 'reproduced_rpkm', 'length'])
                    for name in sorted(set(author) | set(observed)):
                        author_row = author.get(name)
                        reference_name = original_name.get(name, name)
                        length = lengths.get((kind, reference_name), author_row['length'] if author_row else '')
                        count = observed.get(name, 0)
                        mode = 'exact' if name in universe[kind] else ('ensembl_stable_id' if name in compared_universe else 'absent')
                        writer.writerow([name, reference_name if name in compared_universe else 'NA', mode,
                                         int(author_row is not None), int(name in compared_universe),
                                         author_row['count'] if author_row else 'NA', count,
                                         author_row['tpm'] if author_row else 'NA',
                                         count / length / count_total * 1e9 if count_total and count else 0,
                                         length])
    with (result_root / f'{args.result_prefix}-acceptance.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(summaries)
    (result_root / f'{args.result_prefix}-acceptance.json').write_text(json.dumps(summaries, indent=2) + '\n')
    print(json.dumps(summaries, indent=2))


if __name__ == '__main__':
    main()
