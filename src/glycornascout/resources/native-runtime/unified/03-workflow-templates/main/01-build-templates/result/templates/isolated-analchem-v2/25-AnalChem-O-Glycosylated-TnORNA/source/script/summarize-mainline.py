#!/usr/bin/env python3
# Purpose: Summarize primary-line acceptance, RNA ID distributions and count comparisons
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def summarize_distribution(rows):
    """Derive descriptive tables from the six primary-line ID comparisons."""
    summaries = []
    id_sets = {}
    for row in rows:
        path = ROOT / row['source_comparison']
        with path.open(encoding='utf-8') as handle:
            comparison = list(csv.DictReader(handle, delimiter='\t'))
        identifiers = [item['rna_id'] for item in comparison]
        if len(set(identifiers)) != len(identifiers):
            raise ValueError(f'Duplicate comparison IDs: {path}')
        author = {item['rna_id'] for item in comparison if item['author_present'] == '1'}
        detected = {item['rna_id'] for item in comparison
                    if float(item['reproduced_count']) > 0}
        common = author & detected
        actual = (len(author), len(detected), len(common))
        expected = tuple(int(row[key]) for key in
                         ('author_ids', 'detected_ids', 'overlap_ids'))
        if actual != expected:
            raise ValueError(f'ID totals differ from acceptance metrics: {path}')
        author_sum = sum(float(item['author_count']) for item in comparison
                         if item['author_present'] == '1')
        reproduced_sum = sum(float(item['reproduced_count']) for item in comparison)
        summaries.append({
            'run': row['run'], 'sample': row['sample'], 'rna_class': row['rna_class'],
            'author_ids': len(author), 'detected_ids': len(detected),
            'common_ids': len(common), 'missing_author_ids': len(author - detected),
            'additional_ids_vs_sample': len(detected - author),
            'author_counts_sum': author_sum, 'reproduced_counts_sum': reproduced_sum,
            'counts_sum_change_pct': 100 * (reproduced_sum / author_sum - 1),
            'source_comparison': row['source_comparison'],
        })
        id_sets[(row['run'], row['rna_class'])] = (author, detected)
    for row in summaries:
        sample_rows = [item for item in summaries if item['run'] == row['run']]
        row['author_id_fraction'] = row['author_ids'] / sum(
            item['author_ids'] for item in sample_rows)
        row['detected_id_fraction'] = row['detected_ids'] / sum(
            item['detected_ids'] for item in sample_rows)
    union_rows = []
    for kind in ('miRNA', 'snoRNA', 'tRNA'):
        pairs = [value for (run, rna_class), value in id_sets.items() if rna_class == kind]
        author = set.union(*(pair[0] for pair in pairs))
        detected = set.union(*(pair[1] for pair in pairs))
        union_rows.append({
            'rna_class': kind, 'author_union_ids': len(author),
            'detected_union_ids': len(detected),
            'author_shared_between_samples': len(set.intersection(*(p[0] for p in pairs))),
            'detected_shared_between_samples': len(set.intersection(*(p[1] for p in pairs))),
            'union_common_ids': len(author & detected),
            'union_missing_author_ids': len(author - detected),
            'union_additional_ids': len(detected - author),
        })
    for name, output_rows in (
        ('mainline-distribution.tsv', summaries), ('mainline-union.tsv', union_rows)
    ):
        with (ROOT / 'result' / name).open('w', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(output_rows)


def main():
    with (ROOT / 'config/mirna-reference.json').open(encoding='utf-8') as handle:
        mirna_reference = json.load(handle)
    with (ROOT / 'reference/short-target-manifest.json').open() as handle:
        target = json.load(handle)
    rows = []
    with (ROOT / 'result/acceptance-metrics.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['branch'] == 'adapter' and row['rna_class'] == 'miRNA':
                rows.append({
                    'run': row['run'], 'sample': row['sample'], 'rna_class': row['rna_class'],
                    'primary_method': 'adapter+miRDeep2',
                    'reference_scope': f"miRBase {mirna_reference['release']} human mature/hairpin",
                    'author_ids': row['author_ids'],
                    'detected_ids': row['detected_ids'], 'overlap_ids': row['overlap_ids'],
                    'recall': row['recall'], 'precision': row['precision'],
                    'spearman': row['spearman'],
                    'counts_within_5pct': row['fraction_counts_within_5pct'],
                    'assessment': 'partial_reproduction',
                    'numerical_acceptance': row['numerical_acceptance'],
                    'source_metrics': 'result/acceptance-metrics.tsv',
                    'source_comparison': f"result/{row['run']}.adapter.miRNA.comparison.tsv",
                })
    with (ROOT / 'result/short-unique-target-acceptance.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['branch'] == 'adapter' and row['rna_class'] in {'snoRNA', 'tRNA'}:
                rows.append({
                    'run': row['run'], 'sample': row['sample'], 'rna_class': row['rna_class'],
                    'primary_method': 'adapter+blastn-short+unique',
                    'reference_scope': (
                        f"joint targeted database: {target['sequence_count']} sequences "
                        f"({target['class_counts']['snoRNA']} snoRNA + "
                        f"{target['class_counts']['tRNA']} tRNA)"
                    ),
                    'author_ids': row['author_ids'],
                    'detected_ids': row['detected_ids'], 'overlap_ids': row['overlap_ids'],
                    'recall': row['recall'], 'precision': row['precision'],
                    'spearman': row['spearman'],
                    'counts_within_5pct': row['fraction_counts_within_5pct'],
                    'assessment': 'ID_recall_audit_only',
                    'numerical_acceptance': row['numerical_acceptance'],
                    'source_metrics': 'result/short-unique-target-acceptance.tsv',
                    'source_comparison': (
                        f"result/short-unique-target-{row['run']}.adapter."
                        f"{row['rna_class']}.comparison.tsv"
                    ),
                })
    run_order = {'SRR30750800': 0, 'SRR30750799': 1}
    order = {'miRNA': 0, 'snoRNA': 1, 'tRNA': 2}
    expected = {(run, kind) for run in run_order for kind in order}
    observed = {(row['run'], row['rna_class']) for row in rows}
    if observed != expected or len(rows) != len(expected):
        raise ValueError('Mainline requires exactly two samples × three RNA classes')
    for row in rows:
        if not (ROOT / row['source_comparison']).is_file():
            raise FileNotFoundError(row['source_comparison'])
    rows.sort(key=lambda row: (run_order.get(row['run'], 99), order[row['rna_class']]))
    summarize_distribution(rows)
    output = ROOT / 'result/mainline-acceptance.tsv'
    with output.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    print(f'wrote {len(rows)} rows to {output}')


if __name__ == '__main__':
    main()
