#!/usr/bin/env python3
# Purpose: Export N primary-line candidates, QC and independently checked concordance tables
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    acceptance = read(ROOT / 'result/mainline-acceptance.tsv')
    candidates, validation, qc = [], [], []
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
    for ax, row in zip(axes.flat, acceptance):
        comparison = read(ROOT / row['source_comparison'])
        author = [x for x in comparison if x['author_present'] == '1']
        observed = [x for x in comparison if float(x['reproduced_count']) > 0]
        original = np.array([float(x['author_count']) for x in author])
        reproduced = np.array([float(x['reproduced_count']) for x in author])
        assert math.isclose(spearmanr(original, reproduced).statistic, float(row['spearman']), abs_tol=1e-12)
        assert math.isclose(np.mean(abs(reproduced-original)/original <= .05), float(row['counts_within_5pct']), abs_tol=1e-12)
        assert len(author) == int(row['author_ids']) and len(observed) == int(row['detected_ids'])
        for x in observed:
            candidates.append(dict(sample=row['sample'], run=row['run'], rna_class=row['rna_class'],
                rna_id=x['rna_id'], reference_rna_id=x['reference_rna_id'], counts=x['reproduced_count'],
                reference_length=x['length'], class_tpm=x.get('reproduced_class_tpm', 'NA'),
                class_rpkm=x.get('reproduced_rpkm', x.get('reproduced_class_rpkm', 'NA')),
                author_present=x['author_present'], author_count=x['author_count'],
                reference_scope=row['reference_scope'], primary_method=row['primary_method'],
                source_comparison=row['source_comparison']))
        equal_ids = {x['rna_id'] for x in author} == {x['rna_id'] for x in observed}
        count_exact = all(float(x['author_count']) == float(x['reproduced_count']) for x in author)
        normalization = 'reproduced_class_tpm' if row['rna_class'] == 'miRNA' else 'reproduced_rpkm'
        normalization_exact = all(float(x['author_tpm']) == float(x[normalization]) for x in author)
        validation.append(dict(sample=row['sample'], rna_class=row['rna_class'],
            numerical_acceptance=row['numerical_acceptance'], same_positive_id_set=int(equal_ids),
            all_author_counts_exact=int(count_exact), all_author_normalization_exact=int(normalization_exact),
            strict_equivalence='PASS' if equal_ids and count_exact and normalization_exact else 'FAIL'))
        ax.scatter(np.log10(original+1), np.log10(reproduced+1), s=6, alpha=.4,
                   color={'miRNA':'#83639f','snoRNA':'#ea7827','tRNA':'#1f70a9'}[row['rna_class']])
        limit=max(np.log10(original+1).max(),np.log10(reproduced+1).max())
        ax.plot([0,limit],[0,limit],color='grey',linewidth=.7)
        label={'GSM8527815':'CA-N','GSM8527816':'PCA-N'}[row['sample']]
        ax.set_title(f"{label} {row['rna_class']}: recall={float(row['recall']):.1%}, rho={float(row['spearman']):.3f}", fontsize=11)
        ax.set_xlabel('Author log10(Counts + 1)')
        ax.set_ylabel('Reproduced log10(Counts + 1)')
    fig.savefig(ROOT/'result/count-concordance.png', dpi=180)
    fig.savefig(ROOT/'result/count-concordance.pdf')
    plt.close(fig)
    write(ROOT/'result/reproduced-n-glycorna-long.tsv', candidates)
    write(ROOT/'result/strict-equivalence.tsv', validation)
    for sample in read(ROOT/'config/samples.tsv'):
        run=sample['sra_run']
        metrics=json.loads((ROOT/f'data/{run}.adapter.json').read_text())
        tri=(ROOT/f'logs/{run}.trimmomatic.log').read_text()
        counts=re.search(r'Input Reads: (\d+) Surviving: (\d+)', tri)
        cut=(ROOT/f'logs/{run}.cutadapt.log').read_text()
        adapters=re.search(r'Reads with adapters:\s+([\d,]+)', cut)
        passed=re.search(r'Reads written \(passing filters\):\s+([\d,]+)', cut)
        assert int(counts[1])==int(sample['read_count'])
        assert int(passed[1].replace(',',''))==metrics['reads']
        qc.append(dict(sample=sample['geo_sample'],run=run,raw_reads=int(counts[1]),
            quality_trimmed_reads=int(counts[2]),reads_with_adapter=int(adapters[1].replace(',','')),
            adapter_filtered_reads=metrics['reads'],unique_queries=metrics['unique_sequences'],
            adapter_bases=metrics['bases'],q30_fraction=metrics['q30_bases']/metrics['bases']))
    write(ROOT/'result/read-qc.tsv',qc)
    print(json.dumps({'mainline_comparisons':len(acceptance),'candidate_records':len(candidates),
        'candidate_class_id_union':len({(x['rna_class'],x['rna_id']) for x in candidates}),
        'numerical_pass':sum(x['numerical_acceptance']=='PASS' for x in acceptance)},indent=2))


if __name__ == '__main__':
    main()
