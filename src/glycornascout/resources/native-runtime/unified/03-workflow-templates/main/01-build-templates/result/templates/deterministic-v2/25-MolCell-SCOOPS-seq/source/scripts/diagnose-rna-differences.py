#!/usr/bin/env python3
# Purpose: Explain candidate boundary changes and background-membership sensitivity without changing primary results
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def select(abundance, background):
    values = abundance[background]
    factors = np.median(values / np.exp(np.log(values).mean(axis=1))[:, None], axis=0)
    corrected = abundance / factors
    with np.errstate(divide='ignore'):
        fold = np.log2(corrected[:, :2].mean(axis=1) / (corrected[:, 2:].mean(axis=1) + 1))
    return factors, (fold > 2) & (corrected[:, :2] > 32).all(axis=1)


def main():
    out = ROOT / 'results/rna-author-recovered'
    author = np.load(ROOT / 'work/author-s5.npz')
    a = author['rpm'][:, 4:]
    author_bg = (a >= 32).all(axis=1) & (a[:, :2].mean(axis=1) < a[:, 2:].mean(axis=1) / 2)
    author_ids = set(author['ids'][author_bg])
    _, author_call = select(a, author_bg)
    author_candidates = set(author['ids'][author_call])
    columns = ['S5_normalized_count__SCOOPS_' + x for x in ['WT_rep1', 'WT_rep2', 'KO_rep1', 'KO_rep2']]
    q = pd.read_csv(out / 'transcript-quantification.tsv.gz', sep='\t',
                    usecols=['transcript_id', 'transcript_name', 'background', *columns])
    new_ids = set(q.loc[q.background, 'transcript_id'])
    changed = q[q.transcript_id.isin(author_ids ^ new_ids)].copy()
    changed['author_background'] = changed.transcript_id.isin(author_ids)
    changed['reproduction_min_abundance'] = changed[columns].min(axis=1)
    changed['reproduction_WT_over_KO'] = changed[columns[:2]].mean(axis=1) / changed[columns[2:]].mean(axis=1)
    indices = pd.Index(author['ids']).get_indexer(changed.transcript_id)
    assert (indices >= 0).all()
    changed['author_min_abundance'] = a[indices].min(axis=1)
    changed['author_WT_over_KO'] = a[indices, :2].mean(axis=1) / a[indices, 2:].mean(axis=1)
    changed.to_csv(out / 'background-set-differences.tsv', sep='\t', index=False)
    comparisons = pd.read_csv(out / 'candidate-comparison.tsv', sep='\t')
    old_only = comparisons[comparisons.category == 'author_only']
    new_only = comparisons[comparisons.category == 'reproduction_only']
    # Diagnostic only: use the unchanged author counts but the background IDs selected by the new data.
    # This isolates membership effects; it is never substituted for the independent primary branch.
    diagnostic_bg = np.isin(author['ids'], list(new_ids))
    factors, diagnostic_call = select(a, diagnostic_bg)
    diagnostic_ids = set(author['ids'][diagnostic_call])
    lost = author_candidates - diagnostic_ids
    summary = {
        'author_only_background': sorted(author_ids - new_ids),
        'reproduction_only_background': sorted(new_ids - author_ids),
        'author_only_candidate_log2FC_range': [float(old_only.author_log2FC.min()), float(old_only.author_log2FC.max())],
        'reproduction_log2FC_range_for_author_only': [float(old_only.log2FC.min()), float(old_only.log2FC.max())],
        'reproduction_only_candidates': new_only[['transcript_id', 'transcript_name', 'author_log2FC', 'log2FC', 'author_min_corrected_WT', 'reproduction_min_corrected_WT']].to_dict('records'),
        'diagnostic_author_counts_with_reproduction_background': {
            'purpose': 'background membership sensitivity only; unchanged author counts; not independent FASTQ reproduction',
            'background_factors': factors.tolist(),
            'candidates': len(diagnostic_ids),
            'lost_author_candidates': len(lost),
            'added_candidates': len(diagnostic_ids - author_candidates),
            'shared_lost_with_primary_author_only': len(lost & set(old_only.transcript_id)),
        },
    }
    (out / 'discrepancy-summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
