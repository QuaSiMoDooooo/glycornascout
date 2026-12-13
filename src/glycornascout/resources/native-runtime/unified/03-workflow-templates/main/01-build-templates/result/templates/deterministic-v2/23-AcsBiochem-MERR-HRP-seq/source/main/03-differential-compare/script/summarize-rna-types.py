#!/usr/bin/env python3
# Purpose: Summarize detected and enriched RNA classes with gene-level provenance
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'main/03-differential-compare/result'
FAMILIES = {
    'lnc RNA': 'lncRNA', 'lincRNA': 'lncRNA',
    'U RNA': 'U/snRNA', 'snRNA': 'U/snRNA', 'sn RNA': 'U/snRNA',
    'sno RNA': 'snoRNA', 'sca RNA': 'scaRNA', 'mi RNA': 'miRNA',
    'Mt tRNA': 'Mt_tRNA', 'vault RNA': 'vault_RNA',
}


def read(name):
    return pd.read_csv(OUT / name, sep='\t')


def write(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False)


def broad(label):
    if pd.isna(label):
        return 'unannotated'
    if 'pseudogene' in label.lower():
        return 'pseudogene'
    return 'mRNA' if label == 'protein_coding' else 'ncRNA (author rule)'


def compare_types(frame, key, author_mask, fresh_mask, species, scope):
    rows = []
    labels = set(frame.loc[author_mask | fresh_mask, key].unique())
    if key == 'RNA_class':
        labels.update(['mRNA', 'pseudogene', 'ncRNA (author rule)'])
    for label in sorted(labels):
        block = frame[key].eq(label)
        old = set(frame.loc[block & author_mask, 'GeneID'])
        new = set(frame.loc[block & fresh_mask, 'GeneID'])
        rows.append(dict(species=species, scope=scope, RNA_type=label,
                         original_n=len(old), fresh_n=len(new), delta=len(new)-len(old),
                         shared=len(old & new), original_only=len(old-new),
                         fresh_only=len(new-old),
                         original_pct=100*len(old)/author_mask.sum(),
                         fresh_pct=100*len(new)/fresh_mask.sum()))
    result = pd.DataFrame(rows)
    assert result.original_n.sum() == author_mask.sum()
    assert result.fresh_n.sum() == fresh_mask.sum()
    assert (result.shared + result.original_only).equals(result.original_n)
    assert (result.shared + result.fresh_only).equals(result.fresh_n)
    return result


def main():
    samples = pd.read_csv(ROOT / 'main/config/samples.tsv', sep='\t')
    raw, families, classes, detected, total = [], [], [], [], []
    checks = {}
    for species in ['human', 'rat']:
        frame = read(species + '.fresh.differential-comparison.tsv')
        assert frame.GeneID.is_unique and frame.GeneType.notna().all()
        frame['RNA_family'] = frame.GeneType.replace(FAMILIES)
        frame['RNA_class'] = frame.GeneType.map(broad)
        old = frame.author_enrich_small.eq(1)
        new = frame.log2FoldChange.gt(2) & frame.pvalue.lt(.05)
        old_nc = frame.author_ncrna_small.eq(1)
        new_nc = new & frame.RNA_class.eq('ncRNA (author rule)')
        frame['original_selected'] = old
        frame['fresh_selected'] = new
        frame['original_ncrna_selected'] = old_nc
        frame['fresh_ncrna_selected'] = new_nc
        frame['acceptance'] = 'not_selected'
        frame.loc[old & new, 'acceptance'] = 'shared'
        frame.loc[old & ~new, 'acceptance'] = 'original_only'
        frame.loc[new & ~old, 'acceptance'] = 'fresh_only'
        write(frame.loc[old | new], species + '.all-rna-candidate-comparison.tsv')
        raw.append(compare_types(frame, 'GeneType', old, new, species, 'all enriched'))
        families.append(compare_types(frame, 'RNA_family', old_nc, new_nc, species, 'ncRNA enriched'))
        classes.append(compare_types(frame, 'RNA_class', old, new, species, 'all enriched'))
        for mode in ['author', 'fresh']:
            counts = read(species + '.' + mode + '-counts.tsv').set_index('GeneID')
            annotation = frame.set_index('GeneID').reindex(counts.index)
            assert annotation.RNA_class.notna().all()
            for cohort, meta in samples[samples.species.eq('Homo sapiens' if species == 'human' else 'Rattus norvegicus')].groupby('cohort'):
                abundance = counts[meta.count_column.tolist()].sum(axis=1)
                for level in ['RNA_class', 'RNA_family', 'GeneType']:
                    data = annotation[[level]].copy()
                    data['detected_genes'] = abundance.gt(0).astype(int)
                    data['assigned_fragments'] = abundance
                    summary = data.groupby(level)[['detected_genes', 'assigned_fragments']].sum().reset_index().rename(columns={level: 'RNA_type'})
                    assert summary.assigned_fragments.sum() == abundance.sum()
                    assert summary.detected_genes.sum() == abundance.gt(0).sum()
                    summary.insert(0, 'level', level)
                    summary.insert(0, 'mode', mode)
                    summary.insert(0, 'cohort', cohort)
                    detected.append(summary)
        if species == 'human':
            for flag, direction in [('author_enrich_total', 'enriched'), ('author_deplete_total', 'depleted')]:
                for level in ['RNA_class', 'GeneType']:
                    t = frame.loc[frame[flag].eq(1)].groupby(level).size().rename('original_n').reset_index().rename(columns={level: 'RNA_type'})
                    t.insert(0, 'level', level)
                    t.insert(0, 'direction', direction)
                    total.append(t)
            overlap = frame.loc[old_nc & frame.author_ncrna_total.eq(1)].copy()
            assert len(overlap) == 22
            write(overlap, 'human.published-22-overlap-comparison.tsv')
        existing = read(species + '.ncrna-candidate-comparison.tsv')
        assert set(frame.loc[old_nc | new_nc, 'GeneID']) == set(existing.GeneID)
        checks[species] = dict(original_all=int(old.sum()), fresh_all=int(new.sum()),
                               original_nc=int(old_nc.sum()), fresh_nc=int(new_nc.sum()),
                               shared_nc=int((old_nc & new_nc).sum()))
    for frames, name in [(raw, 'rna-types-raw-comparison.tsv'),
                         (families, 'ncrna-family-comparison.tsv'),
                         (classes, 'rna-class-comparison.tsv'),
                         (detected, 'rna-detected-distribution.tsv'),
                         (total, 'published-total-type-distribution.tsv')]:
        write(pd.concat(frames, ignore_index=True), name)
    (OUT / 'rna-type-validation.json').write_text(json.dumps({
        'classification': 'SI GeneType; protein_coding=mRNA; pseudogene substring=pseudogene; remaining=author ncRNA rule',
        'family_aliases': FAMILIES, 'summary': checks,
        'type_totals_and_set_partitions_pass': True,
        'detected_gene_and_fragment_totals_pass': True,
        'existing_ncrna_union_identical': True,
    }, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
