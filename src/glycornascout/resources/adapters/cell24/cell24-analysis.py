#!/usr/bin/env python3
# Purpose: Identify Cell24 glycoRNA sequence candidates and compare matched author S2 calls
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-12-10

import csv
import hashlib
import json
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd
try:
    from probability import fisher_right_log, log_bh, probability_output
    from effect_size import fold_at_least, ratio_columns
except ModuleNotFoundError:
    from glycoserver.probability import fisher_right_log, log_bh, probability_output
    from glycoserver.effect_size import fold_at_least, ratio_columns


TYPES = ['rRNA', 'tRNA', 'snoRNA', 'snRNA', 'miRNA', 'pre_miRNA', 'ncRNA',
         'precursor_RNA', 'sRNA', 'antisense_RNA', 'SRP_RNA', 'Genome']
TEST_FIELDS = ['species', 'sequence', 'cohort', 'comparison', 'input_sample',
               'purified_count', 'input_count', 'purified_mapped', 'input_mapped',
               'purified_RPM', 'input_RPM', 'fold', 'ratio_log2fc', 'fold_change_status', 'pvalue', 'FDR', 'enriched',
               'RNAname', 'RNAtype', 'stage']
TYPE_FIELDS = ['species', 'cohort', 'comparison', 'input_sample', 'RNAtype',
               'candidate_sequences', 'purified_candidate_reads', 'purified_candidate_RPM']
AUTHOR_TYPE_FIELDS = ['RNAtype', 'author_candidates', 'current_full_candidates',
                      'current_S2_candidates', 'current_S2_candidates_author_type',
                      'recovered_author_sequences', 'same_type_recovered',
                      'reclassified_recovered', 'missed_author_sequences',
                      'additional_within_S2_author_type', 'current_outside_S2',
                      'sequence_recall_pct', 'same_type_recall_pct']
AUTHOR_DETAIL_FIELDS = ['sequence', 'in_author_S2', 'author_candidate', 'current_candidate',
                        'author_RNAtype', 'current_RNAtype', 'author_original_flag', 'status']


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p, kind='stable')
    adjusted = np.empty(len(p))
    if len(p):
        adjusted[order] = np.minimum.accumulate(
            (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1].clip(0, 1)
    return adjusted


def statistics(matrix, totals, purified, control, fdr=.05, fold_min=4):
    """One right-tail Fisher/BH family per matched comparison, including zero/zero rows."""
    a = matrix[purified].to_numpy(dtype=np.int64)
    c = matrix[control].to_numpy(dtype=np.int64)
    nt, ni = int(totals[purified]), int(totals[control])
    if (a > nt).any() or (c > ni).any():
        raise ValueError('Cell24 feature count exceeds the all-mapped denominator')
    log_p = fisher_right_log(a, c, nt, ni)
    log_q = log_bh(log_p)
    rpm, inp = a / nt * 1e6, c / ni * 1e6
    ratio = ratio_columns(rpm, inp)
    return pd.DataFrame(dict(purified_count=a, input_count=c, purified_mapped=nt,
        input_mapped=ni, purified_RPM=rpm, input_RPM=inp, **ratio,
        pvalue=probability_output(log_p), FDR=probability_output(log_q),
        enriched=(log_q < np.log(fdr)) & fold_at_least(ratio, fold_min)), index=matrix.index)


def settings_for(runner):
    values = runner.c.get('adapter_parameters')
    if not isinstance(values, dict):
        raise ValueError('Cell24 task adapter parameters are missing')
    return {
        'counts_per_library': values.get('counts_per_library'),
        'FDR_strictly_less_than': values.get('fdr'),
        'RPM_fold_at_least': values.get('rpm_fold'),
        'seed_length': values.get('seed_length'),
        'seed_mismatches': values.get('seed_mismatches'),
    }


def prefilter(matrix, totals, species, counts_per_library=30):
    """Select strictly above the configured count per actual species library."""
    n = len(matrix.columns)
    cutoff = counts_per_library * n
    keep = matrix.sum(axis=1) > cutoff
    metadata = dict(species=species, counts_per_library=counts_per_library, libraries=list(matrix.columns),
                    library_count=n, total_count_gt=cutoff, minimum_integer_total=cutoff+1,
                    mapped_reads={s: int(totals[s]) for s in matrix.columns},
                    tested_sequences=int(keep.sum()))
    return matrix.loc[keep], metadata


def annotations(output, rows, sequences):
    """Collapse by exact sequence and retain the author's first representative."""
    import importlib.util
    path = Path(__file__).with_name('web_cell24_annotations.py')
    spec = importlib.util.spec_from_file_location('web_cell24_annotations', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    selected = module.representatives(output, [row['sample'] for row in rows], sequences)
    records = {seq: {key: row[key] for key in ('RNAname', 'RNAtype', 'stage')}
               for seq, row in selected.items()}
    return pd.DataFrame.from_dict(records, orient='index', columns=['RNAname', 'RNAtype', 'stage']).reindex(sequences)


def author_comparison(runner, candidates):
    default = settings_for(runner).get('author_benchmark')
    cfg = runner.c.get('cell24_author_benchmark', default)
    summary = dict(status='not_applicable', reason='No explicitly matched original mouse PMN design',
                   full_author_set_recall=None)
    by_type, details = [], []
    if cfg:
        expected = cfg['expected_runs']
        actual = {r['sample']: r.get('run') for r in runner.rows if r['species'] == 'mouse'}
        design = {r['sample']: (r['cohort'], r['condition']) for r in runner.rows if r['species'] == 'mouse'}
        matched = all(actual.get(s) == expected.get(s) for s in ['pMN_Input', 'pMN_WGA']) and \
            design.get('pMN_WGA') == ('pMN', 'WGA') and design.get('pMN_Input') == ('pMN', 'Input')
        if matched:
            import openpyxl
            path = Path(cfg['workbook'])
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if digest != cfg['sha256']:
                raise ValueError('Publisher S2 SHA256 differs from the configured benchmark')
            with closing(openpyxl.load_workbook(path, read_only=True, data_only=True)) as book:
                sheet = book['NNgr2_Mouse_nonmiR_isoform_Norm']
                data = list(sheet.values)
                if '> 200 RPM in any' not in str(data[1][0]) or data[13][7:11] != ('PMN_Input', 'PMN_WGA', 'FDR', 'Enriched'):
                    raise ValueError('Unexpected publisher S2 schema/selection text')
                author = {r[2]: dict(RNAtype=r[1], flag=r[10], input=r[7], rpm=r[8], fdr=r[9])
                          for r in data[14:] if r[0] is not None}
            if len(author) != 865:
                raise ValueError('Unexpected original S2 sequence universe')
            query = {r['sequence']: r for r in candidates if r['species'] == 'mouse' and r['comparison'] == 'pMN_WGA'}
            scope, current = set(author), set(query)
            reference = {s for s, r in author.items() if r['flag'] == 1}
            for typ in sorted(set(TYPES) | {r['RNAtype'] for r in author.values()} | {r['RNAtype'] for r in query.values()}):
                ref = {s for s in reference if author[s]['RNAtype'] == typ}
                native = {s for s in current if query[s]['RNAtype'] == typ}
                fixed = {s for s in current & scope if author[s]['RNAtype'] == typ}
                found = ref & current
                by_type.append(dict(RNAtype=typ, author_candidates=len(ref), current_full_candidates=len(native),
                    current_S2_candidates=len(native & scope), current_S2_candidates_author_type=len(fixed),
                    recovered_author_sequences=len(found), same_type_recovered=len(found & native),
                    reclassified_recovered=len(found - native), missed_author_sequences=len(ref - current),
                    additional_within_S2_author_type=len(fixed - reference), current_outside_S2=len(native - scope),
                    sequence_recall_pct=len(found) / len(ref) * 100 if ref else np.nan,
                    same_type_recall_pct=len(found & native) / len(ref) * 100 if ref else np.nan))
            for seq in sorted(reference | current):
                details.append(dict(sequence=seq, in_author_S2=seq in scope, author_candidate=seq in reference,
                    current_candidate=seq in current, author_RNAtype=author.get(seq, {}).get('RNAtype', ''),
                    current_RNAtype=query.get(seq, {}).get('RNAtype', ''), author_original_flag=author.get(seq, {}).get('flag', ''),
                    status='recovered' if seq in reference & current else 'missed' if seq in reference else
                           'additional_within_S2' if seq in scope else 'outside_S2'))
            summary = dict(status='compared_original_mouse_PMN', workbook=str(path), sha256=digest,
                supplied_mouse_libraries=len(actual), original_nine_library_design=actual == expected,
                policy=runner.cell24_policy,
                author_scope='865 sequences with >200 RPM in any sample; original PMN Enriched flags',
                author_candidates=len(reference), current_full_candidates=len(current),
                current_S2_candidates=len(current & scope), recovered=len(reference & current),
                same_type=sum(author[s]['RNAtype'] == query[s]['RNAtype'] for s in reference & current),
                missed=len(reference - current), additional_within_S2=len((current & scope) - reference),
                outside_S2=len(current - scope), full_author_set_recall=None,
                full_author_set_recall_reason='Full GEO RPM table has no full PMN FDR/call labels')
    runner.runtime.write_table(runner.dest / 'glycorna-author-by-type.tsv', by_type, AUTHOR_TYPE_FIELDS)
    runner.runtime.write_table(runner.dest / 'glycorna-author-details.tsv', details, AUTHOR_DETAIL_FIELDS)
    runner.runtime.save_json(runner.dest / 'glycorna-author-summary.json', summary)


def analyze(runner, runtime):
    runner.runtime = runtime
    configured = settings_for(runner)
    if 'prefilter' in configured or 'prefilter_total_counts_strictly_greater_than' in configured:
        raise ValueError('Replace old prefilter settings with counts_per_library: 30')
    policy = dict(counts_per_library=configured.get('counts_per_library', 30),
                  FDR_strictly_less_than=configured.get('FDR_strictly_less_than', .05),
                  RPM_fold_at_least=configured.get('RPM_fold_at_least', 4))
    coefficient = policy['counts_per_library']
    if isinstance(coefficient, bool) or not isinstance(coefficient, (int, float)) or not np.isfinite(coefficient) or coefficient < 0 or coefficient != int(coefficient):
        raise ValueError('Cell24 counts_per_library must be a nonnegative integer')
    for field in ['FDR_strictly_less_than', 'RPM_fold_at_least']:
        value = policy[field]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            raise ValueError('Invalid Cell24 policy field: ' + field)
    if not 0 < policy['FDR_strictly_less_than'] <= 1 or policy['RPM_fold_at_least'] < 1:
        raise ValueError('Invalid Cell24 candidate thresholds')
    runner.cell24_policy = policy
    if any(r['assay'] != 'cell24-small' for r in runner.rows):
        raise ValueError('Cell24 glycoRNA identification requires small-RNA capture and matched Input')
    if len({r['sample'] for r in runner.rows}) != len(runner.rows):
        raise ValueError('Duplicate Cell24 sample identifiers')
    tests, candidates, summaries, types, annotated = [], [], [], [], []
    species_list = list(dict.fromkeys(r['species'] for r in runner.rows))
    unions, families = [], []
    for species in species_list:
        rows = [r for r in runner.rows if r['species'] == species]
        name = 'small-rna' if len(species_list) == 1 else species + '.small-rna'
        matrix = runner.group_matrix(rows, name)
        values = matrix.to_numpy()
        if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
            raise ValueError('Cell24 requires nonnegative integer original read counts')
        totals = {r['sample']: json.loads((runner.out / 'samples' / r['sample'] / 'quantification.json').read_text())
                  ['qc']['mapped_weighted_reads'] for r in rows}
        if any(not np.isfinite(n) or n <= 0 or n != int(n) for n in totals.values()):
            raise ValueError('Cell24 all-mapped denominators must be positive integers')
        if any(not np.isclose(matrix[s].sum(), totals[s], rtol=0, atol=0) for s in totals):
            raise ValueError('Cell24 full sequence counts do not conserve all-mapped reads')
        matrix, family = prefilter(matrix, totals, species, policy['counts_per_library'])
        families.append(family)
        annotation = annotations(runner.out, rows, matrix.index)
        for seq, record in annotation.iterrows():
            annotated.append(dict(species=species, sequence=seq, **record.to_dict()))
        (matrix.divide(pd.Series(totals), axis=1) * 1e6).to_csv(runner.dest / (name + '-rpm.tsv'), sep='\t')
        species_union = set()
        for cohort in dict.fromkeys(r['cohort'] for r in rows):
            group = [r for r in rows if r['cohort'] == cohort]
            inputs = [r['sample'] for r in group if r['condition'] == 'Input']
            from web_replicates import cell24_result, capture_libraries
            for condition, captures in capture_libraries(group):
                sid = condition
                inp = ';'.join(inputs)
                result = cell24_result(runner, matrix, totals, captures, inputs, policy,
                                       statistics, bh).join(annotation)
                selected = result.loc[result.enriched]
                identity = dict(species=species, cohort=cohort, comparison=sid, input_sample=inp)
                records = [dict(**identity, sequence=seq, **r.to_dict()) for seq, r in result.iterrows()]
                tests.extend(records)
                candidates.extend(r for r in records if r['enriched'])
                species_union.update(selected.index)
                summaries.append(dict(**identity, tested_sequences=len(matrix), candidate_sequences=len(selected),
                    purified_mapped=sum(totals[s] for s in captures), input_mapped=sum(totals[s] for s in inputs),
                    purified_candidate_reads=int(selected.purified_count.sum()),
                    percent_purified_mapped_reads=float(selected.purified_RPM.sum() / 1e4)))
                for typ in sorted(set(TYPES) | set(annotation.RNAtype)):
                    subset = selected.loc[selected.RNAtype == typ]
                    types.append(dict(**identity, RNAtype=typ, candidate_sequences=len(subset),
                        purified_candidate_reads=int(subset.purified_count.sum()),
                        purified_candidate_RPM=float(subset.purified_RPM.sum())))
        unions.append(dict(species=species, tested_sequences=len(matrix),
                           union_candidate_sequences=len(species_union), union_scope='all matched capture comparisons in this species'))
    runtime.write_table(runner.dest / 'small-rna-tests.tsv', tests, TEST_FIELDS)
    runtime.write_table(runner.dest / 'small-rna-annotations.tsv', annotated, ['species', 'sequence', 'RNAname', 'RNAtype', 'stage'])
    runtime.write_table(runner.dest / 'glycorna-candidates.tsv', candidates, TEST_FIELDS)
    runtime.write_table(runner.dest / 'glycorna-by-type.tsv', types, TYPE_FIELDS)
    runtime.write_table(runner.dest / 'glycorna-comparisons.tsv', summaries,
        ['species', 'cohort', 'comparison', 'input_sample', 'tested_sequences', 'candidate_sequences',
         'purified_mapped', 'input_mapped', 'purified_candidate_reads', 'percent_purified_mapped_reads'])
    runtime.save_json(runner.dest / 'glycorna-identification.json', dict(
        primary_object='glycoRNA enrichment candidates', unit='exact sequence fragment/isoform per comparison',
        prefilter=f"sum raw counts > {policy['counts_per_library']} * independent library count within the submitted group",
        policy=policy, prefilter_families=families,
        test='One-versus-one: right-tail Fisher exact. Replicated: edgeR quasi-likelihood. BH within each comparison.',
        thresholds=dict(FDR_less_than=policy['FDR_strictly_less_than'], RPM_fold_at_least=policy['RPM_fold_at_least']),
        zero_input='Positive capture with zero Input has an unbounded increase and still requires FDR. Both zero is undefined.',
        annotation_policy='One representative per original sequence: sequence-derived query identity and fixed aligner seed; best score among native bounded reported hits, then whole-reference rank and interval; original sequence counts retained',
        union=unions, comparisons=summaries))
    author_comparison(runner, candidates)
