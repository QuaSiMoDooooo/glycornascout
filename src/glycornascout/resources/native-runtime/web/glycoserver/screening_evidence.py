"""Present saved RNA candidate evidence in the units of each native workflow."""
from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from decimal import Decimal

from .comparison_status import merge as merge_comparison_status, row_status
from .effect_size import reported_effect, screening_effect
from .literature import PARAMETERS
from .result_distributions import METRICS
from .result_groups import JOINT_SCOPE, UNKNOWN_GROUP, comparison_plan, public_samples


THRESHOLD_WORKFLOWS = {'amour': ('tpm', 'TPM'), 'spcgrna': ('minimum_count', 'Count'),
                       'tnorna': ('minimum_count', 'Count')}
COUNT_LABELS = {'weighted_reads': 'Weighted reads', 'estimated_reads': 'Estimated reads',
                'estimated_fragments': 'Estimated fragments', 'assigned_counts': 'Assigned counts'}


def _number(value):
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def _first(*values):
    return next((item for value in values if (item := _number(value)) is not None), None)


def _probability(*values):
    for value in values:
        parsed = _number(value)
        if parsed is None or not 0 <= parsed <= 1:
            continue
        if parsed == 0 and isinstance(value, str) and Decimal(value) > 0:
            return value
        return parsed
    return None


def _native(row):
    try:
        result = json.loads(row.get('native_result') or '{}')
    except (TypeError, ValueError):
        return {}
    return result if isinstance(result, dict) else {}


def _quant_row(path, feature, key):
    if not feature or not path.is_file():
        return {}
    with path.open(encoding='utf-8', newline='') as stream:
        return next((row for row in csv.DictReader(stream, delimiter='\t')
                     if row.get(key) == feature), {})


def _sample_records(samples, values):
    return [dict(sample=sample['sample_id'], condition=sample.get('condition') or '',
                 value=_number(values.get(sample['sample_id']))) for sample in samples]


def _count_records(native, design, candidate, samples):
    pid = design['pipeline_id']
    identity = candidate.get('rna_id') or candidate.get('candidate_id')
    feature = candidate.get('sequence') if pid == 'cell24' else identity
    cohort = native/'cohort'
    matrix = {'ev': f"{design.get('species')}.gene-counts.tsv",
              'vegf': f"{design.get('species')}.counts.tsv",
              'cell24': 'small-rna.counts.tsv'}.get(pid)
    values = {}
    if matrix:
        names = {sample['sample_id'] for sample in samples}
        for path in (cohort/matrix, *cohort.glob(f'groups/*/{matrix}')):
            row = _quant_row(path, feature, 'feature_id')
            for name in names.intersection(row):
                values.setdefault(name, row[name])
            if names <= values.keys():
                break
    if pid != 'ev':
        for sample in samples:
            name = sample['sample_id']
            if name not in values:
                values[name] = _quant_row(native/'samples'/name/'counts.tsv',
                                          feature, 'feature_id').get('count')
    return _sample_records(samples, values)


def _cell24_counts(native, candidates, samples):
    """Read each saved matrix once, retaining only the requested exact sequences."""
    wanted = {row['sequence'] for row in candidates}
    matrix = 'small-rna.counts.tsv'
    cohort = native / 'cohort'
    values = defaultdict(dict)
    names = {sample['sample_id'] for sample in samples}
    for path in (cohort / matrix, *sorted(cohort.glob(f'groups/*/{matrix}'))):
        if not path.is_file():
            continue
        with path.open(encoding='utf-8', newline='') as stream:
            rows = csv.DictReader(stream, delimiter='\t')
            columns = names.intersection(rows.fieldnames or ())
            if columns:
                for row in rows:
                    if row.get('feature_id') in wanted:
                        target = values[row['feature_id']]
                        for key in columns:
                            target.setdefault(key, row[key])
    for name in names:
        missing = {feature for feature in wanted if name not in values[feature]}
        path = native / 'samples' / name / 'counts.tsv'
        if missing and path.is_file():
            with path.open(encoding='utf-8', newline='') as stream:
                for row in csv.DictReader(stream, delimiter='\t'):
                    if row.get('feature_id') in missing:
                        values[row['feature_id']][name] = row.get('count')
    return values


def _tpm_values(native, feature, samples):
    # New group runs link their cohort tables beneath cohort/groups. Frozen
    # examples and single-group runs can publish directly beneath cohort.
    cohort = native/'cohort'
    paths = (*cohort.glob('*.transcript-tpm.tsv'), *cohort.glob('groups/*/*.transcript-tpm.tsv'))
    wanted = {sample['sample_id'] for sample in samples}
    values = {}
    for path in paths:
        with path.open(encoding='utf-8', newline='') as stream:
            table = csv.DictReader(stream, delimiter='\t')
            columns = wanted.intersection(table.fieldnames or ())
            if not columns:
                continue
            for row in table:
                if row.get('transcript_id') == feature:
                    values.update({column: row[column] for column in columns})
                    break
    return values


def _threshold(native, design, candidate, evidence, samples):
    pid = design['pipeline_id']
    param, measure = THRESHOLD_WORKFLOWS[pid]
    threshold = (design.get('analysis_parameters') or {}).get(param, PARAMETERS[pid][param]['default'])
    identity = candidate.get('rna_id') or candidate.get('candidate_id')
    if pid == 'amour':
        values = _tpm_values(native, identity, samples)
    else:
        values = {key: value for row in evidence for key, value in _native(row).items()}
        for row in evidence:
            if row.get('sample_id') and row.get('count') not in ('', None):
                values.setdefault(row['sample_id'], row['count'])
        missing = [sample for sample in samples if sample['sample_id'] not in values
                   and sample.get('run_id') not in values]
        values.update({row['sample']: row['value'] for row in _count_records(native, design, candidate, missing)})
    grouped = defaultdict(list)
    supported = {row['group_id'] for row in evidence if row.get('group_id')}
    for sample in samples:
        value = _first(values.get(sample['sample_id']), values.get(sample.get('run_id')))
        grouped[sample.get('group_id') or UNKNOWN_GROUP].append(
            dict(sample=sample['sample_id'], condition=sample.get('condition') or '', value=value))
    return [dict(group=group, measurements=records, threshold=threshold, measure=measure,
                 is_candidate=group in supported)
            for group, records in grouped.items()]


def _metric_rows(pid, row, native):
    if pid in {'rpal', 'vegf'}:
        capture = 'IP' if pid == 'rpal' else 'vegf'
        control, baseline = ('Control', 'Input') if pid == 'rpal' else ('control', 'input')
        for condition, suffix in ((capture, 'pI'), (control, 'cI')):
            yield (condition, baseline, '', reported_effect(native.get(f'log2FoldChange_{suffix}')),
                   _probability(native.get(f'pvalue_{suffix}')), _probability(native.get(f'padj_{suffix}')))
        suffix = 'delta' if pid == 'rpal' else 'centered'
        yield (capture, control, 'Adjusted contrast difference', reported_effect(native.get('delta_log2FC')),
               _probability(native.get(f'pval_{suffix}')), _probability(native.get(f'padj_{suffix}')))
        return
    effect = screening_effect(row, native)
    yield (None, None, '', effect, _probability(row.get('p_value'), native.get('pvalue'), native.get('PValue')),
           _probability(row.get('fdr'), native.get('FDR'), native.get('padj')))


def _cell24_plan(plans, native):
    # Both legacy sample names and newly saved sample membership identify the capture.
    capture = set(str(native.get('capture_samples') or native.get('comparison') or '').split(';')) - {''}
    matches = [members for _, members in plans if any(capture.intersection(ids)
               for condition, ids in members.items() if condition != 'Input')]
    if len(matches) == 1:
        return matches[0]
    return plans[0][1] if len(plans) == 1 else {}


def _comparative(native, design, candidates, evidence, samples, fragments):
    pid = design['pipeline_id']
    plans = defaultdict(list)
    runtime_plan = []
    try:
        runtime_plan = merge_comparison_status(comparison_plan(design), native.parent.parent)
        for plan in runtime_plan:
            if plan['name'] != 'RT-stop sites':
                plans[plan['group']].append((plan['name'], plan['sample_ids']))
    except (KeyError, TypeError, ValueError):
        pass  # A historical task may lack the fields needed to reconstruct its plan.
    by_id = {row['candidate_id']: row for row in candidates}
    fragment_counts = _cell24_counts(native, candidates, samples) if fragments is not None else None
    counts_cache = {}
    result = []
    for row in evidence:
        group = row.get('group_id') or ''
        scope = row.get('scope') or ''
        source = _native(row)
        candidate = by_id.get(row.get('candidate_id'))
        if candidate is None:
            state, reason = row_status(row, source)
            if state != 'unavailable':
                continue
            group = row.get('group_id') or ''
            baseline = row.get('baseline_condition') or 'input'
            test = row.get('test_condition') or 'enriched'
            result.append(dict(
                group=group,
                scope=row.get('scope') or 'within_group',
                comparison=row.get('comparison') or f'{test} vs {baseline}',
                case=test,
                baseline=baseline,
                log2fc=None,
                fold_change_status='not_comparable',
                p_value=None,
                fdr=None,
                counts=[],
                comparison_status='unavailable',
                reason=reason,
                baseline_library_total=row.get('baseline_library_total'),
                test_library_total=row.get('test_library_total'),
            ))
            continue
        group_samples = [sample for sample in samples if (sample.get('group_id') or UNKNOWN_GROUP) == group]
        if scope == JOINT_SCOPE and pid == 'scoops':
            group_samples = [sample for sample in samples if sample.get('condition') == 'SCOOPS']
        key = (candidate['candidate_id'], group, scope)
        if key not in counts_cache:
            counts_cache[key] = (_count_records(native, design, candidate, group_samples)
                                 if fragment_counts is None else
                                 _sample_records(group_samples, fragment_counts[candidate['sequence']]))
        count_rows = counts_cache[key]
        group_plans = plans[group]
        for case, baseline, label, (effect, effect_state), p_value, fdr in _metric_rows(pid, row, source):
            name = ''
            if pid == 'cell24':
                members = _cell24_plan(group_plans, source)
                case = next((condition for condition in members if condition != 'Input'), None)
                baseline = 'Input' if case else None
            elif case is not None:
                name = f'{case} vs {baseline}'
                members = next((members for plan, members in group_plans if plan == name), {})
                if pid == 'rpal' or label:
                    members = {condition: ids for _, plan_members in group_plans
                               for condition, ids in plan_members.items()}
                    if not label:
                        members = {condition: ids for condition, ids in members.items()
                                   if condition in {case, baseline}}
            elif len(group_plans) == 1:
                name, members = group_plans[0]
                if len(members) == 2:
                    baseline, case = members
            else:
                members = {}
                name = row.get('comparison') if scope == JOINT_SCOPE else ''
            if label:
                name = label
            if members:
                selected = {identifier for ids in members.values() for identifier in ids}
                records = [item for item in count_rows if item['sample'] in selected]
            else:
                records = count_rows if len(group_plans) <= 1 and pid != 'rpal' else []
            if (pid == 'cell24' and effect_state == 'unavailable' and case and baseline
                    and str(source.get('fold', '')).lower() in {'inf', '+inf', 'infinity'}):
                sides = [[item['value'] for item in records if item['condition'] == condition]
                         for condition in (case, baseline)]
                if all(side and all(value is not None and value >= 0 for value in side) for side in sides):
                    observed, reference = (any(value > 0 for value in side) for side in sides)
                    if observed and not reference:
                        effect_state = 'unbounded_increase'
            item = dict(group=group, scope=scope, comparison=name, case=case, baseline=baseline,
                        log2fc=effect, fold_change_status=effect_state, p_value=p_value, fdr=fdr,
                        counts=records, comparison_status='statistical')
            if fragments is not None:
                item['fragment'] = fragments[candidate['rna_id']]
            result.append(item)
    observed = {(row.get('group'), row.get('comparison')) for row in result
                if row.get('comparison_status') == 'unavailable'}
    for status in runtime_plan:
        if status.get('status') != 'unavailable':
            continue
        group = status.get('group') or status.get('group_id') or ''
        baseline = status.get('baseline_condition') or 'input'
        test = status.get('test_condition') or 'enriched'
        name = f'{test} vs {baseline}'
        if (group, name) in observed:
            continue
        result.append(dict(
            group=group,
            scope=status.get('scope') or 'within_group',
            comparison=name,
            case=test,
            baseline=baseline,
            log2fc=None,
            fold_change_status='not_comparable',
            p_value=None,
            fdr=None,
            counts=[],
            comparison_status='unavailable',
            reason=status.get('reason') or '',
            baseline_library_total=status.get('baseline_library_total'),
            test_library_total=status.get('test_library_total'),
        ))
    return result


def screening_evidence(directory, design, candidates, evidence, *, fragments=None):
    """Bind saved statistics and sample quantification without changing candidate calls."""
    native = directory/'analysis/native'
    pid = design['pipeline_id']
    samples = [sample for sample in public_samples(design) if sample.get('sample_id')]
    groups = list(dict.fromkeys(sample.get('group_id') or UNKNOWN_GROUP for sample in samples))
    if pid in THRESHOLD_WORKFLOWS:
        return dict(kind='threshold', groups=groups,
                    thresholds=_threshold(native, design, candidates[0], evidence, samples))
    return dict(kind='comparison', groups=groups, count_unit=COUNT_LABELS.get(METRICS.get(pid, ('',))[0], 'Count'),
                comparisons=_comparative(native, design, candidates, evidence, samples, fragments))