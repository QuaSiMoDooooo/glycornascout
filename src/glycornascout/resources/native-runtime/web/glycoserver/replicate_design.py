# Purpose: Derive the comparison plan used by review and native execution
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-06
"""Define which biological libraries each comparison can use."""
from collections import defaultdict

from .sample_schema import SCOOPS_CONDITIONS, scoops_public_sample


def _selected(by_condition, conditions):
    return {condition: list(by_condition.get(condition, ())) for condition in conditions}


def _condition_counts(selected):
    return {condition: len(rows) for condition, rows in selected.items()}


def _sample_ids(selected):
    return {
        condition: [row['sample_id'] for row in rows]
        for condition, rows in selected.items()
    }


def _model_status(selected):
    residual = sum(map(len, selected.values())) - len(selected)
    if residual >= 2:
        return 'statistical', None
    return (
        'descriptive',
        'The included libraries do not provide residual degrees of freedom for this model.',
    )


def _matched(by_condition, conditions):
    indexed = {}
    for condition in conditions:
        labels = {}
        for row in by_condition.get(condition, ()):
            label = row.get('replicate_id')
            if not label or row.get('replicate_provided', True) is False:
                continue
            labels.setdefault(label, row)
        indexed[condition] = labels
    common = set.intersection(*(set(indexed[condition]) for condition in conditions))
    ordered = [
        label for label in indexed[conditions[0]]
        if label in common
    ]
    return {
        condition: [indexed[condition][label] for label in ordered]
        for condition in conditions
    }


def _paired_status(selected, conditions):
    matched_sets = len(selected[conditions[0]])
    if matched_sets >= 2:
        return 'statistical', None
    if matched_sets:
        return (
            'descriptive',
            'At least two complete matched library sets are required for the paired model.',
        )
    return (
        'descriptive',
        f'No complete matched {", ".join(conditions[:-1])} and {conditions[-1]} '
        'libraries are available.',
    )


def comparisons(design):
    pid = design['pipeline_id']
    groups = defaultdict(list)
    for row in design['samples']:
        sample = scoops_public_sample(row) if pid == 'scoops' else row
        groups[sample['group_id']].append(sample)
    result = []
    for group in sorted(groups):
        rows = groups[group]
        by_condition = defaultdict(list)
        for row in rows:
            by_condition[row['condition']].append(row)

        def add(name, method, status, conditions, *, selected=None, reason=None, filter_rule=None,
                scope='within_group'):
            selected = selected if selected is not None else _selected(by_condition, conditions)
            entry = {
                'group': group,
                'scope': scope,
                'name': name,
                'method': method,
                'status': status,
                'condition_counts': _condition_counts(selected),
                'sample_ids': _sample_ids(selected),
            }
            if reason:
                entry['reason'] = reason
            if filter_rule:
                entry['filter_rule'] = filter_rule
            result.append(entry)

        if pid == 'cell24':
            rate = (design.get('analysis_parameters') or {}).get('counts_per_library', 30)
            filter_rule = f'Total count > {len(rows) * rate:g} across {len(rows)} group libraries ({rate:g} per library).'
            for condition in ('WGA', 'Bio', 'BioPNG'):
                if condition not in by_condition:
                    continue
                conditions = ('Input', condition)
                selected = _selected(by_condition, conditions)
                if all(count == 1 for count in _condition_counts(selected).values()):
                    status, reason = 'read_level', None
                    method = 'Fisher exact test (read counts)'
                else:
                    status, reason = _model_status(selected)
                    method = 'edgeR quasi-likelihood'
                add(f'{condition} vs Input', method, status, conditions,
                    selected=selected, reason=reason, filter_rule=filter_rule)
        elif pid == 'cell21':
            from .cell21_statistics import EXACT_METHOD, METHOD, has_replication
            input_n, enriched_n = (len(by_condition[condition]) for condition in ('Input', 'Enriched'))
            replicated = has_replication(rows)
            add('Enriched vs Input', METHOD if replicated else EXACT_METHOD,
                'statistical' if replicated else 'read_level', ('Input', 'Enriched'),
                filter_rule=(f'RT-stop intersection uses all {input_n} Input and {enriched_n} Enriched '
                             'samples within their conditions. Each sample row is one replicate. '
                             'The site test uses counts before replicate filtering.'))
        elif pid == 'surface':
            control, case = ('A', 'B') if 'A' in by_condition else ('Control', 'Test')
            conditions = (control, case)
            selected = _selected(by_condition, conditions)
            status, reason = _model_status(selected)
            add(f'{case} vs {control}', 'DESeq2', status, conditions,
                selected=selected, reason=reason,
                filter_rule=f'DESeq2 uses {sum(len(values) for values in selected.values())} libraries in this group.')
        elif pid == 'merr':
            case = 'HRP_ER' if 'HRP_ER' in by_condition else 'label_enriched'
            control = next(key for key in by_condition if key != case)
            conditions = (control, case)
            selected = _selected(by_condition, conditions)
            status, reason = _model_status(selected)
            add(f'{case} vs {control}', 'DESeq2', status, conditions,
                selected=selected, reason=reason,
                filter_rule=f'DESeq2 uses {sum(len(values) for values in selected.values())} libraries in this group.')
        elif pid in {'ont', 'ev'}:
            control, case = ('negCtrl', 'IP') if pid == 'ont' else ('input', 'enriched')
            conditions = (control, case)
            selected = _selected(by_condition, conditions)
            status, reason = _model_status(selected)
            filter_rule = None
            if pid == 'ont':
                filter_rule = f'Diagnostic minimum total count: {0.75 * len(rows):g} ({len(rows)} libraries).'
            filter_rule = filter_rule or f'edgeR uses {sum(len(values) for values in selected.values())} libraries in this group.'
            add(f'{case} vs {control}', 'edgeR exact test', status, conditions,
                selected=selected, reason=reason, filter_rule=filter_rule)
        elif pid == 'vegf':
            for case in ('vegf', 'control'):
                conditions = ('input', case)
                selected = _selected(by_condition, conditions)
                status, reason = _model_status(selected)
                add(f'{case} vs input', 'DESeq2', status, conditions,
                    selected=selected, reason=reason)
        elif pid == 'rpal':
            rna_conditions = ('Input', 'IP', 'Control')
            rna_selected = _matched(by_condition, rna_conditions)
            status, reason = _paired_status(rna_selected, rna_conditions)
            rna_pairs = len(rna_selected['Input'])
            min_detected = (rna_pairs + 1) // 2
            filter_rule = (f'Detected in at least {min_detected} of {rna_pairs} matched libraries per Input and IP condition.'
                           if rna_pairs else None)
            add('RNA enrichment', 'Paired DESeq2', status, rna_conditions,
                selected=rna_selected, reason=reason, filter_rule=filter_rule)
            site_conditions = ('Input', 'IP')
            site_selected = _matched(by_condition, site_conditions)
            status, reason = _paired_status(site_selected, site_conditions)
            site_pairs = len(site_selected['Input'])
            filter_rule = (f'Total-variant coverage: {site_pairs} of {site_pairs} pairs. '
                           f'SGID coverage: {(site_pairs + 1) // 2} of {site_pairs} pairs.' if site_pairs else None)
            add('RT-stop sites', 'Paired limma', status, site_conditions,
                selected=site_selected, reason=reason, filter_rule=filter_rule)
        elif pid == 'scoops':
            add('SCOOPS vs Input', 'Normalized capture enrichment', 'threshold', SCOOPS_CONDITIONS,
                filter_rule=(f'Normalization uses all {len(design["samples"])} task libraries. '
                             'Candidate selection uses the Input and SCOOPS libraries from this group.'))
        else:
            for condition in by_condition:
                method = 'Abundance threshold' if pid == 'amour' else 'Detection threshold'
                add(condition, method, 'threshold', (condition,), scope='per_library')
    return result
