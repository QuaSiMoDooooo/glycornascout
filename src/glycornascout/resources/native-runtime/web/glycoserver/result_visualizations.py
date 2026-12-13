"""Project saved candidate membership and quantification into Results views."""
from collections import Counter
from decimal import Decimal
from itertools import chain

from .result_distributions import _slices
from .result_groups import UNKNOWN_GROUP, condition_groups, public_samples


def candidate_membership(rows, groups):
    """Use exactly the candidate identities and memberships rendered by the table."""
    return {
        row['rna_id']: tuple(group for group in groups if row['site_counts'].get(group, 0) > 0)
        for row in rows
    }


def intersection_summary(rows, design, *, group_evidence):
    groups = [row['name'] for row in condition_groups(design)]
    membership = candidate_membership(rows, groups)
    unknown = sum(not value for value in membership.values())
    observed = set(chain.from_iterable(membership.values()))
    if unknown or not group_evidence:
        groups = [group for group in groups if group in observed]
    counts = Counter(value for value in membership.values() if value)
    totals = Counter(chain.from_iterable(membership.values()))
    if len(groups) == 2:
        patterns = [(groups[0],), tuple(groups), (groups[1],)]
    elif len(groups) > 2:
        patterns = sorted(counts, key=lambda value: (-counts[value], tuple(groups.index(g) for g in value)))
    else:
        patterns = []
    keys = {group: str(index) for index, group in enumerate(groups)}
    return {
        'groups': [{'name': group, 'count': totals[group]} for group in groups],
        'declared_group_count': len(condition_groups(design)),
        'unassigned': unknown,
        'intersections': [
            {'key': '.'.join(keys[group] for group in pattern), 'groups': list(pattern), 'count': counts[pattern]}
            for pattern in patterns
        ],
    }


def scoped_distribution(payload, design, rows, fragments, *, scope, key, group_evidence):
    """Summarize the selected group or library in native count units."""
    samples = public_samples(design)
    scopes = [{'scope': 'all', 'label': 'All Samples', 'key': ''}]
    groups = [row['name'] for row in condition_groups(design)]
    membership = candidate_membership(rows, groups)
    observed = set(chain.from_iterable(membership.values()))
    quantified_ids = {row['sample_id'] for row in (payload or {}).get('samples', [])}
    complete_groups = {group for group in groups if
                       {sample['sample_id'] for sample in samples
                        if (sample.get('group_id') or UNKNOWN_GROUP) == group} <= quantified_ids}
    known_groups = observed | (complete_groups if group_evidence and all(membership.values()) else set())
    scopes.extend({'scope': 'group', 'key': group, 'label': group} for group in groups)
    by_sample = {sample['sample_id']: sample for sample in samples}
    scopes.extend(
        {'scope': 'sample', 'key': sample['sample_id'],
         'label': ' · '.join(str(value) for value in
                             (sample['sample_id'], sample.get('group_id'), sample.get('condition')) if value)}
        for sample in samples
    )
    if not any(choice['scope'] == scope and choice['key'] == key for choice in scopes):
        raise ValueError('Select a sample or group from this result.')

    quant = payload or {}
    group = (key if scope == 'group' else by_sample[key].get('group_id') or UNKNOWN_GROUP
             if scope == 'sample' else None)
    sample_ids = {sample['sample_id'] for sample in samples
                  if group is None or (sample.get('group_id') or UNKNOWN_GROUP) == group}
    if scope == 'sample':
        sample_ids = {key}
    records = [sample for sample in quant.get('samples', []) if sample['sample_id'] in sample_ids]
    support = quant.get('sample_support', {}).get(key) if scope == 'sample' else None
    selected = rows if group is None else [row for row in rows if group in membership[row['rna_id']]]
    if scope == 'sample':
        positive = set(support or ())
        if fragments:
            positive = {identity for identity, members in fragments.items()
                        if any((member.get('fragment_sequence') or '').upper().replace('U', 'T') in positive
                               or (member.get('fragment_sequence') or '').upper().replace('T', 'U') in positive
                               for member in members)}
        selected = [row for row in selected if row['rna_id'] in positive]
    categories = Counter(row['rna_type'] for row in selected)
    counted = Counter()
    for sample in records:
        counted.update({row['name']: Decimal(str(row['value'])) for row in sample['categories']})
    covered = bool(sample_ids) and {record['sample_id'] for record in records} == sample_ids
    candidate_status = ('available' if group is None or group in known_groups
                        else 'unavailable')
    if scope == 'sample' and support is None:
        candidate_status = 'unavailable'
    if scope == 'all' and payload is None:
        covered = False
    return {
        'scope': scope, 'key': key, 'scopes': scopes, 'candidate_status': candidate_status,
        'candidate_total': len(selected) if candidate_status == 'available' else None,
        'final_rna_categories': _slices({name: Decimal(value) for name, value in categories.items()}),
        'aligned_read_categories': _slices(counted) if covered else [],
        'selected_total': float(sum(Decimal(str(sample['selected_total'])) for sample in records)) if covered else None,
        'aligned_read_status': ('available' if counted else 'empty') if covered else 'unavailable',
        'aligned_read_unit': quant.get('aligned_read_unit', ''),
        'aligned_read_title': quant.get('aligned_read_title', 'Candidate support by RNA category'),
        'aligned_read_help': quant.get('aligned_read_help', ''),
        'aligned_read_message': '' if covered else 'Saved quantification is unavailable for this selection.',
    }
