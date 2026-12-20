"""Apply saved runtime comparison outcomes to the static experimental design.

Purpose: Keep unavailable enrichment comparisons visible across result surfaces.
Created: 2026-12-18
Creator: Quasimodo
Last modified: 2026-12-18
"""
from __future__ import annotations

import json
from pathlib import Path


FILENAME = 'comparison-status.json'
STATES = {'statistical', 'unavailable'}


def path(directory):
    return Path(directory) / 'analysis/result' / FILENAME


def _entries(payload):
    if isinstance(payload, list):
        rows = payload
    elif isinstance(payload, dict):
        rows = payload.get('comparisons')
        if rows is None:
            rows = payload.get('statuses', [])
    else:
        return []
    return [dict(row) for row in rows if isinstance(row, dict)]


def load(directory):
    """Read only complete runtime receipts; absent files describe older jobs."""
    source = path(directory)
    if not source.is_file():
        return []
    try:
        payload = json.loads(source.read_text(encoding='utf-8'))
    except (OSError, ValueError, TypeError):
        return []
    rows = []
    for row in _entries(payload):
        status = str(row.get('status') or '').strip().casefold()
        if status not in STATES:
            continue
        row['status'] = status
        rows.append(row)
    return rows


def _plan_match(entry, status):
    comparison_id = entry.get('comparison_id')
    status_id = status.get('comparison_id')
    if comparison_id and status_id:
        return comparison_id == status_id
    group = entry.get('group') or entry.get('group_id')
    if group != (status.get('group') or status.get('group_id')):
        return False
    baseline = status.get('baseline_condition')
    test = status.get('test_condition')
    if baseline is not None or test is not None:
        expected = f'{test or entry.get("test_condition", "")} vs {baseline or entry.get("baseline_condition", "")}'
        return str(entry.get('name') or '').casefold() == expected.casefold()
    return True


def apply(plan, statuses):
    """Overlay runtime status without discarding the design-stage description."""
    result = []
    matched = set()
    for entry in plan:
        merged = dict(entry)
        original_status = entry.get('design_status', entry.get('status'))
        selected = next((row for row in statuses if _plan_match(entry, row)), None)
        if selected is not None:
            matched.add(id(selected))
            merged.update(
                design_status=original_status,
                runtime_status=selected['status'],
                status=selected['status'],
            )
            if selected.get('reason'):
                merged['reason'] = selected['reason']
            for key in ('comparison_id', 'baseline_condition', 'test_condition',
                        'baseline_library_total', 'test_library_total'):
                if key in selected:
                    merged[key] = selected[key]
        result.append(merged)
    for status in statuses:
        if id(status) in matched:
            continue
        group = status.get('group_id') or status.get('group') or ''
        baseline = status.get('baseline_condition') or 'input'
        test = status.get('test_condition') or 'enriched'
        result.append(dict(
            group=group,
            scope='within_group',
            name=f'{test} vs {baseline}',
            method='Pooled exact Fisher and independent BH',
            status=status['status'],
            design_status='statistical',
            runtime_status=status['status'],
            reason=status.get('reason') or '',
            comparison_id=status.get('comparison_id') or '',
            baseline_condition=baseline,
            test_condition=test,
            baseline_library_total=status.get('baseline_library_total'),
            test_library_total=status.get('test_library_total'),
            condition_counts={},
            sample_ids={},
        ))
    return result


def merge(plan, directory):
    return apply(plan, load(directory))


def row_status(row, native=None):
    """Resolve one evidence row's runtime state for JSON and TSV downloads."""
    native = native if isinstance(native, dict) else {}
    state = (row.get('comparison_status') or native.get('comparison_status') or
             ('unavailable' if row.get('fold_change_status') == 'not_comparable' else ''))
    reason = row.get('comparison_reason') or native.get('comparison_reason') or ''
    return str(state or '').strip().casefold(), str(reason or '')
