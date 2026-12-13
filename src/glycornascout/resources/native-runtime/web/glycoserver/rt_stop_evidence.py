# Purpose: Resolve submitted libraries and saved RT-stop counts for a result site
# Created: 2026-12-06
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Read observed library counts separately from replicate-filtered totals."""
from collections import Counter
import csv
from functools import lru_cache
import logging
from pathlib import Path

from .public_results import public_evidence_fields
from .result_index import _signature
from .cell21_statistics import STATISTICS_NOTE, evidence_statistics, source_feature


@lru_cache(maxsize=256)
def _cell21_source(signature, group, site_id):
    with Path(signature[0]).open(encoding='utf-8', newline='') as stream:
        rows = csv.DictReader(stream, delimiter='\t')
        matches = [row for row in rows if row['site_id'] == site_id and row['cohort'] == group]
    if len(matches) != 1:
        raise ValueError('The candidate does not resolve to one RT-stop source site')
    site = matches[0]
    return source_feature(site)


@lru_cache(maxsize=512)
def _feature_count(signature, feature):
    with Path(signature[0]).open(encoding='utf-8', newline='') as stream:
        rows = csv.DictReader(stream, delimiter='\t')
        if not {'feature_id', 'count'} <= set(rows.fieldnames or ()):
            raise ValueError('Invalid native RT-stop count table columns')
        matches = [int(row['count']) for row in rows if row['feature_id'] == feature]
    if len(matches) > 1 or (matches and matches[0] < 0):
        raise ValueError('Invalid RT-stop count at the selected source site')
    return matches[0] if matches else 0


def _cell21_observations(directory, design, candidate, summary):
    """Resolve counts by native branch, strand and reference before projection."""
    directory = Path(directory).resolve()
    native = directory/'analysis/native'
    group = summary['group_id']
    site_table = native/'cohort'/design['species']/'enriched-source-sites.tsv'
    feature = _cell21_source(_signature(site_table), group, candidate['source_site_id'])
    replicates = Counter()
    observations = []
    for sample in design['samples']:
        if sample['group_id'] != group:
            continue
        name = sample['sample_id']
        condition = sample['condition']
        condition_key = condition.casefold()
        replicates[condition_key] += 1
        counts = native/'samples'/name/'counts.tsv'
        if not counts.resolve().is_relative_to(directory):
            raise ValueError('Native RT-stop count table leaves the saved task')
        try:
            count = _feature_count(_signature(counts), feature)
        except (OSError, ValueError, KeyError, csv.Error):
            count = None
        observations.append(dict(sample_id=name, run_id=sample.get('run_id') or name,
                                 condition=condition, replicate_id=str(replicates[condition_key]),
                                 count=count, rpm=None))
    for condition, field in (('input', 'reads_input'), ('enriched', 'reads_enriched')):
        values = [row['count'] for row in observations if row['condition'].casefold() == condition]
        if values and None not in values and summary.get(field) not in ('', None):
            retained = sum(values) if all(values) else 0
            if retained != int(summary[field]):
                raise ValueError('Saved library counts disagree with the replicate-filtered site total')
    return observations


def site_evidence(directory, design, candidate, summary, rows):
    """Project a single group and site, including legacy saved library records."""
    group = summary['group_id']
    totals = [
        dict(condition=label, count=summary.get('reads_'+key), rpm=summary.get('rpm_'+key))
        for key, label in (('input', 'Input'), ('enriched', 'Enriched'))
        if any(summary.get(prefix+key) not in ('', None) for prefix in ('reads_', 'rpm_'))
    ]
    observations = [
        {key: row.get(key) for key in ('sample_id', 'run_id', 'replicate_id', 'condition', 'count', 'rpm')}
        for row in rows if row.get('sample_id') and row.get('group_id') == group
    ]
    cell21 = design.get('pipeline_id') == 'cell21'
    if cell21 and not observations:
        try:
            observations = _cell21_observations(directory, design, candidate, summary)
        except (OSError, ValueError, KeyError, csv.Error) as error:
            logging.getLogger(__name__).warning('Saved RT-stop library evidence unavailable: %s', error)
    if cell21:
        totals_by_condition = {
            key: summary.get('reads_' + key)
            for key in ('input', 'enriched')
        }
        condition_values = {}
        for row in observations:
            condition = str(row.get('condition') or '').casefold()
            condition_values.setdefault(condition, []).append(row.get('count'))
        eligible = {}
        for condition, values in condition_values.items():
            total = totals_by_condition.get(condition)
            if total in ('', None):
                eligible[condition] = None
            elif int(total) == 0:
                eligible[condition] = False
            elif values and None not in values and all(int(value) > 0 for value in values):
                eligible[condition] = True
            else:
                eligible[condition] = None
        for row in observations:
            row['observed_count'] = row.get('count')
            included = eligible.get(str(row.get('condition') or '').casefold())
            row['included_in_total'] = included
            if included is False:
                row['count'] = 0 if row.get('count') not in ('', None) else None
                row['rpm'] = None
            elif included is None:
                row['count'] = None
                row['rpm'] = None
    else:
        for row in observations:
            row.setdefault('included_in_total', True)
    measured = sum(row['count'] not in ('', None) for row in observations)
    status = 'unavailable' if not measured else 'partial' if measured < len(observations) else 'available'
    effect = public_evidence_fields(summary)
    return dict(group_id=group, log2fc=effect.get('log2fc'),
                fold_change_status=effect.get('fold_change_status'), condition_totals=totals,
                sample_status=status, library_contributions=observations,
                replicate_filtered=cell21, statistics=evidence_statistics(design, summary),
                statistics_note=STATISTICS_NOTE if cell21 else '')
