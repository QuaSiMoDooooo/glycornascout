"""Read site statistics for completed jobs created before significance testing."""
from __future__ import annotations

import gzip
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import yaml

from workflow.site_statistics import significance_by_site, site_key


LOCUS = re.compile(r'^(.+):(\d+)-\d+\(([+-])\)$')


def _pooled(samples, signals, group, condition, *, generic):
    chosen = [sample for sample in samples if sample['group_id'] == group and
              ((sample['condition'] != 'enriched') if condition == 'input' and generic
               else sample['condition'] == condition)]
    if not chosen:
        return {'+': Counter(), '-': Counter()}
    runs = [[sample['run_id']] for sample in chosen]
    if not generic:
        by_replicate = defaultdict(list)
        for sample in chosen:
            by_replicate[sample['replicate_id']].append(sample['run_id'])
        runs = list(by_replicate.values())
    merged = {'+': Counter(), '-': Counter()}
    for strand in ('+', '-'):
        per_unit = []
        for unit in runs:
            counts = Counter()
            for run in unit:
                counts.update({key: int(value) for key, value in signals[run][strand].items()})
            per_unit.append(counts)
        shared = set(per_unit[0])
        for counts in per_unit[1:]:
            shared.intersection_update(counts)
        merged[strand] = Counter({key: sum(counts[key] for counts in per_unit) for key in shared})
    return merged


@lru_cache(maxsize=4)
def _legacy_statistics(job_directory, group):
    directory = Path(job_directory)
    config = yaml.safe_load((directory / 'config.yaml').read_text(encoding='utf-8'))
    design = config['design']
    samples = [sample for sample in design['samples'] if sample['group_id'] == group]
    if not samples:
        raise ValueError(f'Unknown analysis group: {group}')
    stage = config.get('references', {}).get('stages', [])
    last_stage = stage[-1]['name'] if stage else 'genome'
    section = 'rtstops' if config['signal']['mask'] == 'masked' else 'rtstops_unmasked'
    mapq = str(config['signal']['mapq'])
    signals = {}
    for sample in samples:
        path = directory / 'analysis/mapping' / sample['run_id'] / f'{last_stage}.signal.json.gz'
        with gzip.open(path, 'rt', encoding='utf-8') as stream:
            signals[sample['run_id']] = json.load(stream)['signal'][section][mapq]
    generic = design.get('reference_source') in {'catalog', 'custom'}
    enriched = _pooled(samples, signals, group, 'enriched', generic=generic)
    control = _pooled(samples, signals, group, 'input', generic=generic)
    if not generic and not any(sample['condition'] == 'input' for sample in samples):
        control = _pooled(samples, signals, group, 'control', generic=False)
    return significance_by_site(control, enriched)


def complete_legacy_evidence(job_directory, rows):
    """Overlay statistics on aggregate evidence without changing archived files."""
    note = ''
    for row in rows:
        if row.get('sample_id') or row.get('condition') != 'enriched_vs_input':
            continue
        locus = LOCUS.fullmatch(row.get('site', ''))
        if locus is None:
            continue
        try:
            statistics = _legacy_statistics(str(job_directory), row['group_id'])
        except (OSError, KeyError, TypeError, ValueError, yaml.YAMLError):
            note = 'Site statistics are unavailable because saved mapping signals or the analysis configuration are missing.'
            continue
        value = statistics.get((locus[3], site_key(locus[1], locus[2])))
        if value is not None:
            row['p_value'], row['fdr'] = value
        elif not statistics:
            note = 'Site statistics require nonzero enriched and input/control RT-stop depth on the same strand.'
    return note
