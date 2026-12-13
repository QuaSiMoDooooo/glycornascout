# Purpose: Test RT-stop source-site enrichment using submitted sample rows
# Created: 2026-12-06
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Calculate Cell21 inference before genomic projection or candidate selection."""
from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
from contextlib import contextmanager
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from .probability import binomial_two_tail_log, log_bh, probability_output


CONDITIONS = ('Input', 'Enriched')
METHOD = 'edgeR quasi-likelihood'
EXACT_METHOD = 'Exact RT-stop rate test'
STAT_FIELDS = ('statistics_status', 'statistics_method', 'statistics_depth', 'model_log2fc',
               'p_value', 'fdr', 'tested_source_sites')
PROJECTED_EVIDENCE = 'evidence-with-site-statistics.tsv'
STATISTICS_NOTE = (
    'Site tests compare Enriched with Input within each group using observed RT-stop counts. '
    'Replicated designs use edgeR where the model can be fitted. The exact rate test compares read counts '
    'when a replicate-based model is unavailable. FDR is adjusted over all observed source sites in the group.'
)


def has_replication(samples):
    counts = Counter(sample['condition'] for sample in samples)
    return all(counts[condition] >= 2 for condition in CONDITIONS)


def evidence_path(directory, design):
    result = Path(directory) / 'analysis/result'
    projection = result / PROJECTED_EVIDENCE
    if design.get('pipeline_id') == 'cell21' and projection.is_file():
        return projection
    return result / 'evidence.tsv'


def evidence_statistics(design, row):
    """Return stored site statistics, including the state of historical results."""
    fields = {key: row.get(key, '') for key in STAT_FIELDS}
    if design.get('pipeline_id') == 'cell21' and not fields['statistics_status']:
        fields['statistics_status'] = 'not_calculated'
    return fields


def source_feature(site):
    return f"{site['branch']}|{site['strand']}|{site['reference_id']}:{site['reference_position']}"


def _sample_counts(path):
    frame = pd.read_csv(path, sep='\t', usecols=['feature_id', 'count'],
                        dtype={'feature_id': str, 'count': 'int64'}, keep_default_na=False)
    if (not frame['feature_id'].is_unique or (frame['count'] < 0).any()
            or not frame['feature_id'].str.fullmatch(r'(?:repeat|trna|genome)\|[+-]\|[^|\t]+:\d+').all()):
        raise ValueError(f'Invalid Cell21 source-site counts for {path.parent.name}')
    return frame.set_index('feature_id')['count']


def _sequencing_depth(quantification):
    """Read the number of sequence records entering the saved Cell21 cascade."""
    if not quantification.is_file():
        return None
    qc = json.loads(quantification.read_text(encoding='utf-8')).get('qc', {})
    for branch in ('DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome'):
        records = qc.get(branch, {}).get('input_reads')
        if type(records) is int and records >= 0:
            return records
    return None


def _exact_site_rates(counts, conditions, depth):
    """Two-sided conditional test with a doubled smaller binomial tail."""
    enriched = np.asarray(conditions) == 'Enriched'
    exposure = np.array([depth[~enriched].sum(), depth[enriched].sum()])
    if (exposure <= 0).any():
        raise ValueError('RT-stop site tests require observed sequencing depth for Input and Enriched')
    total = counts.sum(axis=1)
    hits = counts.loc[:, enriched].sum(axis=1)
    probability = exposure[1] / exposure.sum()
    log_p = binomial_two_tail_log(hits, total, probability)
    return pd.DataFrame({'model_log2fc': np.nan, 'log_p_value': log_p,
                         'statistics_method': EXACT_METHOD}, index=counts.index)


def _fit(matrix, samples, sequencing_depth, scratch, rscript):
    """Test the full observed source-site universe and adjust P-values once per group."""
    if matrix.empty:
        return pd.DataFrame(columns=['model_log2fc', 'p_value', 'statistics_method',
                                     'statistics_depth', 'fdr'])
    conditions = [sample['condition'] for sample in samples]
    strata = matrix.index.str.extract(r'^(genome\|[+-]|repeat|trna)', expand=False)
    controls = scratch / 'samples.tsv'
    counts_path = scratch / 'counts.tsv'
    result_path = scratch / 'statistics.tsv'
    replicated = has_replication(samples)
    tested = []
    for stratum, counts in matrix.groupby(strata, sort=False):
        depth = counts.sum(axis=0).to_numpy()
        depth_basis = 'Stratum RT-stop counts'
        if (depth == 0).any():
            if all(value is not None for value in sequencing_depth):
                depth = np.asarray(sequencing_depth)
                depth_basis = 'Sequence records entering the alignment cascade'
            else:
                depth = matrix.sum(axis=0).to_numpy()
                depth_basis = 'All source RT-stop counts'
        result = _exact_site_rates(counts, conditions, depth)
        if replicated and len(counts) > 1 and (depth > 0).all():
            pd.DataFrame({'condition': conditions, 'depth': depth}).to_csv(controls, sep='\t', index=False)
            counts.to_csv(counts_path, sep='\t', index_label='feature_id')
            result_path.unlink(missing_ok=True)
            command = [str(rscript), str(Path(__file__).with_name('cell21-site-statistics.R')),
                       str(counts_path), str(controls), str(result_path)]
            subprocess.run(command, check=True)
            fitted = pd.read_csv(result_path, sep='\t', index_col='feature_id', dtype={'feature_id': str})
            if (not fitted.index.is_unique or not fitted.index.isin(counts.index).all()
                    or not np.isfinite(fitted[['model_log2fc', 'p_value']].to_numpy(dtype=float)).all()
                    or not fitted['p_value'].between(0, 1).all()):
                raise ValueError(f'Invalid Cell21 statistics for {stratum}')
            result.loc[fitted.index, 'model_log2fc'] = fitted['model_log2fc']
            result.loc[fitted.index, 'log_p_value'] = (
                fitted['log_p_value'] if 'log_p_value' in fitted else np.log(fitted['p_value'])
            )
            result.loc[fitted.index, 'statistics_method'] = METHOD
        result['statistics_depth'] = depth_basis
        tested.append(result)
    result = pd.concat(tested)
    if not result.index.is_unique or set(result.index) != set(matrix.index):
        raise ValueError('Cell21 site tests did not cover every observed source site')
    log_p = result.pop('log_p_value')
    result['p_value'] = probability_output(log_p)
    result['fdr'] = probability_output(log_bh(log_p))
    effect = result['model_log2fc']
    result['model_log2fc'] = effect.astype(object).where(effect.notna(), '')
    return result


def _read_tsv(path):
    with path.open(encoding='utf-8', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


@contextmanager
def _staged_file(destination):
    with tempfile.TemporaryDirectory(prefix='.cell21-statistics-', dir=destination.parent) as tmp:
        path = Path(tmp) / destination.name
        yield path
        path.replace(destination)


def _calculate(native, design, sites, audit, rscript):
    """Test each group's complete saved source-site count universe."""
    samples_by_group = defaultdict(list)
    for sample in design.get('samples', []):
        samples_by_group[sample['group_id']].append(sample)
    sites_by_group = defaultdict(list)
    for site in sites:
        sites_by_group[site['cohort']].append(site)
    if set(sites_by_group) - set(samples_by_group):
        raise ValueError('Cell21 source-site groups differ from the submitted samples')
    projected = {}
    with gzip.open(audit, 'wt', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        fields = ('model_log2fc', 'p_value', 'fdr', 'statistics_method', 'statistics_depth')
        writer.writerow(('group_id', 'feature_id', *fields))
        for group, samples in samples_by_group.items():
            sample_dirs = [native / 'samples' / sample['sample_id'] for sample in samples]
            counts = [_sample_counts(path / 'counts.tsv').rename(sample['sample_id'])
                      for path, sample in zip(sample_dirs, samples, strict=True)]
            matrix = pd.concat(counts, axis=1).fillna(0).astype('int64')
            sequencing_depth = [_sequencing_depth(path / 'quantification.json') for path in sample_dirs]
            with tempfile.TemporaryDirectory(prefix='fit-', dir=audit.parent) as scratch:
                result = _fit(matrix, samples, sequencing_depth, Path(scratch), rscript)
            writer.writerows((group, *row) for row in result[list(fields)].itertuples(name=None))
            model = result.to_dict(orient='index')
            for site in sites_by_group[group]:
                feature = source_feature(site)
                if feature not in model:
                    raise ValueError(f'Cell21 candidate in {group} has no observed source-site counts: {feature}')
                projected[group, site['site_id']] = dict(
                    model[feature], tested_source_sites=len(model), statistics_status='tested')
    return projected


def publish(directory, design, *, preserve_saved=False, rscript=None):
    """Attach inference to the existing evidence without changing candidates or native counts."""
    directory = Path(directory)
    native = directory / 'analysis/native'
    result = directory / 'analysis/result'
    source_sites = native / 'cohort' / design['species'] / 'enriched-source-sites.tsv'
    source_evidence = result / 'evidence.tsv'
    destination = result / PROJECTED_EVIDENCE if preserve_saved else source_evidence
    if not source_sites.is_file():
        raise FileNotFoundError('Saved Cell21 source-site table is unavailable')
    rscript = rscript or Path(sys.executable).with_name('Rscript')
    with _staged_file(destination) as stage:
        audit = stage.with_name('rt-stop-statistics.tsv.gz')
        model = _calculate(native, design, _read_tsv(source_sites), audit, rscript)
        sources = {row['candidate_id']: row['source_site_id']
                   for row in _read_tsv(result / 'candidates.tsv')}
        with (source_evidence.open(encoding='utf-8', newline='') as original,
              stage.open('w', encoding='utf-8', newline='') as handle):
            reader = csv.DictReader(original, delimiter='\t')
            fields = list(dict.fromkeys([*reader.fieldnames, *STAT_FIELDS]))
            writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for row in reader:
                if not row.get('sample_id'):
                    identity = (row['group_id'], sources[row['candidate_id']])
                    row.update(model[identity])
                writer.writerow(row)
        audit.replace(result / audit.name)
    return destination
