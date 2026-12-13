# Purpose: Provide replicate-aware comparison helpers for task-local literature workflows
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Shared replicate handling for isolated native literature executions.

The module is copied into each task's native source tree as ``web_replicates.py``.
It therefore uses only the standard scientific stack already available to the
native Cohort runners and does not import the Web service package.
"""
from __future__ import annotations

import json
import operator
import subprocess
import tempfile
from collections import OrderedDict
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

if Path(__file__).parent.name == "glycoserver":
    from glycoserver.effect_size import fold_at_least, log2_ratio, ratio_columns
    from glycoserver.probability import fisher_right_log, log_bh, probability_output
else:
    from effect_size import fold_at_least, log2_ratio, ratio_columns
    from probability import fisher_right_log, log_bh, probability_output

STATUSES = frozenset({'statistical', 'read_level', 'threshold', 'descriptive'})
CELL24_INPUT = 'Input'
RPAL_CONDITIONS = ('Input', 'IP', 'Control')
RPAL_SITE_CONDITIONS = ('Input', 'IP')
HEM = frozenset({'AML2', 'AML3', 'Molm13', 'Jurkat', 'Jeko1', 'Nalm6'})
NONHEM = frozenset({'HeLa', '293T', 'A549', 'Huh7', 'DiFi', 'LPS853', 'LN308'})


def scoops_statistics(matrix, rows, parameters):
    """Estimate shared library factors and select capture enrichment within each group."""
    groups = OrderedDict()
    samples = [row['sample'] for row in rows]
    if not samples or len(samples) != len(set(samples)):
        raise ValueError('SCOOPS requires distinct sample identifiers.')
    if not matrix.index.is_unique or not matrix.columns.is_unique or set(matrix.columns) != set(samples):
        raise ValueError('SCOOPS count matrix must have unique transcripts and the submitted sample columns.')
    for column, row in enumerate(rows):
        group, condition = row['group_id'], row['condition']
        if not group or condition not in {'Input', 'SCOOPS'}:
            raise ValueError('SCOOPS samples require a Group and an Input or SCOOPS condition.')
        groups.setdefault(group, {'Input': [], 'SCOOPS': []})[condition].append(column)
    for group, libraries in groups.items():
        if not all(libraries.values()):
            raise ValueError(f'{group}: SCOOPS requires Input and SCOOPS libraries.')

    counts = matrix[samples].to_numpy(dtype=float)
    if not np.isfinite(counts).all() or (counts < 0).any():
        raise ValueError('Invalid SCOOPS transcript counts.')
    rounded = np.round(counts)
    shared = (rounded > 0).all(axis=1)
    if not shared.any():
        raise ValueError('SCOOPS normalization needs transcripts detected in every included library.')
    logs = np.log(rounded[shared])
    factors = np.exp(np.median(logs - logs.mean(axis=1)[:, None], axis=0))
    normalized = rounded / factors
    normalization = {
        'method': 'median_of_ratios',
        'samples': samples,
        'library_factors': factors.tolist(),
        'shared_transcripts': int(shared.sum()),
        'groups': {group: {condition: [samples[i] for i in columns]
                           for condition, columns in libraries.items()}
                   for group, libraries in groups.items()},
        'comparison': 'SCOOPS vs Input',
        'thresholds': {key: parameters[key] for key in ('log2fc', 'replicate_count')},
    }
    comparisons = []
    for group, libraries in groups.items():
        capture = normalized[:, libraries['SCOOPS']]
        capture_mean = capture.mean(axis=1)
        input_mean = normalized[:, libraries['Input']].mean(axis=1)
        fold, effect_state = log2_ratio(capture_mean, input_mean + 1)
        comparisons.append(pd.DataFrame({
            'transcript_id': matrix.index, 'group_id': group, 'comparison': 'SCOOPS vs Input',
            'log2FC': fold, 'fold_change_status': effect_state, 'mean_normalized_input': input_mean,
            'mean_normalized_scoops': capture_mean,
            'high_confidence': ((fold > parameters['log2fc'])
                                & (capture > parameters['replicate_count']).all(axis=1)),
        }))
    return pd.concat(comparisons, ignore_index=True), normalization


@dataclass(frozen=True)
class Comparison:
    """A comparison plan entry with included libraries and actual sample counts."""

    group: str
    name: str
    method: str
    status: str
    samples: Mapping[str, Sequence[str]]
    counts: Mapping[str, int] | None = None

    def __post_init__(self) -> None:
        if self.status not in STATUSES:
            raise ValueError(f'Unsupported replicate comparison status: {self.status}')
        samples = OrderedDict(
            (str(condition), tuple(str(sample) for sample in values))
            for condition, values in self.samples.items()
        )
        counts = (
            {condition: len(values) for condition, values in samples.items()}
            if self.counts is None
            else {str(condition): int(value) for condition, value in self.counts.items()}
        )
        if any(value < 0 for value in counts.values()):
            raise ValueError('Replicate comparison counts must be nonnegative')
        for condition, values in samples.items():
            if counts.get(condition, 0) < len(values):
                raise ValueError(
                    f'Actual library count is below the included sample count for {condition}'
                )
        object.__setattr__(self, 'group', str(self.group))
        object.__setattr__(self, 'name', str(self.name))
        object.__setattr__(self, 'method', str(self.method))
        object.__setattr__(self, 'samples', samples)
        object.__setattr__(self, 'counts', counts)

    @property
    def sample_ids(self) -> tuple[str, ...]:
        return tuple(sample for values in self.samples.values() for sample in values)

    def as_dict(self) -> dict[str, Any]:
        return {
            'group': self.group,
            'name': self.name,
            'method': self.method,
            'status': self.status,
            'samples': {key: list(value) for key, value in self.samples.items()},
            'counts': dict(self.counts or {}),
        }

    def as_comparison_plan(self) -> dict[str, Any]:
        payload = self.as_dict()
        payload['conditions'] = payload['counts']
        return payload

    def __getitem__(self, key: str) -> Any:
        return self.as_dict()[key]

    def get(self, key: str, default: Any = None) -> Any:
        return self.as_dict().get(key, default)


@dataclass(frozen=True)
class CaptureLibraries:
    """Input samples and one ordered sample list for every capture condition."""

    inputs: tuple[str, ...]
    captures: tuple[tuple[str, tuple[str, ...]], ...]

    @property
    def conditions(self) -> tuple[str, ...]:
        return tuple(condition for condition, _ in self.captures)

    @property
    def samples(self) -> dict[str, tuple[str, ...]]:
        values = OrderedDict()
        if self.inputs:
            values[CELL24_INPUT] = self.inputs
        values.update(self.captures)
        return dict(values)

    def __iter__(self):
        return iter(self.captures)

    def __len__(self) -> int:
        return len(self.captures)

    def __getitem__(self, index):
        return self.captures[index]

    def as_tuple(self) -> tuple[tuple[str, ...], tuple[tuple[str, tuple[str, ...]], ...]]:
        return self.inputs, self.captures


def _rows(value: Any) -> list[dict[str, Any]]:
    if isinstance(value, pd.DataFrame):
        return [dict(row) for row in value.to_dict('records')]
    if hasattr(value, 'rows') and not isinstance(value, Mapping):
        return _rows(value.rows)
    if isinstance(value, Mapping):
        if {'sample', 'sample_id', 'condition'} & set(value):
            return [dict(value)]
        rows = []
        for condition, samples in value.items():
            for sample in samples:
                rows.append({'sample_id': sample, 'condition': condition})
        return rows
    rows = []
    for row in value:
        rows.append(dict(row) if isinstance(row, Mapping) else dict(vars(row)))
    return rows


def _sample(row: Mapping[str, Any]) -> str:
    value = row.get('sample_id') or row.get('sample') or row.get('library_name')
    if not value:
        raise ValueError('Replicate rows require sample_id or sample')
    return str(value)


def _replicate(row: Mapping[str, Any]) -> str:
    value = row.get('replicate_id') or row.get('replicate') or row.get('rep')
    return '' if value is None else str(value)


def _condition(row: Mapping[str, Any]) -> str:
    value = row.get('condition')
    if value is None or str(value) == '':
        raise ValueError(f"Replicate row {_sample(row)} has no condition")
    return str(value)


def _unique_samples(rows: Sequence[Mapping[str, Any]]) -> None:
    samples = [_sample(row) for row in rows]
    if len(samples) != len(set(samples)):
        raise ValueError('Replicate libraries must use unique sample identifiers')


def included_samples(
    rows: Any,
    conditions: Sequence[str] | None = None,
) -> dict[str, list[str]]:
    """Return included sample IDs by condition in first-seen order."""
    records = _rows(rows)
    _unique_samples(records)
    allowed = None if conditions is None else set(conditions)
    grouped: dict[str, list[str]] = OrderedDict()
    for row in records:
        condition = _condition(row)
        if allowed is None or condition in allowed:
            grouped.setdefault(condition, []).append(_sample(row))
    return grouped


def make_comparison(
    group: str,
    name: str,
    method: str,
    samples: Mapping[str, Sequence[str]],
    *,
    status: str | None = None,
    counts: Mapping[str, int] | None = None,
) -> Comparison:
    """Build a validated comparison entry and infer a conservative status."""
    normalized = OrderedDict(
        (str(key), tuple(str(sample) for sample in value))
        for key, value in samples.items()
    )
    actual = (
        {key: len(value) for key, value in normalized.items()}
        if counts is None else {str(key): int(value) for key, value in counts.items()}
    )
    if status is None:
        label = method.casefold()
        library_count = sum(len(value) for value in normalized.values())
        if 'fisher' in label or 'read-level' in label or 'read level' in label:
            status = 'read_level'
        elif any(word in label for word in ('threshold', 'abundance', 'detection')):
            status = 'threshold'
        elif any(word in label for word in
                 ('deseq', 'edger', 'limma', 'statistical', 'paired')):
            status = 'statistical' if library_count > len(normalized) else 'descriptive'
        else:
            status = 'descriptive'
    return Comparison(group, name, method, status, normalized, actual)


def register_comparison(runner: Any, comparison: Comparison) -> None:
    """Keep a readable comparison receipt on the task-local runner."""
    entries = getattr(runner, 'replicate_comparisons', None)
    if entries is None:
        entries = []
        try:
            runner.replicate_comparisons = entries
        except (AttributeError, TypeError):
            return
    if comparison not in entries:
        entries.append(comparison)


def capture_libraries(group: Any) -> CaptureLibraries:
    """Return Cell24 Input libraries and ordered capture-condition lists.

    Iteration yields ``(condition, captures)`` for direct use by the native
    analysis loop. The returned ``inputs`` attribute retains every independent
    Input library.
    """
    records = _rows(group)
    _unique_samples(records)
    inputs: list[str] = []
    grouped: dict[str, list[str]] = OrderedDict()
    for row in records:
        condition = _condition(row)
        sample = _sample(row)
        if condition == CELL24_INPUT:
            inputs.append(sample)
        else:
            grouped.setdefault(condition, []).append(sample)
    return CaptureLibraries(
        tuple(inputs),
        tuple((condition, tuple(samples)) for condition, samples in grouped.items()),
    )


def _totals(values: Mapping[str, Any], samples: Iterable[str]) -> dict[str, float]:
    result = {}
    for sample in samples:
        if sample not in values:
            raise ValueError(f'All-mapped read total is missing for {sample}')
        value = values[sample]
        if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
            raise TypeError(f'All-mapped read total is invalid for {sample}')
        number = float(value)
        if not np.isfinite(number) or number <= 0 or number != int(number):
            raise ValueError(f'All-mapped read total must be a positive integer for {sample}')
        result[sample] = number
    return result


def normalize_per_library(
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    *,
    scale: float = 1e6,
) -> pd.DataFrame:
    """Normalize each independent library by its own all-mapped total."""
    if not isinstance(matrix, pd.DataFrame):
        raise TypeError('Per-library normalization requires a pandas DataFrame')
    if matrix.columns.duplicated().any():
        raise ValueError('Replicate matrices cannot contain duplicate sample columns')
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError('Replicate matrices require finite nonnegative counts')
    denominators = _totals(totals, matrix.columns)
    denominator = pd.Series(denominators).reindex(matrix.columns).to_numpy(dtype=float)
    if (values > denominator[None, :]).any():
        raise ValueError('A replicate feature count exceeds its all-mapped denominator')
    return pd.DataFrame(
        values / denominator[None, :] * float(scale),
        index=matrix.index,
        columns=matrix.columns,
    )


def descriptive_log2_fold(
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    numerator: Sequence[str],
    denominator: Sequence[str],
    *,
    pseudocount: float = 0.0,
    scale: float = 1e6,
) -> pd.Series:
    """Mean per-library normalized numerator/denominator log2 fold."""
    numerator = list(map(str, numerator))
    denominator = list(map(str, denominator))
    if not numerator or not denominator:
        return pd.Series(np.nan, index=matrix.index, name='log2_fold', dtype=float)
    missing = [
        sample for sample in [*numerator, *denominator]
        if sample not in matrix.columns
    ]
    if missing:
        raise ValueError('Replicate matrix is missing comparison samples: ' + ', '.join(missing))
    if pseudocount < 0 or not np.isfinite(pseudocount):
        raise ValueError('Log2 fold pseudocount must be finite and nonnegative')
    normalized = normalize_per_library(matrix, totals, scale=scale)
    top = normalized[numerator].mean(axis=1).to_numpy(dtype=float) + pseudocount
    bottom = normalized[denominator].mean(axis=1).to_numpy(dtype=float) + pseudocount
    values, _ = log2_ratio(top, bottom)
    return pd.Series(values, index=matrix.index, name='log2_fold')


def paired_log2_fold(
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    numerator: Sequence[str],
    denominator: Sequence[str],
    *,
    pseudocount: float = 0.0,
    scale: float = 1e6,
) -> pd.Series:
    """Mean per-library log2 fold for label-matched replicate pairs."""
    numerator = list(map(str, numerator))
    denominator = list(map(str, denominator))
    if len(numerator) != len(denominator):
        raise ValueError('Paired log2 fold requires equally many numerator and denominator libraries')
    if not numerator:
        return pd.Series(np.nan, index=matrix.index, name='log2_fold', dtype=float)
    normalized = normalize_per_library(matrix, totals, scale=scale)
    top = normalized[numerator].to_numpy(dtype=float) + pseudocount
    bottom = normalized[denominator].to_numpy(dtype=float) + pseudocount
    values, state = log2_ratio(top, bottom)
    finite = state == 'finite'
    complete = (finite | (state == 'undefined')).all(axis=1)
    n = finite.sum(axis=1)
    means = np.full(len(matrix), np.nan)
    np.divide(np.nansum(values, axis=1), n, out=means, where=complete & (n > 0))
    return pd.Series(means, index=matrix.index, name='log2_fold')


normalized_log2_fold = descriptive_log2_fold
per_library_log2_fold = descriptive_log2_fold


def _operator(value: str | Callable[[Any, Any], Any]) -> Callable[[Any, Any], Any]:
    if callable(value):
        return value
    choices = {
        '>': operator.gt,
        '>=': operator.ge,
        '<': operator.lt,
        '<=': operator.le,
        '==': operator.eq,
        '!=': operator.ne,
    }
    if value not in choices:
        raise ValueError(f'Unsupported condition threshold operator: {value}')
    return choices[value]


def condition_pass_counts(
    matrix: pd.DataFrame,
    groups: Any,
    threshold: float = 0,
    *,
    operator: str | Callable[[Any, Any], Any] = '>',
) -> pd.DataFrame:
    """Count libraries meeting a threshold in each condition.

    The output contains one integer column per condition, total libraries,
    passing libraries, and the number of conditions with at least one passing
    library. No inferential statistics are added.
    """
    selected = included_samples(groups)
    sample_ids = [sample for values in selected.values() for sample in values]
    missing = [sample for sample in sample_ids if sample not in matrix.columns]
    if missing:
        raise ValueError('Condition matrix is missing samples: ' + ', '.join(missing))
    compare = _operator(operator)
    output = pd.DataFrame(index=matrix.index)
    passing_conditions = pd.Series(0, index=matrix.index, dtype=int)
    for condition, samples in selected.items():
        flags = np.asarray([
            [bool(compare(matrix.loc[index, sample], threshold)) for sample in samples]
            for index in matrix.index
        ], dtype=bool).reshape((len(matrix.index), len(samples)))
        counts = pd.Series(flags.sum(axis=1), index=matrix.index, dtype=int)
        output[condition] = counts
        output[f'{condition}_passing'] = counts
        output[f'{condition}_libraries'] = len(samples)
        passing_conditions += (counts > 0).astype(int)
    output['passing_libraries'] = (
        output[list(selected)].sum(axis=1).astype(int) if selected else 0
    )
    output['libraries'] = len(sample_ids)
    output['passing_conditions'] = passing_conditions
    return output


passing_counts = condition_pass_counts
condition_passing_counts = condition_pass_counts


def _benjamini_hochberg(pvalues: Sequence[float]) -> np.ndarray:
    values = np.asarray(pvalues, dtype=float)
    result = np.full(len(values), np.nan, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return result
    selected = values[finite]
    order = np.argsort(selected, kind='stable')
    adjusted = np.minimum.accumulate(
        (selected[order] * len(selected) / np.arange(1, len(selected) + 1))[::-1]
    )[::-1].clip(0, 1)
    result[np.flatnonzero(finite)[order]] = adjusted
    return result


def _adjust(bh: Callable[[Sequence[float]], Any] | None,
            pvalues: Sequence[float]) -> np.ndarray:
    return _benjamini_hochberg(pvalues) if bh is None else np.asarray(bh(pvalues), dtype=float)


def _one_versus_one(
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    capture: str,
    control: str,
    fdr: float,
    fold_min: float,
    statistics: Callable[..., pd.DataFrame] | None,
    bh: Callable[[Sequence[float]], Any] | None,
) -> pd.DataFrame:
    if statistics is not None:
        result = statistics(matrix, totals, capture, control, fdr, fold_min).copy()
    else:
        capture_counts = matrix[capture].to_numpy(dtype=np.int64)
        input_counts = matrix[control].to_numpy(dtype=np.int64)
        capture_total = int(totals[capture])
        input_total = int(totals[control])
        if (capture_counts > capture_total).any() or (input_counts > input_total).any():
            raise ValueError('Cell24 feature count exceeds the all-mapped denominator')
        log_pvalues = fisher_right_log(capture_counts, input_counts, capture_total, input_total)
        log_adjusted = log_bh(log_pvalues)
        capture_rpm = capture_counts / capture_total * 1e6
        input_rpm = input_counts / input_total * 1e6
        ratio = ratio_columns(capture_rpm, input_rpm)
        result = pd.DataFrame({
            'purified_count': capture_counts,
            'input_count': input_counts,
            'purified_mapped': capture_total,
            'input_mapped': input_total,
            'purified_RPM': capture_rpm,
            'input_RPM': input_rpm,
            **ratio,
            'pvalue': probability_output(log_pvalues),
            'FDR': probability_output(log_adjusted),
            'enriched': (log_adjusted < np.log(fdr)) & fold_at_least(ratio, fold_min),
        }, index=matrix.index)
    # The Fisher calculation makes this decision before serializing FDR.
    return result


def _run_cell24_r(
    runner: Any,
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    captures: Sequence[str],
    inputs: Sequence[str],
) -> pd.DataFrame:
    script = Path(__file__).with_name('replicate-cell24.R')
    if not script.is_file():
        raise FileNotFoundError(f'Task-local Cell24 replicate adapter is missing: {script}')
    samples = [*inputs, *captures]
    counts = matrix[samples].copy()
    metadata = pd.DataFrame({
        'sample': samples,
        'condition': ['input'] * len(inputs) + ['capture'] * len(captures),
        'mapped': [int(_totals(totals, [sample])[sample]) for sample in samples],
    })
    with tempfile.TemporaryDirectory(prefix='cell24-replicates-') as directory:
        directory = Path(directory)
        counts_path = directory/'counts.tsv'
        metadata_path = directory/'samples.tsv'
        output_path = directory/'result.tsv'
        counts.to_csv(counts_path, sep='\t', index_label='sequence')
        metadata.to_csv(metadata_path, sep='\t', index=False)
        command = ['Rscript', str(script), str(counts_path), str(metadata_path), str(output_path)]
        if hasattr(runner, 'execute'):
            runner.execute(command)
        elif callable(runner):
            runner(command)
        else:
            subprocess.run(
                command,
                check=True,
                env=getattr(runner, 'env', None),
            )
        if not output_path.is_file():
            raise RuntimeError('Cell24 replicate adapter produced no result table')
        result = pd.read_csv(output_path, sep='\t')
    required = {'sequence', 'model_log2fc', 'pvalue'}
    if not required.issubset(result.columns):
        raise ValueError('Cell24 replicate adapter result lacks required columns')
    if result['sequence'].duplicated().any():
        raise ValueError('Cell24 replicate adapter returned duplicate sequences')
    missing = matrix.index.difference(pd.Index(result['sequence'].astype(str)))
    if len(missing):
        raise ValueError(
            'Cell24 replicate adapter omitted sequences: '
            + ', '.join(map(str, missing[:5]))
        )
    result = result.set_index('sequence').reindex(matrix.index)
    if 'model_status' not in result:
        finite = np.isfinite(result['pvalue'].to_numpy(dtype=float))
        result['model_status'] = np.where(finite, 'statistical', 'descriptive')
    statuses = set(result['model_status'].dropna().astype(str))
    if result['model_status'].isna().any() or not statuses <= {'statistical', 'descriptive'}:
        raise ValueError('Cell24 replicate adapter returned an invalid model status')
    model = result['model_log2fc'].to_numpy(dtype=float)
    if np.isinf(model).any():
        raise ValueError('Cell24 replicate adapter returned an infinite model log2 fold')
    return result


def _cell24_base(
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    captures: Sequence[str],
    inputs: Sequence[str],
) -> pd.DataFrame:
    capture_counts = matrix[list(captures)].sum(axis=1).to_numpy(dtype=np.int64)
    input_counts = matrix[list(inputs)].sum(axis=1).to_numpy(dtype=np.int64)
    capture_mapped = int(sum(_totals(totals, captures)[sample] for sample in captures))
    input_mapped = int(sum(_totals(totals, inputs)[sample] for sample in inputs))
    normalized = normalize_per_library(matrix, totals)
    capture_rpm = (
        normalized[list(captures)].mean(axis=1).to_numpy(dtype=float)
        if captures else np.full(len(matrix), np.nan)
    )
    input_rpm = (
        normalized[list(inputs)].mean(axis=1).to_numpy(dtype=float)
        if inputs else np.full(len(matrix), np.nan)
    )
    return pd.DataFrame({
        'purified_count': capture_counts,
        'input_count': input_counts,
        'purified_mapped': capture_mapped,
        'input_mapped': input_mapped,
        'purified_RPM': capture_rpm,
        'input_RPM': input_rpm,
        **ratio_columns(capture_rpm, input_rpm),
    }, index=matrix.index)


def _comparison_group(runner: Any, samples: Sequence[str]) -> str:
    try:
        rows = _rows(getattr(runner, 'rows', []))
    except (TypeError, ValueError):
        rows = []
    selected = {sample for sample in samples}
    groups = list(dict.fromkeys(
        str(row.get('cohort') or row.get('group_id') or '')
        for row in rows
        if _sample(row) in selected and (row.get('cohort') or row.get('group_id'))
    ))
    return ';'.join(groups) if groups else 'Cell24'


def _cell24_decorate(
    runner: Any,
    result: pd.DataFrame,
    captures: Sequence[str],
    inputs: Sequence[str],
    status: str,
    method: str,
) -> pd.DataFrame:
    output = result.copy()
    output.index = pd.Index(output.index.astype(str), name='sequence')
    if 'model_log2fc' not in output:
        output['model_log2fc'] = np.nan
    if 'pvalue' not in output:
        output['pvalue'] = np.nan
    if 'FDR' not in output:
        output['FDR'] = np.nan
    output['raw_fold'] = output['fold']
    output['method'] = method
    output['status'] = status
    output['capture_samples'] = ';'.join(captures)
    output['input_samples'] = ';'.join(inputs)
    columns = [
        'purified_count', 'input_count', 'purified_mapped', 'input_mapped',
        'purified_RPM', 'input_RPM', 'fold', 'raw_fold', 'ratio_log2fc',
        'fold_change_status', 'model_log2fc',
        'pvalue', 'FDR', 'enriched', 'method', 'status', 'capture_samples',
        'input_samples',
    ]
    output = output.reindex(columns=columns)
    comparison = make_comparison(
        _comparison_group(runner, [*captures, *inputs]),
        f"{';'.join(captures) or 'capture'} vs {';'.join(inputs) or 'Input'}",
        method,
        {'Input': inputs, 'Capture': captures},
        status=status,
    )
    output.attrs['comparison'] = comparison
    register_comparison(runner, comparison)
    return output


def cell24_result(
    runner: Any,
    matrix: pd.DataFrame,
    totals: Mapping[str, Any],
    captures: Sequence[str],
    inputs: Sequence[str],
    policy: Mapping[str, Any],
    statistics: Callable[..., pd.DataFrame] | None,
    bh: Callable[[Sequence[float]], Any] | None,
) -> pd.DataFrame:
    """Compute one Cell24 capture/Input comparison over exact sequences."""
    if not isinstance(matrix, pd.DataFrame) or matrix.columns.duplicated().any():
        raise ValueError('Cell24 requires a matrix with unique independent columns')
    if not np.isfinite(matrix.to_numpy(dtype=float)).all() \
            or (matrix.to_numpy(dtype=float) < 0).any() \
            or (matrix.to_numpy(dtype=float) != np.floor(matrix.to_numpy(dtype=float))).any():
        raise ValueError('Cell24 requires nonnegative integer original read counts')
    captures = [str(sample) for sample in captures]
    inputs = [str(sample) for sample in inputs]
    if len({*captures, *inputs}) != len(captures) + len(inputs):
        raise ValueError('Cell24 comparison columns must be unique')
    missing = [sample for sample in [*captures, *inputs] if sample not in matrix.columns]
    if missing:
        raise ValueError('Cell24 matrix is missing comparison columns: ' + ', '.join(missing))
    fdr = float(policy.get('FDR_strictly_less_than',
                           policy.get('fdr', 0.05)))
    fold_min = float(policy.get('RPM_fold_at_least',
                                policy.get('fold', 4)))
    if not 0 < fdr <= 1 or fold_min < 1:
        raise ValueError('Invalid Cell24 candidate thresholds')

    base = _cell24_base(matrix, totals, captures, inputs)
    if len(inputs) == 1 and len(captures) == 1:
        statistical = _one_versus_one(
            matrix, totals, captures[0], inputs[0], fdr, fold_min, statistics, bh,
        )
        statistical = statistical.reindex(index=matrix.index)
        for name in ('fold', 'ratio_log2fc', 'fold_change_status'):
            statistical[name] = base[name]
        statistical['model_log2fc'] = np.nan
        return _cell24_decorate(
            runner, statistical, captures, inputs, 'read_level', 'right-tail Fisher exact',
        )

    if inputs and captures and len(inputs) + len(captures) - 2 >= 2:
        model = _run_cell24_r(runner, matrix, totals, captures, inputs)
        pvalues = model['pvalue'].to_numpy(dtype=float)
        finite = np.isfinite(pvalues)
        with np.errstate(divide='ignore'):
            log_pvalues = (model['log_pvalue'].to_numpy(dtype=float)
                           if 'log_pvalue' in model else np.log(pvalues))
        log_adjusted = log_bh(log_pvalues)
        result = base.copy()
        result['model_log2fc'] = model['model_log2fc'].to_numpy(dtype=float)
        result['pvalue'] = probability_output(log_pvalues)
        result['FDR'] = probability_output(log_adjusted)
        result['enriched'] = finite & (log_adjusted < np.log(fdr)) & fold_at_least(result, fold_min)
        if not finite.any():
            return _cell24_decorate(
                runner, result, captures, inputs,
                'descriptive', 'descriptive normalized fold',
            )
        output = _cell24_decorate(
            runner, result, captures, inputs,
            'statistical', 'edgeR quasi-likelihood',
        )
        output.loc[~finite, 'status'] = 'descriptive'
        output.loc[~finite, 'method'] = 'descriptive normalized fold'
        return output

    result = base.copy()
    result['model_log2fc'] = np.nan
    result['pvalue'] = np.nan
    result['FDR'] = np.nan
    result['enriched'] = False
    return _cell24_decorate(
        runner, result, captures, inputs, 'descriptive', 'descriptive normalized fold',
    )


def _source_record(row: Mapping[str, Any]) -> Mapping[str, Any]:
    value = row.get('source_record_json')
    if isinstance(value, Mapping):
        return value
    if isinstance(value, str) and value.strip():
        try:
            parsed = json.loads(value)
        except (TypeError, ValueError):
            return {}
        return parsed if isinstance(parsed, Mapping) else {}
    return {}


def _rpal_branch(row: Mapping[str, Any]) -> str:
    source = _source_record(row)
    explicit = str(
        row.get('variant_super_group')
        or row.get('super_group')
        or row.get('branch')
        or source.get('variant_super_group')
        or ''
    )
    cohort = str(row.get('cohort') or '')
    species = str(row.get('species') or '')
    if species in {'', 'human'} and cohort in HEM | NONHEM:
        branch = 'hematopoietic' if cohort in HEM else 'non-hematopoietic'
        if explicit and explicit != branch:
            raise ValueError('Explicit rPAL supergroup conflicts with the source cellular design')
        return branch
    if explicit:
        if explicit not in {'hematopoietic', 'non-hematopoietic'}:
            raise ValueError(f'Unsupported rPAL source variant supergroup: {explicit}')
        return explicit
    # Uploaded jobs may use a user-defined Group without the paper's cellular
    # super-group metadata. The submitted Group remains the independent rPAL
    # branch; the paper-specific branch names are used only when supplied.
    return str(row.get('group_id') or cohort or '')


def _rpal_rows(
    cohort: Any,
    required: Sequence[str],
    *,
    method: str,
    name: str,
    site: bool,
) -> list[dict[str, Any]]:
    records = _rows(cohort)
    _unique_samples(records)
    required = tuple(required)
    pairs: dict[tuple[str, str, str], dict[str, dict[str, Any]]] = OrderedDict()
    observed_branches: dict[str, dict[str, list[str]]] = OrderedDict()
    for original in records:
        row = dict(original)
        condition = str(row.get('condition') or '')
        if condition not in required:
            continue
        branch = _rpal_branch(row)
        if not branch:
            continue
        observed_branches.setdefault(
            branch, {name: [] for name in required},
        )[condition].append(_sample(row))
        pair = (branch, str(row.get('cohort') or ''), _replicate(row))
        if not pair[2]:
            continue
        conditions = pairs.setdefault(pair, {})
        if condition in conditions:
            conditions[condition] = {'__conflict__': True}
        else:
            conditions[condition] = row

    selected: list[dict[str, Any]] = []
    by_branch: dict[str, list[tuple[dict[str, dict[str, Any]], bool]]] = OrderedDict()
    for pair, conditions in pairs.items():
        branch = pair[0]
        complete = (
            all(condition in conditions for condition in required)
            and all(not conditions[condition].get('__conflict__') for condition in required)
        )
        by_branch.setdefault(branch, []).append((conditions, complete))
        if complete:
            for condition in required:
                row = dict(conditions[condition])
                row['replicate_status'] = 'statistical'
                selected.append(row)

    comparisons = []
    for branch in observed_branches:
        by_branch.setdefault(branch, [])
    for branch, entries in by_branch.items():
        complete = [conditions for conditions, matched in entries if matched]
        samples = {
            condition: [
                _sample(conditions[condition]) for conditions in complete
                if condition in conditions
            ]
            for condition in required
        }
        status = 'statistical' if len(complete) >= 2 else 'descriptive'
        species = next((
            str(conditions[required[0]].get('species') or '')
            for conditions in complete
            if required[0] in conditions and conditions[required[0]].get('species')
        ), '')
        group = ':'.join(value for value in (species, branch) if value)
        comparisons.append(make_comparison(
            group or branch,
            name,
            method,
            samples,
            status=status,
            counts={
                condition: len(observed_branches[branch][condition])
                for condition in required
            },
        ))

    marker = 'rpal_rna_comparisons' if not site else 'rpal_site_comparisons'
    try:
        setattr(cohort, marker, comparisons)
        existing = list(getattr(cohort, 'replicate_comparisons', []))
        existing.extend(item for item in comparisons if item not in existing)
        cohort.replicate_comparisons = existing
    except (AttributeError, TypeError):
        pass
    return selected


def rpal_site_rows(cohort: Any) -> list[dict[str, Any]]:
    """Return Input/IP rows only from label-matched rPAL source pairs."""
    return _rpal_rows(
        cohort,
        RPAL_SITE_CONDITIONS,
        method='paired limma',
        name='RT-stop sites',
        site=True,
    )


def rpal_rna_rows(cohort: Any) -> list[dict[str, Any]]:
    """Return label-matched rPAL Input/IP/Control rows for RNA analysis."""
    return _rpal_rows(
        cohort,
        RPAL_CONDITIONS,
        method='paired DESeq2',
        name='RNA enrichment',
        site=False,
    )


def rpal_rna_manifest(
    manifests: Sequence[Mapping[str, Any]],
    rows: Any,
    selected_rows: Any,
) -> list[dict[str, Any]]:
    """Filter the flattened native manifest by complete selected triples."""
    manifests = [dict(value) for value in manifests]
    sample_rows = _rows(rows)
    if len(manifests) != len(sample_rows):
        raise ValueError('rPAL manifest and source rows are not aligned')
    selected = _rows(selected_rows)
    selected_ids = [_sample(row) for row in selected]
    if len(selected_ids) != len(set(selected_ids)):
        raise ValueError('rPAL selected RNA rows contain duplicate samples')
    wanted = set(selected_ids)
    kept = []
    found = set()
    for manifest, row in zip(manifests, sample_rows, strict=True):
        sample = _sample(row)
        if sample in wanted:
            kept.append(manifest)
            found.add(sample)
    missing = wanted - found
    if missing:
        raise ValueError(
            'rPAL selected RNA samples are absent from the native manifest: '
            + ', '.join(sorted(missing))
        )
    return kept


def empty_rpal_rna_outputs(folder: Path) -> None:
    """Write valid empty RNA outputs when no complete matched triple exists."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    text = {
        'deseq2-pI.csv': (
            'transcript_id,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj,model_status\n'
        ),
        'deseq2-cI.csv': (
            'transcript_id,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj,model_status\n'
        ),
        'wald-all.csv': 'transcript_id,true_positive,model_status\n',
        'wald-tp.csv': 'transcript_id,true_positive,model_status\n',
        'wald-directional.csv': 'transcript_id,model_status\n',
        'family-tp.csv': (
            'family,avg_log2FC_pI,avg_log10padj,combined_zscore\n'
        ),
        'family-directional.csv': (
            'family,avg_log2FC_pI,avg_log10padj,combined_zscore\n'
        ),
        'group-summary.csv': (
            'group,group_id,species,libraries,biological_replicates,reused_input,'
            'transcripts_tested,transcript_hits,family_hits,correction_offset,'
            'empirical_null_sd,model_status\n'
        ),
        'session-info.txt': 'model_status\tdescriptive\n',
    }
    for name, content in text.items():
        (folder/name).write_text(content, encoding='utf-8')


def install(Cohort: type) -> type:
    """Expose stable helpers on a task-local native Cohort class."""
    if getattr(Cohort, '_replicate_runtime_installed', False):
        return Cohort
    Cohort.capture_libraries = staticmethod(capture_libraries)
    Cohort.rpal_site_rows = staticmethod(rpal_site_rows)
    Cohort.rpal_rna_rows = staticmethod(rpal_rna_rows)
    Cohort.make_comparison = staticmethod(make_comparison)
    Cohort._replicate_runtime_installed = True
    return Cohort


__all__ = [
    'STATUSES',
    'CaptureLibraries',
    'Comparison',
    'capture_libraries',
    'cell24_result',
    'condition_pass_counts',
    'condition_passing_counts',
    'descriptive_log2_fold',
    'empty_rpal_rna_outputs',
    'included_samples',
    'install',
    'make_comparison',
    'normalize_per_library',
    'normalized_log2_fold',
    'paired_log2_fold',
    'passing_counts',
    'per_library_log2_fold',
    'register_comparison',
    'rpal_rna_manifest',
    'rpal_rna_rows',
    'rpal_site_rows',
]
