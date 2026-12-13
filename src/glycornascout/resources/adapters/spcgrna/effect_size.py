# Purpose: Calculate and report log2 abundance ratios with explicit zero states
# Created: 2026-12-07
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Shared effect sizes for task-local workflows and public evidence."""
from __future__ import annotations

import json
import math

import numpy as np


STATES = frozenset({'unbounded_increase', 'unbounded_decrease', 'undefined'})


def log2_ratio(numerator, denominator):
    """Return finite log2 ratios and explicit states for zero or missing operands."""
    top, bottom = np.broadcast_arrays(np.asarray(numerator, dtype=float),
                                      np.asarray(denominator, dtype=float))
    valid = np.isfinite(top) & np.isfinite(bottom) & (top >= 0) & (bottom >= 0)
    positive = valid & (top > 0) & (bottom > 0)
    values = np.full(top.shape, np.nan)
    # Divide bounded mantissas and subtract exponents to avoid overflow or
    # underflow without losing ratios near one or exact powers of two.
    a, e = np.frexp(top[positive])
    b, f = np.frexp(bottom[positive])
    values[positive] = np.log2(a / b) + (e - f)
    state = np.full(top.shape, 'unavailable', dtype='<U18')
    state[positive] = 'finite'
    state[valid & (top > 0) & (bottom == 0)] = 'unbounded_increase'
    state[valid & (top == 0) & (bottom > 0)] = 'unbounded_decrease'
    state[valid & (top == 0) & (bottom == 0)] = 'undefined'
    return values, state


def ratio_columns(numerator, denominator):
    """Keep representable linear folds for existing consumers alongside log2 effects."""
    values, state = log2_ratio(numerator, denominator)
    top, bottom = np.broadcast_arrays(np.asarray(numerator, dtype=float),
                                      np.asarray(denominator, dtype=float))
    fold = np.full(values.shape, np.nan)
    with np.errstate(over='ignore', under='ignore'):
        np.divide(top, bottom, out=fold, where=state == 'finite')
    fold[(state == 'finite') & ((fold == 0) | ~np.isfinite(fold))] = np.nan
    fold[state == 'unbounded_decrease'] = 0
    return dict(fold=fold, ratio_log2fc=values, fold_change_status=state)


def fold_at_least(columns, cutoff):
    """Preserve the inclusive RPM fold gate, including a positive/zero ratio."""
    fold = columns['fold']
    log2fc = columns['ratio_log2fc']
    state = columns['fold_change_status']
    return ((state == 'unbounded_increase') |
            ((state == 'finite') & np.where(np.isfinite(fold), fold >= cutoff,
                                             log2fc >= math.log2(cutoff))))


def finite_effect(value):
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return result if math.isfinite(result) else None


def reported_effect(*estimates, status=None, numerator=None, denominator=None):
    """Use a saved model effect first, or verified operands for an abundance ratio."""
    for estimate in estimates:
        if (value := finite_effect(estimate)) is not None:
            return value, 'finite'
    if status in STATES:
        return None, status
    top, bottom = finite_effect(numerator), finite_effect(denominator)
    if top is not None and bottom is not None:
        value, state = log2_ratio(top, bottom)
        return finite_effect(value.item()), state.item()
    return None, 'unavailable'


def evidence_effect(row, native=None):
    """Resolve the public effect from serialized or already parsed evidence."""
    if native is None:
        try:
            native = json.loads(row.get('native_result') or '{}')
        except (TypeError, ValueError):
            native = {}
    return screening_effect(row, native if isinstance(native, dict) else {})


def screening_effect(row, native):
    """Resolve the primary effect, including historical tables with saved ratio operands."""
    top, bottom = native.get('purified_RPM'), native.get('input_RPM')
    # A verified zero pattern also supports a historical ratio without RPM.
    if top in ('', None) or bottom in ('', None):
        counts = finite_effect(native.get('purified_count')), finite_effect(native.get('input_count'))
        if 0 in counts and all(value is not None and value >= 0 for value in counts):
            top, bottom = counts
    if 'mean_normalized_scoops' in native:
        top = native.get('mean_normalized_scoops')
        mean = finite_effect(native.get('mean_normalized_input'))
        bottom = mean + 1 if mean is not None and mean >= 0 else None
    fold = finite_effect(native.get('fold'))
    return reported_effect(native.get('model_log2fc'), row.get('log2fc'),
                           native.get('log2FoldChange'), native.get('logFC'), native.get('log2FC'),
                           native.get('ratio_log2fc'), math.log2(fold) if fold is not None and fold > 0 else None,
                           status=row.get('fold_change_status') or native.get('fold_change_status'),
                           numerator=top, denominator=bottom)
