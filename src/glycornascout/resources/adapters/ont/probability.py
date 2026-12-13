"""Probability calculations and result projections that retain very small tails."""
from __future__ import annotations

import math

import numpy as np
from scipy.stats import binom, hypergeom


LOG_10 = math.log(10)


def log_bh(log_pvalues):
    """Apply Benjamini–Hochberg to the complete family of defined log probabilities."""
    values = np.asarray(log_pvalues, dtype=float)
    result = np.full_like(values, np.nan)
    indices = np.flatnonzero(~np.isnan(values))
    if indices.size:
        order = indices[np.argsort(values[indices], kind='stable')]
        log_ratios = math.log(len(order)) - np.log(np.arange(1, len(order) + 1))
        running = np.minimum.accumulate((values[order] + log_ratios)[::-1])[::-1]
        result[order] = np.minimum(running, 0)
    return result


def fisher_right_log(capture, control, capture_total, control_total):
    """Return log upper tails for the observed 2×2 read-count tables."""
    capture, control = np.asarray(capture), np.asarray(control)
    population = np.broadcast_to(capture_total + control_total, capture.shape)
    draws = np.broadcast_to(capture_total, capture.shape)
    successes = capture + control
    with np.errstate(divide='ignore'):
        log_p = np.log(hypergeom.sf(capture - 1, population, successes, draws))
    # Reconstruct the upper tail relative to its largest mass. For the tiny
    # upper tails, this converges quickly without allocating the support.
    for i in np.flatnonzero(log_p < -650):
        x, total, k, n = map(int, (capture[i], population[i], successes[i], draws[i]))
        mass = float(hypergeom.logpmf(x, total, k, n))
        term = tail = 1.
        for j in range(x, min(k, n)):
            term *= (k - j) * (n - j) / ((j + 1) * (total - k - n + j + 1))
            tail += term
            if term <= tail * 1e-16:
                break
        log_p[i] = mass + math.log(tail)
    return log_p


def binomial_two_tail_log(hits, totals, probability):
    """Log of twice the smaller inclusive binomial tail, capped at one."""
    hits, totals = np.asarray(hits), np.asarray(totals)
    flipped = hits > totals * probability
    with np.errstate(divide='ignore'):
        left = np.log(binom.cdf(hits, totals, probability))
        right = np.log(binom.sf(hits - 1, totals, probability))
    smaller = np.minimum(left, right)
    for i in np.flatnonzero(smaller < -650):
        # Evaluate the smaller tail relative to its first (largest) mass.
        # Reflect the right tail to use the same recurrence in both directions.
        k = int(totals[i] - hits[i] if flipped[i] else hits[i])
        n = int(totals[i])
        p = 1 - probability if flipped[i] else probability
        mass = float(binom.logpmf(k, n, p))
        term = tail = 1.
        for j in range(k, 0, -1):
            term *= (j / (n - j + 1)) * ((1 - p) / p)
            tail += term
            if term <= tail * 1e-16:
                break
        smaller[i] = mass + math.log(tail)
    return np.minimum(0, math.log(2) + smaller)


def probability_text(value):
    """Serialize a log probability as a decimal without exponentiating its full value."""
    if math.isnan(value):
        return ''
    if not math.isfinite(value) or value > 0:
        raise ValueError('Expected a finite log probability at or below zero')
    if value >= -650:
        return format(math.exp(value), '.15g')
    exponent = math.floor(value / LOG_10)
    mantissa = math.exp(value - exponent * LOG_10)
    if mantissa >= 9.99999999999995:
        mantissa, exponent = 1, exponent + 1
    return f'{mantissa:.14g}e{exponent}'


def probability_output(log_values):
    """Keep ordinary values numeric and preserve extreme values as decimal text."""
    values = np.asarray(log_values, dtype=float)
    projected = np.exp(values)
    tiny = np.flatnonzero(values < -650)
    if len(tiny):
        projected = projected.astype(object)
    for i in tiny:
        projected[i] = probability_text(values[i])
    return projected
