# Purpose: Calculate site-level Fisher enrichment and BH-adjusted significance
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-12-07
"""One-sided RT-stop enrichment tests before candidate annotation and filtering."""
from __future__ import annotations

import numpy as np
from glycoserver.probability import fisher_right_log, log_bh, probability_output


def site_key(chrom, position):
    return f'{"MT" if chrom in {"chrM", "chrMT", "MT"} else chrom}:{position}'


def significance_by_site(input_by_strand, enriched_by_strand):
    """Test every observed site; adjust across both strands within one group."""
    keys, pvalues = [], []
    for strand in ('+', '-'):
        input_counts = input_by_strand[strand]
        enriched_counts = enriched_by_strand[strand]
        input_total = sum(input_counts.values())
        enriched_total = sum(enriched_counts.values())
        if not input_total or not enriched_total:
            continue
        strand_sites = sorted(input_counts.keys() | enriched_counts.keys())
        for offset in range(0, len(strand_sites), 100_000):
            batch = strand_sites[offset:offset + 100_000]
            input_values = np.fromiter((input_counts.get(key, 0) for key in batch), dtype=np.int64)
            enriched_values = np.fromiter((enriched_counts.get(key, 0) for key in batch), dtype=np.int64)
            tested = fisher_right_log(enriched_values, input_values, enriched_total, input_total)
            keys.extend((strand, site_key(*key.rsplit(':', 1))) for key in batch)
            pvalues.extend(float(value) for value in tested)
    if not pvalues:
        return {}
    adjusted = probability_output(log_bh(pvalues))
    raw = probability_output(pvalues)
    return dict(zip(keys, zip(raw, adjusted)))


def passes_significance(statistics, mode, cutoff):
    if mode == 'none':
        return True
    if statistics is None:
        return False
    return float(statistics[1 if mode == 'fdr' else 0]) < cutoff
