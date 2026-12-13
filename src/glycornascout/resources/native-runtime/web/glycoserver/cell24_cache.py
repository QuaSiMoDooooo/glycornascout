# Purpose: Verify the accepted PMN two-library demo scope and output checksums
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
"""Verify the accepted two-library PMN revision before presenting its demo."""
from __future__ import annotations

import csv
from functools import lru_cache
import json
from pathlib import Path

from .workflow import sha256

SAMPLES = ('pMN_Input', 'pMN_WGA')
POLICY = dict(counts_per_library=30, FDR_strictly_less_than=.05, RPM_fold_at_least=4)


def validated_cache():
    from .literature import selection_path
    base = selection_path('cell24').parent
    complete = json.loads((base/'cohort/complete.json').read_text())
    paths = [base/'samples.tsv', base/'acceptance.json', base/'cohort/complete.json']
    for item in complete['outputs']:
        path = base/'cohort'/item['path']
        if not path.resolve().is_relative_to((base/'cohort').resolve()):
            raise ValueError('Cell24 cache contains an invalid output path')
        paths.append(path)
    for sample in SAMPLES:
        paths.extend(base/'samples'/sample/name for name in
                     ('counts.tsv', 'quantification.json', 'sequence-annotations.tsv'))
    signature = tuple((str(path), str(path.resolve()), path.stat().st_size,
                       path.stat().st_mtime_ns) for path in paths)
    _verify(str(base), signature)
    return base


@lru_cache(maxsize=4)
def _verify(folder, signature):
    base = Path(folder)
    report = json.loads((base/'cohort/complete.json').read_text())
    accepted = json.loads((base/'acceptance.json').read_text())
    with (base/'samples.tsv').open() as handle:
        samples = list(csv.DictReader(handle, delimiter='\t'))
    if ([row['sample'] for row in samples] != list(SAMPLES) or
        [row['run'] for row in samples] != ['SRR27034834', 'SRR27034830'] or
        report.get('status') != 'completed' or report.get('samples') != 2 or
        report.get('study') != '24-Cell-rerun-GSE224128' or
        accepted.get('status') != 'passed' or accepted.get('products') != len(report['outputs'])):
        raise ValueError('Cell24 cache is not the accepted PMN two-library revision')
    for item in report['outputs']:
        path = base/'cohort'/item['path']
        if path.stat().st_size != item['bytes'] or sha256(path) != item['sha256']:
            raise ValueError('Cell24 accepted output checksum changed: '+item['path'])
    identity = json.loads((base/'cohort/glycorna-identification.json').read_text())
    families = identity['prefilter_families']
    if (identity.get('policy') != POLICY or len(families) != 1 or
        families[0]['libraries'] != list(SAMPLES) or families[0]['species'] != 'mouse' or
        families[0]['library_count'] != 2 or families[0]['total_count_gt'] != 60):
        raise ValueError('Cell24 accepted cache has a different sample/filter policy')
