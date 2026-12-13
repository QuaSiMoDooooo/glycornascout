"""Select one source record per exact sequence in the author's record order."""
from __future__ import annotations

import csv
from pathlib import Path

POLICY = 'cell24-first-sequence-representative-v1'
DESCRIPTION = ('One representative per exact sequence: first ncRNA record in manifest '
               'sample and alignment order, then genome; counts remain sequence based')


def representatives(native, samples, sequences, preferred=None):
    """Retain one complete annotation, never combine names or positions across RNAs.

    The author processes ncRNA SAMs before genome SAMs, samples in manifest
    order, then keeps the first row when collapsing the isoform table by sequence.
    Historical web jobs retain the first SAM record per sample in their TSVs.
    A saved cohort representative is authoritative when one already exists.
    """
    wanted = set(sequences)
    preferred = preferred or {}
    selected = {}
    for sample in samples:
        path = Path(native)/'samples'/sample/'sequence-annotations.tsv'
        with path.open(encoding='utf-8', newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                seq = row['sequence']
                if seq not in wanted:
                    continue
                if row['stage'] not in {'ncrna', 'genome'}:
                    raise ValueError('Unknown Cell24 alignment stage')
                if row['stage'] == 'ncrna' and '__' not in row['RNAname']:
                    raise ValueError('ncRNA reference ID lacks its RNA-type prefix: '+row['RNAname'])
                if seq in preferred and (row['RNAname'], row['stage']) != preferred[seq]:
                    continue
                previous = selected.get(seq)
                if previous is None or (previous['stage'] == 'genome' and row['stage'] == 'ncrna'):
                    selected[seq] = dict(row, source_sample=sample,
                        RNAtype=row['RNAname'].split('__', 1)[0] if row['stage']=='ncrna' else 'Genome')
    missing = wanted-set(selected)
    if samples and missing:
        raise ValueError(f'Cell24 representative annotations missing for {len(missing)} sequences')
    return selected
