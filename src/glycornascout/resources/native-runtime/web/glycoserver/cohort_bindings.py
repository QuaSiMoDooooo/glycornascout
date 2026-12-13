# Purpose: Bind parameters to executed assay adapters and actual input library counts
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
"""Bind Web parameters to the cohort adapters that actually execute."""
from __future__ import annotations

import hashlib
from pathlib import Path


def patch_native_cohort(snapshot, cfg, values):
    """Update only task-local native adapters and return SHA-256 provenance.

    ``snapshot`` is the job's ``native-template`` directory, ``cfg`` is its
    effective native configuration, and ``values`` contains validated Web
    parameter values. The source templates are never modified.
    """
    folder = Path(snapshot) / 'main' / 'src'
    study = cfg['study']
    if study == '20 GB Surface-seq':
        filename = 'surface-el4.R'
        changes = [
            ('el4_alpha', 'res_out$padj < 0.05',
             f"res_out$padj < {values['el4_alpha']}", 3),
            ('el4_log2fc', 'res_out$log2FoldChange > 1',
             f"res_out$log2FoldChange > {values['el4_log2fc']}", 2),
        ]
    elif study == '26 Nature VEGF':
        filename = 'vegf-deseq2.R'
        changes = [
            ('fdr', '< 0.05', f"< {values['fdr']}", 2),
            ('log2fc', 'log2FoldChange_pI > 0.5',
             f"log2FoldChange_pI > {values['log2fc']}", 1),
            ('actual_input_libraries',
             'stopifnot(nrow(input_meta) == 3L, !anyDuplicated(input_meta$replicate))',
             'stopifnot(nrow(input_meta) >= 2L, !anyDuplicated(input_meta$replicate))', 1),
        ]
    else:
        return []
    path = folder / filename
    if path.is_symlink():
        raise ValueError(f'Cohort adapter must be a task-local copy: {path}')
    original = path.read_text(encoding='utf-8')
    text = original
    patches = []
    for parameter, old, new, expected in changes:
        count = text.count(old)
        if count != expected:
            raise ValueError(
                f'Native cohort parameter binding changed: {study}/{filename}/'
                f'{parameter}: expected {expected} matches, found {count}')
        if old == new:
            continue
        before = hashlib.sha256(text.encode()).hexdigest()
        text = text.replace(old, new)
        patches.append(dict(parameter=parameter, file='src/' + filename,
                            matches=count, before=before,
                            after=hashlib.sha256(text.encode()).hexdigest()))
    if text != original:
        path.write_text(text, encoding='utf-8')
    return patches
