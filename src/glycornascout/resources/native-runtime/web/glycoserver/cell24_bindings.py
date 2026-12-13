# Purpose: Bind dynamic Cell24 sample support and candidate policy in job-local copies
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Bind Cell24 identification policy in an isolated job template."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from . import cell24_annotations, effect_size, probability


FISHER_SOURCE_REPLACEMENTS = (
    ('from scipy.stats import hypergeom',
     """try:
    from probability import fisher_right_log, log_bh, probability_output
    from effect_size import fold_at_least, ratio_columns
except ModuleNotFoundError:
    from glycoserver.probability import fisher_right_log, log_bh, probability_output
    from glycoserver.effect_size import fold_at_least, ratio_columns"""),
    ('    p = hypergeom.sf(a - 1, nt + ni, a + c, nt)\n    q = bh(p)',
     '    log_p = fisher_right_log(a, c, nt, ni)\n    log_q = log_bh(log_p)'),
    ("'purified_RPM', 'input_RPM', 'fold', 'pvalue'",
     "'purified_RPM', 'input_RPM', 'fold', 'ratio_log2fc', 'fold_change_status', 'pvalue'"),
    ('    fold = np.divide(rpm, inp, out=np.full(len(a), np.inf), where=inp != 0)\n'
     '    fold[(a == 0) & (c == 0)] = np.nan',
     '    ratio = ratio_columns(rpm, inp)'),
    ('input_mapped=ni, purified_RPM=rpm, input_RPM=inp, fold=fold,',
     'input_mapped=ni, purified_RPM=rpm, input_RPM=inp, **ratio,'),
    ('        pvalue=p, FDR=q, enriched=(q < fdr) & (fold >= fold_min)), index=matrix.index)',
     '        pvalue=probability_output(log_p), FDR=probability_output(log_q),\n'
     '        enriched=(log_q < np.log(fdr)) & fold_at_least(ratio, fold_min)), index=matrix.index)'),
    ('positive capture count: fold=Inf, still requires FDR; zero/zero: fold=NaN, not selected',
     'Positive capture with zero Input has an unbounded increase and still requires FDR. Both zero is undefined.'),
)


def bind_cell24_probability(folder):
    """Patch Fisher statistics in a copied delivery template, including De novo."""
    path = folder/'cell24-analysis.py'
    helpers = (probability, effect_size)
    if path.is_symlink() or any((folder / Path(module.__file__).name).is_symlink() for module in helpers):
        raise ValueError('Cell24 statistical adapter must be task-local')
    original = text = path.read_text(encoding='utf-8')
    for old, new in FISHER_SOURCE_REPLACEMENTS:
        if new in text and old not in text:
            continue
        if text.count(old) != 1:
            raise ValueError('Native Cell24 probability binding changed: ' + old.splitlines()[0])
        text = text.replace(old, new)
    compile(text, str(path), 'exec')
    for module in helpers:
        source = Path(module.__file__)
        (folder/source.name).write_bytes(source.read_bytes())
    if text != original:
        path.write_text(text, encoding='utf-8')


def patch_cell24(snapshot, cfg, values):
    """Configure the copied native Cell24 adapter without external benchmarks.

    Counts remain pooled over the actual libraries of each species. This
    Bind per-library support, candidate gates and the author's representative
    annotation rule in the copied source. External source files stay read-only.
    """
    if cfg.get('study') != '24-Cell-rerun-GSE224128':
        return []
    coefficient = values.get('counts_per_library', 30)
    fdr = values.get('fdr', .05)
    fold = values.get('rpm_fold', 4)
    for name, value in [('counts_per_library', coefficient), ('fdr', fdr), ('rpm_fold', fold)]:
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f'Invalid Cell24 {name}')
    if coefficient < 0 or coefficient != int(coefficient) or not 0 < fdr <= 1 or fold < 1:
        raise ValueError('Invalid Cell24 identification policy')
    coefficient = int(coefficient)
    folder = Path(snapshot) / 'main'
    path = folder / 'src/cell24-analysis.py'
    settings_path = folder / 'config/cell24-identification.json'
    if path.is_symlink() or settings_path.is_symlink():
        raise ValueError('Cell24 adapter and settings must be task-local copies')
    original = path.read_text(encoding='utf-8')
    old_guard = """    if configured.get('counts_per_library', 30) != 30 or configured.get('FDR_strictly_less_than', .05) != .05 or configured.get('RPM_fold_at_least', 4) != 4:
        raise ValueError('Cell24 uses thirty counts per input library, FDR<0.05 and RPM fold>=4')
"""
    old_policy = '    policy = dict(counts_per_library=30, FDR_strictly_less_than=.05, RPM_fold_at_least=4)'
    new_policy = """    policy = dict(counts_per_library=configured.get('counts_per_library', 30),
                  FDR_strictly_less_than=configured.get('FDR_strictly_less_than', .05),
                  RPM_fold_at_least=configured.get('RPM_fold_at_least', 4))
    coefficient = policy['counts_per_library']
    if isinstance(coefficient, bool) or not isinstance(coefficient, (int, float)) or not np.isfinite(coefficient) or coefficient < 0 or coefficient != int(coefficient):
        raise ValueError('Cell24 counts_per_library must be a nonnegative integer')
    for field in ['FDR_strictly_less_than', 'RPM_fold_at_least']:
        value = policy[field]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            raise ValueError('Invalid Cell24 policy field: ' + field)
    if not 0 < policy['FDR_strictly_less_than'] <= 1 or policy['RPM_fold_at_least'] < 1:
        raise ValueError('Invalid Cell24 candidate thresholds')
""".rstrip()
    changes = [
        ('counts_per_library', 'def prefilter(matrix, totals, species):',
         'def prefilter(matrix, totals, species, counts_per_library=30):'),
        ('counts_per_library',
         '    """Thirty counts per supplied library; select strictly above the resulting total."""',
         '    """Select strictly above the configured count per actual species library."""'),
        ('counts_per_library', '    cutoff = 30 * n', '    cutoff = counts_per_library * n'),
        ('counts_per_library', '    metadata = dict(species=species, counts_per_library=30, libraries=list(matrix.columns),',
         '    metadata = dict(species=species, counts_per_library=counts_per_library, libraries=list(matrix.columns),'),
        ('identification_policy', old_guard, ''),
        ('identification_policy', old_policy, new_policy),
        ('counts_per_library', '        matrix, family = prefilter(matrix, totals, species)',
         "        matrix, family = prefilter(matrix, totals, species, policy['counts_per_library'])"),
        ('counts_per_library', "        prefilter='sum raw counts > 30 * supplied library count within each species',",
         "        prefilter=f\"sum raw counts > {policy['counts_per_library']} * supplied library count within each species\","),
    ]
    text = original
    patches = []
    probability_target = folder/'src/probability.py'
    if probability_target.is_symlink():
        raise ValueError('Cell24 probability helper must be task-local')
    changes.extend(('log_probability', old, new) for old, new in FISHER_SOURCE_REPLACEMENTS)
    for parameter, old, new in changes:
        count = text.count(old)
        if count != 1:
            raise ValueError(f'Native Cell24 parameter binding changed: {parameter}: expected 1 match, found {count}')
        before = hashlib.sha256(text.encode()).hexdigest()
        text = text.replace(old, new)
        patches.append(dict(parameter=parameter, file='src/cell24-analysis.py', matches=count,
                            before=before, after=hashlib.sha256(text.encode()).hexdigest()))
    start = text.index('def annotations(output, rows, sequences):')
    end = text.index('\ndef author_comparison(', start)
    replacement = '''def annotations(output, rows, sequences):
    """Collapse by exact sequence and retain the author's first representative."""
    import importlib.util
    path = Path(__file__).with_name('web_cell24_annotations.py')
    spec = importlib.util.spec_from_file_location('web_cell24_annotations', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    selected = module.representatives(output, [row['sample'] for row in rows], sequences)
    records = {seq: {key: row[key] for key in ('RNAname', 'RNAtype', 'stage')}
               for seq, row in selected.items()}
    return pd.DataFrame.from_dict(records, orient='index', columns=['RNAname', 'RNAtype', 'stage']).reindex(sequences)

'''
    before = hashlib.sha256(text.encode()).hexdigest()
    text = text[:start]+replacement+text[end:]
    old_annotation_policy = "annotation_policy='first sample in manifest, ncRNA preferred over genome; first reported alignment per query'"
    if text.count(old_annotation_policy) != 1:
        raise ValueError('Native Cell24 annotation policy binding changed')
    text = text.replace(old_annotation_policy, 'annotation_policy='+repr(cell24_annotations.DESCRIPTION))
    helper = Path(cell24_annotations.__file__)
    helper_target = folder/'src/web_cell24_annotations.py'
    if helper_target.is_symlink():
        raise ValueError('Cell24 representative helper must be task-local')
    helper_target.write_bytes(helper.read_bytes())
    patches.append(dict(parameter=cell24_annotations.POLICY, file='src/cell24-analysis.py',
                        before=before, after=hashlib.sha256(text.encode()).hexdigest(),
                        helper='src/web_cell24_annotations.py',
                        helper_sha256=hashlib.sha256(helper_target.read_bytes()).hexdigest()))
    # Reject old absolute pooled-count policies even when provided through cfg.
    settings = json.loads(settings_path.read_text(encoding='utf-8'))
    settings.update(cfg.get('cell24_identification', {}))
    if 'prefilter' in settings or 'prefilter_total_counts_strictly_greater_than' in settings:
        raise ValueError('Replace old Cell24 prefilter settings with counts_per_library')
    settings.update(counts_per_library=coefficient, FDR_strictly_less_than=fdr,
                    RPM_fold_at_least=fold, author_benchmark=None,
                    annotation_policy=cell24_annotations.POLICY)
    settings_text = json.dumps(settings, ensure_ascii=False, indent=2) + '\n'
    before_settings = hashlib.sha256(settings_path.read_bytes()).hexdigest()
    compile(text, str(path), 'exec')
    probability_target.write_bytes(Path(probability.__file__).read_bytes())
    effect_target = folder/'src/effect_size.py'
    if effect_target.is_symlink():
        raise ValueError('Cell24 effect helper must be task-local')
    effect_target.write_bytes(Path(effect_size.__file__).read_bytes())
    path.write_text(text, encoding='utf-8')
    settings_path.write_text(settings_text, encoding='utf-8')
    cfg.update(cell24_identification=settings, cell24_author_benchmark=None,
               cell24_identification_file=str(settings_path.resolve()))
    patches.append(dict(parameter='cell24_identification', file='config/cell24-identification.json',
                        before=before_settings,
                        after=hashlib.sha256(settings_text.encode()).hexdigest()))
    return patches
