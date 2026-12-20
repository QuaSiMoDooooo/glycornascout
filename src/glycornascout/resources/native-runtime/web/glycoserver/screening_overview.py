# Purpose: Summarize the recorded screening evidence for interactive Results plots
# Created: 2026-12-07
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Build a task-scoped, read-only presentation of the saved screening output."""
from collections import Counter, defaultdict
from contextlib import closing
import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import sqlite3
import tempfile

from .comparison_status import merge as merge_comparison_status
from .effect_size import finite_effect, reported_effect
from .result_groups import comparison_plan, evidence_groups, public_samples, surface_tag


LOG = logging.getLogger(__name__)
VERSION = 3
POINT_LIMIT = 20_000
GRID = 65
FLOOR = Decimal('2.2e-16')


def table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    suffix = path.with_suffix('').suffix if path.suffix == '.gz' else path.suffix
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream, delimiter=',' if suffix == '.csv' else '\t')


def probability(value):
    try:
        p = Decimal(str(value))
    except InvalidOperation:
        return None, None
    if not p.is_finite() or not 0 <= p <= 1:
        return None, None
    height = -math.log10(float(max(p, FLOOR)))
    return height, '< 2.2e-16' if p < FLOOR else str(p)


def gate(metric, operator, value, *, axis=None, transform=None):
    result = dict(metric=metric, operator=operator, value=value)
    number = finite_effect(value)
    if axis and number is not None:
        coordinate = transform(number) if transform else number
        result.update(axis=axis, coordinate=coordinate)
    return result


def native_cohorts(directory, design):
    from .group_runtime import _safe_ids, group_designs
    root = directory / 'analysis/native/cohort'
    links = root / 'groups'
    if links.is_dir():
        groups = [group for group, _ in group_designs(design)]
        return {group: links / key for group, key in zip(groups, _safe_ids(groups), strict=True)}
    return defaultdict(lambda: root)


def _source(cohort, glob, predicate=lambda path: True):
    files = sorted({p.resolve() for p in cohort.glob(glob) if p.is_file() and predicate(p)})
    return files[0] if len(files) == 1 else None


def _candidate_links(directory, design):
    """Index saved final identities by group and each assay's native feature key."""
    result = directory / 'analysis/result'
    candidates = list(table(result / 'candidates.tsv'))
    pid = design['pipeline_id']
    by_id = {row['candidate_id']: row for row in candidates}
    links = {}
    if pid == 'cell21':
        from .cell21_statistics import source_feature
        sites = {row['site_id']: row for row in table(
            directory / 'analysis/native/cohort' / design['species'] / 'enriched-source-sites.tsv')}
        for row in candidates:
            site = sites.get(row.get('source_site_id'))
            if site:
                links.setdefault((site['cohort'], source_feature(site)), (row['rna_id'], row.get('locus')))
        return links
    group_map = evidence_groups(design)
    if not (result / 'evidence.tsv').is_file():
        return links
    parents = {}
    if pid == 'cell24':
        from .result_annotations import annotations_for_display
        try:
            parent_data = annotations_for_display(directory, design)
            parents = {key: value.get('reference_ids', [None])[0]
                       for key, value in parent_data.items() if value.get('reference_ids')}
        except (OSError, ValueError, TypeError, KeyError):
            LOG.info('Cell24 parent annotations unavailable for screening overview')
    for raw in table(result / 'evidence.tsv'):
        row = by_id.get(raw['candidate_id'])
        if row is None:
            continue
        identity = row.get('rna_id') or row['candidate_id']
        feature = row.get('sequence') if pid == 'cell24' else identity
        if not feature:
            continue
        label = parents.get(identity) or parents.get(row['candidate_id'])
        for evidence in group_map.project_many(raw):
            group = evidence.get('group_id')
            if not group:
                continue
            if pid == 'cell24':
                native_data = json.loads(evidence.get('native_result') or '{}')
                comparison = native_data.get('comparison')
                links[(group, feature, '')] = label or identity
                keys = str(native_data.get('capture_samples') or comparison or '').split(';')
                for key in keys:
                    links[(group, feature, key)] = label or identity
            else:
                links[(group, feature)] = identity
                if pid == 'scoops':
                    links[(group, row['candidate_id'])] = identity
    return links


def _points(path, *, identity, x, y, selected, link, predicate=lambda row: True, ratio=False):
    if path is None:
        return
    for row in table(path):
        if not predicate(row):
            continue
        name = row.get(identity) or row.get('gene_id') or row.get('gene') or row.get('feature_id')
        if not name:
            continue
        if ratio:
            effect, state = reported_effect(row.get(x), status=row.get('fold_change_status'),
                                             numerator=row.get('purified_RPM'), denominator=row.get('input_RPM'))
        else:
            effect, state = reported_effect(row.get(x), status=row.get('fold_change_status'))
        if y == 'min_normalized_scoops':
            height, reported = finite_effect(row.get(y)), None
        else:
            height, reported = probability(row.get(y))
        candidate, target = selected(row, name), link(row, name)
        yield (name, effect, height, reported, state, int(candidate), target, None)


def _cell21_points(cohort, result, species, group, links):
    tested = result / 'rt-stop-statistics.tsv.gz'
    source = cohort / species / 'all-rtstop-sites.tsv'
    if not (tested.is_file() and source.is_file()):
        return
    from .cell21_statistics import source_feature
    effects = {source_feature(row): row['log2FC'] for row in table(source) if row['cohort'] == group}
    for row in table(tested):
        if row['group_id'] != group:
            continue
        name = row['feature_id']
        x, state = reported_effect(effects.get(name))
        y, value = probability(row.get('fdr'))
        target, locus = links.get((group, name), (None, None))
        yield (name, x, y, value, state, int(bool(target)), target,
               json.dumps(dict(locus=locus)) if locus else None)


def _threshold_points(path, samples, group, links, pid, threshold, column_counts):
    if path is None:
        return
    identity = 'transcript_id' if pid == 'amour' else 'feature_id'
    for row in table(path):
        values = {}
        for sample in samples:
            name = sample['sample_id']
            value = finite_effect(row.get(name, row.get(sample.get('run_id'))))
            if value is not None and value >= 0:
                values[name] = value
                if threshold is not None and value > threshold:
                    column_counts[name] += 1
        if identity not in row:
            raise ValueError('Screening matrix is missing the native feature column')
        name = row[identity]
        maximum = max(values.values()) if len(values) == len(samples) and values else None
        target = links.get((group, name))
        category = name.split('|', 1)[0] if pid != 'amour' and '|' in name else None
        yield (name, maximum, None, None, 'finite' if maximum is not None else 'unavailable',
               int(bool(target)), target, json.dumps(dict(category=category, measurements=values)))


def _scoops_points(cohort, group, links):
    statistics = cohort / 'csrna/transcripts.tsv'
    if not statistics.is_file():
        return
    minima = {}
    normalization = cohort / 'csrna/normalization.json'
    matrix = cohort / 'scoops.counts.tsv'
    if normalization.is_file() and matrix.is_file():
        meta = json.loads(normalization.read_text(encoding='utf-8'))
        factors = dict(zip(meta['samples'], meta['library_factors'], strict=True))
        names = meta['groups'][group]['SCOOPS']
        minima = {row['feature_id']: min(round(float(row[name])) / factors[name] for name in names)
                  for row in table(matrix)}
    for row in table(statistics):
        if row['group_id'] != group:
            continue
        name = row['transcript_id']
        x, state = reported_effect(row.get('log2FC'), status=row.get('fold_change_status'))
        y = finite_effect(row.get('min_normalized_scoops'))
        target = links.get((group, name))
        yield (name, x, y if y is not None else minima.get(name), None, state, int(bool(target)), target, None)


def _panel_sources(directory, design, links):
    pid, species = design['pipeline_id'], design['species']
    cohorts = native_cohorts(directory, design)
    params = design.get('analysis_parameters') or {}
    saved_samples = public_samples(design)
    plan = merge_comparison_status(comparison_plan(design), directory)
    group_order = {group: index for index, group in enumerate(dict.fromkeys(
        sample.get('group_id') for sample in saved_samples))}
    for comparison in sorted(plan, key=lambda row: group_order.get(row['group'], len(group_order))):
        group, name = comparison['group'], comparison['name']
        cohort = cohorts[group]
        samples = [sample for sample in saved_samples if sample.get('group_id') == group]
        meta = dict(group=group, name=name, method=comparison['method'],
                    design_status=comparison.get('design_status', comparison['status']),
                    sample_ids=comparison['sample_ids'], unit='RNA', kind='volcano',
                    x_label='log₂FC', y_label='−log₁₀(FDR)', rules=[], sample_pass_counts={})
        if comparison.get('runtime_status'):
            meta['runtime_status'] = comparison['runtime_status']
        if comparison.get('reason'):
            meta['reason'] = comparison['reason']
        if comparison.get('filter_rule'):
            meta['notes'] = [comparison['filter_rule']]
        rules = meta['rules']
        x, y, identity = 'log2FoldChange', 'padj', 'feature_id'
        source = None
        predicate = lambda row: True
        target = lambda row, feature: links.get((group, feature))
        selected = lambda row, feature: target(row, feature) is not None

        def probability_gate(metric, key):
            return gate(metric, '<', params.get(key), axis='y', transform=lambda value: probability(value)[0])

        if pid == 'cell21':
            meta.update(unit='RT-stop source site', x_label='RT-stop RPM log₂FC')
            rules.append(gate('RT-stop RPM log₂FC', '>', params.get('log2fc_strict_threshold'), axis='x'))
            meta.setdefault('notes', []).append('FDR reports site test evidence. The RPM effect and native replicate and annotation rules determine candidate calls.')
            yield meta, _cell21_points(cohort, directory / 'analysis/result', species, group, links)
            continue
        if pid == 'surface':
            el4 = set(comparison['sample_ids']) == {'A', 'B'}
            profile = 'el4' if el4 else 'pbmc'
            suffix = '_B_enriched_all.tsv' if el4 else '_DESeq2_all.tsv'
            path = cohort / (surface_tag(species, group) + suffix)
            source = path if path.is_file() else None
            identity = 'gene_id' if el4 else 'gene'
            meta['unit'] = 'Gene'
            rules.extend((gate('log₂FC', '>', params.get(profile + '_log2fc'), axis='x'),
                          probability_gate('FDR', profile + '_alpha')))
        elif pid == 'merr':
            small = 'control_enriched' in comparison['sample_ids']
            source = _source(cohort, '**/*.deseq2.tsv',
                             lambda path: path.name.startswith((group + '.', group + '_')))
            identity = 'GeneID'
            meta['unit'] = 'Gene'
            y = 'pvalue' if small else 'padj'
            rules.extend((gate('log₂FC', '>', params.get('small_log2fc' if small else 'total_log2fc'), axis='x'),
                          probability_gate('P-value' if small else 'FDR', 'p_value' if small else 'fdr')))
        elif pid == 'ont':
            source = _source(cohort, f'*/edger/edgeR_transcript_{group}_nonzero.tsv')
            x, y = 'logFC', 'FDR'
            meta['unit'] = 'Transcript'
            rules.extend((gate('log₂FC', '>', params.get('log2fc'), axis='x'), probability_gate('FDR', 'fdr')))
        elif pid == 'ev':
            source = _source(cohort, f'{species}-edger/edger-results.tsv')
            y = 'pvalue'
            meta['unit'] = 'Gene'
            rules.extend((gate('log₂FC', '>', params.get('log2fc'), axis='x'), probability_gate('P-value', 'p_value')))
        elif pid == 'cell24':
            source = _source(cohort, 'small-rna-tests.tsv')
            capture = set(next((members for condition, members in comparison['sample_ids'].items()
                                if condition != 'Input'), ()))
            aliases = capture | {sample.get('run_id') for sample in samples if sample['sample_id'] in capture}
            aliases.update(condition for condition in comparison['sample_ids'] if condition != 'Input')
            predicate = lambda row: row.get('cohort') == group and (
                row.get('comparison') in aliases or bool(aliases.intersection(row.get('capture_samples', '').split(';'))))
            x, y, identity = 'ratio_log2fc', 'FDR', 'sequence'
            meta.update(unit='Exact sequence fragment', x_label='RPM log₂ ratio')

            def fragment_link(row, feature):
                return next((value for key in sorted(aliases - {None})
                             if (value := links.get((group, feature, key)))), links.get((group, feature, '')))

            target = fragment_link
            selected = lambda row, feature: (row.get('enriched', '').lower() in {'true', '1'}
                                             and row.get('RNAtype', '').casefold() != 'genome'
                                             and bool(target(row, feature)))
            rules.extend((gate('RPM fold', '≥', params.get('rpm_fold'), axis='x', transform=math.log2),
                          probability_gate('FDR', 'fdr')))
            if (rate := params.get('counts_per_library')) is not None:
                rules.append(gate('Pooled count', '>', rate * len(samples)))
            meta.setdefault('notes', []).append('Genome calls are excluded from the final candidates.')
        elif pid in {'rpal', 'vegf'}:
            if pid == 'rpal' and name == 'RT-stop sites':
                for test, label, threshold in (('total', 'Total variants', math.log(2)),
                                               ('sgidshare', 'SGID share', math.log(1.25))):
                    source = _source(cohort, f'**/*.{test}.all.csv',
                                     lambda path: ('groups' in cohort.parts or len(group_order) == 1
                                                   or path.name.startswith(group + '.')))
                    site_panel = dict(meta, name=label, unit='Reference site', x_label='Log odds ratio',
                                      rules=[gate('Log odds ratio', '>', threshold, axis='x'),
                                             gate('FDR', '<', .05, axis='y', transform=lambda value: probability(value)[0])])
                    yield site_panel, _points(source, identity='chr_pos', x='logOR', y='padj', link=lambda row, feature: None,
                                              selected=lambda row, feature: row.get('hit', '').lower() in {'true', '1'})
                continue
            if pid == 'vegf' and name == 'control vs input':
                continue
            pattern = '**/wald-all.csv' if pid == 'rpal' else f'{species}-deseq2/deseq2-combined.tsv'
            source = _source(cohort, pattern)
            base = dict(meta, unit='Transcript', name='IP vs Input' if pid == 'rpal' else 'VEGF vs Input',
                        rules=[gate('log₂FC', '>', params.get('log2fc'), axis='x'), probability_gate('FDR', 'fdr')],
                        notes=['Final candidates pass both the capture vs Input and adjusted capture vs Control rules.'])
            yield base, _points(source, identity='transcript_id', x='log2FoldChange_pI', y='padj_pI',
                                selected=selected, link=target)
            suffix = 'delta' if pid == 'rpal' else 'centered'
            adjusted = dict(base, name='Adjusted capture vs Control', x_label='Direction statistic (z)',
                            sample_ids={key: value for entry in plan if entry['group'] == group
                                        and entry['name'] != 'RT-stop sites'
                                        for key, value in entry['sample_ids'].items()},
                            rules=[gate('Direction statistic (z)', '>', 0, axis='x'), probability_gate('FDR', 'fdr')])
            yield adjusted, _points(source, identity='transcript_id', x='z_' + suffix, y='padj_' + suffix,
                                    selected=selected, link=target)
            continue
        elif pid == 'scoops':
            meta.update(kind='scatter', unit='Transcript', x_label='Corrected log₂FC',
                        y_label='Lowest corrected SCOOPS library count')
            rules.extend((gate('Corrected log₂FC', '>', params.get('log2fc'), axis='x'),
                          gate('Lowest corrected SCOOPS library count', '>', params.get('replicate_count'), axis='y')))
            meta.setdefault('notes', []).append('Library factors are estimated across all groups. Both cutoffs apply within the selected group.')
            yield meta, _scoops_points(cohort, group, links)
            continue
        elif pid in {'amour', 'spcgrna', 'tnorna'}:
            tpm = pid == 'amour'
            measure = 'TPM' if tpm else 'Count'
            source = _source(cohort, f'{species}-{group}.transcript-tpm.tsv' if tpm else 'identified-rna-counts.tsv')
            threshold = params.get('tpm' if tpm else 'minimum_count')
            totals = Counter({sample['sample_id']: 0 for sample in samples})
            meta.update(kind='histogram', unit='Transcript' if tpm else 'RNA', x_label=f'Highest library {measure}',
                        y_label='Features', sample_pass_counts=totals)
            rules.append(gate(measure, '>', threshold, axis='x', transform=math.log1p))
            yield meta, _threshold_points(source, samples, group, links, pid, threshold, totals)
            continue
        else:
            continue
        if y == 'pvalue':
            meta['y_label'] = '−log₁₀(P-value)'
        yield meta, _points(source, identity=identity, x=x, y=y, selected=selected, link=target,
                            predicate=predicate, ratio=pid == 'cell24')


def _legacy_evidence(directory, design, group):
    from .effect_size import evidence_effect
    from .cell21_statistics import evidence_path
    result = directory / 'analysis/result'
    source = evidence_path(directory, design)
    if not source.is_file():
        return
    candidates = {row['candidate_id']: row for row in table(result / 'candidates.tsv')}
    grouping = evidence_groups(design)
    observed = set()
    for raw in table(source):
        candidate = candidates.get(raw['candidate_id'])
        if candidate is None or raw.get('sample_id'):
            continue
        row = grouping.project(raw)
        name = candidate.get('sequence') if design['pipeline_id'] == 'cell24' else candidate.get('rna_id')
        if design['pipeline_id'] == 'cell21':
            row = raw
            name = raw.get('site')
        if not name or row.get('group_id') != group or name in observed:
            continue
        observed.add(name)
        x, state = evidence_effect(row)
        if x is None:
            x = finite_effect(row.get('count'))
        y, value = probability(row.get('fdr'))
        yield (name, x, y, value, state, 1, candidate.get('rna_id'), None)


def _summarize(db, panel, metadata):
    histogram = metadata['kind'] == 'histogram'
    domain = 'x IS NOT NULL' if histogram else 'x IS NOT NULL AND y IS NOT NULL'
    total, candidates, zero = db.execute(
        'SELECT COUNT(*), COALESCE(SUM(candidate),0), COALESCE(SUM(x=0),0) FROM points WHERE panel=?',
        (panel,)).fetchone()
    plotted, xmin, xmax, ymin, ymax = db.execute(
        f'SELECT COUNT(*), MIN(x), MAX(x), MIN(y), MAX(y) FROM points WHERE panel=? AND {domain}',
        (panel,)).fetchone()
    states = dict(db.execute('SELECT state,COUNT(*) FROM points WHERE panel=? GROUP BY state', (panel,)))
    metadata.update(background_count=total, plottable_count=plotted, candidate_count=candidates,
                    effect_states=states, status='available' if plotted else 'descriptive' if total else 'unavailable')
    if metadata.get('runtime_status') == 'unavailable':
        metadata['status'] = 'unavailable'
    if not total or not any(rule['value'] is not None for rule in metadata.get('rules', ())):
        metadata.pop('sample_pass_counts', None)
    if histogram and plotted:
        bins = Counter()
        high = math.log1p(xmax) or 1
        width = high / 35
        for (value, extra) in db.execute('SELECT x,extra FROM points WHERE panel=? AND x IS NOT NULL', (panel,)):
            category = json.loads(extra).get('category')
            index = min(34, int(math.log1p(value) / width)) if value else -1
            bins[('', index)] += 1
            if category:
                bins[(category, index)] += 1
        metadata.update(zero_count=zero, histogram=[
            dict(category=category, lower=index * width if index >= 0 else 0,
                 upper=(index + 1) * width if index >= 0 else 0, count=count)
            for (category, index), count in sorted(bins.items())
        ])
    elif plotted > POINT_LIMIT:
        bins = Counter()
        dx, dy = (xmax - xmin or 1) / GRID, (ymax - ymin or 1) / GRID
        for x, y, candidate in db.execute(f'SELECT x,y,candidate FROM points WHERE panel=? AND {domain}', (panel,)):
            bins[min(GRID-1, int((x-xmin)/dx)), min(GRID-1, int((y-ymin)/dy)), candidate] += 1
        metadata['density'] = [
            [xmin + (col + .5) * dx, ymin + (row + .5) * dy, count, candidate]
            for (col, row, candidate), count in sorted(bins.items())
        ]


def artifact(directory):
    return Path(directory) / 'analysis/result/screening-overview.sqlite'


def cache_artifact(runtime, directory):
    directory = Path(directory).resolve()
    inputs = [str(directory), str(VERSION)]
    for filename in ('candidates.tsv', 'evidence.tsv', 'comparison-status.json',
                     'rt-stop-statistics.tsv.gz'):
        path = directory / 'analysis/result' / filename
        if path.is_file():
            info = path.stat()
            inputs.extend((str(info.st_mtime_ns), str(info.st_size), str(info.st_ino)))
    key = hashlib.sha256('\n'.join(inputs).encode()).hexdigest()
    return Path(runtime) / 'screening-overviews' / f'{key}.sqlite'


def publish(directory, design, destination=None):
    """Publish an atomic optional plot cache, leaving the saved science files intact."""
    if not design.get('pipeline_id') or not design.get('samples'):
        return
    directory = Path(directory)
    destination = destination or artifact(directory)
    fd, tmp = tempfile.mkstemp(prefix='.screening-overview-', dir=destination.parent)
    os.close(fd)
    try:
        links = _candidate_links(directory, design)
        with closing(sqlite3.connect(tmp)) as db, db:
            db.execute(f'PRAGMA user_version={VERSION}')
            db.execute('CREATE TABLE panels (id INTEGER PRIMARY KEY, metadata TEXT NOT NULL)')
            db.execute('CREATE TABLE points (panel INTEGER, feature TEXT, x REAL, y REAL, probability TEXT, '
                       'state TEXT, candidate INTEGER, target TEXT, extra TEXT)')
            db.execute('CREATE INDEX panel_points ON points(panel)')
            for index, (metadata, points) in enumerate(_panel_sources(directory, design, links), 1):
                insert = 'INSERT INTO points VALUES (?,?,?,?,?,?,?,?,?)'
                try:
                    db.executemany(insert, ((index, *point) for point in points))
                    _summarize(db, index, metadata)
                    if (metadata['status'] == 'unavailable' and metadata['kind'] == 'volcano'
                            and metadata['unit'] != 'Reference site'
                            and (design['pipeline_id'] not in {'cell24', 'rpal', 'vegf'})):
                        db.executemany(insert, ((index, *point) for point in
                                                _legacy_evidence(directory, design, metadata['group'])))
                        total = db.execute('SELECT COUNT(*) FROM points WHERE panel=?', (index,)).fetchone()[0]
                        if total:
                            metadata.update(status='candidate_evidence', name=metadata['name'] + ' · Candidate evidence',
                                            background_count=total, candidate_count=total)
                except (OSError, ValueError, KeyError, TypeError, ArithmeticError):
                    LOG.exception('Saved screening panel could not be projected (%s)', design['pipeline_id'])
                    db.execute('DELETE FROM points WHERE panel=?', (index,))
                    metadata.update(status='unavailable')
                db.execute('INSERT INTO panels VALUES (?,?)', (index, json.dumps(metadata, allow_nan=False)))
        os.replace(tmp, destination)
    finally:
        Path(tmp).unlink(missing_ok=True)


def read(path, panel=None, *, offset=0, limit=25, evidence_only=False):
    """Read plot metadata and one bounded view of published evidence."""
    with closing(sqlite3.connect(Path(path).resolve().as_uri() + '?mode=ro', uri=True)) as db:
        if db.execute('PRAGMA user_version').fetchone()[0] != VERSION:
            return {}
        if panel is None:
            return {'panels': [dict(id=index, **{key: meta[key] for key in ('group', 'name', 'status')})
                               for index, text in db.execute('SELECT id,metadata FROM panels ORDER BY id')
                               if (meta := json.loads(text))]}
        row = db.execute('SELECT metadata FROM panels WHERE id=?', (panel,)).fetchone()
        if row is None:
            return None
        meta = json.loads(row[0])
        columns = ('feature', 'x', 'y', 'probability', 'state', 'candidate', 'target', 'extra')
        fields = ','.join(columns)
        if not evidence_only and meta['kind'] != 'histogram' and meta.get('plottable_count'):
            query = f'SELECT {fields} FROM points WHERE panel=? AND x IS NOT NULL AND y IS NOT NULL'
            if 'density' in meta:
                meta['points'] = [dict(zip(columns, point)) for point in db.execute(
                    query + ' AND candidate=1 AND target IS NOT NULL ORDER BY y DESC LIMIT 500', (panel,))]
            else:
                meta['points'] = [dict(zip(columns, point)) for point in db.execute(
                    query + ' ORDER BY candidate', (panel,))]
        meta['evidence'] = [dict(zip(columns, point)) for point in db.execute(
            f'SELECT {fields} FROM points WHERE panel=? AND rowid > ('
            'SELECT COALESCE(MIN(rowid),0) - 1 FROM points WHERE panel=?) + ? ORDER BY rowid LIMIT ?',
            (panel, panel, offset, limit))]
        for item in (*meta.get('points', []), *meta['evidence']):
            item['extra'] = json.loads(item['extra']) if item['extra'] else None
        return {'evidence': meta['evidence']} if evidence_only else meta
