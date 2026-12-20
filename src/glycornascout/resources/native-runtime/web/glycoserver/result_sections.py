"""Summarize the per-file result sections shown on the Results page."""
from __future__ import annotations

import csv
import io
import json
import re
from collections import Counter
from functools import lru_cache
from pathlib import Path

from . import result_alignment
from .effect_size import evidence_effect, finite_effect
from .result_groups import EvidenceGroups, JOINT_LABEL, JOINT_SCOPE, comparison_plan, condition_groups, public_samples
from .result_index import LARGE_RESULT_BYTES, saved_summary
from .sample_schema import CONDITION_ALIASES, REPLICATE_NUMBER, RESULT_COLUMNS, scoops_public_sample

_HIDDEN_SAMPLE_COLUMN = re.compile(
    r'^(?:'
    r'run(?:[_-].*)?|species(?:[_-].*)?|assay(?:[_-].*)?|cohort(?:[_-].*)?|library_structure|'
    r'sample_source|source(?:[_-].*)?|fastq(?:\d.*)?|read[12](?:[_-].*)?|filename|original_filename|stored_name|'
    r'file(?:[_-].*)?|path(?:[_-].*)?|slot_id|template_role|paired_end|'
    r'parsed_sample_key|sample_key|internal(?:[_-].*)?'
    r')$',
    re.IGNORECASE,
)
_INTERNAL_FINGERPRINT = re.compile(
    r'^(?:(?:SEQ|RNA|sequence|sha256)[_:-])?[A-Fa-f0-9]{16,}$',
    re.IGNORECASE,
)
_INTERNAL_COLUMN = re.compile(
    r'sha-?256|checksum|digest|hash|fingerprint|pipeline_version|workflow_revision|'
    r'reference_revision|contract_version|schema_version|provenance',
    re.IGNORECASE,
)
_DEFAULT_SAMPLE_FIELDS = (
    {'key': 'sample_id', 'label': 'Sample', 'required': True, 'visible_in_results': True},
    {'key': 'group_id', 'label': 'Group', 'required': False, 'visible_in_results': True},
    {'key': 'condition', 'label': 'Condition', 'required': True, 'visible_in_results': True},
    {'key': REPLICATE_NUMBER, 'label': 'Replicate', 'visible_in_results': True},
)
_DEFAULT_SAMPLE_COLUMNS = tuple(field['key'] for field in _DEFAULT_SAMPLE_FIELDS)
_SAMPLE_KEY_ALIASES = {
    'sample_id': 'sample',
    'sample': 'sample_id',
    'group_id': 'group',
    'group': 'group_id',
}
_GROUP_KEYS = frozenset(('group_id', 'group'))
_REPLICATE_KEYS = frozenset(('replicate_id', 'replicate', REPLICATE_NUMBER))


def _rows(path):
    if not path.is_file():
        return None
    with path.open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def _public_column(key):
    return (bool(key) and not _HIDDEN_SAMPLE_COLUMN.fullmatch(key)
            and not _INTERNAL_COLUMN.search(key))


def _display_label(key):
    return key.replace('_', ' ').title()


def _public_sample_value(value):
    if value is None:
        return ''
    if isinstance(value, bool):
        return 'Yes' if value else 'No'
    if isinstance(value, (int, float)):
        return str(value)
    if not isinstance(value, str):
        return ''
    value = value.strip()
    return '' if _INTERNAL_FINGERPRINT.fullmatch(value) else value


def _design(job):
    design = job.get('design')
    if isinstance(design, dict) and isinstance(design.get('samples'), list):
        return design
    configuration = job.get('configuration')
    if isinstance(configuration, dict) and isinstance(configuration.get('design'), dict):
        return configuration['design']
    return design if isinstance(design, dict) else {}


def _fields(schema, pipeline_id):
    fields = schema.get('fields') if isinstance(schema, dict) else None
    if not isinstance(fields, list) or not fields:
        keys = RESULT_COLUMNS.get(pipeline_id, _DEFAULT_SAMPLE_COLUMNS)
        records = [dict(field, visible_in_results=True) for field in _DEFAULT_SAMPLE_FIELDS
                   if field['key'] in keys]
    else:
        records = []
        for field in fields:
            if isinstance(field, str):
                records.append({'key': field, 'label': field})
            elif isinstance(field, dict) and isinstance(field.get('key'), str):
                records.append(dict(field))
    if not any(field['key'] in _GROUP_KEYS for field in records):
        records.append({'key': 'group_id', 'label': 'Group', 'required': False,
                        'visible_in_results': True})
    return records


def _columns(schema, pipeline_id):
    fields = _fields(schema, pipeline_id)
    labels = {field['key']: str(field.get('label') or field['key']) for field in fields}
    requested = schema.get('result_columns') if isinstance(schema, dict) else None
    if not isinstance(requested, list) or not requested:
        requested = [field for field in fields if field.get('visible_in_results') is True]
    columns, seen = [], set()
    for item in requested:
        if isinstance(item, str):
            key, label = item, labels.get(item, _display_label(item))
        elif isinstance(item, dict) and isinstance(item.get('key'), str):
            key = item['key']
            label = str(item.get('label') or labels.get(key) or _display_label(key))
        else:
            continue
        if key in _REPLICATE_KEYS:
            key, label = REPLICATE_NUMBER, 'Replicate'
        if key in seen or not _public_column(key):
            continue
        seen.add(key)
        columns.append({'key': key, 'label': label})
    if not any(column['key'] in _GROUP_KEYS for column in columns):
        group = next(field for field in fields if field['key'] in _GROUP_KEYS)
        columns.append({'key': group['key'],
                        'label': str(group.get('label') or 'Group')})
    if REPLICATE_NUMBER not in seen:
        columns.append({'key': REPLICATE_NUMBER, 'label': 'Replicate'})
    return columns


def _public_sample_value_for_key(sample, key):
    value = _public_sample_value(sample.get(key))
    alias = _SAMPLE_KEY_ALIASES.get(key)
    return value or (_public_sample_value(sample.get(alias)) if alias else '')


def _sample_section(sample_rows, columns, pipeline_id):
    """Number the Results rows in saved order within each group and condition."""
    group_key = next(column['key'] for column in columns if column['key'] in _GROUP_KEYS)
    aliases = CONDITION_ALIASES.get(pipeline_id, {})
    counts = Counter()
    rows = []
    for row, condition in sample_rows:
        group = row.get(group_key)
        condition = 'surface' if pipeline_id == 'amour' else condition.casefold()
        key = (group, aliases.get(condition, condition).casefold())
        number = 1
        if all(key):
            counts[key] += 1
            number = counts[key]
        row[REPLICATE_NUMBER] = str(number)
        rows.append(row)
    columns = [column for column in columns if column['key'] in _GROUP_KEYS
               or any(column['key'] in row for row in rows)]
    return {'total': len(rows), 'rows': rows, 'columns': columns}


def _legacy_samples(directory, pipeline_id, *, frozen_example=False):
    if directory is None:
        return None
    directory = Path(directory)
    path = directory/'analysis/result/samples.tsv'
    if not path.is_file():
        path = directory/'native-samples.tsv'
    rows = _rows(path)
    if not rows:
        return None
    columns = _columns(None, pipeline_id)
    aliases = {
        'sample_id': ('sample_id', 'sample'),
        'group_id': ('group_id', 'group', 'cohort'),
        'condition': ('condition',),
    }
    output = []
    for source in rows:
        if pipeline_id == 'scoops':
            source = scoops_public_sample(source)
        elif pipeline_id in {'spcgrna', 'tnorna'}:
            from .sample_schema import public_sample
            source = public_sample(pipeline_id, source, frozen_example=frozen_example)
        row = {}
        for column in columns:
            key = column['key']
            if key == REPLICATE_NUMBER:
                continue
            row[key] = next((_public_sample_value(source.get(name))
                             for name in aliases.get(key, (key,))
                             if _public_sample_value(source.get(name)) != ''), '')
        output.append((row, _public_sample_value(source.get('condition'))))
    return _sample_section(output, columns, pipeline_id)


def _samples(job, directory=None):
    """Project completed-job samples, falling back for historical empty lists."""
    if 'state' in job and job.get('state') != 'completed':
        return None
    design = _design(job)
    samples = design.get('samples')
    if not isinstance(samples, list) or not samples:
        return _legacy_samples(directory, design.get('pipeline_id'),
                               frozen_example=design.get('sample_source') == 'literature-validation')
    pipeline_id = design.get('pipeline_id')
    schema = design.get('sample_schema')
    columns = _columns(schema, pipeline_id)
    rows = []
    for sample in public_samples(dict(design, samples=[item for item in samples if isinstance(item, dict)])):
        row = {}
        for column in columns:
            key = column['key']
            if key == REPLICATE_NUMBER:
                continue
            value = _public_sample_value_for_key(sample, key)
            if value != '':
                row[key] = value
        rows.append((row, _public_sample_value(sample.get('condition'))))
    return _sample_section(rows, columns, pipeline_id)


def samples_tsv(job, directory=None):
    """Return the same public sample projection as a machine-readable TSV."""
    samples = _samples(job, directory)
    if samples is None:
        return None
    output = io.StringIO(newline='')
    fieldnames = [column['key'] for column in samples['columns']]
    writer = csv.DictWriter(output, fieldnames=fieldnames, delimiter='\t',
                            lineterminator='\n', extrasaction='ignore')
    writer.writeheader()
    writer.writerows(samples['rows'])
    return output.getvalue()


def _comparisons(job, directory=None):
    if 'state' in job and job.get('state') != 'completed':
        return None
    design = _design(job)
    if not design.get('comparison_plan') and (not design.get('pipeline_id') or not design.get('samples')):
        return None
    try:
        plan = comparison_plan(design)
    except (KeyError, TypeError, ValueError):
        return None
    if directory:
        from .comparison_status import merge as merge_comparison_status
        plan = merge_comparison_status(plan, directory)
    rows = []
    for entry in plan:
        if not isinstance(entry, dict):
            continue
        condition_counts = entry.get('condition_counts') or entry.get('conditions') or {}
        sample_ids = entry.get('sample_ids') or entry.get('samples') or {}
        counts = {}
        for condition, count in condition_counts.items():
            condition_name = _public_sample_value(condition)
            if condition_name and isinstance(count, int) and not isinstance(count, bool):
                counts[condition_name] = count
        selected = {}
        for condition, names in sample_ids.items():
            condition_name = _public_sample_value(condition)
            if not condition_name or not isinstance(names, list):
                continue
            selected[condition_name] = [
                value for name in names
                if (value := _public_sample_value(name))
            ]
        row = {
            'group': _public_sample_value(entry.get('group')),
            'name': _public_sample_value(entry.get('name')),
            'method': _public_sample_value(entry.get('method')),
            'status': _public_sample_value(entry.get('status')),
            'condition_counts': counts,
            'sample_ids': selected,
        }
        for field in ('reason', 'scope', 'filter_rule', 'runtime_status'):
            if entry.get(field):
                row[field] = _public_sample_value(entry[field])
        if 'scope' not in row and design.get('pipeline_id') == 'scoops' and row['name'] == 'SCOOPS WT vs KO':
            row['scope'] = 'across_groups'
        rows.append(row)
    return {'total': len(rows), 'rows': rows}


def _qc(directory):
    rows = result_alignment.public_qc_rows(directory)
    if rows is None:
        return None
    records = [dict(sample=row.get('sample') or row.get('sample_id', ''), stage=row.get('stage', ''),
                    metrics=result_alignment.public_metrics(
                        result_alignment.qc_metrics(row.get('qc')) if 'qc' in row else row
                    ))
               for row in rows]
    return {'total': len(records), 'rows': records}

def _evidence(directory, design):
    from .cell21_statistics import STATISTICS_NOTE, evidence_path
    path = evidence_path(directory, design)
    try:
        version = path.stat()
    except FileNotFoundError:
        return None
    pid = design.get('pipeline_id')
    groups = tuple(item['name'] for item in condition_groups(design)) if pid else ()
    from .result_groups import evidence_groups
    grouping = evidence_groups(design) if pid else None
    comparison_map = tuple((group, tuple(names)) for group, names in
                           (grouping.comparisons_by_group.items() if grouping else ()))
    joint = bool(grouping and grouping.scoops_pair)
    sample_contexts = json.dumps(grouping.sample_contexts, sort_keys=True) if grouping else '{}'
    minimum_count = grouping.minimum_count if grouping else 0
    summary = _evidence_summary(path, version.st_size, version.st_mtime_ns, version.st_ino, version.st_ctime_ns,
                                pid, design.get('species'), groups, comparison_map, joint,
                                sample_contexts, minimum_count)
    return dict(summary, statistics_note=STATISTICS_NOTE) if pid == 'cell21' else summary


@lru_cache(maxsize=32)
def _evidence_summary(path, size, modified_ns, inode, changed_ns, pid, species, group_names,
                      comparison_map, joint, sample_contexts='{}', minimum_count=0):
    grouping = EvidenceGroups(pid, species, group_names, scoops_pair=joint,
                              comparisons_by_group=dict(comparison_map),
                              sample_contexts=json.loads(sample_contexts),
                              minimum_count=minimum_count) if group_names else None
    def build():
        return _read_evidence_summary(path, grouping)
    if size >= LARGE_RESULT_BYTES:
        cache = path.with_name('evidence-preview-cache.json')
        return saved_summary(cache, (size, modified_ns, inode, changed_ns, pid, species, group_names,
                                     comparison_map, joint, sample_contexts, minimum_count), build)
    return build()


def _read_evidence_summary(path, grouping=None):
    levels, groups = Counter(), Counter()
    first_rows = []
    by_group = {}
    across_groups = unassigned = 0
    with path.open(newline='', encoding='utf-8') as handle:
        rows = csv.DictReader(handle, delimiter='\t')
        for row in rows:
            projected_rows = grouping.project_many(row) if grouping else [row]
            for projected in projected_rows:
                if len(first_rows) < 20:
                    first_rows.append(projected)
                level = projected.get('evidence_level') or 'unknown'
                levels[level] += 1
                if group := projected.get('group_id'):
                    groups[group] += 1
                    if grouping and len(grouping.groups) > 1 and level == 'rna':
                        by_group.setdefault(group, set()).add(projected['candidate_id'])
                elif projected.get('scope') == JOINT_SCOPE:
                    across_groups += 1
                elif grouping:
                    unassigned += 1
    preview = []
    for row in first_rows:
        effect, effect_state = evidence_effect(row)
        preview.append({
            'candidate_id': row.get('candidate_id', ''),
            'evidence_level': row.get('evidence_level', ''),
            'group_id': row.get('group_id', ''),
            'comparison': row.get('comparison', ''),
            'scope': JOINT_LABEL if row.get('scope') == JOINT_SCOPE else '',
            'sample': row.get('sample_id') or row.get('run_id') or '',
            'condition': row.get('condition') or row.get('branch') or '',
            'count': row.get('count') or row.get('reads_enriched') or '',
            'rpm': row.get('rpm') or row.get('rpm_enriched') or '',
            'log2fc': str(effect) if effect is not None else '',
            'fold_change_status': effect_state,
            'p_value': row.get('p_value', ''),
            'fdr': row.get('fdr', ''),
            'model_log2fc': row['model_log2fc'] if finite_effect(row.get('model_log2fc')) is not None else '',
            'statistics_status': row.get('statistics_status', ''),
            'comparison_status': row.get('comparison_status', ''),
            'comparison_reason': row.get('comparison_reason', ''),
            'state': row.get('evidence_state', ''),
        })
    columns = ['Candidate', 'Level', 'Group', 'Comparison', 'Scope', 'Sample', 'Condition', 'Count / reads',
               'RPM', 'log2FC', 'P', 'FDR', 'State', 'Comparison status', 'Comparison note']
    if grouping and grouping.pipeline_id == 'cell21':
        columns.append('Model log2FC')
    return {
        'total': sum(levels.values()),
        'levels': dict(levels),
        'groups': dict(groups),
        'across_groups': across_groups,
        'unassigned': unassigned,
        'rna_candidates_by_group': ({group: len(by_group.get(group, ())) for group in grouping.groups}
                                    if grouping and grouping.pipeline_id != 'cell21'
                                    and len(grouping.groups) > 1 and not unassigned and not across_groups else {}),
        'preview': preview,
        'columns': columns,
    }


def payload(job, directory):
    directory = Path(directory)
    return {
        'samples': _samples(job, directory),
        'comparisons': _comparisons(job, directory),
        'qc': _qc(directory),
        'alignment': result_alignment.payload(directory, _design(job)),
        'evidence': _evidence(directory, _design(job)),
    }
