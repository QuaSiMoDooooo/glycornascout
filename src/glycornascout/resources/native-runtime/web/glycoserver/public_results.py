#!/usr/bin/env python3
# Purpose: Project result identifiers into stable public labels without changing native outputs
# Created: 2026-12-01
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Build user-download projections that do not expose generated reference keys."""
from __future__ import annotations

import copy
import csv
import io
import json
import math
from pathlib import Path
import re
import tarfile
import tempfile
from typing import BinaryIO

from .effect_size import evidence_effect, finite_effect
from .result_annotations import (
    annotations_for_display, _public_reference_interval, _public_reference_label,
    _public_rna_name,
)


INTERNAL_REFERENCE = re.compile(
    r'(?<![A-Za-z0-9.-])([A-Za-z0-9_.-]+(?:__[A-Za-z0-9_.-]+)?__(?:(?:span|source)_[A-Fa-f0-9]{12,64}|locus\d+))(?![A-Za-z0-9])',
    re.IGNORECASE,
)
INTERNAL_CANDIDATE = re.compile(
    r'(?<![A-Za-z0-9])(?:SEQ|RNA|sequence|sha256)[_:-][A-Fa-f0-9]{16,64}(?![A-Za-z0-9])',
    re.IGNORECASE,
)
PRIVATE_ANNOTATION_FIELDS = {'source_sha256', 'input_signature', 'version'}
CANDIDATE_ANNOTATION_FIELDS = (
    'genomic_intervals', 'location_assemblies', 'reference_intervals',
    'reference_location_kind', 'sequence_length', 'sequence_lengths', 'length_basis',
    'location_status', 'location_reason',
)
PRIVATE_FIELD = re.compile(
    r'sha-?256|checksum|digest|hash|fingerprint|input_signature|pipeline_version|workflow_revision|snapshot|'
    r'reference_revision|contract_version|schema_version|source_sha256|provenance',
    re.IGNORECASE,
)
EFFECT_FIELD = re.compile(r'^(?:fold|(?:ratio_|model_|delta_)?log2fc|log2foldchange|logfc|logor)(?:$|_)',
                          re.IGNORECASE)
PUBLIC_ID_MARKER = re.compile(
    r'original_(?:name|id):|__(?:(?:span|source)_[A-Fa-f0-9]{12,64}|locus\d+)$|'
    r'^(?:mRNA|lncRNA|snRNA|snoRNA|miRNA|tRNA|rRNA|misc_RNA|ncRNA|repeat|'
    r'precursor_RNA|antisense_RNA|sRNA|SRP_RNA)(?:__|\|)',
    re.IGNORECASE,
)


def public_reference_id(value: str) -> str:
    """Return the source accession without compiler-only wrappers."""
    return _public_reference_label(value)


def redact_text(value: str, candidate_ids: dict[str, str] | None = None) -> str:
    candidate_ids = candidate_ids or {}
    text = str(value)
    text = INTERNAL_REFERENCE.sub(lambda match: public_reference_id(match.group(1)), text)
    # Descriptions may still contain a compiled miRBase wrapper in historical
    # native result members. Normalize only the declared marker, preserving all
    # other scientific text.
    if PUBLIC_ID_MARKER.search(text):
        text = _public_rna_name(text)
    text = INTERNAL_CANDIDATE.sub(lambda match: candidate_ids.get(match.group(), 'Candidate'), text)
    return text


def public_annotation_document(payload: dict) -> dict:
    """Return a downloadable annotation file with candidate aliases and public source labels."""
    original = payload.get('candidates') or {}
    candidate_ids = {key: f'Candidate-{index:06d}'
                     for index, key in enumerate(original, start=1)}
    candidates = {}
    for internal_id, annotation in original.items():
        public_id = candidate_ids[internal_id]
        row = copy.deepcopy(annotation)
        row['rna_id'] = public_id
        row['candidate_id'] = public_id
        row = _redact_nested(row, candidate_ids)
        for field in ('reference_ids', 'alternate_reference_ids', 'reference_source_ids'):
            row[field] = [public_reference_id(value) for value in row.get(field, [])]
        candidates[public_id] = row
    result = {key: value for key, value in payload.items()
              if key not in PRIVATE_ANNOTATION_FIELDS and key != 'candidates'}
    result['candidates'] = candidates
    return _redact_nested(result, candidate_ids)


def _public_native_evidence(value):
    """Normalize numeric tokens from older native tables before JSON export."""
    if isinstance(value, list):
        return [_public_native_evidence(item) for item in value]
    if isinstance(value, dict):
        return {key: (None if key != 'fold_change_status' and EFFECT_FIELD.match(key) and finite_effect(item) is None
                      else _public_native_evidence(item)) for key, item in value.items()}
    return None if isinstance(value, float) and not math.isfinite(value) else value


def public_evidence_fields(row):
    """Resolve the canonical effect and normalize legacy native evidence."""
    projected = dict(row)
    source = row.get('native_result')
    try:
        native = json.loads(source) if source else None
    except (TypeError, ValueError):
        native = None
    if 'log2fc' in row:
        if str(row.get('fold_change_status') or '').strip().casefold() == 'not_applicable':
            value, state = None, 'not_applicable'
        else:
            value, state = evidence_effect(row, native if native is not None else {})
        if value is None:
            projected['log2fc'] = ''
        elif finite_effect(row['log2fc']) != value:
            projected['log2fc'] = str(value)
        projected['fold_change_status'] = state
    for key, value in row.items():
        if key not in {'log2fc', 'fold_change_status'} and EFFECT_FIELD.match(key) and finite_effect(value) is None:
            projected[key] = ''
    if native is not None:
        safe = _public_native_evidence(native)
        if isinstance(safe, dict) and 'fold_change_status' in projected:
            safe['fold_change_status'] = projected['fold_change_status']
        projected['native_result'] = json.dumps(safe, ensure_ascii=False, allow_nan=False)
    return projected


def _redact_nested(value, candidate_ids):
    if isinstance(value, str):
        return redact_text(value, candidate_ids)
    if isinstance(value, list):
        return [_redact_nested(item, candidate_ids) for item in value]
    if isinstance(value, dict):
        return {redact_text(key, candidate_ids): _redact_nested(item, candidate_ids)
                for key, item in value.items() if not PRIVATE_FIELD.search(key)}
    return value


def public_reference_content(value):
    """Remove generated reference suffixes while retaining internal join keys."""
    if isinstance(value, str):
        text = INTERNAL_REFERENCE.sub(lambda match: public_reference_id(match.group(1)), value)
        if ('original_name:' in text or 'original_id:' in text or '__span_' in text
                or '__source_' in text or re.search(r'__locus\d+', text)):
            return _public_rna_name(text)
        return text
    if isinstance(value, list):
        return [public_reference_content(item) for item in value]
    if isinstance(value, dict):
        projected = {}
        for key, item in value.items():
            if key == 'rna_name' and isinstance(item, str):
                projected[key] = _public_rna_name(item)
            elif key == 'alternate_rna_names' and isinstance(item, list):
                projected[key] = [_public_rna_name(name) for name in item]
            elif key in {'reference_ids', 'alternate_reference_ids', 'reference_source_ids'} and isinstance(item, list):
                projected[key] = [_public_reference_label(identifier) for identifier in item]
            elif key == 'reference_intervals' and isinstance(item, list):
                projected[key] = [_public_reference_interval(interval) for interval in item]
            else:
                projected[public_reference_content(key)] = public_reference_content(item)
        return projected
    return value


def public_json_document(payload: dict) -> dict:
    """Remove internal fingerprints and generated IDs from a downloadable JSON result."""
    return _redact_nested(payload, {})


def _read_tsv(path: Path):
    with path.open(encoding='utf-8', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def public_result_table(directory: Path, design: dict, name: str) -> BinaryIO:
    """Return a temporary TSV projection with joinable public candidate labels."""
    result_dir = Path(directory) / 'analysis/result'
    if name == 'evidence.tsv':
        from .cell21_statistics import evidence_path
        source = evidence_path(directory, design)
    else:
        source = result_dir / name
    candidate_path = result_dir / 'candidates.tsv'
    annotations = annotations_for_display(directory, design) if design.get('pipeline_id') else {}
    grouping = None
    if name == 'evidence.tsv' and design.get('samples'):
        from .result_groups import evidence_groups
        grouping = evidence_groups(design)
    candidate_aliases = {}
    for row in _read_tsv(candidate_path):
        key = row.get('candidate_id') or row.get('rna_id') or ''
        if key and key not in candidate_aliases:
            candidate_aliases[key] = f'Candidate-{len(candidate_aliases) + 1:06d}'
    output = tempfile.SpooledTemporaryFile(max_size=8 * 1024 * 1024, mode='w+b')
    text_output = io.TextIOWrapper(output, encoding='utf-8', newline='', write_through=True)
    with source.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fieldnames = [field for field in (reader.fieldnames or []) if not PRIVATE_FIELD.search(field)]
        include_effect = name == 'evidence.tsv' and 'log2fc' in fieldnames
        if include_effect and 'fold_change_status' not in fieldnames:
            fieldnames.insert(fieldnames.index('log2fc') + 1, 'fold_change_status')
        include_annotations = name == 'candidates.tsv' and 'rna_id' in fieldnames
        if include_annotations:
            fieldnames.extend(field for field in CANDIDATE_ANNOTATION_FIELDS if field not in fieldnames)
        if grouping:
            fieldnames.extend(field for field in ('comparison', 'scope') if field not in fieldnames)
        writer = csv.DictWriter(text_output, fieldnames=fieldnames, delimiter='\t',
                                lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        for source_row in reader:
            projected_rows = grouping.project_many(source_row) if grouping else [source_row]
            for row in projected_rows:
                original_candidate = row.get('candidate_id') or ''
                original_rna = row.get('rna_id') or ''
                if original_candidate in candidate_aliases:
                    row['candidate_id'] = candidate_aliases[original_candidate]
                annotation = (annotations.get(original_candidate) or
                              annotations.get(original_rna) or {})
                if name == 'candidates.tsv':
                    references = annotation.get('reference_ids') or []
                    public_id = references[0] if references else annotation.get('rna_name') or ''
                    if public_id and public_id != 'Not annotated':
                        row['rna_id'] = public_reference_id(public_id)
                    elif original_rna in candidate_aliases:
                        row['rna_id'] = candidate_aliases[original_rna]
                    if annotation.get('rna_name') and annotation['rna_name'] != 'Not annotated':
                        row['description'] = annotation['rna_name']
                    if include_annotations and annotation:
                        for field in CANDIDATE_ANNOTATION_FIELDS:
                            value = annotation.get(field)
                            if field == 'genomic_intervals' and row.get('annotation_locus'):
                                # A site row already identifies its RNA occurrence.
                                value = row['annotation_locus']
                            if isinstance(value, list):
                                value = ' | '.join(map(str, value))
                            row[field] = value if value is not None else ''
                if name == 'evidence.tsv':
                    row = public_evidence_fields(row)
                if row.get('native_result'):
                    try:
                        parsed = json.loads(row['native_result'])
                    except (TypeError, ValueError):
                        pass
                    else:
                        row['native_result'] = json.dumps(
                            _redact_nested(_public_native_evidence(parsed), candidate_aliases),
                            ensure_ascii=False, allow_nan=False)
                row = {key: redact_text(value, candidate_aliases) for key, value in row.items()
                       if key in fieldnames}
                writer.writerow(row)
    text_output.flush()
    text_output.detach()
    output.seek(0)
    return output


def public_native_archive(path: Path, candidate_path: Path) -> BinaryIO | None:
    """Redact generated IDs and internal fingerprints from textual native members."""
    aliases = {}
    for row in _read_tsv(candidate_path):
        key = row.get('candidate_id') or row.get('rna_id') or ''
        if key and key not in aliases:
            aliases[key] = f'Candidate-{len(aliases) + 1:06d}'
    result = tempfile.SpooledTemporaryFile(max_size=8 * 1024 * 1024, mode='w+b')
    changed = False
    text_suffixes = {'.tsv', '.csv', '.json', '.txt', '.yaml', '.yml', '.log'}
    try:
        with tarfile.open(path, 'r:gz') as source, tarfile.open(fileobj=result, mode='w:gz') as target:
            for member in source:
                if not member.isfile():
                    target.addfile(member)
                    continue
                stream = source.extractfile(member)
                if stream is None:
                    target.addfile(member)
                    continue
                suffix = Path(member.name).suffix.casefold()
                if suffix not in text_suffixes:
                    target.addfile(member, stream)
                    continue
                spool = tempfile.SpooledTemporaryFile(max_size=8 * 1024 * 1024, mode='w+b')
                size = 0
                if suffix == '.json':
                    raw = stream.read()
                    try:
                        value = json.loads(raw.decode('utf-8'))
                    except (ValueError, UnicodeDecodeError):
                        updated = redact_text(raw.decode('utf-8', errors='replace'), aliases).encode('utf-8')
                    else:
                        updated = (json.dumps(_redact_nested(value, aliases), ensure_ascii=False,
                                              indent=2) + '\n').encode('utf-8')
                    changed = changed or updated != raw
                    spool.write(updated)
                    size = len(updated)
                elif suffix in {'.tsv', '.csv'}:
                    delimiter = '\t' if suffix == '.tsv' else ','
                    text_in = io.TextIOWrapper(stream, encoding='utf-8', errors='replace', newline='')
                    text_out = io.TextIOWrapper(spool, encoding='utf-8', newline='', write_through=True)
                    reader = csv.reader(text_in, delimiter=delimiter)
                    writer = csv.writer(text_out, delimiter=delimiter, lineterminator='\n')
                    header = next(reader, [])
                    keep = [index for index, field in enumerate(header) if not PRIVATE_FIELD.search(field)]
                    changed = changed or len(keep) != len(header)
                    projected_header = [redact_text(header[index], aliases) for index in keep]
                    changed = changed or any(projected_header[column] != header[index]
                                             for column, index in enumerate(keep))
                    writer.writerow(projected_header)
                    for row in reader:
                        projected = [redact_text(row[index], aliases) if index < len(row) else ''
                                     for index in keep]
                        changed = changed or any(index < len(row) and projected[column] != row[index]
                                                 for column, index in enumerate(keep))
                        writer.writerow(projected)
                    text_out.flush()
                    text_out.detach()
                    text_in.detach()
                    size = spool.tell()
                else:
                    while line := stream.readline():
                        decoded = line.decode('utf-8', errors='replace')
                        key = decoded.split(':', 1)[0].strip().lstrip('#').strip()
                        if suffix in {'.yaml', '.yml'} and PRIVATE_FIELD.search(key):
                            changed = True
                            continue
                        updated = redact_text(decoded, aliases).encode('utf-8')
                        changed = changed or updated != line
                        spool.write(updated)
                        size += len(updated)
                info = copy.copy(member)
                info.size = size
                spool.seek(0)
                target.addfile(info, spool)
                spool.close()
            target.close()
        if not changed:
            result.close()
            return None
        result.seek(0)
        return result
    except Exception:
        result.close()
        raise
