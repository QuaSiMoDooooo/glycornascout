#!/usr/bin/env python3
# Purpose: Run independent native groups for one uploaded literature analysis
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-21
"""Isolate native literature analyses by experimental group within one job."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import yaml


PRIVATE_KEY = re.compile(
    r'sha-?256|checksum|digest|fingerprint|input_signature|pipeline_version|'
    r'workflow_revision|snapshot|reference_revision|contract_version|schema_version|'
    r'^(?:source_record|source_record_json|source_metadata|template_role|file_key|'
    r'slot_id|parsed_sample_key|internal_key|native_key)$',
    re.IGNORECASE,
)
_CELL21_PAPERLIKE_SCHEMA = 'cell21-paperlike-repeat-trna-v1'
_CELL21_HUMAN_FILTERS = {'repeat': '30', 'trna': 'unique', 'genome': '30'}


@dataclass(frozen=True)
class GroupExecution:
    label: str
    safe_id: str
    directory: Path
    design: dict[str, Any]
    config: Path
    samples: Path
    native: Path
    result: Path


class GroupExecutionError(RuntimeError):
    def __init__(self, group: str, stage: str, message: str):
        self.group = group
        self.stage = stage
        super().__init__(f"Group '{group}' failed during {stage}: {message}")


def _ordered_groups(design: Mapping[str, Any]) -> list[tuple[str, list[dict[str, Any]]]]:
    grouped: dict[str, list[dict[str, Any]]] = {}
    for sample in design.get('samples', []):
        label = str(sample.get('group_id') or 'Unassigned').strip()
        grouped.setdefault(label, []).append(copy.deepcopy(sample))
    return list(grouped.items())


def group_designs(design: Mapping[str, Any]) -> list[tuple[str, dict[str, Any]]]:
    """Return group designs in the order their groups first appear."""
    ordered = _ordered_groups(design)
    plan = defaultdict(list)
    for entry in design.get('comparison_plan') or ():
        plan[entry['group']].append(entry)
    base = {key: value for key, value in design.items() if key not in {'samples', 'comparison_plan'}}
    result = []
    for label, samples in ordered:
        current = copy.deepcopy(base)
        current['samples'] = samples
        if 'comparison_plan' in design:
            current['comparison_plan'] = copy.deepcopy(plan[label])
        if len(ordered) > 1:
            current['group_execution'] = {'label': label, 'count': len(ordered)}
        result.append((label, current))
    return result


def requires_fanout(design: Mapping[str, Any]) -> bool:
    """Examples retain their validated single-job route; uploads use group fan-out."""
    if design.get('sample_source') == 'literature-validation':
        return False
    if design.get('pipeline_id') == 'scoops':
        # All groups supply columns for one shared library normalization.
        return False
    return len(_ordered_groups(design)) > 1


def _safe_ids(labels: Iterable[str]) -> list[str]:
    labels = list(labels)
    bases = []
    for label in labels:
        slug = re.sub(r'[^A-Za-z0-9._-]+', '-', label).strip('.-').lower()
        bases.append('group-' + (slug or 'unnamed'))
    counts: dict[str, int] = {}
    for base in bases:
        counts[base.casefold()] = counts.get(base.casefold(), 0) + 1
    result = []
    for label, base in zip(labels, bases, strict=True):
        if counts[base.casefold()] > 1:
            base += '-' + hashlib.sha256(label.encode('utf-8')).hexdigest()[:8]
        result.append(base)
    return result


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if reader.fieldnames is None or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f'Invalid TSV header: {path.name}')
        return list(reader.fieldnames), list(reader)


def _write_tsv(path: Path, fields: Sequence[str] | None = None,
               rows: Iterable[Mapping[str, Any]] = ()) -> Path:
    rows = [dict(row) for row in rows]
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    temporary = None
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', newline='',
                                     dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter='\t',
                                    lineterminator='\n', extrasaction='ignore')
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            os.fsync(handle.fileno())
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def _write_yaml(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent,
                                     delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(yaml.safe_dump(dict(payload), allow_unicode=True, sort_keys=False))
            handle.flush()
            os.fsync(handle.fileno())
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent,
                                     delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(payload, handle, ensure_ascii=False, indent=2)
            handle.write('\n')
            handle.flush()
            os.fsync(handle.fileno())
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def prepare(directory: str | Path, design: Mapping[str, Any],
            config_path: str | Path | None = None) -> list[GroupExecution]:
    """Derive isolated native configs and sample tables from the root contract."""
    directory = Path(directory).resolve()
    config_path = Path(config_path or directory/'config.yaml').resolve()
    if not config_path.is_relative_to(directory):
        raise ValueError('The root native configuration leaves the task directory')
    root_config = yaml.safe_load(config_path.read_text(encoding='utf-8'))
    configured = root_config.get('web_design')
    if configured is not None and configured != dict(design):
        raise ValueError('The root native configuration does not match the submitted design')
    root_samples = Path(root_config.get('samples') or directory/'native-samples.tsv').resolve()
    if not root_samples.is_relative_to(directory) or not root_samples.is_file():
        raise ValueError('The root native sample table is missing or leaves the task')
    fields, native_rows = _read_tsv(root_samples)
    by_sample = {}
    for row in native_rows:
        identity = row.get('sample') or row.get('sample_id')
        if not identity or identity in by_sample:
            raise ValueError('The root native sample table has a missing or duplicate sample')
        by_sample[identity] = row
    all_sample_keys = {key for sample in design.get('samples', [])
                       for key in [*sample.get('read1_keys', []), *sample.get('read2_keys', [])]}
    root_files = dict(root_config.get('files') or {})
    groups = group_designs(design)
    safe_ids = _safe_ids(label for label, _ in groups)
    executions = []
    for (label, group_design), safe_id in zip(groups, safe_ids, strict=True):
        samples = group_design['samples']
        sample_ids = [sample['sample_id'] for sample in samples]
        missing = [sample for sample in sample_ids if sample not in by_sample]
        if missing:
            raise ValueError(f"{label}: native sample metadata is missing for {', '.join(missing)}")
        group_directory = directory/'analysis/groups'/safe_id
        group_native = group_directory/'analysis/native'
        group_result = group_directory/'analysis/result'
        group_samples = group_directory/'native-samples.tsv'
        group_config = group_directory/'config.yaml'
        effective_path = group_native/'config/effective.json'
        group_directory.mkdir(parents=True, exist_ok=True)
        current = copy.deepcopy(root_config)
        cell21_paperlike = _prepare_cell21_filters(
            current,
            preserve_derived_config=effective_path.is_file(),
        )
        current['samples'] = str(group_samples)
        current['output'] = str(group_native)
        current['web_design'] = group_design
        group_keys = {key for sample in samples
                      for key in [*sample.get('read1_keys', []), *sample.get('read2_keys', [])]}
        current['files'] = {key: value for key, value in root_files.items()
                            if key not in all_sample_keys or key in group_keys}
        _write_tsv(group_samples, fields, [by_sample[sample] for sample in sample_ids])
        _write_yaml(group_config, current)
        if cell21_paperlike:
            _backfill_cell21_effective(effective_path)
        executions.append(GroupExecution(
            label=label,
            safe_id=safe_id,
            directory=group_directory,
            design=current['web_design'],
            config=group_config,
            samples=group_samples,
            native=group_native,
            result=group_result,
        ))
    return executions


def snakemake_command(config: Mapping[str, Any], directory: Path) -> list[str]:
    """Build the native command while reusing the root immutable template."""
    task = directory.parents[2]
    environment = Path(str(config['environment_prefix']))
    return [
        str(environment/'bin/snakemake'),
        '-s', str(task/'native-template/main/Snakefile'),
        '--configfile', str(directory/'config.yaml'),
        '--cores', os.environ.get('GLYCO_JOB_CORES', '32'),
        '--resources', 'mem_mb=128000',
        '--rerun-incomplete',
        '--quiet',
        'progress',
    ]


def _default_runner(command: Sequence[str], *, cwd: Path, log_path: Path,
                    environment: Mapping[str, str]) -> subprocess.CompletedProcess:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('a', encoding='utf-8') as log:
        return subprocess.run(command, cwd=cwd, stdout=log, stderr=subprocess.STDOUT,
                              check=False, env=dict(environment))


def _environment(config: Mapping[str, Any]) -> dict[str, str]:
    environment = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    prefix = str(config['environment_prefix'])
    environment['PATH'] = str(Path(prefix)/'bin') + os.pathsep + environment.get('PATH', '')
    return environment


def _update(store, job_id: str, **fields: Any) -> None:
    if store is not None:
        store.update(job_id, **fields)


def _prepare_cell21_filters(
    config: dict[str, Any], *, preserve_derived_config: bool
) -> bool:
    design = config.get('web_design') or {}
    contract = config.get('adapter_contract') or {}
    pipeline_id = design.get('pipeline_id') or contract.get('engine_key')
    if (
        pipeline_id != 'cell21'
        or config.get('reference_schema') != _CELL21_PAPERLIKE_SCHEMA
    ):
        return False
    parameters = config.setdefault('parameters', {})
    if not isinstance(parameters, dict):
        raise ValueError('Cell21 native configuration parameters must be an object')
    existing = parameters.get('cell21_rtstop_filters')
    if existing is not None and existing != _CELL21_HUMAN_FILTERS:
        raise ValueError(
            'Cell21 human fixed RT-stop filters differ from the reference contract'
        )
    # Existing derived configs are an immutable Snakemake settings snapshot.
    # Backfill effective.json instead so completed sample jobs remain reusable.
    if existing is None and not preserve_derived_config:
        parameters['cell21_rtstop_filters'] = dict(_CELL21_HUMAN_FILTERS)
    return True


def _backfill_cell21_effective(effective_path: Path) -> None:
    if not effective_path.is_file():
        return
    original = effective_path.stat()
    effective = json.loads(effective_path.read_text(encoding='utf-8'))
    parameters = effective.get('parameters')
    if not isinstance(parameters, dict):
        raise ValueError('Cell21 effective parameters must be an object')
    existing = parameters.get('cell21_rtstop_filters')
    if existing is not None and existing != _CELL21_HUMAN_FILTERS:
        raise ValueError(
            'Cell21 human fixed RT-stop filters differ from the reference contract'
        )
    if existing is None:
        parameters['cell21_rtstop_filters'] = dict(_CELL21_HUMAN_FILTERS)
        _write_json(effective_path, effective)
        os.utime(
            effective_path,
            ns=(original.st_atime_ns, original.st_mtime_ns),
        )


def _log(logger: Callable[[Path, str], None] | None, directory: Path, message: str) -> None:
    if logger is not None:
        logger(directory, message)


def _require_result(run: GroupExecution) -> None:
    missing = [name for name in ('candidates.tsv', 'evidence.tsv', 'qc.tsv')
               if not (run.result/name).is_file()]
    if missing:
        raise ValueError('Group conversion did not produce ' + ', '.join(missing))


def _split_context(value: str) -> list[str]:
    return [item.strip() for item in str(value or '').split(',') if item.strip()]


def _prefixed_context(group: str, contrast: str) -> str:
    if contrast == group or contrast.startswith(group + ':') or contrast.startswith(group + '/'):
        return contrast
    return f'{group}:{contrast}'


def _scoped_candidate_id(group: str, candidate_id: str) -> str:
    """Return the public candidate key used to join results from multiple groups."""
    return _prefixed_context(group, candidate_id)


def _sanitize_string(value: str, directory: Path) -> str:
    text = value.replace(str(directory), '<task>')
    parts = text.split(';')
    if len(parts) > 1 and all(part and Path(part).is_absolute() for part in parts):
        return ';'.join(Path(part).name for part in parts)
    if Path(text).is_absolute():
        return Path(text).name
    return text


def sanitize_record(value: Any, directory: str | Path) -> Any:
    """Remove paths and submitter-internal sample plumbing from public records."""
    directory = Path(directory)
    if isinstance(value, str):
        if value[:1] in {'{', '['}:
            try:
                return sanitize_record(json.loads(value), directory)
            except (TypeError, ValueError):
                pass
        return _sanitize_string(value, directory)
    if isinstance(value, list):
        return [sanitize_record(item, directory) for item in value]
    if isinstance(value, dict):
        return {
            str(key): sanitize_record(item, directory)
            for key, item in value.items()
            if not PRIVATE_KEY.search(str(key))
        }
    return value


def sanitized_rows(fields: Sequence[str], rows: Iterable[Mapping[str, Any]],
                   directory: str | Path) -> tuple[list[str], list[dict[str, Any]]]:
    keep = [field for field in fields if not PRIVATE_KEY.search(field)]
    cleaned = []
    for row in rows:
        item = sanitize_record({key: row.get(key, '') for key in keep}, directory)
        for key, value in list(item.items()):
            if key == 'native_result' and isinstance(value, dict):
                item[key] = json.dumps(value, ensure_ascii=False)
            elif isinstance(value, (dict, list)):
                item[key] = json.dumps(value, ensure_ascii=False)
        cleaned.append(item)
    return keep, cleaned


def _merge_candidates(executions: Sequence[GroupExecution], destination: Path,
                      directory: Path) -> None:
    fields: list[str] = []
    candidates: dict[tuple[str, str], dict[str, Any]] = {}
    for run in executions:
        group_fields, rows = _read_tsv(run.result/'candidates.tsv')
        for field in ('candidate_id', 'group_id'):
            if field not in fields:
                fields.append(field)
        fields.extend(field for field in group_fields
                      if field not in fields and field != 'group_id'
                      and not PRIVATE_KEY.search(field))
        for row in rows:
            identity = row.get('candidate_id') or row.get('rna_id')
            if not identity:
                raise ValueError(f"{run.label}: a native candidate has no identity")
            key = (run.label, identity)
            if key in candidates:
                raise ValueError(
                    f"{run.label}: duplicate native candidate identity: {identity}"
                )
            contexts = {_prefixed_context(run.label, value)
                        for value in _split_context(row.get('enriched_comparisons', ''))}
            item = sanitize_record(dict(row), directory)
            item['candidate_id'] = _scoped_candidate_id(run.label, identity)
            item['group_id'] = run.label
            item['enriched_comparisons'] = ','.join(sorted(contexts))
            item['native_contrast_count'] = max(
                len(contexts), int(float(row.get('native_contrast_count') or 0))
            )
            candidates[key] = item
    pipeline_id = executions[0].design.get('pipeline_id') if executions else None
    if pipeline_id != 'cell21':
        rna_counts: dict[str, int] = {}
        for item in candidates.values():
            rna_id = str(item.get('rna_id') or '')
            rna_counts[rna_id] = rna_counts.get(rna_id, 0) + 1
        for item in candidates.values():
            rna_id = str(item.get('rna_id') or '')
            if rna_counts[rna_id] > 1:
                item['rna_id'] = item['candidate_id']
    _write_tsv(destination/'candidates.tsv', fields, candidates.values())


def _merge_evidence(executions: Sequence[GroupExecution], destination: Path,
                    directory: Path) -> None:
    fields: list[str] = ['candidate_id', 'group_id']
    output = []
    for run in executions:
        group_fields, rows = _read_tsv(run.result/'evidence.tsv')
        fields.extend(field for field in group_fields
                      if field not in fields and field != 'group_id'
                      and not PRIVATE_KEY.search(field))
        sample_ids = {sample['sample_id'] for sample in run.design.get('samples', [])}
        run_ids = {
            sample.get('run_id') or sample['sample_id']
            for sample in run.design.get('samples', [])
        }
        for row in rows:
            candidate_id = row.get('candidate_id', '')
            sample_id = row.get('sample_id', '')
            run_id = row.get('run_id', '')
            if sample_id and sample_id not in sample_ids:
                raise ValueError(
                    f"{run.label}: evidence references a sample outside the group: {sample_id}"
                )
            if run_id and run_id not in run_ids:
                raise ValueError(
                    f"{run.label}: evidence references a run outside the group: {run_id}"
                )
            # Native converters use contrast names in this public field when a
            # result row represents more than one library. The job-level group
            # remains the stable public scope; native context stays in
            # native_result and enriched_comparisons.
            if candidate_id:
                row['candidate_id'] = _scoped_candidate_id(run.label, candidate_id)
            row['group_id'] = run.label
            keep, cleaned = sanitized_rows(fields, [row], directory)
            output.extend(cleaned)
    _write_tsv(destination/'evidence.tsv', fields, output)


def _merge_qc(executions: Sequence[GroupExecution], destination: Path,
              directory: Path) -> None:
    fields = ['group_id', 'sample', 'stage', 'qc']
    output = []
    for run in executions:
        group_fields, rows = _read_tsv(run.result/'qc.tsv')
        fields.extend(field for field in group_fields
                      if field not in fields and field != 'group_id'
                      and not PRIVATE_KEY.search(field))
        for row in rows:
            row['group_id'] = run.label
        _, cleaned = sanitized_rows(fields, rows, directory)
        output.extend(cleaned)
    _write_tsv(destination/'qc.tsv', fields, output)


def _replace_directory(source: Path, destination: Path) -> None:
    destination = destination.resolve()
    if destination.exists():
        if destination.is_symlink() or not destination.is_dir():
            raise ValueError(f'Refusing to replace a non-directory result path: {destination}')
        shutil.rmtree(destination)
    source.replace(destination)


def merge_results(executions: Sequence[GroupExecution], directory: str | Path) -> Path:
    """Merge group conversions into the standard root result filenames."""
    directory = Path(directory).resolve()
    staging = Path(tempfile.mkdtemp(prefix='.result-groups-', dir=directory/'analysis'))
    try:
        _merge_candidates(executions, staging, directory)
        _merge_evidence(executions, staging, directory)
        _merge_qc(executions, staging, directory)
        destination = directory/'analysis/result'
        _replace_directory(staging, destination)
        return destination/'candidates.tsv'
    finally:
        if staging.exists():
            shutil.rmtree(staging, ignore_errors=True)


def _link(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    try:
        destination.symlink_to(source, target_is_directory=source.is_dir())
    except OSError:
        if source.is_dir():
            shutil.copytree(source, destination)
            return
        if source.is_file():
            try:
                os.link(source, destination)
            except OSError:
                shutil.copy2(source, destination)
            return
        raise FileNotFoundError(source)


def _append_tsv(paths: Sequence[Path], destination: Path,
                group_by: str | None = None) -> None:
    available = [path for path in paths if path.is_file()]
    if not available:
        return
    fields: list[str] = []
    output = []
    for path, group in zip(paths, group_by or [None]*len(paths), strict=True):
        if not path.is_file():
            continue
        current_fields, rows = _read_tsv(path)
        fields.extend(field for field in current_fields if field not in fields)
        if group and 'cohort' in current_fields:
            mismatched = {row['cohort'] for row in rows if row.get('cohort') not in {'', group}}
            if mismatched:
                raise ValueError(f'{group}: native cohort values do not match the group')
            for row in rows:
                row['cohort'] = group
        if group:
            for field in ('site_id', 'entity_key', 'projection_id'):
                if field not in current_fields:
                    continue
                prefix = group + ':'
                for row in rows:
                    value = row.get(field, '')
                    if value and not value.startswith(prefix):
                        row[field] = prefix + value
        output.extend(rows)
    _write_tsv(destination, fields, output)


def _merge_matrices(paths: Sequence[Path], destination: Path) -> None:
    available = [path for path in paths if path.is_file()]
    if not available:
        return
    fields: list[str] = []
    rows: dict[str, dict[str, str]] = {}
    order = []
    for path in available:
        current_fields, current_rows = _read_tsv(path)
        if not current_fields or current_fields[0] not in {'feature_id', 'gene_id'}:
            raise ValueError(f'Native count matrix lacks a feature key: {path.name}')
        key = current_fields[0]
        for field in current_fields:
            if field not in fields:
                fields.append(field)
        for row in current_rows:
            identity = row[key]
            previous = rows.setdefault(identity, {})
            if identity not in order:
                order.append(identity)
            for field, value in row.items():
                if field in previous and previous[field] not in {'', value}:
                    raise ValueError(f'Conflicting native count values for {identity}/{field}')
                previous[field] = value
    _write_tsv(destination, fields, [{field: row.get(field, '') for field in fields}
                                    for row in (rows[identity] for identity in order)])


def _merge_cell24_annotations(executions: Sequence[GroupExecution], destination: Path) -> None:
    fields: list[str] = ['group_id']
    selected: dict[tuple[str, str, str], dict[str, str]] = {}
    order: list[tuple[str, str, str]] = []
    for run in executions:
        path = run.native/'cohort/small-rna-annotations.tsv'
        if not path.is_file():
            continue
        current_fields, rows = _read_tsv(path)
        fields.extend(field for field in current_fields if field not in fields)
        for row in rows:
            identity = (run.label, row.get('species', ''), row.get('sequence', ''))
            if not identity[2]:
                continue
            previous = selected.get(identity)
            if previous is not None and previous.get('stage') == row.get('stage'):
                comparable = ('RNAname', 'start', 'end', 'strand')
                if any(previous.get(name, '') != row.get(name, '') for name in comparable):
                    raise ValueError(
                        f"{run.label}: conflicting Cell24 annotations for one exact sequence"
                    )
                continue
            if previous is None or (
                    previous.get('stage') == 'genome' and row.get('stage') == 'ncrna'):
                selected[identity] = dict(row, group_id=run.label)
                if identity not in order:
                    order.append(identity)
    if order:
        _write_tsv(destination, fields, [selected[identity] for identity in order])


def _merge_cohort_tables(executions: Sequence[GroupExecution], native: Path,
                         design: Mapping[str, Any]) -> None:
    cohort = native/'cohort'
    cohort.mkdir(parents=True, exist_ok=True)
    reports = []
    for run in executions:
        report_path = run.native/'cohort/complete.json'
        if report_path.is_file():
            reports.append(json.loads(report_path.read_text(encoding='utf-8')))
    studies = {report.get('study') for report in reports if report.get('study')}
    if len(studies) > 1:
        raise ValueError('Group native reports use different literature workflows')
    _write_json(cohort/'complete.json', {
        'status': 'completed',
        'study': next(iter(studies), ''),
        'group_count': len(executions),
        'groups': [run.label for run in executions],
    })
    group_links = cohort/'groups'
    for run in executions:
        if (run.native/'cohort').is_dir():
            _link(run.native/'cohort', group_links/run.safe_id)
    species = str(design['species'])
    if design.get('pipeline_id') == 'cell21':
        for filename in ('enriched-source-sites.tsv', 'rna-coordinate-entities.tsv',
                         'annotation-evidence.tsv'):
            paths = [run.native/'cohort'/species/filename for run in executions]
            destination = cohort/species/filename
            destination.parent.mkdir(parents=True, exist_ok=True)
            _append_tsv(paths, destination, [run.label for run in executions])
    if design.get('pipeline_id') == 'ev':
        names = sorted({path.name for run in executions
                        for path in (run.native/'cohort').glob('*.gene-counts.tsv')})
        for name in names:
            _merge_matrices([run.native/'cohort'/name for run in executions], cohort/name)
    if design.get('pipeline_id') == 'cell24':
        _merge_cell24_annotations(executions, cohort/'small-rna-annotations.tsv')


def build_native_view(executions: Sequence[GroupExecution], directory: str | Path,
                      design: Mapping[str, Any]) -> Path:
    """Build a lightweight native view with linked samples and merged native schemas."""
    directory = Path(directory).resolve()
    analysis = directory/'analysis'
    staging = Path(tempfile.mkdtemp(prefix='.native-groups-', dir=analysis))
    try:
        sample_root = staging/'samples'
        seen = set()
        for run in executions:
            for sample in run.design.get('samples', []):
                name = sample['sample_id']
                source = run.native/'samples'/name
                if name in seen or not source.is_dir():
                    raise ValueError(f'Missing or duplicate native sample directory: {name}')
                seen.add(name)
                _link(source, sample_root/name)
        _merge_cohort_tables(executions, staging, design)
        _write_json(staging/'group-runtime.json', {
            'status': 'completed',
            'group_count': len(executions),
            'groups': [run.label for run in executions],
        })
        destination = analysis/'native'
        _replace_directory(staging, destination)
        return destination
    finally:
        if staging.exists():
            shutil.rmtree(staging, ignore_errors=True)


def public_samples(design: Mapping[str, Any], config: Mapping[str, Any]) -> tuple[list[str], list[dict[str, Any]]]:
    fields = [
        'sample_id', 'run_id', 'group_id', 'condition', 'replicate_id',
        'assay', 'library_structure', 'read_layout', 'read1_files', 'read2_files',
    ]
    files = config.get('files') or {}
    rows = []
    for sample in design.get('samples', []):
        rows.append({
            'sample_id': sample.get('sample_id', ''),
            'run_id': sample.get('run_id', sample.get('sample_id', '')),
            'group_id': sample.get('group_id', ''),
            'condition': sample.get('condition', ''),
            'replicate_id': sample.get('replicate_id', ''),
            'assay': sample.get('assay', ''),
            'library_structure': sample.get('library_structure', ''),
            'read_layout': design.get('read_layout', ''),
            'read1_files': ';'.join(Path(files[key]).name for key in sample.get('read1_keys', [])
                                     if key in files),
            'read2_files': ';'.join(Path(files[key]).name for key in sample.get('read2_keys', [])
                                     if key in files),
        })
    return fields, rows


def publish_samples(directory: str | Path, design: Mapping[str, Any]) -> Path:
    directory = Path(directory).resolve()
    config = yaml.safe_load((directory/'config.yaml').read_text(encoding='utf-8'))
    fields, rows = public_samples(design, config)
    result = _write_tsv(directory/'analysis/result/samples.tsv', fields, rows)
    _write_tsv(directory/'native-samples.tsv', fields, rows)
    return result


def execute(directory: str | Path, design: dict[str, Any], job_id: str, store,
            *, converter: Callable[[Path, dict[str, Any], Path, Path], Any],
            finisher: Callable[[Path, dict[str, Any]], Any],
            runner: Callable[..., subprocess.CompletedProcess] | None = None,
            logger: Callable[[Path, str], None] | None = None) -> Path:
    """Run every group in order, convert independently, then publish one result."""
    directory = Path(directory).resolve()
    executions = prepare(directory, design)
    root_config = yaml.safe_load((directory/'config.yaml').read_text(encoding='utf-8'))
    progress = [dict(group=run.label, status='pending') for run in executions]
    _update(store, job_id, state='running', group_progress=copy.deepcopy(progress),
            validation_progress=dict(phase='workflow_group', completed=0,
                                     total=len(executions), current_file=executions[0].label))
    runner = runner or _default_runner
    for index, run in enumerate(executions):
        progress[index]['status'] = 'running'
        _update(store, job_id, state='running', group_progress=copy.deepcopy(progress),
                validation_progress=dict(phase='workflow_group', completed=index,
                                         total=len(executions), current_file=run.label))
        _log(logger, directory, f'Native group started: {run.label}')
        command = snakemake_command(yaml.safe_load(run.config.read_text(encoding='utf-8')),
                                    run.directory)
        _update(store, job_id, command=command)
        try:
            result = runner(command, cwd=run.directory, log_path=run.directory/'workflow.log',
                            environment=_environment(root_config))
            if result.returncode:
                raise RuntimeError(f'native workflow exited with {result.returncode}')
        except Exception as error:
            progress[index]['status'] = 'failed'
            _update(store, job_id, group_progress=copy.deepcopy(progress))
            raise GroupExecutionError(run.label, 'workflow', str(error)) from error
        _log(logger, directory, f'Native group completed: {run.label}')
        try:
            converter(directory, run.design, run.native, run.result)
            _require_result(run)
        except Exception as error:
            progress[index]['status'] = 'failed'
            _update(store, job_id, group_progress=copy.deepcopy(progress))
            raise GroupExecutionError(run.label, 'result conversion', str(error)) from error
        progress[index]['status'] = 'completed'
        _update(store, job_id, group_progress=copy.deepcopy(progress),
                validation_progress=dict(phase='workflow_group', completed=index+1,
                                         total=len(executions), current_file=run.label))
        _log(logger, directory, f'Native group result converted: {run.label}')
    output = merge_results(executions, directory)
    native = build_native_view(executions, directory, design)
    publish_samples(directory, design)
    finisher(native, design)
    required = [
        directory/'analysis/result/candidates.tsv',
        directory/'analysis/result/evidence.tsv',
        directory/'analysis/result/qc.tsv',
        directory/'analysis/result/samples.tsv',
        directory/'analysis/result/candidate-annotations.json',
        directory/'analysis/result/rna-distribution.json',
        directory/'analysis/result/native-results.tar.gz',
    ]
    missing = [path.name for path in required if not path.is_file()]
    if missing:
        raise RuntimeError('Final group result is missing ' + ', '.join(missing))
    return output
