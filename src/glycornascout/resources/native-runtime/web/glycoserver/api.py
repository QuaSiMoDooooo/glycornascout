"""Capability-scoped job API for site and RNA evidence routes."""
from __future__ import annotations

import csv
import copy
from collections import defaultdict
from functools import lru_cache
import gzip
import heapq
import hashlib
import hmac
import json
import os
import re
import secrets
import shutil
import signal
import sqlite3
import subprocess
import sys
import threading
import time
import uuid
from datetime import datetime, timedelta, timezone
import fcntl
from pathlib import Path

import pysam
from flask import Blueprint, abort, current_app, g, has_request_context, jsonify, request, send_file

from .workflow import ARCHIVE, IDENT, MOUSE_ARCHIVE, MOUSE_SNAKEFILE, RETENTION_DAYS, STAGES, SNAKEFILE, SUBMISSION_FORMATS, archived_config, capabilities, demo_design, expiry, make_config, manifest, mouse_design, rna_design, required_file_keys, sha256, validate_design, validate_submission_format
from .workflow import catalog_site_design, site_design
from .parameters import CATALOGUE, effective_parameters
from .site_evidence import complete_legacy_evidence
from .effect_size import reported_effect
from .cell21_statistics import evidence_path as site_statistics_evidence_path, evidence_statistics
from .rna_views import fasta_lengths, read_rows, relative_base, rna_name, rna_summaries
from .result_index import candidate_rows as indexed_candidate_rows
from .result_index import evidence_rows as indexed_evidence_rows
from .result_index import load_candidates as load_candidate_index
from .result_index import load_evidence as load_evidence_index
from .result_index import LARGE_RESULT_BYTES, candidate_page, demo_counts, projected_rows, rna_site_rows, saved_summary
from .structures import predict_r2dt, predict_rnafold_isolated, sequence_digest, write_status
from .structure_catalog import lookup as lookup_saved_structure
from .notifications import (enabled as notifications_enabled, send_email_access_code,
                            validate_recipient)
from .review import configuration, review_checks
from .references import ASSEMBLIES, archive_downloads, catalogue_bundle, default_source, downloadable, reference_keys, route as analysis_route, source as reference_source

api = Blueprint('api', __name__)
JOB_ID = re.compile(r'^(?:[a-f0-9]{32}|[A-Za-z0-9][A-Za-z0-9_-]{0,78})$')
_JOB_RECORD_UNSET = object()
MAX_FILE = 16 * 1024**3
_RNA_CANDIDATE_SUMMARY_LOCKS = tuple(threading.Lock() for _ in range(16))
RNACENTRAL_ID = re.compile(r'URS[0-9A-F]+_[0-9]+')
SITE_SEQUENCE_MISMATCH = ('The genome annotation sequence differs from the RNA reference for '
                          'this RNAcentral ID; its RT-stop coordinates cannot be placed on '
                          'a verified RNA structure.')
SITE_REFERENCE_INDEX_MISSING = ('The RNA reference identity index is unavailable; '
                                'sequence matching for this structure cannot be verified yet.')
STRUCTURE_UNAVAILABLE_DISPLAY = 'The data is unavailable'
EMAIL_ACCESS_CODE = re.compile(r'^[0-9]{6}$')


def store():
    return current_app.extensions['job_store']


def canonical_job_id(job_id):
    from .workflow_identity import alias_target
    return alias_target(current_app.extensions.get('job_store'), job_id)


@api.url_value_preprocessor
def resolve_job_alias(_endpoint, values):
    if values and 'job_id' in values:
        values['job_id'] = canonical_job_id(values['job_id'])


def job_record(job_id):
    """Keep authorization, metadata and result files on one request snapshot."""
    job_id = canonical_job_id(job_id)
    if not has_request_context():
        return store().get(job_id)
    records = g.setdefault('result_job_records', {})
    if job_id not in records:
        records[job_id] = copy.deepcopy(store().get(job_id))
    return records[job_id]


def job_dir(job_id, *, record=_JOB_RECORD_UNSET):
    if not JOB_ID.fullmatch(job_id):
        abort(404)
    from .result_locations import resolve_directory
    try:
        selected = job_record(job_id) if record is _JOB_RECORD_UNSET else record
        return resolve_directory(current_app.config['RUNTIME'], canonical_job_id(job_id), selected)
    except (OSError, ValueError, TypeError):
        response = jsonify(error='The saved result generation is unavailable or inconsistent.',
                           state='result_generation_unavailable')
        response.status_code = 409
        abort(response)


def expired_id_path():
    return Path(current_app.config['RUNTIME']) / 'expired-job-ids.txt'


def is_expired_id(job_id):
    path = expired_id_path()
    if not path.is_file():
        return False
    with path.open(encoding='ascii', errors='ignore') as handle:
        return any(line.rstrip('\r\n') == job_id for line in handle)


def record_expired_id(job_id):
    """Persist an expiry tombstone before the job record and files are removed."""
    path = expired_id_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    lock_path = path.parent / 'job-id.lock'
    with lock_path.open('a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            if is_expired_id(job_id):
                return
            with path.open('a', encoding='ascii') as handle:
                handle.write(job_id + '\n')
                handle.flush()
                os.fsync(handle.fileno())
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def allocate_job_id(runtime, store_instance, preferred=None, *, allow_staged=False):
    """Reserve a fresh ID outside active, staged, deleting, and expired jobs."""
    runtime = Path(runtime)
    jobs = runtime / 'jobs'
    deleting = runtime / 'deleting'
    uploads_dir = runtime / 'uploads'
    reservations = runtime / 'job-id-reservations'
    reservations.mkdir(parents=True, exist_ok=True)
    lock_path = runtime / 'job-id.lock'
    lock_path.touch(exist_ok=True)
    tombstones = runtime / 'expired-job-ids.txt'
    getter = getattr(store_instance, 'get', lambda _ident: None)
    candidates = [preferred] if preferred else [uuid.uuid4().hex for _ in range(10)]
    with lock_path.open('r+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            expired = set(tombstones.read_text(encoding='ascii', errors='ignore').splitlines()) if tombstones.exists() else set()
            for ident in candidates:
                if not ident or not JOB_ID.fullmatch(ident) or ident in expired:
                    continue
                if getter(ident) is not None:
                    continue
                staged_job = allow_staged and preferred == ident and (jobs / ident / 'uploads').is_dir()
                if ((jobs / ident).exists() and not staged_job) or (uploads_dir / ident).exists():
                    continue
                if deleting.is_dir() and any(path.name == ident or path.name.startswith(ident + '-') for path in deleting.iterdir()):
                    continue
                try:
                    descriptor = os.open(reservations / ident, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
                except FileExistsError:
                    continue
                os.close(descriptor)
                # Recheck after reservation to close a race with a task created by another worker.
                if (getter(ident) is not None or
                        ((jobs / ident).exists() and not staged_job) or (uploads_dir / ident).exists()):
                    (reservations / ident).unlink(missing_ok=True)
                    continue
                return ident
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
    raise RuntimeError('Could not reserve a unique job ID')


def authorized(job_id, *, allow_expired=False):
    job = job_record(job_id)
    if not job:
        abort(410 if is_expired_id(job_id) else 404)
    supplied = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    if supplied:
        token_matches = hmac.compare_digest(
            hashlib.sha256(supplied.encode()).hexdigest(), job.get('token_sha256', ''))
        if not token_matches:
            lookup = getattr(store(), 'email_for_session', None)
            email = lookup(supplied) if callable(lookup) else None
            owner = job.get('notification_email')
            if (not email or not isinstance(owner, str)
                    or not hmac.compare_digest(email.strip().lower().encode(),
                                               owner.strip().lower().encode())):
                abort(403)
    elif request.method == 'GET' and job.get('state') == 'completed':
        # The result ID is a capability URL. GET endpoints expose saved results only;
        # mutations and in-progress jobs still require the per-job bearer token.
        pass
    else:
        abort(403)
    if not allow_expired and job.get('expires_at', '9999') <= __import__('datetime').datetime.now(__import__('datetime').timezone.utc).isoformat():
        abort(410)
    return job


def cleanup_expired():
    from .uploads import cleanup_uploads
    cleanup_uploads()
    from .job_queue import current_queue
    queue = current_queue()
    for item in store().expired():
        if not queue.prepare_analysis_deletion(item['_id']):
            continue
        record_expired_id(item['_id'])
        if item.get('worker_pid') and item.get('state') in {'queued', 'validating', 'running'}:
            try: os.killpg(item['worker_pid'], signal.SIGTERM)
            except ProcessLookupError: pass
        shutil.rmtree(job_dir(item['_id'], record=item), ignore_errors=True)
        store().delete(item['_id'])
    cleanup_pending_deletions()


def cleanup_pending_deletions():
    pending = Path(current_app.config['RUNTIME']) / 'deleting'
    for directory in pending.iterdir() if pending.is_dir() else ():
        if directory.is_dir():
            try:
                shutil.rmtree(directory)
            except OSError:
                current_app.logger.exception('Could not finish deleting job files: %s', directory.name)


def finish_job_deletion(directory, app, source=None, worker_pid=None):
    try:
        if worker_pid:
            deadline = time.monotonic() + 5
            while time.monotonic() < deadline:
                try:
                    os.killpg(worker_pid, 0)
                except ProcessLookupError:
                    break
                time.sleep(.1)
            else:
                try:
                    os.killpg(worker_pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
        shutil.rmtree(directory)
        # A worker can recreate its original path while handling SIGTERM.
        if source is not None and source.exists():
            orphan = directory.parent / f'{source.name}-{uuid.uuid4().hex}'
            source.rename(orphan)
            shutil.rmtree(orphan)
    except OSError:
        app.logger.exception('Could not finish deleting job files: %s', directory.name)


def validate_fastq(path):
    from .fastq_validation import inspect_fastq
    return inspect_fastq(path, full=True)


def validate_fasta(path):
    opener = gzip.open if path.name.endswith('.gz') else open
    records = 0; names = set(); sequences = set()
    try:
        with opener(path, 'rt', encoding='ascii') as handle:
            while header := handle.readline():
                sequence = handle.readline().strip().upper()
                name = header[1:].strip().split()[0] if header.startswith('>') and header[1:].strip() else ''
                if (not re.fullmatch(r'[A-Za-z0-9_.:-]+_x[1-9][0-9]*', name)
                    or not re.fullmatch('[ACGTUN]+', sequence)):
                    raise ValueError(f'Invalid collapsed FASTA record {records + 1}; use two lines and a _xN count')
                if name in names or sequence in sequences:
                    raise ValueError('Collapsed FASTA names and sequences must be unique')
                names.add(name); sequences.add(sequence); records += 1
    except (OSError, UnicodeError, EOFError) as error:
        raise ValueError(f'Cannot read collapsed FASTA: {error}') from error
    if not records:
        raise ValueError('Empty collapsed FASTA')


def validate_bam(path, index):
    try:
        with pysam.AlignmentFile(str(path), 'rb', index_filename=str(index)) as bam:
            if bam.header.get('HD', {}).get('SO') != 'coordinate' or not bam.has_index():
                raise ValueError('BAM must be coordinate-sorted and indexed')
            chromosomes = dict(zip(bam.references, bam.lengths))
            if chromosomes.get('chr1', chromosomes.get('1')) != 248956422:
                raise ValueError('BAM header must identify GRCh38 chr1 (248956422 bases)')
            if chromosomes.get('chrM', chromosomes.get('MT', 16569)) != 16569:
                raise ValueError('BAM mitochondrial contig length does not match GRCh38')
            bam.check_index()
    except (OSError, ValueError) as error:
        raise ValueError(f'Invalid BAM/BAI: {error}') from error


def validate_matrix(path, design):
    expected = ['feature_id', *(s['sample_id'] for s in design['samples'])]
    seen = set(); rows = 0
    try:
        with Path(path).open(newline='', encoding='utf-8') as handle:
            reader = csv.reader(handle, delimiter='\t')
            if next(reader, []) != expected:
                raise ValueError('Count table header must be feature_id followed by sample_id columns in design order')
            for row in reader:
                rows += 1
                if len(row) != len(expected) or not row[0] or row[0] in seen:
                    raise ValueError(f'Invalid or duplicate feature_id at row {rows + 1}')
                if any(not re.fullmatch(r'(0|[1-9][0-9]*)', x) or int(x) > 2**63-1 for x in row[1:]):
                    raise ValueError(f'Counts must be nonnegative signed 64-bit integers at row {rows + 1}')
                seen.add(row[0])
    except (UnicodeError, OSError) as error:
        raise ValueError(f'Cannot read count table: {error}') from error
    if not rows:
        raise ValueError('Count table has no feature rows')


def validate_files(design, paths, deep=True, on_file=None, fastq_full=True):
    from .references import reference_keys, validate_fasta as validate_reference_fasta, validate_annotation
    fmt = design['input_format']
    index_keys = {f"{sample['file_key']}_bai" for sample in design['samples']} if fmt == 'bam' else set()
    if set(paths) != required_file_keys(design):
        raise ValueError('Provided files do not match the selected samples and input format')
    from .raw_references import is_direct, validate_direct_paths
    if is_direct(design):
        validate_direct_paths(design, paths)
    for key, path in paths.items():
        if key.startswith('source__'):
            continue
        if on_file:
            on_file(key, False)
        path = Path(path)
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f'Missing or empty file: {key}')
        if key in reference_keys(design):
            if key == 'reference_bundle':
                from .workflow_selection import inspect_bundle
                inspect_bundle(path,design)
            elif key == 'reference_annotation_tsv':
                if not path.name.endswith('.tsv'): raise ValueError(f'{key}: expected .tsv')
                if deep: validate_annotation(path)
            else:
                if not path.name.endswith(('.fa', '.fasta', '.fa.gz', '.fasta.gz')):
                    raise ValueError(f'{key}: expected .fa or .fasta with optional .gz')
                if deep: validate_reference_fasta(path, rna=key == 'reference_rna_fasta')
            if on_file:
                on_file(key, True)
            continue
        if fmt in {'fastq', 'prepared_fastq'} and not path.name.endswith(('.fastq', '.fastq.gz', '.fq', '.fq.gz')):
            raise ValueError('FASTQ requires .fq, .fq.gz, .fastq or .fastq.gz')
        if fmt in {'fastq', 'prepared_fastq'} and deep and fastq_full:
            validate_fastq(path)
            if fmt == 'prepared_fastq':
                validate_prepared_mouse_fastq(path, effective_parameters(design)['minimum_length'])
        if fmt == 'collapsed_fasta' and not path.name.endswith(('.fa', '.fasta', '.fa.gz', '.fasta.gz')):
            raise ValueError('Collapsed FASTA requires .fa/.fasta with optional .gz')
        if fmt == 'collapsed_fasta' and deep: validate_fasta(path)
        if fmt == 'bam' and not path.name.endswith('.bam') and key not in index_keys:
            raise ValueError('BAM inputs require .bam and .bai')
        if fmt == 'bam' and key in index_keys and not path.name.endswith('.bai'):
            raise ValueError('BAM index requires .bai')
        if fmt == 'count_table' and not path.name.endswith(('.tsv', '.txt')):
            raise ValueError('Count table requires TSV')
        if on_file:
            on_file(key, True)
    if fmt == 'bam' and deep:
        for sample in design['samples']:
            key = sample['file_key']
            validate_bam(Path(paths[key]), Path(paths[f'{key}_bai']))
    if fmt == 'count_table' and deep: validate_matrix(paths['matrix'], design)


def validate_prepared_mouse_fastq(path, minimum_length=10):
    opener = gzip.open if path.name.endswith('.gz') else open
    shortest = None
    with opener(path, 'rt', encoding='ascii') as handle:
        while header := handle.readline():
            sequence = handle.readline().strip()
            handle.readline(); handle.readline()
            if not re.search(r'_x[1-9][0-9]*\s*$', header) or len(sequence) < minimum_length:
                raise ValueError(f'Prepared RNA FASTQ requires _xN read weights and sequences of at least {minimum_length} nt')
            shortest = len(sequence) if shortest is None else min(shortest, len(sequence))
    return shortest


def launch(design, paths, file_meta, ident=None, notification_email=None):
    from .workflow_selection import for_submission
    from .workflow_identity import default_workflow_name, demo_job_id, workflow_name
    selected = for_submission(design)
    permanent_demo = (design.get('sample_source') == 'literature-validation' and
                      design.get('example_mode', 'quick-demo') == 'quick-demo')
    if selected is not None and permanent_demo:
        # Shared demo identity must not depend on a caller's project/name edits.
        design = selected.template(design['pipeline_id'], design['species'], example=True)
        selected.validate(design)
        preferred = demo_job_id(design['pipeline_id'])
        from .unified_demo_refresh import refresh
        if design['pipeline_id'] == 'surface':
            selected = selected.raw
            design = selected.template('surface', design['species'], example=True)
        existing = refresh(store().get(preferred), design, current_app.config['RUNTIME'], store(), selected)
        return jsonify(job_id=preferred, state=existing['state'], expires_at=existing.get('expires_at'),
                       permanent=True, reused=True, result_url=f'#/results?id={preferred}'), 200
    preferred = demo_job_id(design['pipeline_id']) if permanent_demo else ident
    reservations = Path(current_app.config['RUNTIME']) / 'job-id-reservations'
    if permanent_demo:
        existing = getattr(store(), 'get', lambda _ident: None)(preferred)
        if existing:
            if existing.get('state') != 'completed':
                return jsonify(error='The persistent Quick demo is not complete yet.', job_id=preferred,
                               state=existing.get('state')), 409
            from .demo_refresh import refresh_if_stale
            existing = refresh_if_stale(existing, design, current_app.config['RUNTIME'], store())
            return jsonify(job_id=preferred, state=existing['state'], expires_at=existing.get('expires_at'),
                           permanent=True, reused=True, result_url=f'#/results?id={preferred}'), 200
    if design.get('pipeline_id') and not permanent_demo:
        design = dict(design, project_name=default_workflow_name(design['pipeline_id'], design.get('project_name')))
    ident = allocate_job_id(current_app.config['RUNTIME'], store(), preferred=preferred,
                            allow_staged=bool(ident))
    token = secrets.token_urlsafe(32)
    directory = job_dir(ident, record=None)
    if not directory.exists():
        directory.mkdir(parents=True, exist_ok=False)
    (reservations / ident).unlink(missing_ok=True)
    recipient = validate_recipient(notification_email)
    workflow_path=MOUSE_SNAKEFILE if analysis_route(design)=='rna' else SNAKEFILE
    if design.get('pipeline_id'):
        from .workflow_selection import root as literature_root
        workflow_path=literature_root(design['pipeline_id'])/'main/Snakefile'
    job = dict(_id=ident, token_sha256=hashlib.sha256(token.encode()).hexdigest(), state='queued',
               schema_version='2.0' if design.get('pipeline_id') else '1.5', workflow_sha256=sha256(workflow_path),
               general_script_sha256=sha256(SNAKEFILE.parent/'general.py'),
               design=design, analysis_parameters=selected.effective(design) if selected is not None else effective_parameters(design), input_files=file_meta,
               configuration=configuration(design, file_meta), notification_email=recipient,
               notification_state='pending' if recipient else 'disabled',
               expires_at='9999-12-31T23:59:59+00:00' if permanent_demo else expiry(),
               permanent=permanent_demo,
               kind='example' if design.get('sample_source') in {'GSE136967', 'mouse-archive', 'literature-validation'} else 'uploaded')
    if design.get('pipeline_id'):
        job['workflow_name'] = workflow_name(design['pipeline_id'])
    from .job_queue import JobQueue
    selection = {}
    pins = dict(job['configuration'].get('source_sha256', {}))
    pins[str(workflow_path)] = job['workflow_sha256']
    if selected is not None:
        registry = Path(current_app.config['UNIFIED_REGISTRY']).resolve()
        selection = dict(UNIFIED_REGISTRY=str(registry), UNIFIED_ROOT=str(selected.base))
        pins.update(selected.inputs)
        entry_source = selected.base / '03-workflow-templates/main/src/unified-web-entry.py'
        pins.update({str(path): sha256(path) for path in (registry/'launch.json', entry_source)})
    input_paths = {key: ([os.fspath(item) for item in value] if isinstance(value, list) else os.fspath(value))
                   for key, value in paths.items()}
    job['dispatch'] = JobQueue.waiting('analyze', paths=input_paths, selection=selection, pins=pins)
    try:
        (directory / 'configuration.json').write_text(json.dumps(job['configuration'], indent=2, ensure_ascii=False) + '\n')
        if recipient:
            secret = directory / '.notification-token'
            descriptor = os.open(secret, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            with os.fdopen(descriptor, 'w') as handle:
                handle.write(token)
        store().create(job)
    except Exception:
        # An ambiguous MongoDB write must remain recoverable by the scheduler.
        if store().get(ident) is None:
            shutil.rmtree(directory, ignore_errors=True)
        raise
    return jsonify(job_id=ident, token=token, state='queued', expires_at=job['expires_at'],
                   permanent=permanent_demo, result_url=f'#/results?id={ident}'), 202


@api.post('/jobs/email-access')
def request_email_access():
    body = request.get_json(silent=True) or {}
    try:
        email = validate_recipient(body.get('email'))
    except ValueError as error:
        return jsonify(error=str(error)), 400
    if not email:
        return jsonify(error='Enter a valid email address.'), 400
    email = email.strip().lower()
    code = f'{secrets.randbelow(1_000_000):06d}'
    now = datetime.now(timezone.utc)
    code_hash = hashlib.sha256(f'{email}:{code}'.encode('utf-8')).hexdigest()
    if not store().create_email_challenge(
            email, code_hash, now=now, expires_at=now + timedelta(minutes=10)):
        return jsonify(error='A code was recently sent. Try again shortly.'), 429
    try:
        send_email_access_code(email, code)
    except Exception:
        store().delete_email_challenge(email)
        current_app.logger.warning('Jobs email access-code delivery failed')
        return jsonify(error='The access code could not be sent. Try again later.'), 503
    return jsonify(message='If email delivery is available, an access code is on the way.'), 202


@api.post('/jobs/email-access/verify')
def verify_email_access():
    body = request.get_json(silent=True) or {}
    try:
        email = validate_recipient(body.get('email'))
    except ValueError as error:
        return jsonify(error=str(error)), 400
    code = body.get('code')
    if not email or not isinstance(code, str) or not EMAIL_ACCESS_CODE.fullmatch(code):
        return jsonify(error='Enter the email address and six-digit code.'), 400
    email = email.strip().lower()
    code_hash = hashlib.sha256(f'{email}:{code}'.encode('utf-8')).hexdigest()
    now = datetime.now(timezone.utc)
    if not store().consume_email_challenge(email, code_hash, now=now):
        return jsonify(error='The code is invalid or expired.'), 403
    access_token = secrets.token_urlsafe(32)
    expires_at = now + timedelta(days=30)
    store().create_email_access_session(email, access_token, expires_at=expires_at)
    return jsonify(email=email, token=access_token, expires_at=expires_at.isoformat()), 200


@api.get('/jobs/email-access')
def email_access_jobs():
    supplied = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    lookup = getattr(store(), 'email_for_session', None)
    email = lookup(supplied) if supplied and callable(lookup) else None
    if not email:
        abort(401)
    rows = store().list_email_jobs(
        email, now_iso=datetime.now(timezone.utc).isoformat())
    jobs = []
    for job in rows:
        design = job.get('design') or {}
        protocol = design.get('protocol')
        route = ('RNA-level enrichment' if protocol == 'rna_enrichment' else
                 'RT-stop site identification' if protocol == 'rt_stop' else
                 'Descriptive feature counts')
        jobs.append({
            'job_id': job.get('_id'),
            'state': job.get('state'),
            'route': route,
            'analysis_name': design.get('experiment_name') or '',
            'created_at': job.get('created_at'),
            'updated_at': job.get('updated_at'),
            'expires_at': job.get('expires_at'),
            'candidate_rows': job.get('candidate_rows'),
            'notification_state': job.get('notification_state', 'disabled'),
        })
    return jsonify(email=email, jobs=jobs)


@api.delete('/jobs/email-access')
def revoke_email_access():
    supplied = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    lookup = getattr(store(), 'email_for_session', None)
    email = lookup(supplied) if supplied and callable(lookup) else None
    if not email:
        abort(401)
    store().delete_email_access_session(supplied)
    return '', 204


@api.get('/health')
def health():
    store().ping()
    from .workflow_selection import current_entry
    selected = current_entry()
    if selected is not None:
        return jsonify(status='ok', workflow='unified-literature-workflows',
                       reference_snapshot=selected.registry['reference_snapshot'], retention_days=RETENTION_DAYS)
    return jsonify(status='ok', workflow=str(SNAKEFILE), retention_days=RETENTION_DAYS)


@api.get('/profile')
def profile():
    from .workflow_selection import current_entry
    selected = current_entry()
    if selected is not None:
        species = list(selected.entry('cell21')['references'])
        return jsonify(routes=[dict(id='site', label='RT-stop site identification'),
                               dict(id='rna', label='RNA-level identification')],
                       species=[dict(id=name, label=name.replace('-', ' ').title(), enabled=True,
                                     assembly=selected.source_manifest('cell21', name)['assembly']) for name in species],
                       input_formats={name:['fastq'] for name in [*species,'custom']},
                       retention_days=RETENTION_DAYS, reference=selected.registry['reference_snapshot'],
                       stages=list(STAGES), email_notifications=notifications_enabled(), parameters={})
    cfg=archived_config()
    return jsonify(routes=[dict(id='site', label='RT-stop site identification', reference='GRCh38-archive-2025'),
                           dict(id='rna', label='RNA-level identification', reference='GRCm39-45S-meisq-6273')],
                   species=[dict(id=name, label=name.replace('-', ' ').title(), assembly=assembly, enabled=True)
                            for name, assembly in ASSEMBLIES.items()],
                   input_formats={species: ['fastq'] for species in ASSEMBLIES}, retention_days=RETENTION_DAYS,
                   reference='GRCh38-archive-2025', stages=list(STAGES), email_notifications=notifications_enabled(),
                   parameters={key:cfg[key] for key in ('preprocess','mapping','signal')})


@api.get('/references')
def references_catalogue():
    from .workflow_selection import current_entry
    selected = current_entry()
    if selected is not None:
        return jsonify(references=[selected.reference(pid, species) for pid, item in selected.entries.items()
                                   for species in item['references']])
    items = []
    for name, assembly in ASSEMBLIES.items():
        for route_name in ('site', 'rna'):
            mode = default_source(route_name, name)
            if mode == 'archive':
                files = archive_downloads(route_name, name)
                manifest = next(iter(files.values()))
                label = 'Archived analysis reference'
            else:
                manifest, _ = catalogue_bundle(route_name, name)
                names = ['manifest.json', 'genome.fa', 'annotation.tsv', 'annotation.bed'] if route_name == 'site' else ['manifest.json', 'genome.fa', 'rna.fa']
                files = {filename: downloadable(route_name, name, filename) for filename in names}
                label = 'RNAcentral 27'
            items.append(dict(species=name, assembly=assembly, route=route_name,
                              source=mode, reference='GRCh38-archive-2025' if (route_name, name) == ('site', 'human') else
                              'GRCm39-45S-meisq-6273' if (route_name, name) == ('rna', 'mouse') else 'rnacentral-27',
                              annotation=label, manifest_sha256=sha256(manifest),
                              files=[dict(name=filename, url=f'/api/references/{route_name}/{name}/{filename}') for filename in files]))
    return jsonify(references=items)


@api.get('/references/<route_name>/<species>/<filename>')
def download_reference(route_name, species, filename):
    try:
        path = downloadable(route_name, species, filename)
    except (ValueError, FileNotFoundError, KeyError):
        abort(404)
    return send_file(path, as_attachment=True, download_name=filename)


@api.get('/examples/GSE136967')
def example():
    from .workflow_identity import workflow_name
    from .workflow_selection import template
    design=template('cell21',example=True)
    return jsonify(design=design, files=[dict(file_key=s['file_key'], source='server_example') for s in design['samples']],
                   note=f'Validated FASTQ examples for {workflow_name("cell21")}.')


@api.get('/parameters')
def parameters():
    from .literature import PARAMETERS, STUDIES
    from .parameter_contract import parameter_specs
    from .workflow_identity import IDENTITIES, workflow_name
    from .workflow_selection import current_entry
    selected = current_entry()
    pipelines = parameter_specs({**PARAMETERS, **(selected.specs if selected is not None else {})})
    for pid, specs in pipelines.items():
        if pid in IDENTITIES:
            for spec in specs.values():
                help_text = spec.get('help', {})
                reason = help_text.get('default_reason')
                if isinstance(reason, str) and STUDIES[pid] in reason:
                    spec['help'] = dict(help_text, default_reason=reason.replace(STUDIES[pid], workflow_name(pid)))
    if selected is not None:
        return jsonify(routes={}, pipelines=pipelines)
    routes = {}
    for route, catalogue in CATALOGUE.items():
        allowed = {'fastq'}
        routes[route] = {name: {**spec, 'formats': [fmt for fmt in spec['formats'] if fmt in allowed]}
                         for name, spec in catalogue.items() if any(fmt in allowed for fmt in spec['formats'])}
    return jsonify(routes=routes, pipelines=pipelines)


@api.post('/design/review')
def review_example_design():
    try:
        design = json.loads(json.dumps((request.get_json(silent=True) or {})['design']))
        validate_design(design)
        validate_submission_format(design)
        if design.get('pipeline_id'):
            from .workflow_selection import example_paths, public_example_design
            example_paths(design)
            reviewed = public_example_design(design)
            config = configuration(design)
            if reviewed is not design:
                config = dict(config, design=reviewed, analysis_parameters=reviewed['analysis_parameters'])
            from .workflow_identity import public_job_configuration, public_job_design
            example = {'design': design, 'permanent': design.get('example_mode') == 'quick-demo'}
            return jsonify(ready=True, design=public_job_design(example, reviewed),
                           checks=review_checks(reviewed), configuration=public_job_configuration(example, config))
        if design.get('sample_source') not in {'GSE136967', 'mouse-archive'}:
            raise ValueError('This review endpoint is for bundled archive examples')
        expected = required_file_keys(design)
        if design['sample_source'] == 'GSE136967':
            mapping = archived_config()['fastq']
            paths = [ARCHIVE / mapping[key] for key in expected]
        else:
            archived = json.loads((MOUSE_ARCHIVE / 'config/statistics.json').read_text(encoding='utf-8'))
            sources = {role: MOUSE_ARCHIVE / 'resources/validation/inputs' / f'{accession}.fastq.gz'
                       for role, accession in archived['samples'].items()}
            paths = [sources[key] for key in expected]
        if not all(path.is_file() and path.stat().st_size for path in paths):
            raise ValueError('An archive example input file is missing or empty')
        return jsonify(ready=True, design=design, checks=review_checks(design), configuration=configuration(design))
    except (KeyError, TypeError, ValueError) as error:
        return jsonify(error=str(error), checks=review_checks({}, error)), 400


@api.get('/templates/site')
def site_template():
    from .workflow_selection import current_entry
    if request.args.get('generic') == '1' and current_entry() is None:
        return jsonify(design=site_design())
    from .workflow_selection import template
    return jsonify(design=template('cell21'))


@api.get('/templates/rna')
def rna_template():
    from .workflow_selection import current_entry
    if request.args.get('generic') == '1' and current_entry() is None:
        return jsonify(design=rna_design())
    from .workflow_selection import template
    return jsonify(design=template('cell24'))


@api.get('/examples/mouse-archive')
@api.get('/templates/mouse')
def mouse_template():
    from .workflow_selection import template
    return jsonify(design=template('cell24',example=True))


@api.post('/jobs')
def submit():
    if request.is_json:
        from .uploads import submit_staged
        try:
            return submit_staged(request.get_json())
        except (KeyError, TypeError, ValueError, FileNotFoundError, PermissionError) as error:
            status = 404 if isinstance(error, FileNotFoundError) else 403 if isinstance(error, PermissionError) else 400
            return jsonify(error=str(error)), status
    directory=None
    upload_job_id=None
    try:
        design=json.loads(request.form['design'])
        recipient=validate_recipient(request.form.get('notification_email'))
        validate_design(design)
        validate_submission_format(design)
        expected=required_file_keys(design)
        if design.get('sample_source') == 'literature-validation':
            if request.files:raise ValueError('Validated examples use server-provided FASTQ files')
            from .workflow_selection import example_paths
            paths=example_paths(design)
        elif design.get('sample_source') == 'GSE136967':
            if request.files:
                raise ValueError('Example files are selected on the server; remove sample_source to upload replacements')
            mapping=archived_config()['fastq']
            if design['input_format']!='fastq' or not expected <= set(mapping):
                raise ValueError('The example only provides its eight original FASTQ run IDs')
            paths={key:str((ARCHIVE / mapping[key]).resolve()) for key in expected}
        elif design.get('sample_source') == 'mouse-archive':
            if request.files:
                raise ValueError('Example files are selected on the server; remove sample_source to upload replacements')
            archived=json.loads((MOUSE_ARCHIVE / 'config/statistics.json').read_text(encoding='utf-8'))
            source_files={role: MOUSE_ARCHIVE / 'resources/validation/inputs' / f'{accession}.fastq.gz'
                          for role, accession in archived['samples'].items()}
            paths={key:str(source_files[key].resolve()) for key in expected}
        else:
            if set(request.files) != expected:
                raise ValueError(f'Expected file fields: {sorted(expected)}')
            index_keys = {f"{sample['file_key']}_bai" for sample in design['samples']} if design['input_format'] == 'bam' else set()
            upload_job_id=allocate_job_id(current_app.config['RUNTIME'], store())
            directory=job_dir(upload_job_id, record=None) / 'uploads'; directory.mkdir(parents=True)
            (Path(current_app.config['RUNTIME']) / 'job-id-reservations' / upload_job_id).unlink(missing_ok=True)
            paths={}
            for key in sorted(expected):
                filename=request.files[key].filename or ''
                if key not in reference_keys(design) and not IDENT.fullmatch(key.removesuffix('_bai')):
                    raise ValueError('Invalid upload field name')
                valid_suffixes = {'fastq': ('.fastq', '.fastq.gz', '.fq', '.fq.gz'), 'prepared_fastq': ('.fastq', '.fastq.gz'),
                                  'collapsed_fasta': ('.fa', '.fasta', '.fa.gz', '.fasta.gz'),
                                  'count_table': ('.tsv', '.txt'),
                                  'bam': ('.bai',) if key in index_keys else ('.bam',)}
                suffixes = (('.zip',) if key == 'reference_bundle' else ('.tsv',) if key == 'reference_annotation_tsv' else
                            ('.fa.gz', '.fasta.gz', '.fa', '.fasta')) if key in reference_keys(design) else valid_suffixes[design['input_format']]
                if not filename.endswith(suffixes):
                    raise ValueError(f'Invalid filename extension for {key}: expected {suffixes}')
                suffix=next((part for part in suffixes if filename.endswith(part)), Path(filename).suffix)
                if design['input_format']=='collapsed_fasta' and filename.endswith('.gz'): suffix='.fasta.gz'
                target=directory / f'{key}{suffix}'
                size=0
                with target.open('wb') as out:
                    while block := request.files[key].stream.read(8*1024*1024):
                        size+=len(block)
                        limit=MAX_FILE
                        if size>limit: raise ValueError(f'File exceeds {limit//1024**3} GiB limit')
                        out.write(block)
                paths[key]=str(target)
        validate_files(design, paths, deep=False)
        example = design.get('sample_source') in {'GSE136967', 'mouse-archive', 'literature-validation'}
        meta={key:dict(sha256=None, validation='pending', bytes=Path(path).stat().st_size,
                       source='example' if example else 'upload') for key,path in paths.items()}
        if not example and design['input_format'] == 'fastq':
            from .fastq_validation import inspect_fastq
            for key in expected - reference_keys(design):
                checked = inspect_fastq(paths[key])
                meta[key].update(validation='quick_validated', quick_validation_seconds=checked['seconds'])
        return launch(design, paths, meta, upload_job_id, **({'notification_email': recipient} if recipient else {}))
    except (KeyError, TypeError, ValueError, IndexError, json.JSONDecodeError) as error:
        if directory: shutil.rmtree(directory.parent, ignore_errors=True)
        return jsonify(error=str(error)), 400


@api.get('/jobs/<job_id>')
def job_status(job_id):
    from .workflow_identity import public_job_configuration, public_job_design
    job=authorized(job_id)
    directory=job_dir(job_id)
    design = job['design']
    configuration = job.get('configuration') or {}
    analysis_parameters = job.get('analysis_parameters', design.get('analysis_parameters', {}))
    if design.get('pipeline_id') == 'surface':
        from .parameter_contract import surface_saved_parameters
        analysis_parameters = surface_saved_parameters(design, analysis_parameters)
        configuration = dict(configuration, analysis_parameters=surface_saved_parameters(
            design, configuration.get('analysis_parameters', analysis_parameters)))
        design = dict(design, analysis_parameters=surface_saved_parameters(design, design.get('analysis_parameters')))
        if isinstance(configuration.get('design'), dict):
            configuration['design'] = dict(configuration['design'], analysis_parameters=design['analysis_parameters'])
    design = public_job_design(job, design)
    configuration = public_job_configuration(job, configuration)
    result_url = f'#/results?id={job_id}'
    if request.args.get('view') == 'results':
        if design.get('pipeline_id') == 'scoops' and (directory/'analysis/native/cohort/csrna/normalization.json').is_file():
            from .sample_schema import scoops_parameters
            design = dict(design, analysis_parameters=scoops_parameters(design.get('analysis_parameters', {})))
            configuration = dict(configuration, analysis_parameters=scoops_parameters(configuration.get('analysis_parameters', {})))
        return jsonify(job_id=job_id, result_url=result_url, state=job['state'], design={
            key: design[key] for key in ('pipeline_id', 'protocol', 'input_format', 'method',
                                        'reference', 'analysis_parameters', 'project_name', 'species', 'reference_source', 'assembly',
                                        'comparison_plan', 'workflow_name')
            if key in design
        }, configuration={
            key: configuration[key] for key in ('reference', 'pipeline_version', 'analysis_parameters')
            if key in configuration
        }, expires_at=job['expires_at'], permanent=bool(job.get('permanent')), error=job.get('error'))
    progress=[];workflow_stages=[]
    for path in sorted((directory / 'analysis/mapping').glob('*/*.accounting.tsv')):
        with path.open() as handle:
            row=next(csv.DictReader(handle, delimiter='\t'), None)
            if row: progress.append(dict(run=row['run'], stage=row['stage'], input_reads=row.get('input_reads'),
                                         unaligned_reads=row.get('unaligned_reads')))
    mouse_accounting = directory / 'analysis/mouse/counts/accounting.tsv'
    if mouse_accounting.is_file():
        with mouse_accounting.open() as handle:
            progress = [dict(run=row['accession'], stage=row['stage'], input_reads=row.get('input_reads'),
                             unaligned_reads=row.get('unaligned_reads')) for row in csv.DictReader(handle, delimiter='\t')]
    if job['design'].get('pipeline_id'):
        from .literature_examples import mapping_progress, workflow_progress
        progress=mapping_progress(directory,job['design'])
        workflow_stages=workflow_progress(directory,job['design'],job['state'])
    return jsonify(job_id=job_id, state=job['state'], design=design, input_files=job['input_files'],
                   schema_version=job.get('schema_version', '1.1'),
                   analysis_parameters=analysis_parameters if design.get('pipeline_id') == 'surface' or 'analysis_parameters' in job else effective_parameters(design),
                   capabilities=capabilities(job['design']),
                   configuration=configuration if configuration else job.get('configuration'),
                   notification_state=job.get('notification_state', 'disabled'), notification_error=job.get('notification_error'),
                   validation_progress=job.get('validation_progress'),
                   created_at=job.get('created_at'), updated_at=job.get('updated_at'), expires_at=job['expires_at'],
                    permanent=bool(job.get('permanent')), result_url=result_url,
                   error=job.get('error'), failure_stage=job.get('failure_stage'),
                   progress=progress, workflow_stages=workflow_stages, candidate_rows=job.get('candidate_rows'))


@api.get('/jobs/<job_id>/reproduction')
def job_reproduction(job_id):
    job=authorized(job_id)
    if job['state']!='completed':
        return jsonify(error='job not complete'), 409
    from .reproduction import payload
    return jsonify(payload(job, job_dir(job_id)))


@api.get('/jobs/<job_id>/result-sections')
def job_result_sections(job_id):
    job=authorized(job_id)
    if job['state']!='completed':
        return jsonify(error='job not complete'), 409
    from .result_sections import payload
    data = payload(job, job_dir(job_id))
    if job['design'].get('pipeline_id') == 'cell24':
        from .cell24_results import reference_groups
        rows, groups, _, _ = _rna_candidate_summary_data(job_id, job)
        identities = reference_groups(rows)
        data['evidence']['rna_candidates_by_group'] = {
            group: sum(any((row.get('site_counts') or {}).get(group, 0) > 0 for row in fragments)
                       for fragments in identities.values()) for group in groups}
    return jsonify(data)


def result_path(job_id, name):
    path=job_dir(job_id) / 'analysis/result' / name
    if not path.is_file(): abort(404)
    return path


def _file_version(path):
    try:
        stat = Path(path).stat()
    except OSError:
        return None
    return str(Path(path).resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ino


@lru_cache(maxsize=4)
def _cached_rna_candidate_summaries(candidate_version, evidence_version, fasta_version,
                                   groups, site_route, rna_route, public_groups, annotation_version):
    """Reuse the RNA table derived from one completed result snapshot."""
    candidates_path = Path(candidate_version[0])
    if site_route and candidate_version[1] >= LARGE_RESULT_BYTES:
        def build_site_summary():
            candidates = projected_rows(candidates_path, ('candidate_id', 'rna_id', 'rna_type',
                                                          'description', 'annotation_locus'))
            evidence = (projected_rows(evidence_version[0], ('candidate_id', 'group_id', 'site', 'sample_id'))
                        if evidence_version else ())
            return rna_summaries(candidates, evidence, groups, site_route=True, public_groups=public_groups)
        rows = saved_summary(candidates_path.with_name('rna-candidate-summary-cache.json'),
                             (candidate_version, evidence_version, groups), build_site_summary)
    else:
        candidates = load_candidate_index(candidates_path)['candidates']
        if evidence_version and rna_route and annotation_version:
            from .result_groups import evidence_groups
            grouping = evidence_groups(json.loads(annotation_version[1]))
            evidence = (projected for row in projected_rows(evidence_version[0],
                            ('candidate_id', 'group_id', 'comparison', 'scope', 'native_result',
                             'sample_id', 'run_id', 'condition', 'count'))
                        for projected in grouping.project_many(row))
        else:
            evidence = load_evidence_index(evidence_version[0])['evidence'] if evidence_version else ()
        rows = rna_summaries(candidates, evidence, groups, site_route=site_route, rna_route=rna_route, public_groups=public_groups)
    if fasta_version and rows:
        lengths = fasta_lengths(fasta_version[0], {row['rna_id'] for row in rows})
        for row in rows:
            row['sequence_length'] = lengths.get(row['rna_id'])
    if annotation_version:
        from .result_annotations import annotate_summaries, annotations_for_display
        annotation_path, design_json, _, _ = annotation_version
        directory = Path(annotation_path).parent.parent.parent
        design = json.loads(design_json)
        annotate_summaries(directory, design, rows, annotations=annotations_for_display(directory, design))
        if design['pipeline_id'] == 'cell24':
            sequences = {row['rna_id']: row.get('sequence', '').upper().replace('T', 'U')
                         for row in candidates}
            for row in rows:
                row['fragment_sequence'] = sequences.get(row['rna_id'], '')
    return tuple(rows)


def _rna_candidate_summary_data(job_id, job):
    design = job['design']
    directory = job_dir(job_id)
    protocol = design.get('protocol')
    site_route = protocol == 'rt_stop' and design.get('input_format') != 'count_table'
    rna_route = protocol == 'rna_enrichment'
    groups = tuple(dict.fromkeys(sample.get('group_id') or 'Unassigned'
                                 for sample in design.get('samples', [])))
    if design.get('pipeline_id'):
        from .result_groups import JOINT_LABEL, comparison_plan, evidence_groups
        groups = evidence_groups(design).groups or groups
        if design['pipeline_id'] == 'scoops' and design.get('samples'):
            if any(row.get('scope') == 'across_groups' for row in comparison_plan(design)):
                groups = (*groups, JOINT_LABEL)
    candidate_version = _file_version(result_path(job_id, 'candidates.tsv'))
    use_evidence = site_route or (rna_route and design.get('pipeline_id'))
    evidence_version = _file_version(directory / 'analysis/result/evidence.tsv') if use_evidence else None
    fasta_version = (_file_version(_rna_reference_fasta(job_id, design))
                     if rna_route and not design.get('pipeline_id') else None)
    annotation_version = None
    if design.get('pipeline_id'):
        annotation_path = directory / 'analysis/result/candidate-annotations.json'
        # Track all declared inputs of the saved annotation. Use only file metadata.
        from .result_annotations import _read_saved_annotations
        saved = _file_version(annotation_path)
        try:
            value = _read_saved_annotations(*saved) if saved else {}
            sources = tuple(_file_version(row['path']) for row in value.get('input_signature', {}).get('files', []))
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            sources = ()
        annotation_version = (str(annotation_path), json.dumps(design, sort_keys=True), saved, sources)
    lock = _RNA_CANDIDATE_SUMMARY_LOCKS[hash(job_id) % len(_RNA_CANDIDATE_SUMMARY_LOCKS)]
    with lock:
        rows = _cached_rna_candidate_summaries(candidate_version, evidence_version, fasta_version,
                                               groups, site_route, rna_route, bool(design.get('pipeline_id') and rna_route), annotation_version)
    columns = (
        groups if site_route or (rna_route and (design.get('pipeline_id') or len(groups) > 1))
        else ('Supporting mapped sites',)
        if rna_route else ()
    )
    return rows, columns, site_route, rna_route


def _rna_candidate_value(row, key):
    if key == 'rna_id':
        return ' '.join([*(row.get('reference_ids') or []), row.get('rna_id') or ''])
    if key == 'rna_name':
        return ' '.join([row.get('rna_name') or '', *(row.get('alternate_rna_names') or [])])
    if key == 'genomic_intervals':
        return ' '.join(row.get('genomic_intervals') or row.get('reference_intervals') or [])
    if key == 'sequence_length':
        length = row.get('sequence_length')
        return length if length is not None else next(iter(row.get('sequence_lengths') or []), None)
    if key.startswith('site:'):
        return (row.get('site_counts') or {}).get(key[5:], 0)
    return row.get(key)


def _natural_sort_key(value):
    return tuple((1, int(part)) if part.isdigit() else (0, part.casefold())
                 for part in re.split(r'(\d+)', str(value)))


@api.get('/jobs/<job_id>/candidates')
def candidates(job_id):
    job=authorized(job_id)
    if job['state']!='completed': return jsonify(error='job not complete'),409
    limit = min(max(request.args.get('limit', default=100, type=int), 1), 500)
    offset = max(request.args.get('offset', default=0, type=int), 0)
    query = request.args.get('q', '').casefold().strip()
    rows, total = candidate_page(result_path(job_id, 'candidates.tsv'), offset, limit, query)
    from .public_results import public_reference_content
    return jsonify(public_reference_content(
        dict(candidates=rows, total=total, offset=offset, limit=limit)))


def _project_literature_evidence(design, rows):
    if not design.get('pipeline_id') or not design.get('samples'):
        return rows
    from .result_groups import evidence_groups
    grouping = evidence_groups(design)
    return [projected for row in rows for projected in grouping.project_many(row)]


@api.get('/jobs/<job_id>/evidence')
def evidence(job_id):
    job=authorized(job_id)
    if job['state']!='completed': return jsonify(error='job not complete'),409
    cid=request.args.get('candidate_id')
    if not cid: return jsonify(error='candidate_id is required for evidence queries; download evidence.tsv for all rows'),400
    path = site_statistics_evidence_path(job_dir(job_id), job['design'])
    if not path.is_file():
        abort(404)
    rows = indexed_evidence_rows(path, {cid})
    if request.args.get('view') == 'site':
        from .rt_stop_evidence import site_evidence
        design = job['design']
        group = request.args.get('group_id')
        if not group or design.get('protocol') != 'rt_stop' or design.get('input_format') == 'count_table':
            return jsonify(error='Select an RT-stop candidate and its sample group.'), 400
        rows = _project_literature_evidence(design, rows)
        summary = next((row for row in rows if not row.get('sample_id') and
                        (row.get('group_id') or 'Unassigned') == group), None)
        candidate = next(iter(indexed_candidate_rows(result_path(job_id, 'candidates.tsv'),
                                                     candidate_id=cid)), None)
        if summary is None or candidate is None:
            abort(404)
        return jsonify(site_evidence(job_dir(job_id), design, candidate,
                                     dict(summary, group_id=group), rows))
    legacy_site = (not job['design'].get('pipeline_id') and job['design']['protocol'] == 'rt_stop' and
                   job['design']['input_format'] != 'count_table' and
                   'significance_filter' not in job['design'].get('analysis_parameters', {}))
    if legacy_site:
        rows = [dict(row) for row in rows]
    note = complete_legacy_evidence(job_dir(job_id), rows) if legacy_site else ''
    rows = _project_literature_evidence(job['design'], rows)
    if job['design'].get('pipeline_id') == 'cell21':
        from .cell21_statistics import STATISTICS_NOTE
        rows = [dict(row, **evidence_statistics(job['design'], row)) if not row.get('sample_id') else row
                for row in rows]
        note = STATISTICS_NOTE
    from .public_results import public_evidence_fields, public_reference_content
    return jsonify(public_reference_content(dict(
        evidence=[public_evidence_fields(row) for row in rows], total=len(rows), statistics_note=note)))


@lru_cache(maxsize=8)
def _fasta_offsets(path_string, size, modified_ns, inode):
    """Build a reusable byte-offset index for an uncompressed FASTA."""
    del size, modified_ns, inode
    offsets = {}
    path = Path(path_string)
    with path.open('rb') as handle:
        current = None
        sequence_start = None
        while True:
            position = handle.tell()
            line = handle.readline()
            if not line:
                if current is not None:
                    offsets[current] = (sequence_start, position)
                break
            if line.startswith(b'>'):
                if current is not None:
                    offsets[current] = (sequence_start, position)
                current = line[1:].split(None, 1)[0].decode('ascii', 'ignore')
                sequence_start = handle.tell()
    return offsets


@lru_cache(maxsize=4096)
def _gzip_fasta_sequence(path_string, size, modified_ns, inode, identifier):
    del size, modified_ns, inode
    with gzip.open(path_string, 'rt', encoding='ascii') as handle:
        current = None
        chunks = []
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                if current == identifier:
                    return ''.join(chunks).upper()
                current = line[1:].split()[0]
                chunks = []
            elif current == identifier:
                chunks.append(line)
        return ''.join(chunks).upper() if current == identifier else None


def _fasta_sequence(path, identifier):
    """Read one FASTA record through a reusable index or a cached gzip scan."""
    path = Path(path)
    stat = path.stat()
    signature = (str(path.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ino)
    if path.name.endswith('.gz'):
        return _gzip_fasta_sequence(*signature, identifier)
    span = _fasta_offsets(*signature).get(identifier)
    if span is None:
        return None
    with path.open('rb') as handle:
        handle.seek(span[0])
        raw = handle.read(span[1] - span[0])
    return b''.join(raw.split()).decode('ascii').upper()


@api.get('/jobs/<job_id>/candidates/<candidate_id>/sequence')
def candidate_sequence(job_id, candidate_id):
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    candidate = next(iter(indexed_candidate_rows(result_path(job_id, 'candidates.tsv'),
                                                 candidate_id=candidate_id)), None)
    if candidate is None:
        abort(404)
    sequence, sequence_source = _sequence_for_candidate(job_id, job, candidate)
    if not sequence:
        return jsonify(error='Sequence is unavailable for this candidate in the selected reference'), 404
    return jsonify(candidate_id=candidate_id, rna_id=candidate.get('rna_id', ''),
                   sequence=sequence, length=len(sequence), source=sequence_source)


def _sequence_for_candidate(job_id, job, candidate):
    design = job['design']
    if design.get('pipeline_id'):
        from .literature_results import sequence_for
        return sequence_for(job_dir(job_id),design,candidate)
    from .references import archive_downloads, reference_info, route as analysis_route, source as reference_source
    route_name = analysis_route(design)
    sequence = None
    sequence_source = None
    if route_name == 'rna':
        if reference_source(design) == 'archive':
            fasta = archive_downloads('rna', design.get('species', ''))['rna.fa']
        else:
            fasta = reference_info(job_dir(job_id), design)['rna_fasta']
        sequence = _fasta_sequence(fasta, candidate.get('rna_id', ''))
        sequence_source = 'selected RNA reference'
    else:
        interval = candidate.get('annotation_locus', '')
        if not interval:
            # Generic site results keep only the RT-stop locus. Recover the
            # overlapping RNA interval from the selected annotation bundle.
            try:
                if reference_source(design) == 'archive':
                    annotation = archive_downloads('site', design.get('species', ''))['annotation.tsv']
                else:
                    annotation = reference_info(job_dir(job_id), design)['annotation_tsv']
                with Path(annotation).open(encoding='utf-8', newline='') as handle:
                    for row in csv.DictReader(handle, delimiter='\t'):
                        if row.get('rna_id') == candidate.get('rna_id'):
                            interval = f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})"
                            break
            except (OSError, KeyError):
                interval = ''
        match = re.fullmatch(r'(.+):(\d+)-(\d+)\(([+-])\)', interval)
        if match:
            chrom, start, end, strand = match.group(1), int(match.group(2)), int(match.group(3)), match.group(4)
            if reference_source(design) == 'archive':
                fasta = archive_downloads('site', design.get('species', ''))['genome.fa']
            else:
                fasta = reference_info(job_dir(job_id), design)['genome_fasta']
            try:
                with pysam.FastaFile(str(fasta)) as genome:
                    names = (chrom, chrom.removeprefix('chr'), 'MT' if chrom in {'chrM', 'chrMT', 'M'} else chrom)
                    reference = next((name for name in names if name in genome.references), None)
                    if reference is None:
                        raise KeyError(f'{chrom} is absent from the genome FASTA')
                    sequence = genome.fetch(reference, start, end).upper()
                    if strand == '-':
                        sequence = sequence.translate(str.maketrans('ACGTUNRYSWKMBDHV',
                                                                    'TGCAANYRSWMKVHDB'))[::-1]
                sequence_source = 'selected genome annotation interval'
            except (OSError, ValueError, KeyError):
                sequence = None
    return sequence, sequence_source


def _rna_reference_fasta(job_id, design):
    from .references import archive_downloads, reference_info, source as reference_source
    if reference_source(design) == 'archive':
        return archive_downloads('rna', design.get('species', ''))['rna.fa']
    return reference_info(job_dir(job_id), design)['rna_fasta']


@lru_cache(maxsize=16)
def _rna_reference_digests(path: Path, modified_ns: int) -> dict[str, set[str]]:
    """Index exact preset RNA sequences by RNAcentral identifier."""
    matches = defaultdict(set)
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            identifier = RNACENTRAL_ID.search(row.get('rna_id') or '')
            digest = row.get('sequence_sha256') or ''
            if identifier and re.fullmatch(r'[0-9a-f]{64}', digest):
                matches[identifier.group()].add(digest)
    return dict(matches)


def _site_sequence_mismatch(design, rna_id, sequence):
    if design.get('pipeline_id'):return None
    if (design.get('protocol') != 'rt_stop' or reference_source(design) != 'catalog'):
        return None
    identifier = RNACENTRAL_ID.search(rna_id or '')
    if identifier is None:
        return None
    path = Path(current_app.config['RUNTIME']) / 'structures/index' / f"{design.get('species')}-rna-catalog.tsv"
    try:
        digests = _rna_reference_digests(path, path.stat().st_mtime_ns).get(identifier.group())
    except OSError:
        return SITE_REFERENCE_INDEX_MISSING
    return SITE_SEQUENCE_MISMATCH if digests and sequence_digest(sequence) not in digests else None


def _sequence_payload(job_id, design, sequence, source, rna_type='', mismatch_reason=None):
    record, _ = (None, None) if mismatch_reason else lookup_saved_structure(sequence, rna_type)
    return dict(sequence=sequence.upper().replace('T', 'U'), source=source,
                structure=record['dot_bracket'] if record else None,
                structure_info={key: value for key, value in record.items()
                                if key not in {'dot_bracket', 'coordinates'}} if record else None,
                structure_coordinates=record['coordinates'] if record else None,
                structure_access='precomputed' if record else 'unavailable',
                structure_reason=None if record else STRUCTURE_UNAVAILABLE_DISPLAY)


def _visual_candidates(job_id, job):
    rows, columns, _, _ = _rna_candidate_summary_data(job_id, job)
    fragments = None
    if job['design'].get('pipeline_id') == 'cell24':
        from .cell24_results import reference_groups
        fragments = reference_groups(rows)
        rows = [dict(members[0], rna_id=identity, site_counts={
            group: any(member['site_counts'].get(group, 0) > 0 for member in members)
            for group in columns
        }) for identity, members in fragments.items()]
    return rows, fragments


def _group_evidence(job_id):
    return (job_dir(job_id) / 'analysis/result/evidence.tsv').is_file()


@api.get('/jobs/<job_id>/candidate-intersections')
def candidate_intersections(job_id):
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    from .result_visualizations import intersection_summary
    rows, _ = _visual_candidates(job_id, job)
    return jsonify(intersection_summary(rows, job['design'], group_evidence=_group_evidence(job_id)))


@api.get('/jobs/<job_id>/screening-overview')
def screening_overview(job_id):
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    import sqlite3
    from . import screening_overview as overview
    from .public_results import public_reference_content
    directory = job_dir(job_id)
    path = overview.artifact(directory)
    if not path.is_file():
        path = overview.cache_artifact(current_app.config['RUNTIME'], directory)
    if not path.is_file():
        return jsonify(panels=[], status='candidate_evidence')
    panel = request.args.get('panel', type=int)
    offset = max(0, request.args.get('offset', 0, type=int))
    evidence_only = request.args.get('view') == 'evidence'
    try:
        payload = overview.read(path, panel, offset=offset, evidence_only=evidence_only)
    except (OSError, sqlite3.Error, ValueError):
        current_app.logger.warning('Screening overview could not be loaded for %s', job_id)
        return jsonify(panels=[], status='candidate_evidence')
    if payload is None:
        return jsonify(error='Select a comparison from this result.'), 400
    return jsonify(public_reference_content(payload))


@api.get('/jobs/<job_id>/rna-candidates')
def rna_candidates(job_id):
    """Paginate unique RNA identities with per-group RT-stop counts."""
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    rows, columns, site_route, rna_route = _rna_candidate_summary_data(job_id, job)
    fragment_total = None
    if job['design'].get('pipeline_id') == 'cell24':
        from .cell24_results import reference_summaries, sequence_key
        fragment_total = len({sequence_key(row) for row in rows})
        rows, _ = reference_summaries(job_dir(job_id), job['design'], rows)
    all_rows = rows
    if intersection := request.args.get('intersection'):
        from .result_visualizations import candidate_membership, intersection_summary
        summary = intersection_summary(rows, job['design'], group_evidence=_group_evidence(job_id))
        pattern = next((item['groups'] for item in summary['intersections']
                        if item['key'] == intersection), None)
        if pattern is None:
            return jsonify(error='Select an intersection from this result.'), 400
        membership = candidate_membership(rows, [item['name'] for item in summary['groups']])
        rows = [row for row in rows if membership[row['rna_id']] == tuple(pattern)]
    if group := request.args.get('group'):
        from .result_groups import condition_groups
        if not rna_route or group not in {item['name'] for item in condition_groups(job['design'])} or group not in columns:
            return jsonify(error='Select a candidate group from this result.'), 400
        rows = [row for row in rows if (row.get('site_counts') or {}).get(group, 0) > 0]
    allowed_filters = {'rna_type', 'rna_id', 'rna_name', 'genomic_intervals', 'sequence_length'}
    allowed_filters.update('site:' + group for group in columns)
    try:
        filters = json.loads(request.args.get('filters', '{}'))
    except (TypeError, ValueError):
        return jsonify(error='filters must be a JSON object'), 400
    if not isinstance(filters, dict) or any(key not in allowed_filters for key in filters):
        return jsonify(error='one or more candidate filters are unsupported'), 400
    filters = {key: str(value).strip().casefold()[:200] for key, value in filters.items()
               if value is not None and str(value).strip()}
    if filters:
        rows = [row for row in rows if all(needle in str(value if value is not None else '').casefold()
                for key, needle in filters.items() for value in (_rna_candidate_value(row, key),))]
    query = request.args.get('q', '').casefold().strip()
    if query:
        rows = [row for row in rows if query in ' '.join((row['rna_id'], row['rna_name'], row['rna_type'],
                                                        ' '.join(row['genomic_intervals']),
                                                        ' '.join(row.get('reference_ids', [])))).casefold()]
    total = len(rows)
    sort_key = request.args.get('sort', '')
    if sort_key:
        if sort_key not in allowed_filters:
            return jsonify(error='candidate sort field is unsupported'), 400
        descending = request.args.get('direction', 'asc').casefold() == 'desc'
        present, missing = [], []
        for row in rows:
            value = _rna_candidate_value(row, sort_key)
            if value is None or str(value).strip().casefold() in {'', '—', '-', 'n/a', 'na', 'null', 'undefined'}:
                missing.append(row)
            elif sort_key == 'sequence_length' or sort_key.startswith('site:'):
                present.append((float(value), row))
            else:
                present.append((_natural_sort_key(value), row))
        present.sort(key=lambda item: item[0], reverse=descending)
        rows = [row for _, row in present] + missing
    view = request.args.get('view')
    table_view = view in {'table', 'links'}
    limit = request.args.get('limit', default=10 if table_view else None, type=int)
    offset = max(request.args.get('offset', default=0, type=int), 0)
    selected = rows[offset:] if limit is None else rows[offset:offset + min(max(limit, 1), 50 if table_view else 500)]
    if table_view:
        from .database_links import database_links_many
        if view == 'links' or request.args.get('include_links') != 'false':
            links = database_links_many(job_dir(job_id), job['design'], selected, all_annotations=all_rows)
            if view == 'links':
                return jsonify(candidates=[dict(rna_id=row['rna_id'], database_links=link)
                                            for row, link in zip(selected, links)])
            selected = [dict(row, database_links=link) for row, link in zip(selected, links)]
        selected = [dict(row, assembly=job['design'].get('assembly') or '') for row in selected]
        fields = ('database_links', 'assembly', 'rna_id', 'rna_type', 'rna_name', 'reference_ids', 'genomic_intervals', 'reference_intervals',
                  'reference_location_kind', 'location_assemblies', 'location_scopes', 'location_status',
                  'sequence_length', 'sequence_lengths', 'site_counts', 'fragment_count', 'alignment_flank')
        selected = [{key: row[key] for key in fields if key in row} for row in selected]
    from .public_results import public_reference_content
    return jsonify(public_reference_content(dict(
        candidates=selected, total=total, offset=offset, limit=len(selected),
        **({'fragment_total': fragment_total} if fragment_total is not None else {}),
        sample_categories=columns,
        evidence_level='rt_stop' if site_route else 'rna_enrichment' if rna_route else 'descriptive')))


@api.get('/jobs/<job_id>/rna-detail')
def rna_detail(job_id):
    """Return an RNA, its genomic occurrences and per-category candidate evidence."""
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    rna_id = request.args.get('rna_id', '')
    if not rna_id:
        return jsonify(error='rna_id is required'), 400
    design = job['design']
    protocol = design.get('protocol')
    site_route = protocol == 'rt_stop' and design.get('input_format') != 'count_table'
    rna_route = protocol == 'rna_enrichment'
    reference_annotation = fragment_annotations = None
    if design.get('pipeline_id') == 'cell24':
        reference_annotation, members = _cell24_reference(job_id, job, rna_id)
        rna_id = reference_annotation['rna_id']
        candidates = tuple(candidate for member in members for candidate in indexed_candidate_rows(
            result_path(job_id, 'candidates.tsv'), rna_id=member['rna_id']))
        from .cell24_results import sequence_key
        member_index = {member['rna_id']: member for member in members}
        fragment_numbers = {sequence: index for index, sequence in enumerate(
            dict.fromkeys(sequence_key(member) for member in members), 1)}
        fragment_annotations = {}
        for candidate in candidates:
            member = member_index[candidate['rna_id']]
            fragment_annotations[candidate['rna_id']] = dict(number=fragment_numbers[sequence_key(member)],
                sequence=candidate['sequence'].upper().replace('T', 'U'),
                target_intervals=member.get('reference_intervals') or [])
    else:
        candidates = indexed_candidate_rows(result_path(job_id, 'candidates.tsv'), rna_id=rna_id)
    if not candidates:
        abort(404)
    ids = {row['candidate_id'] for row in candidates}
    evidence_path = site_statistics_evidence_path(job_dir(job_id), design)
    evidence_rows = indexed_evidence_rows(evidence_path, ids) if evidence_path.is_file() else ()
    evidence_rows = _project_literature_evidence(design, evidence_rows)
    if site_route and not design.get('pipeline_id') and 'significance_filter' not in design.get('analysis_parameters', {}):
        evidence_rows = [dict(row) for row in evidence_rows]
        complete_legacy_evidence(job_dir(job_id), evidence_rows)
    intervals = sorted({row.get('annotation_locus', '') for row in candidates if row.get('annotation_locus')})
    first = candidates[0]
    sequences = {}
    sequence_contexts = {}
    if reference_annotation is not None:
        if parent := _cell24_parent(job_id, design, rna_id):
            sequences['RNA reference'] = _sequence_payload(job_id, design, parent['sequence'],
                                                           parent['source'], reference_annotation['rna_type'])
    elif site_route:
        from .reference_sequences import selected_reference, relative_position as spliced_position
        selected = selected_reference(job_dir(job_id),design) if design.get('pipeline_id') else None
        if selected is not None:
            unique = [next(row for row in candidates if row.get('annotation_locus') == interval) for interval in intervals]
            sequence_contexts = dict(zip(intervals,selected.lookup(unique)))
        for interval in intervals:
            candidate = next(row for row in candidates if row.get('annotation_locus') == interval)
            if interval in sequence_contexts:
                item = sequence_contexts[interval]
                sequence,source = item['sequence'],item['source']
            else:
                sequence, source = _sequence_for_candidate(job_id, job, candidate)
            if sequence:
                sequences[interval] = _sequence_payload(job_id, design, sequence, source,
                                                        candidate.get('rna_type') or '',
                                                        _site_sequence_mismatch(design, candidate.get('rna_id'), sequence))
    else:
        sequence, source = _sequence_for_candidate(job_id, job, first)
        if sequence:
            sequences['RNA reference'] = _sequence_payload(job_id, design, sequence, source,
                                                           first.get('rna_type') or '')
    if sequences:
        from .rna_modifications import ModificationCatalogError, observations_for_sequence
        catalog_path = current_app.config.get('RNA_MODIFICATION_DATA')
        for item in sequences.values():
            try:
                item['modifications'] = observations_for_sequence(
                    design.get('species', ''), item['sequence'], catalog_path)
            except ModificationCatalogError as error:
                current_app.logger.warning('RNA modification catalog unavailable for %s: %s', job_id, error)
                item['modifications'] = dict(status='unavailable', observations=[], observation_count=0,
                                             reference_occurrences=[])
    groups = list(dict.fromkeys(sample.get('group_id') or 'Unassigned' for sample in design.get('samples', [])))
    if site_route:
        by_candidate = defaultdict(list)
        for row in evidence_rows:
            by_candidate[row['candidate_id']].append(row)
        tables = {group: [] for group in groups}
        for candidate in candidates:
            interval = candidate.get('annotation_locus') or ''
            position = relative_base(candidate.get('locus'), interval)
            if interval in sequence_contexts:
                position = spliced_position(sequence_contexts[interval],candidate.get('locus'))
            sequence = sequences.get(interval, {}).get('sequence') or ''
            base = sequence[position - 1] if position and position <= len(sequence) else ''
            for row in by_candidate[candidate['candidate_id']]:
                if row.get('sample_id'):
                    continue
                group = row.get('group_id') or 'Unassigned'
                effect, effect_state = reported_effect(
                    row.get('log2fc'), status=row.get('fold_change_status'))
                tables.setdefault(group, []).append(dict(candidate_id=candidate['candidate_id'],
                    genomic_site=candidate.get('locus') or '', genomic_interval=interval,
                    relative_position=position, nucleotide=base,
                    log2fc=row['log2fc'] if effect is not None else '', fold_change_status=effect_state,
                    p_value=row.get('p_value') or '', fdr=row.get('fdr') or '',
                    **({key: value for key, value in evidence_statistics(design, row).items()
                        if key not in {'p_value', 'fdr'}} if design.get('pipeline_id') == 'cell21' else {}),
                    observed_signals=[sample for sample in by_candidate[candidate['candidate_id']]
                                      if sample.get('sample_id') and (sample.get('group_id') or 'Unassigned') == group]))
        for rows in tables.values():
            rows.sort(key=lambda row: (row['genomic_interval'], row['relative_position'] or 0, row['genomic_site']))
    else:
        tables = {f"{pair['enriched']}_vs_{pair['input']}": [] for pair in design.get('comparisons', [])} if rna_route else {}
        if rna_route:
            site_file = job_dir(job_id) / 'analysis/mouse/result/glycorna-sites.tsv'
            if site_file.is_file():
                sequence = sequences.get('RNA reference', {}).get('sequence') or ''
                for row in rna_site_rows(site_file, rna_id):
                    for key, value in row.items():
                        if key.endswith('.enriched') and value == 'True':
                            name = key.removesuffix('.enriched')
                            position = int(row['Start']) + 1
                            tables.setdefault(name, []).append(dict(genomic_site='', genomic_interval='',
                                mapped_interval=f"{row['Start']}-{row['End']} (0-based RNA reference)",
                                relative_position=position, nucleotide=sequence[position - 1] if position <= len(sequence) else '', log2fc='',
                                p_value=row.get(name + '.p_value') or '', fdr=row.get(name + '.FDR') or '',
                                observed_signals=[]))
    annotation = dict(rna_id=rna_id, rna_name=rna_name(first), genomic_intervals=intervals,
                      sequence_length=len(next(iter(sequences.values()))['sequence']) if sequences else None)
    if reference_annotation is not None:
        annotation = {key: value for key, value in reference_annotation.items() if key != 'rna_type'}
    elif design.get('pipeline_id'):
        from .result_annotations import annotate_summaries
        annotate_summaries(job_dir(job_id), design, [annotation])
    from .database_links import database_links
    annotation['database_links'] = database_links(job_dir(job_id), design, annotation)
    if request.args.get('download') == 'modifications':
        interval = request.args.get('interval', '')
        if interval not in sequences:
            return jsonify(error='Select a resolved RNA sequence for modification data.'), 400
        bundle = sequences[interval].get('modifications', {})
        response = jsonify(rna_id=rna_id, species=design.get('species'),
                           reference_interval=interval, **bundle)
        response.headers['Content-Disposition'] = 'attachment; filename="rna-modifications.json"'
        return response
    screening = None
    if rna_route and design.get('pipeline_id'):
        from .screening_evidence import screening_evidence
        screening = screening_evidence(job_dir(job_id), design, candidates, evidence_rows,
                                       fragments=fragment_annotations)
    from .public_results import public_evidence_fields, public_reference_content
    sample_evidence = ([public_evidence_fields(row) for row in evidence_rows]
                       if not site_route and reference_annotation is None else [])
    return jsonify(public_reference_content(dict(
        pipeline_id=design.get('pipeline_id'), species=design.get('species') or '',
        assembly=design.get('assembly') or '', native_method=design.get('method'),
        rna_type=first.get('rna_type') or 'Unclassified RNA',
        **annotation,
        sources='; '.join(annotation.get('annotation_sources', [])) or first.get('sources') or '',
        sequences=sequences, tables=tables,
        evidence_level='rt_stop' if site_route else 'rna_enrichment' if rna_route else 'descriptive',
        screening=screening, sample_evidence=sample_evidence)))


def _cell24_reference(job_id, job, identifier):
    from .cell24_results import reference_summaries
    rows, _, _, _ = _rna_candidate_summary_data(job_id, job)
    summaries, groups = reference_summaries(job_dir(job_id), job['design'], rows)
    for reference in summaries:
        members = groups[reference['rna_id']]
        if reference['rna_id'] == identifier or any(row['rna_id'] == identifier for row in members):
            return reference, members
    abort(404)


def _cell24_parent(job_id, design, rna_id):
    from .cell24_results import parent_sequence
    try:
        return parent_sequence(job_dir(job_id), design, rna_id)
    except (OSError, ValueError, KeyError, TypeError) as error:
        current_app.logger.warning('Cell24 full RNA unavailable for %s: %s', job_id, error)
        return None


def _structure_target(job_id, job, rna_id, interval):
    if job['design'].get('pipeline_id') == 'cell24':
        if interval != 'RNA reference':
            return None, '', 'Select the RNA reference sequence.'
        reference, _ = _cell24_reference(job_id, job, rna_id)
        parent = _cell24_parent(job_id, job['design'], reference['rna_id'])
        if parent is None:
            return None, '', 'No complete RNA sequence is available for this reference entry.'
        return parent['sequence'], reference['rna_type'], None
    candidates = list(indexed_candidate_rows(result_path(job_id, 'candidates.tsv'), rna_id=rna_id))
    if not candidates:
        abort(404)
    if job['design']['protocol'] == 'rt_stop' and job['design'].get('input_format') != 'count_table':
        candidate = next((row for row in candidates if row.get('annotation_locus') == interval), None)
        if candidate is None:
            return None, '', 'Select a listed RNA genomic occurrence.'
    elif interval == 'RNA reference':
        candidate = candidates[0]
    else:
        return None, '', 'Select the RNA reference sequence.'
    try:
        sequence, _ = _sequence_for_candidate(job_id, job, candidate)
    except (OSError, ValueError, KeyError, TypeError) as error:
        return None, '', f'Selected RNA reference is invalid: {error}'
    if not sequence:
        return None, '', 'No RNA sequence is available for this reference entry.'
    if reason := _site_sequence_mismatch(job['design'], candidate.get('rna_id'), sequence):
        return None, '', reason
    return sequence, candidate.get('rna_type') or '', None


def generate_queued_structure(job_store, dispatch, directory):
    job_id, sequence, method = (dispatch[key] for key in ('parent', 'sequence', 'method'))
    try:
        write_status(directory, 'running')
        record = (predict_r2dt if method == 'r2dt' else predict_rnafold_isolated)(sequence, directory)
        job_store.record_structure(f'{job_id}:{sequence_digest(sequence)}:{method}', record, job_id=job_id)
        write_status(directory, 'completed')
    except Exception as error:
        write_status(directory, 'failed', error=str(error))
        raise


def _saved_structure_request(job_id, job):
    rna_id, interval = request.args.get('rna_id'), request.args.get('interval')
    if not rna_id or not interval:
        return None, None, 'rna_id and interval are required.'
    sequence, rna_type, error = _structure_target(job_id, job, rna_id, interval)
    if error:
        return None, None, error
    model, layout = lookup_saved_structure(sequence, rna_type)
    return model, layout, None


@api.get('/jobs/<job_id>/rna-structure')
def rna_structure(job_id):
    """Compatibility URL for reading a published RNA structure."""
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='Job must be completed before viewing an RNA structure.'), 409
    model, _, error = _saved_structure_request(job_id, job)
    if error:
        return jsonify(error=error), 400
    if model is None:
        return jsonify(status='unavailable')
    from .public_results import public_reference_content
    return jsonify(status='completed', structure=public_reference_content(model))


@api.get('/jobs/<job_id>/rna-structure-artifact')
def rna_structure_artifact(job_id):
    """Download the same verified layout used on the RNA detail page."""
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='Job must be completed before downloading an RNA structure.'), 409
    if request.args.get('format') != 'json':
        return jsonify(error='format=json is required.'), 400
    model, layout, error = _saved_structure_request(job_id, job)
    if error:
        return jsonify(error=error), 400
    if model is None:
        return jsonify(error=STRUCTURE_UNAVAILABLE_DISPLAY), 404
    return send_file(layout, mimetype='application/json', as_attachment=True,
                     download_name='rna-structure.json')


@api.get('/jobs/<job_id>/qc')
def qc(job_id):
    job=authorized(job_id)
    if job['state']!='completed': return jsonify(error='job not complete'),409
    from .result_alignment import public_qc_rows
    rows = public_qc_rows(job_dir(job_id))
    if rows is None:
        abort(404)
    return jsonify(qc=rows)


def _reference_annotation_path(job_id, design):
    from .references import archive_downloads, reference_info, route as analysis_route, source as reference_source
    if analysis_route(design) != 'site':
        return None
    if design.get('pipeline_id'):
        return None
    if reference_source(design) == 'archive':
        return archive_downloads('site', design.get('species', ''))['annotation.tsv']
    return reference_info(job_dir(job_id), design)['annotation_tsv']


def _site_aligned_rna_categories(job_id, job):
    """Assign final genome RT-stop counts to one overlapping RNA type."""
    annotation_path = _reference_annotation_path(job_id, job['design'])
    if not annotation_path:
        return {}
    by_chrom = {}
    with Path(annotation_path).open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if (row.get('rna_type') or '').casefold() == 'lncrna':
                continue
            try:
                start, end = int(row['start']), int(row['end'])
            except (KeyError, TypeError, ValueError):
                continue
            by_chrom.setdefault(row['chrom'], []).append((start, end, row.get('rna_type') or 'Unclassified RNA'))
    for intervals in by_chrom.values():
        intervals.sort(key=lambda item: item[0])
    parameters = effective_parameters(job['design'])
    mapq = str(parameters.get('mapq', 30))
    section = 'rtstops' if parameters.get('mask') == 'masked' else 'rtstops_unmasked'
    positions_by_chrom = {}
    for signal_path in sorted((job_dir(job['_id']) / 'analysis/mapping').glob('*/genome.signal.json.gz')):
        with gzip.open(signal_path, 'rt', encoding='utf-8') as handle:
            payload = json.load(handle)
        selected = payload.get('signal', {}).get(section, {}).get(mapq, {})
        for strand_counts in selected.values():
            for key, value in strand_counts.items():
                try:
                    chrom, position = key.rsplit(':', 1)
                    position = int(position)
                    positions_by_chrom.setdefault(chrom, {})[position] = positions_by_chrom.setdefault(chrom, {}).get(position, 0) + int(value)
                except (TypeError, ValueError):
                    continue
    counts = {}
    for chrom, positions in positions_by_chrom.items():
        intervals = by_chrom.get(chrom, [])
        if not intervals:
            counts['Unannotated'] = counts.get('Unannotated', 0) + sum(positions.values())
            continue
        active = []
        interval_index = 0
        for position in sorted(positions):
            while interval_index < len(intervals) and intervals[interval_index][0] <= position:
                start, end, category = intervals[interval_index]
                heapq.heappush(active, (end - start, end, category))
                interval_index += 1
            while active and active[0][1] <= position:
                heapq.heappop(active)
            category = active[0][2] if active else 'Unannotated'
            counts[category] = counts.get(category, 0) + positions[position]
    return counts


def _rna_aligned_categories(job_id, job):
    sqlite_path = job_dir(job_id) / 'analysis/mouse/counts/site-counts.sqlite'
    if sqlite_path.is_file():
        with sqlite3.connect(sqlite_path) as connection:
            rows = connection.execute(
                "SELECT RNAtype, SUM(count) FROM site_counts WHERE branch = 'ncRNA' GROUP BY RNAtype"
            ).fetchall()
        return {str(name): int(value) for name, value in rows if name and value}
    return _site_aligned_rna_categories(job_id, job)


def _cell24_category_counts(job_id, job):
    from collections import Counter
    from .cell24_results import reference_groups
    rows, _, _, _ = _rna_candidate_summary_data(job_id, job)
    counts = Counter(members[0]['rna_type'] for members in reference_groups(rows).values())
    return counts


@api.get('/jobs/<job_id>/rna-distribution')
def rna_distribution(job_id):
    """Return final RNA categories and aligned reads grouped by RNA type."""
    job = authorized(job_id)
    if job['state'] != 'completed':
        return jsonify(error='job not complete'), 409
    if (scope := request.args.get('scope')) is not None:
        from .result_distributions import load_distribution
        from .result_visualizations import scoped_distribution
        directory = job_dir(job_id)
        rows, fragments = _visual_candidates(job_id, job)
        payload = None
        if job['design'].get('pipeline_id'):
            try:
                payload = load_distribution(directory, job['design'])
            except (OSError, ValueError, KeyError, TypeError):
                current_app.logger.info('Scoped quantification unavailable for %s', job_id)
        elif scope == 'all':
            return rna_distribution_legacy(job_id, job)
        try:
            return jsonify(scoped_distribution(payload, job['design'], rows, fragments, scope=scope,
                                              key=request.args.get('key', ''),
                                              group_evidence=_group_evidence(job_id)))
        except ValueError as error:
            return jsonify(error=str(error)), 400
    return rna_distribution_legacy(job_id, job)


def rna_distribution_legacy(job_id, job):
    if job['design'].get('pipeline_id'):
        from .result_distributions import load_distribution, METRICS
        try:
            payload = load_distribution(job_dir(job_id), job['design'])
            if job['design']['pipeline_id'] == 'cell24':
                counts = _cell24_category_counts(job_id, job)
                payload = dict(payload, final_rna_categories=[dict(name=name, value=count)
                               for name, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))])
            excluded = {'input_signature', 'sample_support'}
            if request.args.get('view') == 'chart':
                excluded.update(('samples', 'source_sha256'))
            return jsonify({key: value for key, value in payload.items() if key not in excluded})
        except (ValueError, OSError, KeyError) as error:
            current_app.logger.warning('RNA distribution unavailable for %s: %s', job_id, error)
            metric = METRICS.get(job['design']['pipeline_id'], ('assigned_counts', 'Assigned counts by RNA category'))
            category_ids = {}
            with result_path(job_id, 'candidates.tsv').open(encoding='utf-8', newline='') as handle:
                candidate_rows = csv.DictReader(handle, delimiter='\t')
                for row in candidate_rows:
                    category = (row.get('rna_type') or 'Unclassified RNA').strip() or 'Unclassified RNA'
                    category_ids.setdefault(category, set()).add(row.get('rna_id') or row.get('candidate_id') or '')
            category_counts = (_cell24_category_counts(job_id, job) if job['design']['pipeline_id'] == 'cell24'
                               else {category: len(ids) for category, ids in category_ids.items()})
            return jsonify(final_rna_categories=[{'name': name, 'value': value} for name, value in
                           sorted(category_counts.items(), key=lambda item: (-item[1], item[0]))],
                           aligned_read_categories=[], aligned_read_status='unavailable',
                           aligned_read_unit=metric[0], aligned_read_title=metric[1],
                           aligned_read_message='Saved quantification could not be loaded.',
                           aligned_read_help='The saved native counts or their candidate identities are missing or inconsistent.')
    category_ids = {}
    for row in load_candidate_index(result_path(job_id, 'candidates.tsv'))['candidates']:
        category = (row.get('rna_type') or 'Unclassified RNA').strip() or 'Unclassified RNA'
        category_ids.setdefault(category, set()).add(row.get('rna_id') or row.get('candidate_id') or '')
    category_counts = {category: len(ids) for category, ids in category_ids.items()}
    mapped_counts = _rna_aligned_categories(job_id, job)
    return jsonify(final_rna_categories=[{'name': name, 'value': value} for name, value in
                                         sorted(category_counts.items(), key=lambda item: (-item[1], item[0]))],
                   aligned_read_categories=[{'name': name, 'value': value} for name, value in
                                            sorted(mapped_counts.items(), key=lambda item: (-item[1], item[0]))
                                            if name in category_counts])


@api.get('/jobs/<job_id>/comparison')
def comparison(job_id):
    job=authorized(job_id)
    if job['state']!='completed': return jsonify(error='job not complete'),409
    return jsonify(json.loads(result_path(job_id,'archive-comparison.json').read_text()))


@api.get('/jobs/<job_id>/download/<name>')
def download(job_id,name):
    job=authorized(job_id)
    directory=job_dir(job_id)
    if name in {'samples.tsv', 'alignment.tsv', 'qc.tsv'}:
        if job['state'] != 'completed':
            return jsonify(error='Job must be completed before downloading results.'), 409
        from io import BytesIO
        from . import result_alignment
        from .result_sections import samples_tsv, _design
        if name == 'samples.tsv':
            content = samples_tsv(job, directory)
        elif name == 'alignment.tsv':
            alignment = result_alignment.payload(directory, _design(job))
            content = result_alignment.alignment_tsv(alignment) if alignment is not None else None
        else:
            rows = result_alignment.public_qc_rows(directory)
            content = result_alignment.legacy_tsv(rows) if rows is not None else None
        if content is None:
            abort(404)
        return send_file(BytesIO(content.encode('utf-8')), as_attachment=True, download_name=name,
                         mimetype='text/tab-separated-values; charset=utf-8')
    if name == 'candidate-annotations.json' and job['design'].get('pipeline_id'):
        if job['state'] != 'completed':
            return jsonify(error='Job must be completed before downloading annotations.'), 409
        from .result_annotations import load_annotations
        try:
            payload = load_annotations(directory, job['design'])
        except (ValueError, OSError, KeyError, TypeError):
            return jsonify(error='Saved candidate annotations could not be loaded.'), 409
        from .public_results import public_annotation_document
        response = jsonify(public_annotation_document(payload))
        response.headers['Content-Disposition'] = 'attachment; filename="candidate-annotations.json"'
        return response
    if name in {'candidates.tsv', 'evidence.tsv', 'signals.tsv'} and job['design'].get('pipeline_id'):
        if job['state'] != 'completed':
            return jsonify(error='Job must be completed before downloading results.'), 409
        from .public_results import public_result_table
        try:
            projected = public_result_table(directory, job['design'], name)
        except (OSError, ValueError, KeyError, TypeError):
            return jsonify(error='The public result projection could not be prepared.'), 409
        response = send_file(projected, as_attachment=True, download_name=name,
                             mimetype='text/tab-separated-values; charset=utf-8')
        response.call_on_close(projected.close)
        return response
    if name == 'rna-distribution.json' and job['design'].get('pipeline_id'):
        from .result_distributions import load_distribution
        try:
            payload = load_distribution(directory, job['design'])
            if job['design']['pipeline_id'] == 'cell24':
                counts = _cell24_category_counts(job_id, job)
                payload = dict(payload, final_rna_categories=[dict(name=name, value=count)
                               for name, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))])
        except (ValueError, OSError, KeyError):
            return jsonify(error='Saved quantification could not be loaded.'), 409
        from .public_results import public_json_document
        response = jsonify(public_json_document({key: value for key, value in payload.items()
                                                if key != 'sample_support'}))
        response.headers['Content-Disposition'] = 'attachment; filename="rna-distribution.json"'
        return response
    if name == 'archive-comparison.json' and job['design'].get('pipeline_id'):
        if job['state'] != 'completed':
            return jsonify(error='Job must be completed before downloading comparisons.'), 409
        try:
            payload = json.loads((directory/'analysis/result/archive-comparison.json').read_text(encoding='utf-8'))
        except (OSError, ValueError):
            return jsonify(error='The saved comparison could not be loaded.'), 409
        from .public_results import public_json_document
        response = jsonify(public_json_document(payload))
        response.headers['Content-Disposition'] = 'attachment; filename="archive-comparison.json"'
        return response
    allowed={'manifest.json':directory/'manifest.json','config.yaml':directory/'config.yaml',
             'configuration.json':directory/'configuration.json',
             'workflow.log':directory/'workflow.log',
             **{n:directory/'analysis/result'/n for n in ('candidates.tsv','evidence.tsv','signals.tsv','archive-comparison.json')}}
    if job['design'].get('pipeline_id'):
        allowed['native-results.tar.gz']=directory/'analysis/result/native-results.tar.gz'
    elif analysis_route(job['design']) == 'rna':
        allowed['rna-abundance.tsv'] = directory/'analysis/mouse/result/glycorna-rna.tsv'
        allowed['mapped-sites.tsv'] = directory/'analysis/mouse/result/glycorna-sites.tsv'
        allowed['rna-summary.json'] = directory/'analysis/mouse/result/summary.json'
        allowed['mouse-rna.tsv'] = directory/'analysis/mouse/result/glycorna-rna.tsv'
        allowed['mouse-sites.tsv'] = directory/'analysis/mouse/result/glycorna-sites.tsv'
        allowed['mouse-summary.json'] = directory/'analysis/mouse/result/summary.json'
    if name not in allowed or not allowed[name].is_file(): abort(404)
    if name == 'native-results.tar.gz' and job['design'].get('pipeline_id'):
        import tarfile
        from .public_results import public_native_archive
        try:
            projected = public_native_archive(allowed[name], directory/'analysis/result/candidates.tsv')
        except (OSError, ValueError, tarfile.TarError):
            return jsonify(error='The public native-result archive could not be prepared.'), 409
        if projected is not None:
            response = send_file(projected, as_attachment=True, download_name=name,
                                 mimetype='application/gzip')
            response.call_on_close(projected.close)
            return response
    return send_file(allowed[name], as_attachment=True, download_name=name)


@api.delete('/jobs/<job_id>')
def delete_job(job_id):
    job=authorized(job_id, allow_expired=True)
    from .job_queue import current_queue
    queue = current_queue()
    if not queue.prepare_analysis_deletion(job_id):
        return jsonify(error='Could not stop this job. Try again shortly.'), 503
    pid=job.get('worker_pid')
    if pid and job['state'] in {'queued','validating','running'}:
        try: os.killpg(pid, signal.SIGTERM)
        except ProcessLookupError: pass
    source = job_dir(job_id)
    pending = Path(current_app.config['RUNTIME']) / 'deleting'
    staged = None
    try:
        if source.exists():
            pending.mkdir(parents=True, exist_ok=True)
            staged = pending / f'{job_id}-{uuid.uuid4().hex}'
            source.rename(staged)
        store().delete(job_id)
    except OSError as error:
        if staged is not None and staged.exists():
            staged.rename(source)
        return jsonify(error=f'Could not schedule server job deletion: {error}'), 500
    except Exception:
        if staged is not None and staged.exists():
            staged.rename(source)
        raise
    if staged is not None:
        active_pid = pid if job['state'] in {'queued', 'validating', 'running'} else None
        threading.Thread(target=finish_job_deletion, args=(staged, current_app._get_current_object(), source, active_pid),
                         daemon=True, name=f'job-delete-{job_id[:8]}').start()
    return jsonify(state='deleting'), 202


@api.get('/demo-results')
def demo_results():
    """List the public workflow demos without exposing private job records."""
    from .literature import STUDIES
    from .workflow_identity import demo_job_id, workflow_name
    from .result_groups import condition_groups
    entries = []
    for pid in STUDIES:
        ident = demo_job_id(pid)
        job = job_record(ident)
        design = (job or {}).get('design', {})
        available = bool(job and job.get('permanent') and job.get('state') == 'completed'
                         and design.get('pipeline_id') == pid
                         and design.get('sample_source') == 'literature-validation'
                         and design.get('example_mode', 'quick-demo') == 'quick-demo')
        rna_count = site_count = None
        groups = []
        if available:
            groups = condition_groups(design)
            candidates_path = job_dir(ident) / 'analysis/result/candidates.tsv'
            if candidates_path.is_file():
                rna_count, site_count = demo_counts(candidates_path, pid == 'cell21')
        extra = {}
        if available and pid == 'cell24' and rna_count is not None:
            from .cell24_results import reference_groups, sequence_key
            rows, _, _, _ = _rna_candidate_summary_data(ident, job)
            extra['candidate_fragments'] = len({sequence_key(row) for row in rows})
            rna_count = len(reference_groups(rows))
        entries.append(dict(pipeline_id=pid, label=workflow_name(pid),
                            route='site' if pid == 'cell21' else 'rna', job_id=ident,
                            available=available,
                            species=design.get('species') if available else None,
                            assembly=design.get('assembly') if available else None,
                            sample_count=len(design.get('samples', [])) if available else None,
                            rna_candidates=rna_count, site_candidates=site_count, **extra,
                            conditions=groups[0]['conditions'] if len(groups) == 1 else [],
                            condition_groups=groups,
                            result_url=f'#/results?id={ident}' if available else None))
    return jsonify(results=entries)


@api.get('/pipelines')
def literature_catalogue():
    from .workflow_selection import catalogue
    return jsonify(pipelines=catalogue())


@api.get('/pipelines/<pipeline_id>/template')
def literature_template(pipeline_id):
    from .workflow_selection import template
    try:
        return jsonify(design=template(pipeline_id,request.args.get('species'),request.args.get('example')=='1'))
    except (ValueError,KeyError) as error:
        return jsonify(error=str(error)),400


@api.get('/pipelines/<pipeline_id>/reference/<species>')
def literature_reference(pipeline_id,species):
    from .workflow_selection import reference,root,reference_input_manifest
    try:
        payload=reference(pipeline_id,species)
        if request.args.get('upload_manifest')=='1':
            from io import BytesIO
            from .workflow_selection import reference_input_manifest
            content=reference_input_manifest(pipeline_id,species)
            return send_file(BytesIO((json.dumps(content,indent=2)+'\n').encode()),as_attachment=True,download_name='web-reference.json',mimetype='application/json')
        if request.args.get('download')=='1':
            from .workflow_selection import current_entry
            if current_entry() is not None:
                from io import BytesIO
                content = reference_input_manifest(pipeline_id, species)
                return send_file(BytesIO((json.dumps(content,indent=2)+'\n').encode()),as_attachment=True,
                                 download_name='web-reference.json',mimetype='application/json')
            return send_file(root(pipeline_id)/'main/config/references.json',as_attachment=True,download_name=f'{pipeline_id}-references.json')
        return jsonify(reference=payload)
    except (ValueError,KeyError) as error:
        return jsonify(error=str(error)),400


@api.get('/pipelines/<pipeline_id>/reference/<species>/asset/<int:index>')
def literature_reference_asset(pipeline_id,species,index):
    from .workflow_selection import current_entry,reference_files
    try:
        from . import raw_references
        entry=current_entry()
        if entry is not None and raw_references.enabled():
            manifest=entry.source_manifest(pipeline_id,species)
            if manifest.get('reference_snapshot')=='unified-2026-11-07-v1':
                files=raw_references.original_files(
                    pipeline_id,species,entry.reference_files(pipeline_id,species))
                if index<0 or index>=len(files):abort(404)
                item,path=files[index]
                return send_file(path,as_attachment=True,
                                 download_name=Path(item['path']).name,conditional=True)
        files=list(reference_files(pipeline_id,species).values())
        if index<0 or index>=len(files):abort(404)
        from .workflow_selection import reference_input_manifest
        name=reference_input_manifest(pipeline_id,species)['files'][index]['path']
        return send_file(files[index],as_attachment=True,download_name=name)
    except (ValueError,KeyError,FileNotFoundError):abort(404)


@api.get('/pipelines/<pipeline_id>/examples/<species>/<kind>/<int:index>')
def literature_example_download(pipeline_id,species,kind,index):
    from .literature_downloads import example_files,precomputed_files
    try:
        from .workflow_selection import current_entry
        selected = current_entry()
        if selected is not None:
            if kind != 'fastq':abort(404)
            files = selected.example_files(pipeline_id,species)
            if not 0 <= index < len(files):abort(404)
            path = files[index][-1]
            return send_file(path,as_attachment=True,download_name=path.name,conditional=True)
        if kind=='fastq':files=example_files(pipeline_id,species)
        elif kind=='precomputed':files=precomputed_files(pipeline_id,species)
        else:abort(404)
        if not 0<=index<len(files):abort(404)
        path=files[index][-1]
        return send_file(path,as_attachment=True,download_name=path.name,conditional=True)
    except (ValueError,KeyError,FileNotFoundError):abort(404)
