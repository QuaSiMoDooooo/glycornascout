"""RNA secondary structure comparisons with expiring capability links and a frozen example."""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
import fcntl
import hashlib
import hmac
import io
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import signal
import sys
import time
import uuid
import zipfile

from .job_queue import current_queue, stop_queued_tool

from flask import Blueprint, abort, current_app, jsonify, request, send_file
from .secondary_analysis import MAX_BODY, checked_structure, save_json, validate_request

secondary_api = Blueprint('secondary_tool', __name__)


def example_root():
    return Path(current_app.config.get('SECONDARY_EXAMPLE') or Path(__file__).resolve().parents[3] / 'example' / 'secondary-structure')


def resolve_source(value, target):
    """Resolve the selected saved structure using the identification job capability."""
    from .api import authorized, canonical_job_id, job_record, is_expired_id, _structure_target
    from .structure_catalog import lookup as lookup_saved_structure
    if not isinstance(value, dict):
        raise ValueError('Select a saved RNA structure from an RNA detail page.')
    ident, rna_id, interval = (value.get(key) for key in ('job_id', 'rna_id', 'interval'))
    if not all(isinstance(item, str) and item for item in (ident, rna_id, interval)):
        raise ValueError('The source RNA selection is incomplete.')
    ident = canonical_job_id(ident)
    # This operation snapshots saved result data; the source job is never mutated.
    # Match the completed-result capability policy used by RNA detail GET requests.
    if request.headers.get('Authorization', '').removeprefix('Bearer ').strip():
        source_job = authorized(ident)
    else:
        source_job = job_record(ident)
        if not source_job:
            abort(410 if is_expired_id(ident) else 404)
        if source_job.get('state') != 'completed':
            abort(403)
        if source_job.get('expires_at', '9999') <= datetime.now(timezone.utc).isoformat():
            abort(410)
    if source_job['state'] != 'completed':
        raise ValueError('The source identification job must be completed.')
    sequence, rna_type, error = _structure_target(ident, source_job, rna_id, interval)
    if error:
        raise ValueError(error)
    if sequence.upper().replace('T', 'U') != target['sequence']:
        raise ValueError('The target sequence has changed. Reload it from the RNA detail page.')
    record, _ = lookup_saved_structure(sequence, rna_type)
    if record is None:
        raise ValueError('The selected saved structure is unavailable. Open the RNA detail and select a completed structure.')
    checked_structure(target['sequence'], record['dot_bracket'])
    return {**record, 'sequence': target['sequence']}


def jobs_root():
    root = Path(current_app.config['RUNTIME']) / 'secondary-jobs'
    root.mkdir(parents=True, exist_ok=True)
    return root


def tombstone(ident):
    return (jobs_root().parent / 'secondary-expired' / ident).is_file()


def alive(pid):
    if not isinstance(pid, int) or pid < 2:
        return False
    try:
        return not Path(f'/proc/{pid}/stat').read_text().rsplit(')', 1)[-1].lstrip().startswith('Z')
    except OSError:
        return False


def stop_worker(pid, directory):
    if not alive(pid):
        return True
    try:
        args = Path(f'/proc/{pid}/cmdline').read_bytes().split(b'\0')
        if b'glycoserver.secondary_worker' not in args or str(directory).encode() not in args:
            return True  # PID has been reused; this task has no live worker.
        os.killpg(pid, signal.SIGTERM)
        deadline = time.monotonic() + 3
        while alive(pid) and time.monotonic() < deadline:
            time.sleep(.05)
        if alive(pid):
            os.killpg(pid, signal.SIGKILL)
            deadline = time.monotonic() + 1
            while alive(pid) and time.monotonic() < deadline:
                time.sleep(.05)
        return not alive(pid)
    except ProcessLookupError:
        return True
    except OSError:
        return False


def cleanup_expired_jobs():
    root = jobs_root()
    with (root / 'submission.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for path in root.glob('*/status.json'):
            if not re.fullmatch('[a-f0-9]{32}', path.parent.name) or path.parent.is_symlink():
                continue
            try:
                state = json.loads(path.read_text())
                if datetime.fromisoformat(state['expires_at']) > datetime.now(timezone.utc):
                    continue
                if state.get('managed_queue') and not stop_queued_tool('secondary', path.parent.name):
                    continue
                if not state.get('managed_queue') and not stop_worker(state.get('worker_pid'), path.parent):
                    continue
                expired = root.parent / 'secondary-expired'
                expired.mkdir(exist_ok=True)
                (expired / path.parent.name).touch()
                shutil.rmtree(path.parent)
            except (ValueError, KeyError, TypeError, OSError):
                current_app.logger.exception('Could not clean Secondary structure job %s', path.parent.name)


def job(ident):
    if not re.fullmatch('[a-f0-9]{32}', ident):
        abort(404)
    if tombstone(ident):
        abort(410, description='This Secondary structure result has expired.')
    directory = jobs_root() / ident
    if not (directory / 'status.json').is_file():
        abort(404)
    state = json.loads((directory / 'status.json').read_text())
    if datetime.fromisoformat(state['expires_at']) <= datetime.now(timezone.utc):
        abort(410, description='This Secondary structure result has expired.')
    token = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    if token:
        if not hmac.compare_digest(hashlib.sha256(token.encode()).hexdigest(), state['token_hash']):
            abort(403)
    elif state['state'] != 'completed':
        abort(403)
    if not state.get('managed_queue') and state['state'] in {'queued', 'running'} and not alive(state.get('worker_pid')):
        state.update(state='failed', error='The worker stopped. Submit the sequences again.')
        save_json(directory / 'status.json', state)
    return directory, state


@secondary_api.get('/example')
def example():
    root = example_root()
    return jsonify(inputs=json.loads((root / 'request.json').read_text()),
                   result=json.loads((root / 'result.json').read_text()),
                   provenance=json.loads((root / 'example-source.json').read_text()))


@secondary_api.post('/jobs')
def submit():
    raw = request.stream.read(MAX_BODY + 1)
    if len(raw) > MAX_BODY:
        return jsonify(error='The combined request must be at most 64 KiB.'), 413
    try:
        value = json.loads(raw)
        query, target = validate_request(value)
        source = resolve_source(value['target_source'], target) if value.get('target_source') else None
    except (ValueError, TypeError, UnicodeError) as error:
        return jsonify(error=str(error)), 400
    if any(not os.access(Path(sys.executable).parent / name, os.X_OK) for name in ('RNAfold', 'RNAforester', 'RNAdistance')):
        return jsonify(error='Structure comparison is unavailable. Please try again later.'), 503
    root = jobs_root()
    queue = current_queue()
    with queue.lock():
        ident, token = uuid.uuid4().hex, secrets.token_urlsafe(32)
        directory = root / ident
        directory.mkdir(mode=0o700)
        payload = dict(query=value['query'], target=value['target'])
        if source:
            payload['target_source'] = {key: value['target_source'].get(key) for key in ('job_id', 'rna_id', 'interval', 'method')}
            from .api import canonical_job_id
            payload['target_source']['job_id'] = canonical_job_id(payload['target_source']['job_id'])
            save_json(directory / 'target-source.json', source)
        save_json(directory / 'request.json', payload)
        now = datetime.now(timezone.utc)
        state = dict(job_id=ident, state='queued', managed_queue=True, stage='Waiting for the Secondary structure worker',
                     created_at=now.isoformat(), expires_at=(now + timedelta(days=7)).isoformat(),
                     token_hash=hashlib.sha256(token.encode()).hexdigest(),
                     summary=dict(query_length=len(query['sequence']), target_length=len(target['sequence'])))
        save_json(directory / 'status.json', state)
        queue.enqueue('secondary', ident, state['expires_at'], arguments=[])
    return jsonify(job_id=ident, token=token, state='queued', expires_at=state['expires_at']), 202


@secondary_api.get('/jobs/<ident>')
def status(ident):
    directory, state = job(ident)
    payload = {key: value for key, value in state.items() if key not in {'token_hash', 'worker_pid', 'managed_queue'}}
    if state['state'] == 'completed':
        payload['result'] = json.loads((directory / 'result.json').read_text())
        payload['inputs'] = json.loads((directory / 'request.json').read_text())
    return jsonify(payload)


def result_download(directory):
    output = io.BytesIO()
    with zipfile.ZipFile(output, 'w', zipfile.ZIP_DEFLATED) as archive:
        for name in ['request.json', 'result.json', 'provenance.json', 'example-source.json',
                     'query.dbn', 'target.dbn', 'alignment.fasta', 'distances.tsv',
                     'rnaforester.input.txt', 'rnaforester.stdout.txt', 'rnadistance.stdout.txt', 'target-source.json']:
            if (directory / name).is_file():
                archive.write(directory / name, name)
        payload = json.loads((directory / 'request.json').read_text())
        archive.writestr('query.fasta', payload['query'])
        archive.writestr('target.fasta', payload['target'])
    output.seek(0)
    return send_file(output, mimetype='application/zip', as_attachment=True, download_name='secondary-structure-results.zip')


@secondary_api.get('/jobs/<ident>/download')
def download(ident):
    directory, state = job(ident)
    if state['state'] != 'completed':
        return jsonify(error='The Secondary structure search is not complete.'), 409
    return result_download(directory)


@secondary_api.get('/example/download')
def example_download():
    return result_download(example_root())
