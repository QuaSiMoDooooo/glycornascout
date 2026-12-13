"""Capability-scoped Motif jobs, frozen examples and motif-library discovery."""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
import fcntl
import csv
from collections import defaultdict
from functools import lru_cache
import hashlib
import hmac
import json
import math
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

from .workflow_identity import demo_job_id

from flask import Blueprint, abort, current_app, jsonify, request, send_file

from .motif_analysis import (INPUT_FILES, MAX_BYTES, METHODS, checked_mode, parse_fasta, prepare_inputs, read_tsv, save_json,
                             finite, sequence_context_profile, streme_positive_sites)

motif_api = Blueprint('motif_tool', __name__)


def resources() -> Path:
    return Path(current_app.config.get('MOTIF_RESOURCES') or Path(current_app.config['RUNTIME']) / 'motif-resources')


@lru_cache(maxsize=4)
def read_catalog(path: str, modified: int):
    del modified
    return json.loads(Path(path).read_text())


def catalog():
    path = resources() / 'catalog.json'
    if not path.is_file():
        abort(503, description='Motif resources are unavailable. Run scripts/prepare-motif-tool.py in the glycorna environment.')
    return read_catalog(str(path), path.stat().st_mtime_ns)


def checked_methods(values):
    if not isinstance(values, list) or not values or any(value not in METHODS for value in values):
        raise ValueError('Select one or more of AME, FIMO and STREME.')
    return [value for value in METHODS if value in values]


def filter_result(result, methods):
    payload = {**result, 'methods': methods}
    for method in METHODS:
        if method not in methods:
            payload[method] = []
    if 'fimo' not in methods:
        payload.update(hits=[], hit_total=0)
    if not any(method in methods for method in ('fimo', 'ame')):
        payload.update(motifs={}, library=None)
    return payload


@motif_api.get('/catalog')
def get_catalog():
    value = {**catalog(), 'tools': {name: bool(shutil.which(name)) for name in (*METHODS, 'cd-hit-est')}}
    return jsonify(value)


def example_directory(mode: str) -> Path:
    return resources() / ('example-rna' if mode == 'rna' else 'example')


def available_example(mode: str) -> Path:
    catalog()
    directory = example_directory(mode)
    if not (directory / 'result.json').is_file():
        abort(503, description='The selected example is unavailable.')
    return directory


def example_prefix(mode: str) -> str:
    return demo_job_id('cell24' if mode == 'rna' else 'cell21')


@motif_api.get('/example/files/<name>')
def example_file(name):
    try:
        mode = checked_mode(request.args.get('mode', 'site'))
    except ValueError as error:
        return jsonify(error=str(error)), 400
    if name not in INPUT_FILES[mode].values():
        abort(404)
    path = available_example(mode) / name
    if not path.is_file():
        abort(404)
    return send_file(path, as_attachment=True, download_name=f'{example_prefix(mode)}.{name}')


@motif_api.get('/example')
def example_result():
    try:
        mode = checked_mode(request.args.get('mode', 'site'))
        methods = checked_methods(request.args.get('methods', ','.join(METHODS)).split(','))
    except ValueError as error:
        return jsonify(error=str(error)), 400
    directory = available_example(mode)
    return jsonify(filter_result(json.loads((directory / 'result.json').read_text()), methods))


def rna_sequence_context(records):
    """Summarize complete matched RNAs in twenty equal relative-length bins."""
    bin_count = 20
    base_counts = [dict.fromkeys('ACGU', 0) for _ in range(bin_count)]
    positions = [0] * bin_count
    for record in records:
        sequence = record['sequence']
        length = len(sequence)
        for index, base in enumerate(sequence):
            if base in 'ACGU':
                base_counts[index * bin_count // length][base] += 1
        for hit in record['hits']:
            if hit['start'] is not None and hit['end'] is not None:
                midpoint = (hit['start'] + hit['end'] - 2) / 2
                positions[math.floor(midpoint * bin_count / length)] += 1
    profile = []
    for index, counts in enumerate(base_counts):
        total = sum(counts.values())
        profile.append(dict(offset=f'{index * 5}–{(index + 1) * 5}%', denominator=total,
                            **{base: count / total if total else None for base, count in counts.items()}))
    return profile, positions


def motif_sequence_context(directory: Path, method: str, motif_id: str):
    if method not in METHODS or not motif_id:
        raise ValueError('Select an AME, FIMO or STREME motif.')
    result = json.loads((directory / 'result.json').read_text())
    if not any(row.get('motif_id') == motif_id for row in result.get(method, [])):
        raise ValueError('The selected motif is not present in this result.')
    positives = parse_fasta((directory / 'positive.dedup.fasta').read_text())
    site_level = result.get('mode', 'site') == 'site'
    if not site_level and method == 'ame':
        raise ValueError('Select a FIMO or STREME motif for RNA sequence matches.')
    frozen_example = site_level and bool(result.get('cached'))
    metadata_path = directory / ('sites.tsv' if frozen_example else 'positive-representatives.tsv')
    if not frozen_example and not metadata_path.is_file():
        metadata_path = directory / 'windows.tsv'
    metadata_key = 'site_id' if frozen_example else 'record_id'
    metadata = {row[metadata_key]: row for row in read_tsv(metadata_path)} if metadata_path.is_file() else {}
    map_path = directory / 'fimo-sequence-map.tsv'
    original_ids = {row['sequence_id']: row['site_id'] for row in read_tsv(map_path)
                    if row['group'] == 'positive'} if map_path.is_file() else {}
    rna_locations = defaultdict(list)
    annotation_path = directory / 'rna-locations.tsv'
    if frozen_example and annotation_path.is_file():
        for row in read_tsv(annotation_path):
            site_id = row.pop('site_id')
            rna_locations[site_id].append(row)
    matches = defaultdict(list)
    if method in {'ame', 'fimo'}:
        fimo_path = directory / 'fimo-positive' / 'fimo.tsv'
        if not fimo_path.is_file():
            fimo_path = directory / 'fimo-positive.tsv'
        if not fimo_path.is_file() and method == 'ame':
            raise ValueError('This result has no saved FIMO positions for AME motifs.')
        with fimo_path.open(encoding='utf-8') as stream:
            rows = csv.DictReader((line for line in stream if line.strip() and not line.startswith('#')), delimiter='\t')
            for row in rows:
                ident = row['sequence_name']
                if row['motif_id'] == motif_id and ident in positives:
                    matches[ident].append(dict(start=int(row['start']), end=int(row['stop']), strand=row['strand'],
                                               match=row['matched_sequence'].replace('T', 'U'),
                                               p_value=finite(row['p-value']), score=finite(row['score'])))
    else:
        streme_path = directory / 'streme' / 'sites.tsv'
        if not streme_path.is_file():
            streme_path = directory / 'streme-sites.tsv'
        sequence_map_path = directory / 'streme-sequence-map.tsv'
        sequence_map = {site: ident for ident, site in original_ids.items()}
        if sequence_map_path.is_file():
            for row in read_tsv(sequence_map_path):
                streme_id, sequence_id = row.get('streme_sequence_id'), row.get('sequence_id')
                if not streme_id or not sequence_id:
                    raise ValueError('The STREME sequence map is missing a sequence identifier.')
                if streme_id in sequence_map and sequence_map[streme_id] != sequence_id:
                    raise ValueError('The STREME sequence map contains conflicting identifiers.')
                sequence_map[streme_id] = sequence_id
        for ident, row in streme_positive_sites(streme_path, motif_id, positives, sequence_map):
            start, end = int(row['site_Start']), int(row['site_End'])
            match = row['site_Sequence'].replace('T', 'U')
            original = metadata.get(original_ids.get(ident, ident), {})
            # STREME 5.5.8 adds the numeric range start embedded in the frozen FASTA
            # header to its window indices, regardless of genomic strand.
            shift = int(original['start0']) - 1 if frozen_example and original.get('start0') else 0
            start, end = start - shift, end - shift
            if not (1 <= start <= end <= len(positives[ident]) and
                    positives[ident][start - 1:end].replace('T', 'U') == match):
                start = end = None
            matches[ident].append(dict(start=start, end=end, strand='+', match=match,
                                       p_value=None, score=finite(row['site_Score'])))
    windows = []
    for ident, hits in sorted(matches.items()):
        original = metadata.get(original_ids.get(ident, ident), {})
        fields = ('sequence_id', 'rna_id', 'rna_name', 'rna_type')
        if site_level:
            fields += ('site_id', 'position', 'assembly', 'chrom', 'start0', 'end0', 'strand', 'source_site_id', 'rna_position')
        window = {key: original[key] for key in fields if original.get(key) not in (None, '')}
        window.setdefault('sequence_id', original_ids.get(ident, ident))
        if site_level:
            window.setdefault('site_id', original_ids.get(ident, ident))
        locations = rna_locations.get(window.get('site_id', ''), [])
        if not locations and site_level and original.get('rna_start0') and original.get('rna_end0'):
            location_fields = ('rna_start0', 'rna_end0', 'rna_position', 'rna_name')
            locations = [{key: original[key] for key in location_fields if original.get(key)}]
        names = sorted({location['rna_name'] for location in locations if location.get('rna_name')})
        window['rna_name'] = window.get('rna_name') or ' / '.join(names)
        if site_level:
            for hit in hits:
                hit['start'] = hit['start'] - 26 if hit['start'] is not None else None
                hit['end'] = hit['end'] - 26 if hit['end'] is not None else None
        hits.sort(key=lambda hit: (hit['start'] is None, hit['start'] or 0, hit['end'] or 0, hit['strand']))
        windows.append(dict(**window, id=ident, sequence=positives[ident].replace('T', 'U'),
                            rna_locations=locations, hits=hits))
    sequences = [positives[ident] for ident in sorted(matches)] if site_level else []
    evidence = 'ame-fimo' if method == 'ame' else method
    payload = dict(method=method, evidence=evidence, motif_id=motif_id, sequence_count=len(windows), windows=windows)
    if site_level:
        payload['profile'] = sequence_context_profile(sequences)
    else:
        payload['profile'], payload['positions'] = rna_sequence_context(windows) if windows else ([], [])
    return payload


@motif_api.get('/example/sequence-context')
def example_sequence_context():
    try:
        mode = checked_mode(request.args.get('mode', 'site'))
        return jsonify(motif_sequence_context(available_example(mode), request.args.get('method', ''),
                                              request.args.get('motif_id', '')))
    except (ValueError, OSError) as error:
        return jsonify(error=str(error)), 400


def jobs_root() -> Path:
    path = Path(current_app.config['RUNTIME']) / 'motif-jobs'
    path.mkdir(parents=True, exist_ok=True)
    return path


def expired_job_ids_path() -> Path:
    return Path(current_app.config['RUNTIME']) / 'motif-expired-job-ids.txt'


def is_expired_job_id(ident: str) -> bool:
    path = expired_job_ids_path()
    if not path.is_file():
        return False
    with path.open(encoding='ascii', errors='ignore') as stream:
        return any(line.rstrip('\r\n') == ident for line in stream)


def record_expired_job_id(ident: str) -> None:
    """Persist a tombstone before deleting an expired Motif result."""
    path = expired_job_ids_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with (path.parent / 'motif-job-id.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            if is_expired_job_id(ident):
                return
            with path.open('a', encoding='ascii') as stream:
                stream.write(ident + '\n')
                stream.flush()
                os.fsync(stream.fileno())
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def _worker_matches_job(pid: int, directory: Path) -> bool:
    """Avoid signalling an unrelated process if a stored PID has been reused."""
    try:
        args = Path(f'/proc/{pid}/cmdline').read_bytes().split(b'\0')
    except OSError:
        return False
    return (any(b'glycoserver.motif_worker' in arg for arg in args)
            and str(directory).encode() in args)


def _worker_alive(pid: int) -> bool:
    try:
        stat = Path(f'/proc/{pid}/stat').read_text()
        if stat.rsplit(')', 1)[-1].lstrip().startswith('Z'):
            return False
        os.kill(pid, 0)
        return True
    except (FileNotFoundError, ProcessLookupError):
        return False
    except (PermissionError, OSError):
        return True


def _stop_expired_worker(pid: int, directory: Path) -> bool:
    """Stop an expired task before its directory is removed; return when stopped."""
    if not _worker_matches_job(pid, directory):
        return not _worker_alive(pid)
    try:
        os.killpg(pid, signal.SIGTERM)
    except ProcessLookupError:
        return True
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        if not _worker_alive(pid):
            return True
        time.sleep(0.05)
    if _worker_matches_job(pid, directory):
        try:
            os.killpg(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    deadline = time.monotonic() + 1
    while time.monotonic() < deadline:
        if not _worker_alive(pid):
            return True
        time.sleep(0.05)
    return not _worker_alive(pid)


def cleanup_expired_jobs() -> None:
    """Remove expired user Motif jobs while preserving frozen resources/examples."""
    root = jobs_root()
    # Match the submission admission lock so a job cannot be created while cleanup
    # scans or removes it. The worker's ID and directory are fixed before it starts.
    with (root / 'submission.lock').open('a+') as admission:
        fcntl.flock(admission.fileno(), fcntl.LOCK_EX)
        try:
            now = datetime.now(timezone.utc)
            for status_path in root.glob('*/status.json'):
                ident = status_path.parent.name
                if not re.fullmatch('[a-f0-9]{32}', ident):
                    continue
                try:
                    state = json.loads(status_path.read_text())
                    expires = datetime.fromisoformat(state['expires_at'])
                    if expires.tzinfo is None or expires > now:
                        continue
                except (OSError, KeyError, TypeError, ValueError):
                    continue

                directory = status_path.parent
                if state.get('managed_queue') and not stop_queued_tool('motif', ident):
                    continue
                record_expired_job_id(ident)
                if not state.get('managed_queue') and state.get('state') in {'queued', 'validating', 'running'}:
                    try:
                        pid = int(state.get('worker_pid') or 0)
                    except (TypeError, ValueError):
                        pid = 0
                    if pid and not _stop_expired_worker(pid, directory):
                        current_app.logger.warning('Expired Motif worker %s is still stopping; retaining %s',
                                                   pid, ident)
                        continue
                shutil.rmtree(directory, ignore_errors=True)
        finally:
            fcntl.flock(admission.fileno(), fcntl.LOCK_UN)


def job(ident: str):
    if not re.fullmatch('[a-f0-9]{32}', ident):
        abort(404)
    if is_expired_job_id(ident):
        abort(410)
    directory = jobs_root() / ident
    path = directory / 'status.json'
    if not path.is_file():
        abort(404)
    state = json.loads(path.read_text())
    token = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    if token:
        if not hmac.compare_digest(hashlib.sha256(token.encode()).hexdigest(), state['token_hash']):
            abort(403)
    elif request.method == 'GET' and state.get('state') == 'completed':
        # Completed result IDs are capability links. GET endpoints are read-only;
        # active jobs and all non-GET operations continue to require the bearer token.
        pass
    else:
        abort(403)
    if datetime.fromisoformat(state['expires_at']) <= datetime.now(timezone.utc):
        abort(410)
    if not state.get('managed_queue') and state['state'] in {'queued', 'running'}:
        try:
            if state.get('worker_pid'):
                os.kill(state['worker_pid'], 0)
        except ProcessLookupError:
            state.update(state='failed', error='The worker stopped before completion. Submit the input again.')
            save_json(path, state)
    return directory, state


@motif_api.post('/jobs')
def submit(*, source_mode=None, source_job_id=None):
    if request.content_length and request.content_length > 3 * MAX_BYTES + 1024 * 1024:
        return jsonify(error='Each input file must be at most 20 MiB.'), 413
    try:
        value = catalog()
        mode = source_mode or checked_mode(request.form.get('mode', 'site'))
        if set(request.files) - INPUT_FILES[mode].keys():
            raise ValueError('Upload the files specified for the selected Motif analysis mode.')
        methods = checked_methods(json.loads(request.form.get('methods', json.dumps(METHODS) if source_mode else '[]')))
        example_path = example_directory(mode) / 'result.json'
        source_result = json.loads(example_path.read_text()) if source_mode else {}
        species = request.form.get('species', source_result.get('species', ''))
        if source_mode and species != source_result.get('species'):
            raise ValueError('Use the example result species for its prepared inputs.')
        if species not in {row['value'] for row in value['species']}:
            raise ValueError('Select a species from the installed motif library.')
        known = any(method in methods for method in ('ame', 'fimo'))
        texts = {}
        for field, name in INPUT_FILES[mode].items():
            upload = request.files.get(field)
            if source_mode:
                path = example_directory(mode) / name
                if field == 'annotations' and not path.is_file():
                    continue
                with path.open('rb') as source:
                    raw = source.read(MAX_BYTES + 1)
            elif upload is None:
                if field == 'annotations':
                    continue
                if mode == 'rna':
                    raise ValueError('Upload both a Positive RNA FASTA and a Control RNA FASTA.')
                raise ValueError('Upload both a sequence FASTA and a sites TSV.')
            else:
                raw = upload.stream.read(MAX_BYTES + 1)
            if len(raw) > MAX_BYTES:
                raise ValueError('Each input file must be at most 20 MiB.')
            texts[name] = raw.decode('utf-8-sig')
        # Exact downloaded example files are recognized even when re-uploaded.
        if not source_mode and example_path.is_file():
            example = json.loads(example_path.read_text())
            example_hashes = (value['example']['sha256'] if mode == 'site'
                              else example['provenance']['input_sha256'])
            exact_example = species == example.get('species', 'Homo_sapiens') and {
                name: hashlib.sha256(text.encode()).hexdigest() for name, text in texts.items()
            } == example_hashes
            if exact_example:
                return jsonify(state='completed', cached=True, result=filter_result(example, methods))
        executables = set(methods)
        if mode == 'site':
            executables.add('cd-hit-est')
            if 'ame' in methods:
                executables.add('fimo')
        for name in sorted(executables):
            if not shutil.which(name):
                raise ValueError(f'{name} is unavailable in the webserver environment.')
        _, summary = prepare_inputs(mode, texts)
        if known and not (resources() / 'libraries' / f'{species}.meme').is_file():
            raise ValueError('The selected species motif matrix is unavailable.')
    except (ValueError, UnicodeError, TypeError) as error:
        return jsonify(error=str(error)), 400
    root = jobs_root()
    queue = current_queue()
    with queue.lock():
        ident = uuid.uuid4().hex
        while is_expired_job_id(ident) or (root / ident).exists():
            ident = uuid.uuid4().hex
        token = secrets.token_urlsafe(32)
        directory = root / ident
        directory.mkdir(mode=0o700)
        for name, text in texts.items():
            (directory / name).write_text(text, encoding='utf-8')
        save_json(directory / 'request.json', dict(species=species, methods=methods, mode=mode))
        now = datetime.now(timezone.utc)
        state = dict(job_id=ident, state='queued', managed_queue=True, stage='Waiting for the Motif worker', methods=methods,
                     species=species, mode=mode, summary=summary, created_at=now.isoformat(),
                     expires_at=(now + timedelta(days=7)).isoformat(),
                     token_hash=hashlib.sha256(token.encode()).hexdigest())
        if source_job_id:
            state['source_job_id'] = source_job_id
        save_json(directory / 'status.json', state)
        queue.enqueue('motif', ident, state['expires_at'], arguments=[str(resources().resolve())])
    return jsonify(job_id=ident, token=token, state='queued', cached=False), 202


@motif_api.get('/jobs/<ident>')
def status(ident):
    directory, state = job(ident)
    payload = {key: value for key, value in state.items() if key not in {'token_hash', 'worker_pid', 'managed_queue'}}
    if state['state'] == 'completed':
        payload['result'] = json.loads((directory / 'result.json').read_text())
    return jsonify(payload)


@motif_api.get('/jobs/<ident>/sequence-context')
def job_sequence_context(ident):
    directory, state = job(ident)
    if state['state'] != 'completed':
        return jsonify(error='The motif analysis is not complete.'), 409
    try:
        return jsonify(motif_sequence_context(directory, request.args.get('method', ''),
                                             request.args.get('motif_id', '')))
    except (ValueError, OSError) as error:
        return jsonify(error=str(error)), 400


@motif_api.get('/example/download')
def example_download():
    try:
        mode = checked_mode(request.args.get('mode', 'site'))
    except ValueError as error:
        return jsonify(error=str(error)), 400
    return result_download(available_example(mode), f'{example_prefix(mode)}.motif-results.zip')


@motif_api.get('/jobs/<ident>/download')
def download(ident):
    directory, _ = job(ident)
    return result_download(directory, 'motif-results.zip')


def result_download(directory: Path, name: str):
    # A random temporary archive avoids races when two downloads start together;
    # it is removed after send_file has opened its file descriptor on Linux.
    path = directory / f'.download-{uuid.uuid4().hex}.zip'
    try:
        with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as archive:
            for item in sorted(directory.rglob('*')):
                if (item.is_file() and not item.is_symlink() and item.suffix != '.zip'
                        and item.name not in {'status.json'} and not item.name.startswith('.')):
                    archive.write(item, item.relative_to(directory))
        response = send_file(path, as_attachment=True, download_name=name)
    finally:
        path.unlink(missing_ok=True)
    return response
