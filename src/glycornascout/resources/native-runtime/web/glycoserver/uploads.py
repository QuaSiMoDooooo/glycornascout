"""Temporary, token-gated uploads and pre-submission review."""
from __future__ import annotations

import copy
import fcntl
import hashlib
import json
import os
import re
import secrets
import shutil
import threading
import time
import uuid
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from pathlib import Path

from flask import Blueprint, current_app, jsonify, request

from .workflow import required_file_keys, validate_design, validate_submission_format
from .notifications import validate_recipient
from .review import configuration, review_checks
from .references import reference_keys, validate_annotation, validate_fasta
from . import sample_schema as sample_contract, workflow_selection

uploads = Blueprint('uploads', __name__)
UPLOAD_TTL = timedelta(hours=24)
MAX_FILE = 16 * 1024**3
MAX_REFERENCE_FILE = 16 * 1024**3
MAX_SOURCE_FILE = 128 * 1024**3
SUFFIXES = {
    'fastq': ('.fastq.gz', '.fq.gz', '.fastq', '.fq'),
}
REFERENCE_SUFFIXES = {'reference_bundle': ('.zip',), 'reference_genome_fasta': ('.fa.gz', '.fasta.gz', '.fa', '.fasta'),
                      'reference_rna_fasta': ('.fa.gz', '.fasta.gz', '.fa', '.fasta'),
                      'reference_annotation_tsv': ('.tsv',)}
SESSION_ID = re.compile(r'^[a-f0-9]{32}$')
_DEFAULT_FILENAME_SCHEMA = object()
_LENIENT_GENERIC_FILENAME_SCHEMA = object()


def now():
    return datetime.now(timezone.utc)


def root():
    return Path(current_app.config['RUNTIME']) / 'uploads'


def directory(ident):
    if not SESSION_ID.fullmatch(ident):
        raise ValueError('Invalid upload session ID')
    return root() / ident


@contextmanager
def session_lock(ident):
    path = directory(ident)
    if not path.is_dir():
        raise FileNotFoundError('Upload session not found')
    with (path / '.lock').open('a+b') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            yield path
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def read_session(path):
    value = json.loads((path / 'session.json').read_text())
    if value['expires_at'] <= now().isoformat():
        raise ValueError('Upload session expired; upload the files again')
    token = request.headers.get('Authorization', '').removeprefix('Bearer ').strip()
    if not token or not secrets.compare_digest(hashlib.sha256(token.encode()).hexdigest(), value['token_sha256']):
        raise PermissionError('Invalid upload session token')
    if value['state'] != 'open':
        raise ValueError('Upload session has already been submitted')
    return value


def save_session(path, value):
    temporary = path / 'session.json.tmp'
    temporary.write_text(json.dumps(value, sort_keys=True))
    temporary.replace(path / 'session.json')


def response_error(error):
    status = 404 if isinstance(error, FileNotFoundError) else 403 if isinstance(error, PermissionError) else 400
    return jsonify(error=str(error)), status


def parse_name(filename, fmt, role='fastq', workflow_schema=_DEFAULT_FILENAME_SCHEMA):
    if not filename or len(filename) > 255 or filename != Path(filename).name or '\\' in filename or filename.startswith('.') or any(ord(c) < 32 for c in filename):
        raise ValueError('Filename must be a basename of at most 255 characters without control characters')
    from .source_compiler.source_contract import upload_suffixes
    suffixes = SUFFIXES[fmt] if role == 'fastq' else REFERENCE_SUFFIXES.get(role, upload_suffixes(role))
    suffix = next((item for item in suffixes if filename.endswith(item)), None)
    if suffix is None:
        raise ValueError(f'{filename}: expected {", ".join(suffixes)}')
    if role != 'fastq':
        return suffix, None
    if workflow_schema is None:
        return suffix, None
    if workflow_schema is _LENIENT_GENERIC_FILENAME_SCHEMA:
        try:
            return sample_contract.parse_filename(filename, None)
        except ValueError:
            return suffix, None
    if workflow_schema is _DEFAULT_FILENAME_SCHEMA:
        workflow_schema = None
    return sample_contract.parse_filename(filename, workflow_schema)


def public_session(value):
    return dict(upload_id=value['id'], input_format=value['input_format'], expires_at=value['expires_at'],
                files=list(value['files'].values()), reviewed=bool(value.get('review')))


@uploads.post('/uploads')
def create_upload():
    body = request.get_json(silent=True) or {}
    fmt = body.get('input_format')
    if fmt not in SUFFIXES:
        return jsonify(error='Only FASTQ (.fq, .fq.gz, .fastq or .fastq.gz) uploads are supported'), 400
    pipeline_id = body.get('pipeline_id')
    species = body.get('species')
    if pipeline_id:
        if not isinstance(species, str) or not species:
            return jsonify(error='species is required for a literature workflow upload'), 400
        try:
            contract = workflow_selection.sample_schema_for_profile(pipeline_id, species)
        except (ValueError, KeyError) as error:
            return jsonify(error=str(error)), 400
    else:
        contract = sample_contract.generic_schema()
    ident = uuid.uuid4().hex
    token = secrets.token_urlsafe(32)
    path = directory(ident)
    path.mkdir(parents=True, mode=0o700)
    value = dict(id=ident, input_format=fmt, state='open', expires_at=(now()+UPLOAD_TTL).isoformat(),
                 token_sha256=hashlib.sha256(token.encode()).hexdigest(), files={}, review=None,
                 pipeline_id=pipeline_id or None, species=species or None, sample_schema=contract)
    save_session(path, value)
    return jsonify(**public_session(value), token=token), 201


@uploads.get('/uploads/<ident>')
def upload_status(ident):
    try:
        with session_lock(ident) as path:
            value = read_session(path)
            changed = False
            for file_id, entry in value['files'].items():
                if entry['status'] == 'validating' and time.time() - entry.get('validation_started_at', 0) > 30:
                    entry['validation_started_at'] = time.time()
                    start_quick_validation(ident, file_id)
                    changed = True
            if changed:
                save_session(path, value)
            return jsonify(public_session(value))
    except (ValueError, FileNotFoundError, PermissionError) as error:
        return response_error(error)


@uploads.delete('/uploads/<ident>')
def discard_upload(ident):
    try:
        with session_lock(ident) as path:
            read_session(path)
            shutil.rmtree(path, ignore_errors=True)
            return '', 204
    except (ValueError, FileNotFoundError, PermissionError) as error:
        return response_error(error)


def preflight(path, value, entry):
    file_path = path / entry['file_id'] / entry['stored_name']
    role = entry.get('role', 'fastq')
    if role.startswith('source__'):
        # Native source semantics, taxonomy, release and all records are validated by the offline compiler.
        # Read the compression header now; do not label this as full content verification.
        if entry['suffix'].endswith('.gz'):
            import gzip
            with gzip.open(file_path,'rb') as stream:
                stream.read(4096)
        elif not file_path.stat().st_size:
            raise ValueError('Original source file is empty')
        entry.update(status='valid', validation='source_staged')
        return
    if role == 'reference_bundle':
        from . import source_zip
        if source_zip.selected(entry.get('reference_design')):
            entry['reference_profile']=source_zip.inspect(file_path,entry['reference_design'])
            entry.update(status='valid',validation='filenames_checked')
            return
        from .workflow_selection import inspect_bundle
        entry['reference_profile']=inspect_bundle(file_path)
    elif role == 'reference_annotation_tsv':
        validate_annotation(file_path)
    elif role in REFERENCE_SUFFIXES:
        validate_fasta(file_path, rna=role == 'reference_rna_fasta')
    else:
        raise ValueError('Unknown reference file role')
    entry['status'] = 'valid'
    entry['validation'] = 'fully_verified'


def start_quick_validation(ident, file_id):
    """Run the 2,000-read check after the upload response can return."""
    app = current_app._get_current_object()

    def check():
        with app.app_context():
            try:
                with session_lock(ident) as path:
                    value = json.loads((path / 'session.json').read_text())
                    entry = value['files'].get(file_id)
                    if value['state'] != 'open' or entry is None:
                        return
                    target = path / file_id / entry['stored_name']
                try:
                    from .fastq_validation import inspect_fastq
                    result = inspect_fastq(target)
                    status, error = 'quick_validated', None
                except Exception as exc:
                    result = {}
                    status, error = 'invalid', str(exc).replace(target.name, entry['name'], 1)
                with session_lock(ident) as path:
                    value = json.loads((path / 'session.json').read_text())
                    if value['state'] != 'open' or file_id not in value['files']:
                        return
                    value['files'][file_id].update(status=status, validation=status, error=error,
                                                   quick_validation_seconds=result.get('seconds'),
                                                   quick_reads=result.get('reads'))
                    value['review'] = None
                    save_session(path, value)
            except (FileNotFoundError, KeyError, ValueError):
                return

    threading.Thread(target=check, name=f'fastq-check-{file_id[:8]}', daemon=True).start()


@uploads.post('/uploads/<ident>/files')
def upload_file(ident):
    try:
        with session_lock(ident) as path:
            value = read_session(path)
            if value['input_format'] not in SUFFIXES:
                raise ValueError('This upload session uses an unsupported format; start a new FASTQ session')
            if 'file' not in request.files:
                raise ValueError('file is required')
            upload = request.files['file']
            name = upload.filename or ''
            role = request.form.get('role', 'fastq')
            contract = _LENIENT_GENERIC_FILENAME_SCHEMA
            if role == 'fastq' and value.get('pipeline_id'):
                contract = workflow_selection.sample_schema_for_profile(value['pipeline_id'], value['species'])
            suffix, parsed = parse_name(name, value['input_format'], role, workflow_schema=contract)
            from . import source_zip
            zip_design = None
            if role=='reference_bundle' and request.form.get('reference_input_schema') in source_zip.SCHEMAS:
                zip_design=dict(reference_source='custom',reference_input_schema=request.form['reference_input_schema'],
                    pipeline_id=request.form.get('pipeline_id'),species=request.form.get('species'))
                source_zip.requirements(zip_design['pipeline_id'],zip_design['species'])
            if any(item['name'].casefold() == name.casefold() and item.get('role','fastq') == role for item in value['files'].values()):
                raise ValueError(f'Duplicate filename: {name}')
            file_id = uuid.uuid4().hex
            target_dir = path / file_id
            target_dir.mkdir(mode=0o700)
            target = target_dir / ('data'+suffix)
            entry = dict(file_id=file_id, name=name, suffix=suffix, role=role, stored_name=target.name,
                         bytes=0, sha256=None, parsed=parsed, status='uploading', error=None)
            if zip_design is not None:entry['reference_design']=zip_design
            value['files'][file_id] = entry
            value['review'] = None
            save_session(path, value)
        started = time.monotonic()
        digest = hashlib.sha256()
        size = 0
        try:
            with target.open('wb') as out:
                while block := upload.stream.read(8 * 1024 * 1024):
                    size += len(block)
                    limit = (MAX_SOURCE_FILE if role.startswith('source__') else
                             MAX_FILE if role == 'fastq' else MAX_REFERENCE_FILE)
                    if size > limit:
                        raise ValueError(f"{name}: file exceeds {limit//1024**3} GiB limit")
                    digest.update(block)
                    out.write(block)
            if not size:
                raise ValueError(f'{name}: file is empty')
            with session_lock(ident) as path:
                value = read_session(path)
                entry = value['files'][file_id]
                entry.update(bytes=size, sha256=digest.hexdigest(), upload_seconds=round(time.monotonic()-started, 3),
                             status='validating')
                if role == 'fastq':
                    entry['validation_started_at'] = time.time()
                    save_session(path, value)
                    start_quick_validation(ident, file_id)
                else:
                    try:
                        preflight(path, value, entry)
                    except (ValueError, OSError, UnicodeError, EOFError) as error:
                        if zip_design is not None:raise
                        entry.update(status='invalid', error=str(error))
                save_session(path, value)
                return jsonify(entry), 201
        except Exception:
            with session_lock(ident) as path:
                value = read_session(path)
                value['files'].pop(file_id, None)
                save_session(path, value)
            shutil.rmtree(target_dir, ignore_errors=True)
            raise
    except (ValueError, FileNotFoundError, PermissionError, OSError) as error:
        return response_error(error)


@uploads.delete('/uploads/<ident>/files/<file_id>')
def remove_file(ident, file_id):
    try:
        with session_lock(ident) as path:
            value = read_session(path)
            if file_id not in value['files']:
                raise ValueError('Unknown file ID')
            entry = value['files'].pop(file_id)
            shutil.rmtree(path / file_id, ignore_errors=True)
            value['review'] = None
            save_session(path, value)
            return '', 204
    except (ValueError, FileNotFoundError, PermissionError) as error:
        return response_error(error)


def check_review(value, design, file_map):
    design = validate_design(copy.deepcopy(design))
    validate_submission_format(design)
    if design.get('sample_source'):
        raise ValueError('Archive examples use server files and cannot use uploaded files')
    if design.get('pipeline_id'):
        if value.get('pipeline_id') != design.get('pipeline_id'):
            raise ValueError('Upload session belongs to a different workflow; start a new session')
        if value.get('species') != design.get('species'):
            raise ValueError('Upload session belongs to a different species; start a new session')
        if not isinstance(value.get('sample_schema'), dict):
            raise ValueError('Upload session predates the workflow sample contract; start a new session')
    if design['input_format'] != value['input_format']:
        raise ValueError('input_format changed; create a new upload session')
    expected = required_file_keys(design)
    if not isinstance(file_map, dict) or set(file_map) != expected:
        raise ValueError(f'File mapping must contain exactly these fields: {sorted(expected)}')
    if any(not isinstance(v, (str, list)) or (isinstance(v, list) and
            any(not isinstance(i, str) for i in v)) for v in file_map.values()):
        raise ValueError('File mapping values must be upload IDs or lists of upload IDs')
    assigned = [item for value in file_map.values() for item in (value if isinstance(value,list) else [value])]
    if len(set(assigned)) != len(assigned):
        raise ValueError('Each uploaded file may be assigned only once')
    if set(assigned) != set(value['files']):
        raise ValueError('Every uploaded file must be assigned exactly once')
    from .raw_references import is_direct, requirements
    required = {r['role']:r for r in requirements(design['pipeline_id'],design['species'],design['reference_input_schema'])} if is_direct(design) else {}
    sample_file_keys = {
        key for sample in design.get('samples', [])
        for key in [*(sample.get('read1_keys') or []), *(sample.get('read2_keys') or [])]
    }
    for key, selection in file_map.items():
        ids = selection if isinstance(selection,list) else [selection]
        if not ids or (len(ids)>1 and not required.get(key,{}).get('multiple')
                       and key not in sample_file_keys):
            raise ValueError(key+': choose exactly one file, or all pages for a paginated source')
    expanded = [(key, item) for key, selection in file_map.items() for item in (selection if isinstance(selection,list) else [selection])]
    for key, file_id in expanded:
        entry = value['files'].get(file_id)
        if entry is None or entry['status'] not in {'valid', 'quick_validated'}:
            raise ValueError(f'{key}: file has not passed content validation')
        role = key if key in reference_keys(design) else 'fastq'
        if role == 'fastq' and design.get('pipeline_id'):
            parsed = entry.get('parsed')
            if not isinstance(parsed, dict) or not parsed.get('filename_valid'):
                raise ValueError(f'{entry.get("name", key)}: FASTQ filename has not passed the workflow sample contract')
        if role=='reference_bundle':
            profile=entry.get('reference_profile',{})
            from .workflow_selection import current_entry
            selected = current_entry()
            if selected is not None:
                source = directory(value['id'])/file_id/entry['stored_name']
                from .workflow_selection import inspect_bundle
                current = inspect_bundle(source, design)
                from .raw_references import is_raw
                if is_raw(current) and is_raw(profile):
                    if any(current.get(k) != profile.get(k) for k in ('species','assembly','files')):
                        raise ValueError('Reference ZIP contract changed; validate the upload again')
                    profile = current
                elif current != profile:
                    raise ValueError('Reference ZIP contract changed; validate the upload again')
            if any(profile.get(k)!=design.get(k) for k in ('pipeline_id','species','assembly')):
                raise ValueError('Reference ZIP workflow, species and assembly must match the analysis')
        if entry.get('role', 'fastq') != role:
            raise ValueError(f'{key}: selected file has the wrong reference role')
        from .source_compiler.source_contract import upload_suffixes
        if entry['suffix'] not in (REFERENCE_SUFFIXES.get(role,upload_suffixes(role)) if role != 'fastq' else SUFFIXES[design['input_format']]):
            raise ValueError(f'{key}: file format does not match input_format')
    if design.get('pipeline_id'):
        sample_contract.validate_file_assignments(
            design['samples'], file_map, value['files'], design['sample_schema']
        )
    return design


def review_digest(design, file_map, value):
    payload = dict(design=design, file_map=file_map,
                   checksums={key:[value['files'][i]['sha256'] for i in
                              (selection if isinstance(selection,list) else [selection])]
                              for key,selection in file_map.items()})
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


@uploads.post('/uploads/<ident>/review')
def review_upload(ident):
    try:
        with session_lock(ident) as path:
            value = read_session(path)
            body = request.get_json(silent=True) or {}
            design = check_review(value, body.get('design'), body.get('file_map'))
            digest = review_digest(design, body['file_map'], value)
            export = configuration(design, {key: ([value['files'][i]['name'] for i in file_id] if isinstance(file_id,list) else value['files'][file_id]['name'])
                                            for key, file_id in body['file_map'].items()})
            value['review'] = digest
            save_session(path, value)
            checks = review_checks(design)
            checks[0]['detail'] = 'FASTQ quick check passed; full gzip and FASTQ verification runs before analysis'
            return jsonify(ready=True, review_id=digest, design=design, checks=checks,
                           configuration=export)
    except (ValueError, KeyError, TypeError, FileNotFoundError, PermissionError) as error:
        return jsonify(error=str(error), checks=review_checks({}, error)), response_error(error)[1]


def submit_staged(body):
    from .api import job_dir, launch
    recipient = validate_recipient(body.get('notification_email'))
    ident = body.get('upload_id', '')
    with session_lock(ident) as path:
        value = read_session(path)
        design = check_review(value, body.get('design'), body.get('file_map'))
        digest = review_digest(design, body['file_map'], value)
        if not value.get('review') or body.get('review_id') != digest or value['review'] != digest:
            raise ValueError('Review is stale; run Review & Submit checks again')
        job_id = uuid.uuid4().hex
        destination = job_dir(job_id, record=None) / 'uploads'
        destination.mkdir(parents=True)
        paths = {}
        metadata = {}
        try:
            for key, selection in body['file_map'].items():
                ids = selection if isinstance(selection,list) else [selection]
                for index, file_id in enumerate(ids):
                    stage_uploaded_file(value, path, destination, key, file_id, index if isinstance(selection,list) else None, paths, metadata)
            response = launch(design, paths, metadata, job_id, **({'notification_email': recipient} if recipient else {}))
        except Exception:
            shutil.rmtree(destination.parent, ignore_errors=True)
            raise
        value['state'] = 'submitted'
        from .source_zip import selected as zip_selected
        if zip_selected(design):
            for entry in value['files'].values():
                if entry.get('role')=='reference_bundle':
                    shutil.rmtree(path/entry['file_id'],ignore_errors=True)
        save_session(path, value)
        return response


def stage_uploaded_file(value, path, destination, key, file_id, index, paths, metadata):
    entry = value['files'][file_id]
    source = path / file_id / entry['stored_name']
    if key == 'source__rfam-family-fastas':
        target = destination / key / entry['name']
        target.parent.mkdir(parents=True, exist_ok=True)
    else:
        target = destination / (key + (('-'+str(index)) if index is not None else '') + entry['suffix'])
    os.link(source, target)
    if index is None:
        paths[key] = str(target)
    else:
        paths.setdefault(key,[]).append(str(target))
    record = dict(sha256=entry['sha256'],
             validation=entry.get('validation', 'fully_verified' if entry['status'] == 'valid' else 'quick_validated'),
             bytes=entry['bytes'], source='upload', original_filename=entry['name'],
             file_id=file_id, upload_seconds=entry.get('upload_seconds'),
             quick_validation_seconds=entry.get('quick_validation_seconds'))
    if index is None:
        metadata[key] = record
    else:
        metadata.setdefault(key,[]).append(record)


def cleanup_uploads():
    base = root()
    if not base.is_dir():
        return
    for path in base.iterdir():
        if not path.is_dir() or not SESSION_ID.fullmatch(path.name):
            continue
        try:
            with session_lock(path.name):
                value = json.loads((path / 'session.json').read_text())
                if value['expires_at'] <= now().isoformat() or value['state'] == 'submitted':
                    shutil.rmtree(path, ignore_errors=True)
        except (OSError, ValueError, KeyError):
            continue
