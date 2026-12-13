# Purpose: Persist exact task reference sources without global current settings
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Write immutable source intent; runtime consumers must verify staged source bytes.

This isolated primitive does not activate production templates or result readers.
"""
from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import tempfile

_SPEC = importlib.util.spec_from_file_location(
    'job_source_prepared', Path(__file__).with_name('prepared-reference-contract.py'))
PREPARED = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(PREPARED)
FILENAME = 'reference-source-binding.json'
IDENTITY = ('pipeline_id', 'species', 'assembly', 'reference_snapshot', 'reference_revision')
DESIGN = ('pipeline_id', 'species', 'assembly', 'reference_source', 'sample_source', 'example_mode')
INDEX_SUFFIXES = PREPARED.INDEX_SUFFIXES + ('.fai', '.gzi', '.bai', '.csi')


def valid_sha(value):
    return isinstance(value, str) and re.fullmatch('[a-f0-9]{64}', value) is not None


def canonical_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def relative(value):
    if (not isinstance(value, str) or not value or chr(92) in value or chr(0) in value
            or Path(value).is_absolute()
            or any(p in {'', '.', '..'} for p in value.split('/'))):
        raise ValueError('Task reference source requires a safe relative path')
    return value


def contained(root, name):
    root = Path(root).resolve()
    path = root / relative(name)
    if not path.resolve().is_relative_to(root):
        raise ValueError('Task reference source leaves its selected directory: ' + name)
    return path


def manifest_files(manifest):
    """Validate all declared roles, including sources not used by demo candidates."""
    if (not isinstance(manifest, dict) or manifest.get('contract_version') != 3
            or not isinstance(manifest.get('assembly'), str) or not manifest['assembly'].strip()):
        raise ValueError('Task reference requires a versioned source manifest and assembly')
    relative(manifest.get('reference_root'))
    rows = manifest.get('files')
    if not isinstance(rows, list) or not rows:
        raise ValueError('Task reference source manifest has no files')
    roles, names = {}, set()
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError('Task reference source record must be an object')
        name = relative(row.get('path'))
        role, checksum = row.get('role'), row.get('sha256')
        source_name = name.lower().removesuffix('.gz')
        if (not isinstance(role, str) or not re.fullmatch('[A-Za-z0-9_]+', role)
                or role in roles or name.casefold() in names or row.get('required') is not True
                or row.get('format') not in PREPARED.FORMATS
                or source_name.endswith(INDEX_SUFFIXES)
                or (checksum is not None and not valid_sha(checksum))):
            raise ValueError('Task reference source manifest contains duplicate or invalid source roles')
        roles[role] = row
        names.add(name.casefold())
    return roles


def prepared_origin(manifest, prepared_contract, profile, base, digest):
    """Pin the explicit source origin, including De novo tasks before staging."""
    if prepared_contract is None or profile is None or base is None:
        raise ValueError('Prepared task sources require their explicit verified contract')
    base = Path(base).resolve()
    staging = contained(base, profile['source_bundle'])
    root = contained(staging, manifest['reference_root'])
    manifest_path = contained(staging, 'web-reference.json')
    native = contained(base, profile['native_reference'])
    if canonical_sha(manifest) != canonical_sha(prepared_contract['manifest']):
        raise ValueError('Prepared source contract changed before task binding')
    files = manifest_files(manifest)
    expected_sources = {role: contained(root, row['path']).resolve() for role, row in files.items()}
    actual_sources = {role: Path(p).resolve() for role, p in prepared_contract['sources'].items()}
    if expected_sources != actual_sources:
        raise ValueError('Prepared source contract paths differ from its manifest')
    seals = {str(contained(native, 'complete.json')): profile['native_manifest_sha256'],
             str(contained(staging, 'complete.json')): profile['bundle_complete_sha256'],
             str(manifest_path): profile['source_manifest_sha256']}
    if any(not row.get('sha256') for row in files.values()):
        raise ValueError('Prepared source files require sealed checksums')
    if any(not valid_sha(expected) or digest(Path(p)) != expected for p, expected in seals.items()):
        raise ValueError('Prepared reference completion or manifest changed before task binding')
    if canonical_sha(json.loads(manifest_path.read_text(encoding='utf-8'))) != canonical_sha(manifest):
        raise ValueError('Prepared source manifest bytes differ from their saved contract')
    if (prepared_contract.get('native_manifest_sha256') != profile['native_manifest_sha256']
            or prepared_contract.get('bundle_complete_sha256') != profile['bundle_complete_sha256']):
        raise ValueError('Prepared contract seals differ from their selected profile')
    return dict(source_root=str(root.resolve()), source_manifest=str(manifest_path.resolve()),
                native_reference=str(native.resolve()), seals=seals)


def write_binding(directory, config, manifest, *, prepared_contract=None, profile=None, base=None):
    """Save an exclusive task-owned record; do not resolve current/global settings.

    Prepared sources must arrive with the explicit verified source contract.
    Uploaded sources may omit per-file checksums: their exact archive is pinned,
    and a future runtime consumer must compare staged bytes to that archive.
    De novo sources are pinned before staging, without requiring generated indexes.
    """
    directory = Path(directory).resolve()
    path = directory / FILENAME
    if path.exists() or path.is_symlink():
        raise FileExistsError('Task reference binding already exists: ' + str(path))
    digest = PREPARED.ArtifactHasher()
    manifest = copy.deepcopy(manifest)
    files = manifest_files(manifest)
    design = config.get('web_design', {})
    if (any(not isinstance(design.get(k), str) or not design[k].strip()
            for k in ('pipeline_id', 'species', 'assembly'))
            or design.get('reference_source') not in {'literature', 'custom'}
            or any(manifest.get(k) != (design.get(k) if k in DESIGN else config.get(k))
                   for k in IDENTITY)):
        raise ValueError('Task source manifest differs from its saved design')
    references = config.get('references')
    if not isinstance(references, dict) or set(references) != {design['species']}:
        raise ValueError('Task reference binding requires a single selected reference')
    native = Path(references[design['species']]).resolve()
    custom = design['reference_source'] == 'custom'
    local = custom or (design.get('sample_source') == 'literature-validation'
                       and design.get('example_mode', 'quick-demo') == 'de-novo')
    seals, upload, origin = {}, None, None
    if local:
        staging = contained(directory, 'custom-reference' if custom else 'example-reference')
        root = contained(staging, manifest['reference_root'])
        manifest_path = contained(staging, 'web-reference.json')
        if native != root.resolve():
            raise ValueError('Local task source root differs from its native configuration')
        for row in files.values():
            contained(root, row['path'])
        if custom:
            archive = Path(config['files']['reference_bundle']).resolve()
            upload = dict(path=str(archive), sha256=digest(archive))
        elif any(not row.get('sha256') for row in files.values()):
            raise ValueError('De novo Prepared sources require sealed source file checksums')
        else:
            origin = prepared_origin(manifest, prepared_contract, profile, base, digest)
    else:
        origin = prepared_origin(manifest, prepared_contract, profile, base, digest)
        root, manifest_path = Path(origin['source_root']), Path(origin['source_manifest'])
        if native != Path(origin['native_reference']):
            raise ValueError('Prepared task native reference differs from its saved source selection')
        seals = origin['seals']
    binding = dict(schema_version=1, manifest=manifest, manifest_sha256=canonical_sha(manifest),
        design={k: design.get(k) for k in DESIGN}, native_reference=str(native),
        source_root=str(root.resolve()), source_manifest=str(manifest_path.resolve()), local=local,
        prepared_seals=seals, upload_archive=upload, prepared_origin=origin,
        source_policy='saved task sources only; no current settings or cross-version fallback')
    payload = (json.dumps(binding, indent=2) + chr(10)).encode('utf-8')
    # Publish a complete record atomically without replacing another task's record.
    fd, temporary = tempfile.mkstemp(prefix='.reference-binding-', dir=directory)
    try:
        with os.fdopen(fd, 'wb') as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return dict(path=FILENAME, sha256=hashlib.sha256(payload).hexdigest(),
                manifest_sha256=binding['manifest_sha256'])
