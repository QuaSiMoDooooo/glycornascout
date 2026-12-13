# Purpose: Read and stage exact saved task sources without current registry or cross-version fallback
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-12-11
"""Task-local source consumer shared by execution and result-annotation adapters."""
from __future__ import annotations

import errno
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import stat
import tempfile
import zipfile

_SPEC = importlib.util.spec_from_file_location('bound_runtime_sources',
    Path(__file__).with_name('unified-job-sources.py'))
SOURCES = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(SOURCES)
MAX_ENTRIES = 50000
MAX_EXPANDED = 128 * 1024**3


def _read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _normalized_manifest(value):
    from glycoserver.workflow_identity import normalize_reference_manifest

    return normalize_reference_manifest(value)


def _absolute(value):
    if not isinstance(value, str) or not Path(value).is_absolute():
        raise ValueError('Saved task reference requires an absolute source path')
    path = Path(value)
    if str(path.resolve()) != value:
        raise ValueError('Saved task reference source path changed or follows a new symlink')
    return path


def _origin(record, digest):
    origin = record.get('prepared_origin')
    if not isinstance(origin, dict):
        raise ValueError('Saved Prepared source origin is missing')
    root = _absolute(origin['source_root'])
    manifest_path = _absolute(origin['source_manifest'])
    native = _absolute(origin['native_reference'])
    if (manifest_path.name != 'web-reference.json'
            or SOURCES.contained(manifest_path.parent, record['manifest']['reference_root']).resolve() != root):
        raise ValueError('Saved Prepared source origin differs from its manifest root')
    expected_paths = {str(manifest_path), str(native/'complete.json'), str(manifest_path.parent/'complete.json')}
    seals = origin.get('seals')
    if not isinstance(seals, dict) or set(seals) != expected_paths:
        raise ValueError('Saved Prepared source origin has incomplete seals')
    for name, expected in seals.items():
        if not SOURCES.valid_sha(expected) or digest(_absolute(name)) != expected:
            raise ValueError('Saved Prepared source seal changed: '+name)
    if _normalized_manifest(_read(manifest_path)) != _normalized_manifest(record['manifest']):
        raise ValueError('Saved Prepared source manifest changed')
    return root


def _archive(record, config, digest):
    upload = record.get('upload_archive')
    if not isinstance(upload, dict) or not SOURCES.valid_sha(upload.get('sha256')):
        raise ValueError('Saved uploaded archive binding is missing')
    path = _absolute(upload['path'])
    if (Path(config['files']['reference_bundle']).resolve() != path or digest(path) != upload['sha256']):
        raise ValueError('Uploaded reference archive changed after task creation')
    with zipfile.ZipFile(path) as archive:
        archived = _normalized_manifest(_read_archive_manifest(archive))
        saved = _normalized_manifest(record['manifest'])
        if archived != saved:
            raise ValueError('Uploaded archive manifest differs from the saved task')
    return path


def _read_archive_manifest(archive):
    if archive.getinfo('web-reference.json').file_size > 65536:
        raise ValueError('Uploaded reference manifest exceeds 64 KiB')
    return json.loads(archive.read('web-reference.json'))


def load(directory, config, *, design=None, digest=None, require_staged=True):
    """Verify all bound roles and return paths; no global settings are consulted.

    Before local staging, validate the exact archive or Prepared source origin.
    After staging, compare every payload with its declared SHA or archive bytes.
    A caller may reuse ArtifactHasher within one bounded verification pass.
    """
    directory = Path(directory).resolve()
    digest = digest or SOURCES.PREPARED.ArtifactHasher()
    pointer = config.get('web_source_binding')
    if (not isinstance(pointer, dict) or pointer.get('path') != SOURCES.FILENAME
            or not SOURCES.valid_sha(pointer.get('sha256'))):
        raise ValueError('Task reference source binding is required')
    path = SOURCES.contained(directory, SOURCES.FILENAME)
    if digest(path) != pointer['sha256']:
        raise ValueError('Saved task reference binding checksum changed')
    record = _read(path)
    manifest = record.get('manifest')
    files = SOURCES.manifest_files(manifest)
    selected = config.get('web_design', {})
    expected_design = {key: selected.get(key) for key in SOURCES.DESIGN}
    if (record.get('schema_version') != 1 or record.get('design') != expected_design
            or (design is not None and {key: design.get(key) for key in SOURCES.DESIGN} != expected_design)
            or record.get('manifest_sha256') != SOURCES.canonical_sha(manifest)
            or pointer.get('manifest_sha256') != record.get('manifest_sha256')
            or any(manifest.get(key) != (selected.get(key) if key in SOURCES.DESIGN else config.get(key))
                   for key in SOURCES.IDENTITY)):
        raise ValueError('Saved source identity differs from the task configuration/design')
    references = config.get('references', {})
    native = _absolute(record['native_reference'])
    if set(references) != {selected['species']} or Path(references[selected['species']]).resolve() != native:
        raise ValueError('Saved native reference differs from the selected task reference')
    custom = selected['reference_source'] == 'custom'
    local = custom or (selected.get('sample_source') == 'literature-validation'
                       and selected.get('example_mode') == 'de-novo')
    if record.get('local') is not local:
        raise ValueError('Saved reference staging mode differs from this task')
    root, manifest_path = _absolute(record['source_root']), _absolute(record['source_manifest'])
    if local:
        staging = SOURCES.contained(directory, 'custom-reference' if custom else 'example-reference')
        if (root != SOURCES.contained(staging, manifest['reference_root']).resolve()
                or manifest_path != SOURCES.contained(staging, 'web-reference.json').resolve() or native != root):
            raise ValueError('Saved local source root leaves the task staging area')
    archive = _archive(record, config, digest) if custom else None
    origin_root = None if custom else _origin(record, digest)
    if not local:
        if root != origin_root or native != Path(record['prepared_origin']['native_reference']):
            raise ValueError('Prepared sources differ from their saved origin')
        if record.get('prepared_seals') != record['prepared_origin']['seals']:
            raise ValueError('Prepared source seals differ from their saved origin')
    source_root = root if require_staged or not local else origin_root
    if source_root is None:
        return dict(manifest=manifest, sources={}, record=record, archive=archive)
    if (
        require_staged
        and _normalized_manifest(_read(manifest_path))
        != _normalized_manifest(manifest)
    ):
        raise ValueError('Staged reference manifest differs from the saved task')
    sources = {role: SOURCES.contained(source_root, row['path']) for role, row in files.items()}
    archive_hashes = {}
    if custom:
        with zipfile.ZipFile(archive) as stream:
            for role, row in files.items():
                member = manifest['reference_root']+'/'+row['path']
                with stream.open(member) as source:
                    archive_hashes[role] = hashlib.file_digest(source, 'sha256').hexdigest()
    for role, source in sources.items():
        if not source.is_file():
            raise ValueError('Saved task reference source is missing: '+role)
        expected = files[role].get('sha256') or archive_hashes.get(role)
        if not SOURCES.valid_sha(expected) or digest(source) != expected:
            raise ValueError('Saved task reference source checksum changed: '+role)
        if role in archive_hashes and expected != archive_hashes[role]:
            raise ValueError('Uploaded source bytes differ from their declared checksum: '+role)
    return dict(manifest=manifest, sources=sources, record=record, archive=archive)


def stage_example(directory, config, *, digest=None):
    """Stage only saved Prepared source files; never borrow indexes or current paths."""
    digest = digest or SOURCES.PREPARED.ArtifactHasher()
    verified = load(directory, config, digest=digest, require_staged=False)
    record, manifest = verified['record'], verified['manifest']
    if not record['local'] or record['upload_archive'] is not None:
        raise ValueError('Only a bound De novo example can stage Prepared source files')
    root = Path(record['source_root'])
    target = Path(record['source_manifest']).parent
    if target.exists() or target.is_symlink():
        load(directory, config, digest=digest)
        return root, manifest
    target.mkdir()
    root.mkdir(parents=True, exist_ok=True)
    inventory = {}
    for role, source in verified['sources'].items():
        row = SOURCES.manifest_files(manifest)[role]
        destination = SOURCES.contained(root, row['path'])
        destination.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(source.resolve(), destination)
        except OSError as error:
            if error.errno != errno.EXDEV:
                raise
            shutil.copyfile(source, destination)
        inventory[role] = dict(source=str(source), path=row['path'], sha256=row['sha256'])
    Path(record['source_manifest']).write_text(json.dumps(manifest, indent=2)+chr(10), encoding='utf-8')
    (target/'source-provenance.json').write_text(json.dumps(inventory, indent=2)+chr(10), encoding='utf-8')
    load(directory, config, digest=digest)
    return root, manifest


def uploaded_members(archive, manifest):
    """Allow exactly the sealed source payload, safe directories and its manifest."""
    roles = SOURCES.manifest_files(manifest)
    prefix = manifest['reference_root']
    expected = {'web-reference.json', *(prefix+'/'+row['path'] for row in roles.values())}
    directories = {str(parent) for name in expected for parent in Path(name).parents if str(parent) != '.'}
    members = archive.infolist()
    if len(members) > MAX_ENTRIES or sum(row.file_size for row in members) > MAX_EXPANDED:
        raise ValueError('Uploaded reference exceeds expanded size or member limits')
    seen, files = set(), {}
    for row in members:
        name = SOURCES.relative(row.filename.rstrip('/'))
        mode = row.external_attr >> 16
        kind = stat.S_IFMT(mode)
        if (row.orig_filename != row.filename or name.casefold() in seen or row.flag_bits & 1
                or stat.S_ISLNK(mode) or kind not in (0, stat.S_IFREG, stat.S_IFDIR)
                or (row.is_dir() and kind == stat.S_IFREG)
                or (not row.is_dir() and kind == stat.S_IFDIR)):
            raise ValueError('Uploaded reference has duplicate, encrypted or non-regular members')
        seen.add(name.casefold())
        if row.is_dir():
            if name not in directories:
                raise ValueError('Uploaded reference has an undeclared directory')
        else:
            files[name] = row
    if set(files) != expected:
        raise ValueError('Uploaded reference files differ from the saved source-only manifest')
    return files


def stage_upload(directory, config, *, design=None, digest=None):
    """Stage an exact bound ZIP without consulting global workflow references."""
    digest = digest or SOURCES.PREPARED.ArtifactHasher()
    verified = load(directory, config, design=design, digest=digest, require_staged=False)
    record, manifest, archive_path = verified['record'], verified['manifest'], verified['archive']
    if not record['local'] or archive_path is None or record['prepared_origin'] is not None:
        raise ValueError('Only a task-bound uploaded reference can use ZIP staging')
    target = Path(record['source_manifest']).parent
    root = Path(record['source_root'])
    marker = target/'validated-reference.json'
    with zipfile.ZipFile(archive_path) as archive:
        files = uploaded_members(archive, manifest)
        if target.exists() or target.is_symlink():
            if marker.is_symlink() or not marker.is_file():
                raise ValueError('Uploaded reference staging is incomplete; preserved files cannot be overwritten')
            report = _read(marker)
            if (report.get('manifest') != manifest
                    or report.get('archive_sha256') != record['upload_archive']['sha256']
                    or report.get('source_binding_sha256') != config['web_source_binding']['sha256']):
                raise ValueError('Uploaded reference staging belongs to another source binding')
            sources = load(directory, config, design=design, digest=digest)['sources']
            if report.get('assets') != {role: str(path) for role, path in sources.items()}:
                raise ValueError('Uploaded reference staging assets differ from the saved sources')
            return root, report
        target.mkdir()
        for name, member in files.items():
            destination = SOURCES.contained(target, name)
            destination.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(member) as source, destination.open('xb') as output:
                shutil.copyfileobj(source, output, 8 * 1024 * 1024)
            if destination.stat().st_size != member.file_size:
                raise ValueError('Uploaded reference member size differs after staging: '+name)
    sources = load(directory, config, design=design, digest=digest)['sources']
    for role, path in sources.items():
        if not path.stat().st_size and not (manifest['pipeline_id'] in {'spcgrna', 'tnorna'}
                and manifest['species'] == 'yeast' and role in {'mature', 'hairpin'}):
            raise ValueError('Uploaded reference source must be non-empty: '+role)
    report = dict(manifest=manifest, archive_sha256=record['upload_archive']['sha256'],
                  source_binding_sha256=config['web_source_binding']['sha256'],
                  assets={role: str(path) for role, path in sources.items()},
                  index_policy='source-only; index construction is workflow-specific')
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', prefix='.validated-reference-',
                                         dir=target, delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(json.dumps(report, indent=2)+'\n')
            handle.flush(); os.fsync(handle.fileno())
        os.link(temporary, marker)
    finally:
        if temporary is not None: temporary.unlink(missing_ok=True)
    return root, report


def annotation_sources(directory, config, design, *, digest=None):
    """Match existing result-reader role selection after full saved-source validation."""
    sources = load(directory, config, design=design, digest=digest)['sources']
    excluded = {'genome', 'adapter', 'adapters_fasta', 'repeat_fasta', 'trna_fasta',
        'DV_fasta', 'ZV_fasta', 'HCV_JFH1_fasta', 'retroviral_fasta', 'projection_repeat',
        'projection_trna', 'projection_loci', 'reference_loci', 'assembly_report',
        'compatible_annotation', 'annotation', 'metadata'}
    if design['pipeline_id'] == 'cell21':
        excluded.remove('metadata')
    return {role: path for role, path in sources.items() if role not in excluded}
