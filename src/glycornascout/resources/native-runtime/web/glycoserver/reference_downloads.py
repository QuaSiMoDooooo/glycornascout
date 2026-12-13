"""Versioned source downloads; archive selection never selects an analysis runtime."""
from __future__ import annotations

from collections import deque
import hashlib
import importlib.util
import io
import json
from pathlib import Path, PurePosixPath
import re
import stat
import zipfile

from flask import Blueprint, Response, abort, current_app, g, jsonify, request, send_file, stream_with_context

from .workflow_identity import demo_job_id, public_catalogue

downloads = Blueprint('reference_downloads', __name__)
VERSIONS = {'unified', 'paper'}


def encoded(value):
    return (json.dumps(value, ensure_ascii=False, indent=2) + '\n').encode('utf-8')


def selected_entry():
    """Use an explicit download registry, independently of the submission entry."""
    if 'download_reference_entry' not in g:
        from . import literature, workflow_selection
        from .workflow import PIPELINE
        directory = current_app.config.get('DOWNLOAD_UNIFIED_REGISTRY') or current_app.config.get('UNIFIED_REGISTRY')
        base = Path(current_app.config.get('UNIFIED_ROOT') or PIPELINE/'test/multi-species-pipeline-unified-version').resolve()
        if not directory:
            configuration = current_app.config.get('DOWNLOAD_REFERENCE_CONFIG')
            if configuration:
                config = json.loads(Path(configuration).read_text(encoding='utf-8'))
                if config.get('schema_version') != 1 or config.get('purpose') != 'download-only':
                    raise ValueError('Invalid reference download configuration')
                directory = base/config['unified_registry']
        if directory:
            current = workflow_selection.current_entry()
            if current is not None and Path(directory).resolve() == Path(current_app.config.get('UNIFIED_REGISTRY', '')).resolve():
                entry = current
            else:
                path = base/'03-workflow-templates/main/src/unified-web-entry.py'
                spec = importlib.util.spec_from_file_location('download_unified_web_entry', path)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                entry = module.WebEntry(base, directory, literature)
        else:
            entry = None
        g.download_reference_entry = entry
    return g.download_reference_entry


def ordered(rows):
    return sorted(rows, key=lambda row: (row['route'] != 'site', row['label']))


@downloads.get('')
@downloads.get('/')
def catalogue():
    from . import literature
    sections = []
    try:
        entry = selected_entry()
        if entry is None:
            raise ValueError('The unified download registry is not configured.')
        from .workflow_selection import current_entry
        active = current_entry()
        sections.append(dict(id='unified', label='Unified references', available=True,
            status='current' if active is not None and active.registry == entry.registry else 'validation',
            snapshot=entry.registry['reference_snapshot'], pipelines=ordered(public_catalogue(entry.catalogue()))))
    except (ValueError, OSError, KeyError) as error:
        current_app.logger.warning('Unified reference downloads unavailable: %s', error)
        sections.append(dict(id='unified', label='Unified references', available=False,
            status='unavailable', error='Unified references are temporarily unavailable.', pipelines=[]))
    # Archive data uses its own source catalogue even after unified cutover.
    sections.append(dict(id='paper', label='Paper-version archive', available=True,
        status='archive', snapshot='paper-version', pipelines=ordered(public_catalogue(literature.catalogue()))))
    return jsonify(versions=sections)


def resolve_native(version, pid, species):
    from . import literature
    if version not in VERSIONS:
        abort(404)
    if version == 'unified':
        entry = selected_entry()
        if entry is None:
            abort(503, description='Unified references are not configured.')
        if pid not in entry.entries:
            abort(404)
        profile = entry.entry(pid)['references'].get(species)
        if profile is None:
            abort(404)
        manifest = entry.source_manifest(pid, species)
        paths = entry.reference_files(pid, species)
        folder = entry.base/profile['source_bundle']
        receipt_path = folder/'complete.json'
        if entry.hasher(receipt_path) != profile['bundle_complete_sha256']:
            raise ValueError('The source bundle completion record changed.')
        receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
        files = []
        for item in manifest['files']:
            path = paths[item['role']]
            recorded = receipt['artifacts'][manifest['reference_root']+'/'+item['path']]
            if path.stat().st_size != recorded['bytes'] or recorded['sha256'] != item['sha256']:
                raise ValueError('The source file differs from its bundle record.')
            files.append((item, path))
        reference = dict(assembly=manifest['assembly'], snapshot=manifest['reference_snapshot'],
            revision=manifest.get('reference_revision'), manifest_sha256=profile['source_manifest_sha256'],
            method=entry.method(pid))
        return reference, manifest, files, (entry, profile)
    if pid not in literature.STUDIES or species not in literature.settings(pid)['references']:
        abort(404)
    reference = literature.reference(pid, species, include_downloads=False)
    manifest = literature.reference_input_manifest(pid, species)
    paths = literature.reference_files(pid, species)
    if set(paths) != {item['role'] for item in manifest['files']}:
        raise ValueError('The archived source file list is incomplete.')
    files = [(item, Path(paths[item['role']])) for item in manifest['files']]
    reference['configuration_sha256'] = reference['manifest_sha256']
    reference.update(snapshot='paper-version', revision=None,
        manifest_sha256=hashlib.sha256(encoded(manifest)).hexdigest(), method=reference['annotation'])
    return reference, manifest, files, None


def resolve(version, pid, species):
    reference, manifest, files, selected = resolve_native(version, pid, species)
    from .compact_references import public_export
    concise, paths = public_export(manifest, {row['role']: path for row, path in files})
    reference = dict(reference, source_manifest_sha256=reference['manifest_sha256'],
                     manifest_sha256=hashlib.sha256(encoded(concise)).hexdigest())
    return reference, concise, [(row, paths[row['role']]) for row in concise['files']], selected


def archive_zip(entry, profile, manifest, files):
    """Check exact archive membership before exposing a prebuilt, resumable ZIP."""
    from .compact_references import is_compact
    from .raw_references import is_raw
    if is_compact(manifest) or is_raw(manifest):
        from .workflow import ROOT
        import fcntl
        directory = ROOT/'runtime/concise-reference-zips'
        directory.mkdir(parents=True, exist_ok=True)
        key = hashlib.sha256(encoded(manifest)).hexdigest()
        path = directory/(key+'.zip')
        checksum_path = directory/(key+'.sha256')
        with (directory/(key+'.lock')).open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not path.is_file() or not checksum_path.is_file():
                temporary = path.with_suffix('.part')
                with temporary.open('wb') as output:
                    for chunk in streamed_zip(manifest, files):
                        output.write(chunk)
                with temporary.open('rb') as stream:
                    checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
                temporary.replace(path)
                checksum_path.write_text(checksum+'\n')
        return path, checksum_path.read_text().strip()
    path = (entry.base/profile['source_bundle']).with_suffix('.zip')
    checksum_path = path.with_suffix('.zip.sha256')
    checksum = checksum_path.read_text(encoding='utf-8').split()[0]
    if not re.fullmatch('[a-f0-9]{64}', checksum):
        raise ValueError('The ZIP build checksum is invalid.')
    expected = {manifest['reference_root']+'/'+item['path']: source.stat().st_size for item, source in files}
    expected['web-reference.json'] = (entry.base/profile['source_bundle']/'web-reference.json').stat().st_size
    with zipfile.ZipFile(path) as archive:
        members = archive.infolist()
        names = [row.filename for row in members]
        if len(names) != len(set(name.casefold() for name in names)) or set(names) != set(expected):
            raise ValueError('The ZIP contains missing, duplicate or unexpected members.')
        for row in members:
            mode = row.external_attr >> 16
            if row.flag_bits & 1 or stat.S_ISLNK(mode) or (stat.S_IFMT(mode) and not stat.S_ISREG(mode)):
                raise ValueError('The ZIP contains unsafe members.')
            if row.filename in expected and row.file_size != expected[row.filename]:
                raise ValueError('The ZIP member size differs from the selected source.')
        if hashlib.sha256(archive.read('web-reference.json')).hexdigest() != profile['source_manifest_sha256']:
            raise ValueError('The ZIP manifest differs from the selected reference.')
    return path, checksum


def public_provenance(value):
    """Keep scientific identity and source hashes without exposing server directories."""
    if isinstance(value, dict):
        return {key: public_provenance(item) for key, item in value.items()}
    if isinstance(value, list):
        return [public_provenance(item) for item in value]
    if isinstance(value, str) and value.startswith('/'):
        return Path(value).name
    return value


def metadata(version, pid, species):
    from .literature_downloads import describe
    from . import raw_references, source_archive
    reference, manifest, files, selected = resolve_native(version, pid, species)
    individual = (version == 'unified' and raw_references.enabled() and
                  manifest.get('reference_snapshot') == 'unified-2026-11-07-v1')
    if individual:
        originals = raw_references.original_files(pid,species,{row['role']:path for row,path in files})
        manifest = raw_references.manifest_for(pid,species)
    else:
        reference, manifest, files, selected = resolve(version,pid,species)
    prefix = f'/api/downloads/{version}/{pid}/{species}'
    rows = []
    for index, (item, path) in enumerate(files):
        row = describe(item['role'], path, prefix+f'/assets/{index}')
        if manifest.get('input_schema') == 'raw-database-reference-v1':
            row.update(category='Database source files',group=item.get('label') or item['role'],
                       description=item.get('label') or item['role'])
        rows.append(dict(row, **item, name=item['path']))
    if individual:
        rows = raw_references.original_download_rows(pid,species,originals)
    bundle = dict(url=prefix+'/bundle', format='ZIP', bytes=None, sha256=None,
        resumable=False, manifest_url=prefix+'/manifest')
    provenance = {}
    if selected:
        entry, profile = selected
        from .compact_references import is_compact
        from .raw_references import is_raw
        if not (is_compact(manifest) or is_raw(manifest)):
            path, checksum = archive_zip(entry, profile, manifest, files)
            bundle.update(bytes=path.stat().st_size, sha256=checksum, resumable=True)
        else:
            # Create the multi-GB ZIP only when requested, then serve Range
            # requests from the cached archive without rebuilding reference data.
            from .workflow import ROOT
            key = hashlib.sha256(encoded(manifest)).hexdigest()
            cached = ROOT/'runtime/concise-reference-zips'/(key+'.zip')
            bundle.update(resumable=True, bytes=cached.stat().st_size if cached.is_file() else None)
        native = entry.base/profile['native_reference']/'complete.json'
        if entry.hasher(native) != profile['native_manifest_sha256']:
            raise ValueError('The native reference provenance changed.')
        provenance = public_provenance(json.loads(native.read_text(encoding='utf-8'))['identity'])
        species_records = entry.read_sealed(entry.base/'02-reference-rebuild/main/config/species.json')
        species_record = next((row for row in species_records if row['species'] == species), None)
        if species_record is None or species_record['assembly'] != manifest['assembly']:
            raise ValueError('The snapshot species metadata differs from the selected assembly.')
        provenance['snapshot_species'] = species_record
    else:
        provenance = dict(workflow_reference_configuration_sha256=reference['configuration_sha256'],
            scope='Reference versions used for paper reproduction and cross-species adaptations')
    provenance['source_manifest_sha256'] = reference.get('source_manifest_sha256')
    for row in rows:
        if row['role'] == 'source_provenance':
            row.update(category='Optional provenance',
                description='Optional source attribution supplied with this example; not needed to construct a custom reference.')
    return dict(version=version, pipeline_id=pid, species=species,
        assembly=reference['assembly'], snapshot=reference['snapshot'], revision=reference['revision'],
        method=reference['method'], manifest_sha256=reference['manifest_sha256'],
        files=rows, bundle=bundle, manifest=manifest, provenance=provenance,
        metadata_url=prefix+'/metadata',
        upload_bundle=source_archive.describe(pid, species, originals) if individual else None)


class ZipBuffer(io.RawIOBase):
    """A bounded, non-seekable sink drained after each source block."""
    def __init__(self):
        self.chunks = deque()
        self.position = 0

    def writable(self):
        return True

    def tell(self):
        return self.position

    def write(self, value):
        self.position += len(value)
        self.chunks.append(bytes(value))
        return len(value)

    def drain(self):
        while self.chunks:
            yield self.chunks.popleft()


def streamed_zip(manifest, files):
    """Serve original sources without a second multi-gigabyte archive or index files."""
    buffer = ZipBuffer()
    with zipfile.ZipFile(buffer, 'w', compression=zipfile.ZIP_STORED, allowZip64=True) as archive:
        archive.writestr('web-reference.json', encoded(manifest))
        yield from buffer.drain()
        for item, path in files:
            name = PurePosixPath(manifest['reference_root'])/item['path']
            if name.is_absolute() or '..' in name.parts:
                raise ValueError('Unsafe source archive member')
            before = path.stat()
            with path.open('rb') as source, archive.open(str(name), 'w', force_zip64=True) as output:
                while chunk := source.read(1024*1024):
                    output.write(chunk)
                    yield from buffer.drain()
            after = path.stat()
            if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
                raise ValueError('The reference changed during download.')
            yield from buffer.drain()
    yield from buffer.drain()


@downloads.get('/<version>/<pid>/<species>')
def reference_metadata(version, pid, species):
    try:
        return jsonify(reference=metadata(version, pid, species))
    except (ValueError, KeyError, OSError, zipfile.BadZipFile) as error:
        current_app.logger.warning('Reference metadata unavailable for %s/%s/%s: %s', version, pid, species, error)
        return jsonify(error='The selected reference files or provenance are unavailable.'), 409


@downloads.get('/<version>/<pid>/<species>/<kind>')
def artifact(version, pid, species, kind):
    if kind not in {'manifest', 'metadata', 'bundle'}:
        abort(404)
    try:
        reference, manifest, files, selected = resolve(version, pid, species)
        if kind == 'manifest':
            return send_file(io.BytesIO(encoded(manifest)), as_attachment=True,
                download_name='web-reference.json', mimetype='application/json')
        if kind == 'metadata':
            return send_file(io.BytesIO(encoded(metadata(version, pid, species))), as_attachment=True,
                download_name=f'{demo_job_id(pid)}-{species}-{version}-metadata.json', mimetype='application/json')
        name = f'{demo_job_id(pid)}-{species}-{version}-reference.zip'
        if selected:
            path, checksum = archive_zip(*selected, manifest, files)
            response = send_file(path, as_attachment=True, download_name=name, conditional=True)
            response.headers['X-Checksum-SHA256'] = checksum
            return response
        response = Response(stream_with_context(streamed_zip(manifest, files)), mimetype='application/zip')
        response.headers['Content-Disposition'] = f'attachment; filename="{name}"'
        return response
    except (ValueError, KeyError, OSError, zipfile.BadZipFile) as error:
        current_app.logger.warning('Reference artifact unavailable for %s/%s/%s: %s', version, pid, species, error)
        return jsonify(error='The selected reference download is unavailable.'), 409


@downloads.get('/<version>/<pid>/<species>/assets/<int:index>')
def source_file(version, pid, species, index):
    try:
        _, _, files, _ = resolve(version, pid, species)
        if not 0 <= index < len(files):
            abort(404)
        item, path = files[index]
        return send_file(path, as_attachment=True, download_name=Path(item['path']).name, conditional=True)
    except (ValueError, KeyError, OSError):
        abort(404)


@downloads.get('/unified/<pid>/<species>/originals/<int:index>')
def original_source_file(pid, species, index):
    from . import raw_references
    try:
        _,manifest,files,_ = resolve_native('unified',pid,species)
        if not raw_references.enabled() or manifest.get('reference_snapshot') != 'unified-2026-11-07-v1':
            abort(404)
        sources = raw_references.original_files(pid,species,{row['role']:path for row,path in files})
        if not 0 <= index < len(sources):
            abort(404)
        _,path = sources[index]
        return send_file(path,as_attachment=True,download_name=path.name,conditional=True)
    except (ValueError,KeyError,OSError):
        abort(404)


@downloads.get('/unified/<pid>/<species>/rfam.fa.gz')
def combined_rfam_source(pid, species):
    from . import raw_references, rfam_sources
    from werkzeug.wsgi import wrap_file
    try:
        _, manifest, files, _ = resolve_native('unified', pid, species)
        if not raw_references.enabled() or manifest.get('reference_snapshot') != 'unified-2026-11-07-v1':
            abort(404)
        sources = rfam_sources.family_sources(raw_references.original_files(
            pid, species, {row['role']: path for row, path in files}))
        if not sources:
            abort(404)
        reader = rfam_sources.ConcatenatedReader([path for _, path in sources])
        response = Response(wrap_file(request.environ, reader), mimetype='application/gzip', direct_passthrough=True)
        response.content_length = reader.size
        response.headers['Content-Disposition'] = 'attachment; filename="Rfam.fa.gz"'
        response.set_etag(hashlib.sha256(encoded([(item['role'], item['sha256']) for item, _ in sources])).hexdigest())
        response.last_modified = max(path.stat().st_mtime for _, path in sources)
        response.call_on_close(reader.close)
        try:
            return response.make_conditional(request, accept_ranges=True, complete_length=reader.size)
        except Exception:
            reader.close()
            raise
    except (ValueError, KeyError, OSError):
        abort(404)


@downloads.get('/unified/<pid>/<species>/rnacentral.json.gz')
def combined_rnacentral_source(pid, species):
    from . import raw_references, rnacentral_sources
    from werkzeug.wsgi import wrap_file
    try:
        if pid != 'rpal':
            abort(404)
        _, manifest, files, _ = resolve_native('unified', pid, species)
        if not raw_references.enabled() or manifest.get('reference_snapshot') != 'unified-2026-11-07-v1':
            abort(404)
        sources = rnacentral_sources.metadata_sources(raw_references.original_files(
            pid, species, {row['role']: path for row, path in files}))
        if not sources:
            abort(404)
        signature = rnacentral_sources.signature(sources)
        reader, size = rnacentral_sources.open_combined(signature,
            Path(current_app.config['RUNTIME'])/'reference-download-tmp')
        response = Response(wrap_file(request.environ, reader), mimetype='application/gzip', direct_passthrough=True)
        response.content_length = size
        response.headers['Content-Disposition'] = 'attachment; filename="RNAcentral.json.gz"'
        response.set_etag(hashlib.sha256(encoded(signature)).hexdigest())
        response.last_modified = max(path.stat().st_mtime for _, path in sources)
        response.call_on_close(reader.close)
        try:
            return response.make_conditional(request, accept_ranges=True, complete_length=size)
        except Exception:
            reader.close()
            raise
    except (ValueError, KeyError, OSError):
        abort(404)


@downloads.get('/unified/<pid>/<species>/reference.zip')
def upload_ready_source_archive(pid, species):
    from . import raw_references, source_archive
    from werkzeug.wsgi import wrap_file
    reader = None
    try:
        _, manifest, files, _ = resolve_native('unified', pid, species)
        if not raw_references.enabled() or manifest.get('reference_snapshot') != 'unified-2026-11-07-v1':
            abort(404)
        originals = raw_references.original_files(pid, species, {row['role']: path for row, path in files})
        selected = source_archive.members(pid, species, originals)
        signature = [(m.name, m.sources, m.size, m.generated) for m in selected]
        etag = hashlib.sha256(encoded(signature)).hexdigest()
        size = source_archive.layout(selected)[1]
        modified = max(value[3] for m in selected for value in m.sources)/1e9
        if request.method == 'HEAD' or request.if_none_match.contains(etag):
            response = Response(mimetype='application/zip')
        else:
            reader = source_archive.ArchiveReader(selected, Path(current_app.config['RUNTIME'])/'reference-zip-metadata')
            response = Response(wrap_file(request.environ, reader, buffer_size=1024*1024),
                                mimetype='application/zip', direct_passthrough=True)
            response.call_on_close(reader.close)
        response.content_length = size
        response.headers['Content-Disposition'] = 'attachment; filename="'+source_archive.filename(pid, species)+'"'
        response.set_etag(etag)
        response.last_modified = modified
        return response.make_conditional(request, accept_ranges=True, complete_length=size)
    except (ValueError, KeyError, OSError) as error:
        if reader is not None:
            reader.close()
        current_app.logger.warning('Reference ZIP unavailable for %s/%s: %s', pid, species, error)
        return jsonify(error='The selected reference ZIP is unavailable.'), 409
    except Exception:
        if reader is not None:
            reader.close()
        raise
