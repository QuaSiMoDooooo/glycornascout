# Purpose: Resolve sealed unified Prepared sources from their complete upload manifest without legacy path inference
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Pure source-bundle consumer for staged production catalogue acceptance."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re

SNAPSHOT = 'unified-2026-11-07-v1'
FORMATS = {'FASTA', 'GTF', 'BED', 'CSV', 'TSV'}
INDEX_SUFFIXES = ('.bt2', '.bt2l', '.ht2', '.ht2l', '.bwt', '.sa', '.pac', '.ann', '.amb')


class ArtifactHasher:
    """Bound hard-link reuse to this verification pass and detect in-pass changes."""
    def __init__(self):
        self.cache = {}

    def __call__(self, path):
        path = Path(path)
        before = path.stat()
        key = (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns)
        if key not in self.cache:
            digest = hashlib.sha256()
            with path.open('rb') as stream:
                for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
                    digest.update(chunk)
            after = path.stat()
            if key != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
                raise ValueError('Prepared source changed while its bytes were being verified: '+str(path))
            self.cache[key] = digest.hexdigest()
        return self.cache[key]


def local(root, name):
    if (not isinstance(name, str) or '\\' in name or Path(name).is_absolute()
            or any(part in {'', '.', '..'} for part in name.split('/'))):
        raise ValueError('Prepared manifest contains an unsafe relative path')
    path = root/name
    if not path.resolve().is_relative_to(root.resolve()) or not path.is_file():
        raise ValueError('Prepared source is missing or leaves its selected bundle: '+name)
    return path


def load_bundle(root, pipeline_id, species, native_manifest_sha256, *, required, optional=(),
                reference_revision=None, bundle_complete_sha256=None, digest=None):
    """Return the same source roles/files users receive in the index-free ZIP."""
    root = Path(root)
    digest = digest or ArtifactHasher()
    if not re.fullmatch('[a-f0-9]{64}', native_manifest_sha256 or ''):
        raise ValueError('Prepared sources require the exact selected native manifest SHA')
    complete_path = local(root, 'complete.json')
    checksum = digest(complete_path)
    if bundle_complete_sha256 is not None and checksum != bundle_complete_sha256:
        raise ValueError('Prepared source bundle differs from its explicit completion binding')
    complete = json.loads(complete_path.read_text())
    identity = complete['identity']
    expected = dict(pipeline_id=pipeline_id, species=species, reference_snapshot=SNAPSHOT,
                    native_manifest_sha256=native_manifest_sha256)
    if (complete.get('status') != 'source_bundle_audited_not_upload_execution_accepted'
            or any(identity.get(key) != value for key, value in expected.items())
            or identity.get('reference_revision') != reference_revision):
        raise ValueError('Prepared source identity differs from its selected native reference')
    artifacts = complete['artifacts']
    verified = {str(complete_path): checksum}
    for name, item in artifacts.items():
        path = local(root, name)
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError('Prepared source artifact differs from its completion receipt: '+name)
        if name.lower().endswith(INDEX_SUFFIXES):
            raise ValueError('Prepared source bundle must not distribute alignment indexes')
        verified[str(path)] = item['sha256']
    if not {'web-reference.json', 'library-integrity.json'} <= set(artifacts):
        raise ValueError('Prepared bundle lacks its source manifest or full-library audit')
    manifest = json.loads((root/'web-reference.json').read_text())
    if (manifest.get('contract_version') != 3
            or any(manifest.get(key) != expected[key] for key in ('pipeline_id','species','reference_snapshot'))
            or manifest.get('reference_revision') != reference_revision
            or not isinstance(manifest.get('assembly'), str) or not 1 <= len(manifest['assembly']) <= 120):
        raise ValueError('Prepared upload manifest differs from its selected workflow/species/revision')
    prefix = manifest['reference_root']
    if (not isinstance(prefix,str) or '\\' in prefix or Path(prefix).is_absolute()
            or any(part in {'','.','..'} for part in prefix.split('/'))):
        raise ValueError('Prepared upload root must be a safe relative directory')
    sources, members = {}, set()
    for row in manifest['files']:
        role, name = row['role'], prefix+'/'+row['path']
        path = local(root, name)
        if (role in sources or name.casefold() in members or row.get('required') is not True
                or row.get('format') not in FORMATS or name not in artifacts
                or row['sha256'] != artifacts[name]['sha256']):
            raise ValueError('Prepared source manifest has duplicated, unsealed or invalid source files')
        sources[role] = path
        members.add(name.casefold())
    if not set(required) <= set(sources) <= set(required) | set(optional):
        raise ValueError('Prepared source roles do not satisfy the complete uploaded-file contract')
    actual = {str(path.relative_to(root)).casefold() for path in (root/prefix).rglob('*') if path.is_file()}
    if actual != members:
        raise ValueError('Prepared source root contains unlisted or missing downloadable files')
    audit = json.loads((root/'library-integrity.json').read_text())
    if (audit.get('status') != 'passed' or audit.get('scope') != 'complete_selected_reference_library'
            or audit.get('pipeline_id') != pipeline_id or audit.get('species') != species):
        raise ValueError('Prepared full-library annotation audit is incomplete or mismatched')
    for role, expected_sha in audit.get('annotation_sha256',{}).items():
        if role not in sources or digest(sources[role]) != expected_sha:
            raise ValueError('Prepared full-library audit describes a different source role: '+role)
    if digest(complete_path) != checksum:
        raise ValueError('Prepared bundle completion changed during source resolution')
    return dict(manifest=manifest, sources=sources, inputs=verified, bundle_complete_sha256=checksum,
                native_manifest_sha256=native_manifest_sha256, annotation_integrity=audit,
                source_policy='identical Prepared download and Upload source-file roles; no legacy resolver')
