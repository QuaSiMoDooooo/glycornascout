# Purpose: Resolve and audit the persistent Unified General Pipeline rPAL reference selection
# Created: 2026-12-18
# Creator: Quasimodo
# Last modified: 2026-12-19
"""One persisted General Pipeline selection over the versioned rPAL source bundles."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re


WEB_ROOT = Path(__file__).resolve().parents[1]
PROJECT_ROOT = WEB_ROOT.parents[1]
DEFAULT_SELECTION = WEB_ROOT / 'workflow/active-general-reference.json'
SPECIES = ('human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis')
SPECIES_LABELS = {
    'human': 'Human', 'mouse': 'Mouse', 'rat': 'Rat', 'zebrafish': 'Zebrafish',
    'fruit-fly': 'Fruit fly', 'yeast': 'Yeast', 'arabidopsis': 'Arabidopsis',
}
REFERENCE = 'unified-rpal-source-supported-v2'
REFERENCE_SNAPSHOT = 'unified-2026-11-07-v1'
REFERENCE_REVISION = 'source-supported-v2'
REFERENCE_ROLES = (
    ('rna_fasta', 'RNA reference FASTA'),
    ('metadata', 'RNA annotation metadata'),
    ('reference_catalog', 'Reference sequence catalog'),
    ('rna_coordinates', 'Direct RNA coordinate annotations'),
)
GENERAL_TO_SOURCE = {
    'rna_fasta': ('transcripts', 'sources/transcripts.fa', 'FASTA'),
    'metadata': ('rna_metadata', 'sources/rna_metadata.tsv', 'TSV'),
    'reference_catalog': ('rna_catalog', 'sources/rna_catalog.tsv', 'TSV'),
    'rna_coordinates': ('rna_coordinates', 'sources/rna_coordinates.tsv', 'TSV'),
}
REQUIRED_SOURCE_ROLES = {
    'transcripts', 'transcript_family', 'rna_metadata', 'rna_coordinates', 'rna_catalog',
}
SELECTION_FIELDS = {
    'schema_version', 'registry_kind', 'unified_root', 'registry_directory',
    'registry_sha256', 'completion_sha256',
}
REGISTRY_KIND = 'general-rpal-reference'
REPRODUCTION_FIELDS = {
    'workflow', 'workflow_name', 'demo_job_id', 'reference_selection',
    'example_manifest', 'source_workflow_id', 'reference_snapshot',
    'reference_revision', 'persistent_design_fields',
}
PERSISTENT_DESIGN_FIELDS = (
    'pipeline_id', 'species', 'analysis_level', 'quantification_mode',
    'read_layout', 'protocol', 'reference', 'reference_source',
    'reference_snapshot', 'reference_revision', 'assembly',
)
_VALIDATION_CACHE = {}
_DIGEST_CACHE = {}


class GeneralReferenceError(ValueError):
    """Structured failure for General reference selection and asset contracts."""

    def __init__(self, code, message, *, status=503, details=None):
        super().__init__(message)
        self.code = code
        self.status = status
        self.details = details or {}

    def payload(self):
        messages = {
            'reference_selection_missing': 'The General reference selection is unavailable.',
            'reference_registry_missing': 'The General reference registry is unavailable.',
            'reference_asset_missing': 'A required General reference asset is unavailable.',
            'reference_digest_mismatch': 'The selected General reference failed its integrity check.',
            'reference_selection_invalid': 'The selected General reference configuration is invalid.',
            'reference_selection_mismatch': 'The selected General reference does not match this design.',
            'unsupported_reference_species': 'The selected species is not available for the General reference.',
            'reference_audit_failed': 'The selected General reference failed its integrity check.',
            'reference_pins_missing': 'The submitted General reference identity is incomplete.',
            'reference_pins_invalid': 'The submitted General reference identity is invalid.',
            'reference_changed_after_submission': 'The selected General reference changed after submission.',
        }
        details = dict(self.details)
        if 'path' in details:
            details['name'] = Path(details.pop('path')).name
        if 'selection' in details:
            details['selection'] = Path(details['selection']).name
        return dict(
            error=messages.get(self.code, 'The selected General reference is unavailable.'),
            code=self.code,
            details=details,
        )


@dataclass(frozen=True)
class GeneralReferenceSelection:
    """One resolved reference choice passed explicitly through a request or task."""

    species: str
    files: dict
    source_files: dict
    assembly: str
    profile: dict
    state_path: str | None
    registry_directory: str | None
    registry_sha256: str | None
    completion_sha256: str | None
    metadata_paths: tuple
    pinned_files: dict
    receipt: dict


def _safe_species_name(species):
    return (
        isinstance(species, str)
        and bool(species.strip())
        and len(species) <= 120
        and not any(ord(char) < 32 for char in species)
        and '/' not in species
        and '\\' not in species
    )


def _selected_value(selected, key):
    for payload in (selected.receipt, selected.profile):
        if isinstance(payload, dict):
            value = payload.get(key)
            if isinstance(value, str) and value.strip():
                return value.strip()
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                return str(value)
    return ''


def reference_identity(species, selection=None):
    """Return the public reference identity from an explicit selection or the rPAL default."""
    selected = _selection(species, selection) if selection is not None else None
    reference = (_selected_value(selected, 'reference') if selected is not None else '') or REFERENCE
    snapshot = (
        _selected_value(selected, 'reference_snapshot') if selected is not None else ''
    ) or REFERENCE_SNAPSHOT
    revision = (
        _selected_value(selected, 'reference_revision') if selected is not None else ''
    ) or REFERENCE_REVISION
    source = _selected_value(selected, 'reference_source') if selected is not None else ''
    if not source:
        source = ('unified' if reference == REFERENCE
                  and snapshot == REFERENCE_SNAPSHOT
                  and revision == REFERENCE_REVISION else 'auto-build')
    label = (
        (_selected_value(selected, 'species_label') if selected is not None else '')
        or (_selected_value(selected, 'scientific_name') if selected is not None else '')
        or SPECIES_LABELS.get(species)
        or species.replace('-', ' ').replace('_', ' ').strip().title()
    )
    return dict(
        reference=reference,
        reference_source=source,
        reference_snapshot=snapshot,
        reference_revision=revision,
        species_label=label,
        scientific_name=(
            _selected_value(selected, 'scientific_name') if selected is not None else ''
        ),
        provider=_selected_value(selected, 'provider') if selected is not None else '',
        assembly_accession=(
            _selected_value(selected, 'assembly_accession') if selected is not None else ''
        ),
        release=_selected_value(selected, 'release') if selected is not None else '',
    )


def _json(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise FileNotFoundError(f'Required General reference metadata is missing: {path.name}')
    value = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(value, dict):
        raise ValueError(f'General reference metadata must be an object: {path.name}')
    return value


def _sha(path):
    path = Path(path)
    stat = path.stat()
    signature = (
        str(path.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_ino,
    )
    cached = _DIGEST_CACHE.get(signature)
    if cached is not None:
        return cached
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    value = digest.hexdigest()
    _DIGEST_CACHE[signature] = value
    return value


def _stat_signature(path):
    path = Path(path)
    stat = path.lstat()
    return (str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_ino)


def _digest_matches(path, expected, label):
    if not isinstance(expected, str) or not re.fullmatch(r'[a-f0-9]{64}', expected):
        raise ValueError(f'General reference has an invalid SHA-256 for {label}')
    observed = _sha(path)
    if observed != expected:
        raise ValueError(f'General reference changed for {label}')


def selection_path():
    explicit = os.environ.get('GLYCO_GENERAL_REFERENCE')
    return Path(explicit).expanduser() if explicit else DEFAULT_SELECTION


def _absolute_directory(value, label):
    if not isinstance(value, str) or not value or any(ord(char) < 32 for char in value):
        raise ValueError(f'{label} must be an absolute directory')
    path = Path(value)
    if not path.is_absolute():
        raise ValueError(f'{label} must be an absolute directory')
    if not path.is_dir():
        raise GeneralReferenceError(
            'reference_registry_missing',
            f'General reference directory is missing: {label}',
            status=503,
            details={'directory_role': label},
        )
    return path.resolve()


def _relative_child(root, value, label):
    if (not isinstance(value, str) or not value or Path(value).is_absolute()
            or any(ord(char) < 32 for char in value)):
        raise ValueError(f'{label} must be relative to the selected unified reference root')
    path = (root / value).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f'{label} leaves the selected unified reference root')
    return path


def _file_rows(profile, label):
    rows = profile.get('files')
    if not isinstance(rows, list) or not rows:
        raise ValueError(f'General reference profile has no files: {label}')
    result = {}
    for item in rows:
        if not isinstance(item, dict):
            raise ValueError(f'General reference file row must be an object: {label}')
        role = item.get('role')
        if not isinstance(role, str) or not role or role in result:
            raise ValueError(f'General reference has an empty or duplicate role: {label}')
        if item.get('required') is not True:
            raise ValueError(f'General reference role must be required: {label}/{role}')
        result[role] = item
    missing = REQUIRED_SOURCE_ROLES - set(result)
    if missing:
        raise ValueError(
            f'General reference is missing roles for {label}: ' + ', '.join(sorted(missing))
        )
    extra = set(result) - REQUIRED_SOURCE_ROLES
    if extra:
        raise ValueError(
            f'General reference has unexpected roles for {label}: ' + ', '.join(sorted(extra))
        )
    return result


def _validate_profile(unified_root, species, profile, snapshot):
    if (not isinstance(profile, dict) or profile.get('pipeline_id') != 'general'
            or profile.get('source_workflow_id') != 'rpal'
            or profile.get('species') != species
            or profile.get('reference_snapshot') != snapshot
            or profile.get('reference_revision') != REFERENCE_REVISION
            or not isinstance(profile.get('assembly'), str) or not profile['assembly']):
        raise ValueError(f'General reference profile identity differs: {species}')
    reproduction = profile.get('reproduction')
    expected_reproduction = dict(
        reference_selection_role=REGISTRY_KIND,
        role_mapping={role: source[0] for role, source in GENERAL_TO_SOURCE.items()},
        persistent_design_fields=list(PERSISTENT_DESIGN_FIELDS),
    )
    if reproduction != expected_reproduction:
        raise ValueError(f'General reference reproduction fields differ: {species}')
    bundle = _relative_child(
        unified_root, profile.get('source_bundle'), f'General {species} source bundle'
    )
    if not bundle.is_dir() or bundle.is_symlink():
        raise ValueError(f'General source bundle is unavailable: {species}')
    _digest_matches(
        bundle / 'complete.json', profile.get('bundle_complete_sha256'),
        f'{species}/complete.json',
    )
    _digest_matches(
        bundle / 'web-reference.json', profile.get('source_manifest_sha256'),
        f'{species}/web-reference.json',
    )
    complete = _json(bundle / 'complete.json')
    identity = complete.get('identity', {})
    if (not isinstance(identity, dict)
            or identity.get('pipeline_id') != 'rpal'
            or identity.get('species') != species
            or identity.get('reference_snapshot') != snapshot
            or identity.get('reference_revision') != REFERENCE_REVISION):
        raise ValueError(f'General source completion identity differs: {species}')
    bundle_manifest = _json(bundle / 'web-reference.json')
    if (bundle_manifest.get('pipeline_id') != 'rpal'
            or bundle_manifest.get('species') != species
            or bundle_manifest.get('reference_snapshot') != snapshot
            or bundle_manifest.get('reference_revision') != REFERENCE_REVISION
            or bundle_manifest.get('assembly') != profile['assembly']):
        raise ValueError(f'General source bundle manifest identity differs: {species}')
    integrity = bundle_manifest.get('annotation_integrity', {})
    for name in ('annotation_units', 'with_genomic_annotation', 'without_genomic_annotation'):
        if type(profile.get(name)) is not int or profile[name] != integrity.get(name):
            raise ValueError(f'General reference annotation counts differ: {species}/{name}')
    reference_root = bundle_manifest.get('reference_root')
    if (not isinstance(reference_root, str) or not reference_root
            or Path(reference_root).is_absolute() or '..' in Path(reference_root).parts):
        raise ValueError(f'General source bundle has an invalid reference root: {species}')
    artifacts = complete.get('artifacts')
    if not isinstance(artifacts, dict) or not artifacts:
        raise ValueError(f'General source bundle has no completion artifacts: {species}')
    artifacts_root = bundle.resolve()
    for artifact, record in artifacts.items():
        artifact_path = _relative_child(bundle, artifact, f'General {species} artifact')
        if artifact_path.parent != artifacts_root and not artifact_path.is_relative_to(artifacts_root):
            raise ValueError(f'General source artifact leaves its bundle: {species}')
        if not artifact_path.is_file() or artifact_path.is_symlink():
            raise ValueError(f'General source artifact is missing: {species}/{artifact}')
        if not isinstance(record, dict):
            raise ValueError(f'General source artifact receipt is invalid: {species}/{artifact}')
        if (type(record.get('bytes')) is not int
                or artifact_path.stat().st_size != record['bytes']):
            raise ValueError(f'General source artifact size differs: {species}/{artifact}')
        _digest_matches(
            artifact_path, record.get('sha256'), f'{species}/{artifact}',
        )
    profile_files = _file_rows(profile, species)
    manifest_files = {row.get('role'): row for row in bundle_manifest.get('files', [])}
    if set(manifest_files) != REQUIRED_SOURCE_ROLES or len(bundle_manifest.get('files', [])) != 5:
        raise ValueError(f'General source manifest roles differ: {species}')
    files = {}
    for role in sorted(REQUIRED_SOURCE_ROLES):
        item = profile_files[role]
        manifest_item = manifest_files[role]
        relative = item.get('path')
        if (manifest_item.get('path') != relative
                or manifest_item.get('sha256') != item.get('sha256')
                or manifest_item.get('format') != item.get('format')):
            raise ValueError(f'General profile and manifest differ: {species}/{role}')
        path = _relative_child(
            bundle, reference_root + '/' + relative,
            f'General {species} source {role}',
        )
        if not path.is_file() or path.is_symlink():
            raise ValueError(f'General source file is missing: {species}/{role}')
        if type(item.get('bytes')) is not int or path.stat().st_size != item['bytes']:
            raise ValueError(f'General source file size differs: {species}/{role}')
        _digest_matches(path, item.get('sha256'), f'{species}/{role}')
        artifact_name = reference_root + '/' + relative
        recorded = artifacts.get(artifact_name)
        if (not isinstance(recorded, dict) or recorded.get('bytes') != item['bytes']
                or recorded.get('sha256') != item['sha256']):
            raise ValueError(f'General source completion record differs: {species}/{role}')
        files[role] = path
    return dict(paths=files, profile=profile, manifest=bundle_manifest, bundle=bundle)


def _validate_selection(path_text):
    selected = Path(path_text)
    config = _json(selected)
    if set(config) != SELECTION_FIELDS:
        raise ValueError('Invalid persistent General reference selection schema')
    if type(config.get('schema_version')) is not int or config['schema_version'] != 1 \
            or config.get('registry_kind') != REGISTRY_KIND:
        raise ValueError('Unsupported persistent General reference selection')
    unified_root = _absolute_directory(config.get('unified_root'), 'unified_root')
    registry_directory = _absolute_directory(
        config.get('registry_directory'), 'registry_directory'
    )
    registry_path = registry_directory / 'registry.json'
    completion_path = registry_directory / 'complete.json'
    for path, name in (
        (registry_path, 'registry.json'),
        (completion_path, 'complete.json'),
    ):
        if not path.is_file() or path.is_symlink():
            raise GeneralReferenceError(
                'reference_registry_missing',
                f'General reference registry file is missing: {name}',
                status=503,
                details={'name': name},
            )
    _digest_matches(registry_path, config.get('registry_sha256'), 'registry.json')
    _digest_matches(completion_path, config.get('completion_sha256'), 'complete.json')
    registry = _json(registry_path)
    completion = _json(completion_path)
    if (registry.get('schema_version') != 1
            or registry.get('registry_kind') != REGISTRY_KIND
            or registry.get('pipeline_id') != 'general'
            or registry.get('source_workflow_id') != 'rpal'
            or registry.get('reference_snapshot') != REFERENCE_SNAPSHOT
            or registry.get('reference_revision') != REFERENCE_REVISION
            or registry.get('profiles') != len(SPECIES)
            or registry.get('workflows') != 1
            or registry.get('status') != 'verified_general_rpal_reference'):
        raise ValueError('General reference registry identity is incomplete')
    reproduction = registry.get('reproduction')
    if (not isinstance(reproduction, dict) or set(reproduction) != REPRODUCTION_FIELDS
            or reproduction.get('workflow') != 'general'
            or reproduction.get('workflow_name') != 'Unified General Pipeline'
            or reproduction.get('demo_job_id') != 'Unified-General-Pipeline-demo'
            or reproduction.get('reference_selection') != 'workflow/active-general-reference.json'
            or reproduction.get('example_manifest') != 'example/general-pipeline/manifest.json'
            or reproduction.get('source_workflow_id') != 'rpal'
            or reproduction.get('reference_snapshot') != REFERENCE_SNAPSHOT
            or reproduction.get('reference_revision') != REFERENCE_REVISION
            or reproduction.get('persistent_design_fields') != list(PERSISTENT_DESIGN_FIELDS)):
        raise ValueError('General reference reproduction selection is incomplete')
    if (completion.get('registry_kind') != REGISTRY_KIND
            or completion.get('registry_sha256') != config['registry_sha256']
            or completion.get('profiles') != len(SPECIES)
            or completion.get('workflows') != 1
            or completion.get('reference_snapshot') != REFERENCE_SNAPSHOT
            or completion.get('reference_revision') != REFERENCE_REVISION
            or completion.get('production_cutover') is not False):
        raise ValueError('General reference completion receipt differs from its registry')
    references = registry.get('references')
    if not isinstance(references, dict) or set(references) != set(SPECIES):
        raise ValueError('General reference registry must define all seven species')
    return dict(
        path=str(selected.resolve()),
        unified_root=str(unified_root),
        registry_directory=str(registry_directory),
        registry_sha256=config['registry_sha256'],
        completion_sha256=config['completion_sha256'],
        registry=registry,
        completion=completion,
        references=references,
        resolved_species=(),
    )


def _cached_validation(selected, species=None):
    targets = SPECIES if species is None else (_species(species),)
    cache_key = (str(selected), targets)
    cached = _VALIDATION_CACHE.get(cache_key)
    watched = ()
    if cached is not None:
        signature, value, watched = cached
        try:
            current = tuple(_stat_signature(path) for path in watched)
        except OSError:
            current = None
        if current == signature:
            return value
    state = _validate_selection(str(selected))
    resolved = {}
    paths = {
        selected,
        Path(state['registry_directory']) / 'registry.json',
        Path(state['registry_directory']) / 'complete.json',
    }
    for name in targets:
        profile = state['references'][name]
        result = _validate_profile(
            Path(state['unified_root']), name, profile, REFERENCE_SNAPSHOT
        )
        resolved[name] = result
        paths.update({
            result['bundle'] / 'complete.json',
            result['bundle'] / 'web-reference.json',
            result['bundle'] / 'library-integrity.json',
            *result['paths'].values(),
        })
    state = dict(state, references=resolved)
    watched = tuple(sorted(paths))
    signature = tuple(_stat_signature(path) for path in watched)
    _VALIDATION_CACHE[cache_key] = (signature, state, watched)
    return state


def _validation_error(error, selected=None):
    if isinstance(error, GeneralReferenceError):
        return error
    message = str(error)
    lowered = message.casefold()
    details = {'selection': str(selected)} if selected is not None else {}
    if isinstance(error, FileNotFoundError):
        return GeneralReferenceError(
            'reference_asset_missing', message, status=503, details=details
        )
    if any(word in lowered for word in ('sha-256', 'digest', 'changed for')):
        return GeneralReferenceError(
            'reference_digest_mismatch', message, status=409, details=details
        )
    if any(word in lowered for word in (
        'missing', 'unavailable', 'no files', 'no completion artifacts',
    )):
        return GeneralReferenceError(
            'reference_asset_missing', message, status=503, details=details
        )
    return GeneralReferenceError(
        'reference_selection_invalid', message, status=503, details=details
    )


def validate_selection(path=None, *, species=None):
    """Validate the persistent selection, sealed registry, and exact source assets."""
    selected = Path(path).expanduser() if path is not None else selection_path()
    if not selected.is_absolute():
        selected = (WEB_ROOT / selected).resolve()
    if selected.is_symlink() or not selected.is_file():
        raise GeneralReferenceError(
            'reference_selection_missing',
            f'Persistent General reference selection is missing: {selected}',
            status=503,
            details={'selection': str(selected)},
        )
    try:
        return _cached_validation(selected.resolve(), species)
    except (FileNotFoundError, ValueError) as error:
        raise _validation_error(error, selected) from error


def _species(species):
    if species not in SPECIES:
        raise GeneralReferenceError(
            'unsupported_reference_species',
            f'Unsupported General reference species: {species}',
            status=400,
            details={'species': species, 'supported': list(SPECIES)},
        )
    return species


def _selected(species):
    return validate_selection(species=species)['references'][_species(species)]


def _receipt_from_state(species, state):
    selected = state['references'][species]
    manifest_files = []
    for role, description in REFERENCE_ROLES:
        source_role, _path, file_format = GENERAL_TO_SOURCE[role]
        path = selected['paths'][source_role]
        manifest_files.append(dict(
            role=role,
            path=str(path),
            source_role=source_role,
            format=file_format,
            description=description,
            required=True,
            bytes=path.stat().st_size,
            sha256=_sha(path),
        ))
    return dict(
        workflow_id='general',
        reference=REFERENCE,
        reference_snapshot=REFERENCE_SNAPSHOT,
        reference_revision=REFERENCE_REVISION,
        assembly=selected['profile']['assembly'],
        source_workflow_id='rpal',
        source_bundle=selected['profile']['source_bundle'],
        registry_kind=REGISTRY_KIND,
        registry_sha256=state['registry_sha256'],
        completion_sha256=state['completion_sha256'],
        persistent_selection=dict(
            file=state['path'],
            registry_directory=state['registry_directory'],
            design_fields=list(PERSISTENT_DESIGN_FIELDS),
        ),
        files=manifest_files,
    )


def resolve(species, *, audit=True):
    """Resolve one species selection once and carry it explicitly through callers."""
    species = _species(species)
    if audit:
        audit_if_stale(species)
    state = validate_selection(species=species)
    selected = state['references'][species]
    source_paths = dict(selected['paths'])
    files = {
        role: source_paths[GENERAL_TO_SOURCE[role][0]]
        for role, _label in REFERENCE_ROLES
    }
    metadata_paths = {
        Path(state['path']),
        Path(state['registry_directory']) / 'registry.json',
        Path(state['registry_directory']) / 'complete.json',
        selected['bundle'] / 'complete.json',
        selected['bundle'] / 'web-reference.json',
        selected['bundle'] / 'library-integrity.json',
        *source_paths.values(),
    }
    existing = tuple(sorted(str(path.resolve()) for path in metadata_paths if path.is_file()))
    pinned = {path: _sha(Path(path)) for path in existing}
    return GeneralReferenceSelection(
        species=species,
        files=files,
        source_files=source_paths,
        assembly=selected['profile']['assembly'],
        profile=dict(selected['profile']),
        state_path=state['path'],
        registry_directory=state['registry_directory'],
        registry_sha256=state['registry_sha256'],
        completion_sha256=state['completion_sha256'],
        metadata_paths=existing,
        pinned_files=pinned,
        receipt=_receipt_from_state(species, state),
    )


def saved_selection(species, files, *, assembly, receipt=None):
    """Bind a historical task to its own saved reference paths, never the live registry."""
    if not _safe_species_name(species):
        raise GeneralReferenceError(
            'reference_selection_invalid',
            f'Invalid saved General reference species: {species!r}',
            status=409,
        )
    if not isinstance(files, dict):
        raise GeneralReferenceError(
            'reference_selection_invalid',
            'Saved General reference file mapping is missing',
            status=409,
        )
    resolved = {}
    for role, _label in REFERENCE_ROLES:
        value = files.get(role)
        if not isinstance(value, (str, os.PathLike)):
            raise GeneralReferenceError(
                'reference_asset_missing',
                f'Saved General reference role is missing: {role}',
                status=409,
                details={'role': role},
            )
        path = Path(value).resolve()
        if not path.is_file():
            raise GeneralReferenceError(
                'reference_asset_missing',
                f'Saved General reference asset is missing: {path}',
                status=409,
                details={'role': role, 'path': str(path)},
            )
        resolved[role] = path
    if not isinstance(assembly, str) or not assembly:
        raise GeneralReferenceError(
            'reference_selection_invalid',
            'Saved General reference assembly is missing',
            status=409,
        )
    pinned = {str(path): _sha(path) for path in sorted(resolved.values())}
    return GeneralReferenceSelection(
        species=species,
        files=resolved,
        source_files=dict(resolved),
        assembly=assembly,
        profile={},
        state_path=None,
        registry_directory=None,
        registry_sha256=None,
        completion_sha256=None,
        metadata_paths=tuple(sorted(pinned)),
        pinned_files=pinned,
        receipt=dict(receipt) if isinstance(receipt, dict) else {},
    )


def _selection(species, selection=None):
    if selection is None:
        return resolve(_species(species))
    if not isinstance(selection, GeneralReferenceSelection):
        raise GeneralReferenceError(
            'reference_selection_invalid',
            'Resolved General reference selection is missing',
            status=400,
        )
    if not _safe_species_name(species):
        raise GeneralReferenceError(
            'reference_selection_invalid',
            f'Invalid General reference species: {species!r}',
            status=400,
        )
    if selection.species != species:
        raise GeneralReferenceError(
            'reference_selection_mismatch',
            f'Resolved General reference species {selection.species} differs from {species}',
            status=400,
        )
    return selection


def source_files(species, selection=None):
    """Return rPAL source roles consumed by the complete-library integrity audit."""
    return dict(_selection(species, selection).source_files)


def reference_files(species, selection=None):
    """Return the four General Pipeline roles through one persistent selection."""
    return dict(_selection(species, selection).files)


def assembly(species, selection=None):
    return _selection(species, selection).assembly


def reference_input_manifest(species, selection=None):
    selected = _selection(species, selection)
    identity = reference_identity(species, selected)
    files = []
    for role, description in REFERENCE_ROLES:
        source_role, _path, file_format = GENERAL_TO_SOURCE[role]
        path = selected.files[role]
        files.append(dict(
            role=role,
            path=f'{role}/{path.name}',
            source_role=source_role,
            format=file_format,
            description=description,
            required=True,
            bytes=path.stat().st_size,
            sha256=_sha(path),
        ))
    return dict(
        schema_version='general-rpal-reference-v1',
        contract_version=1,
        pipeline_id='general',
        species=species,
        assembly=selected.assembly,
        reference=identity['reference'],
        reference_source=identity['reference_source'],
        reference_snapshot=identity['reference_snapshot'],
        reference_revision=identity['reference_revision'],
        reference_root='reference',
        files=files,
    )


@lru_cache(maxsize=32)
def _supported_types(path_text, modified_ns, size):
    types = set()
    path = Path(path_text)
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            value = (row.get('biotype') or row.get('rna_type')
                     or row.get('canonical_rna_type'))
            if value:
                types.add(value)
    return tuple(sorted(types))


def supported_rna_types(species, selection=None):
    selected = _selection(species, selection)
    results = set()
    for role in ('metadata', 'reference_catalog'):
        path = selected.files[role]
        stats = path.stat()
        results.update(_supported_types(str(path), stats.st_mtime_ns, stats.st_size))
    return sorted(results)


def reference_payload(species, selection=None):
    selected = _selection(species, selection)
    identity = reference_identity(species, selected)
    manifest = reference_input_manifest(species, selected)
    rows = []
    for index, item in enumerate(manifest['files']):
        rows.append(dict(
            item,
            name=item['path'],
            category=('Reference sequences' if item['role'] == 'rna_fasta' else 'Annotations'),
            url=f'/api/pipelines/general/reference/{species}/asset/{index}',
        ))
    return dict(
        pipeline_id='general',
        species=species,
        species_label=identity['species_label'],
        assembly=manifest['assembly'],
        reference=identity['reference'],
        reference_source=identity['reference_source'],
        reference_snapshot=identity['reference_snapshot'],
        reference_revision=identity['reference_revision'],
        supported_rna_types=supported_rna_types(species, selected),
        files=rows,
    )


def audit_destination(species):
    runtime = Path(os.environ.get('GLYCO_RUNTIME') or WEB_ROOT / 'runtime')
    safe = re.sub(r'[^A-Za-z0-9._-]+', '_', str(species).strip()) or 'custom'
    return runtime / 'reference-audits/general' / (safe + '.json')


def audit(species, *, destination=None, selection=None):
    """Run the shared complete-library ID, length, sequence and coordinate audit."""
    selected = _selection(species, selection)
    identity = reference_identity(species, selected)
    from . import reference_integrity
    target = Path(destination) if destination is not None else audit_destination(species)
    return reference_integrity.audit_reference(
        'general',
        species,
        selected.source_files,
        target,
        reference_snapshot=identity['reference_snapshot'],
        reference_revision=identity['reference_revision'],
    )


def audit_if_stale(species, *, destination=None, selection=None):
    """Return a passing complete-library audit and verify selected pins."""
    if selection is None:
        selection = resolve(species, audit=False)
    try:
        report = audit(species, destination=destination, selection=selection)
    except (OSError, ValueError) as error:
        raise GeneralReferenceError(
            'reference_audit_failed',
            f'General reference full-library audit could not run: {error}',
            status=503,
            details={'species': species},
        ) from error
    signature = report.get('input_signature') or {}
    if (report.get('pipeline_id') != 'general'
            or report.get('species') != species
            or report.get('status') != 'passed'
            or signature.get('reference_snapshot') != reference_identity(
                species, selection
            )['reference_snapshot']
            or signature.get('reference_revision') != reference_identity(
                species, selection
            )['reference_revision']):
        raise GeneralReferenceError(
            'reference_audit_failed',
            f'General reference full-library audit did not pass: {species}',
            status=503,
            details={'species': species},
        )
    return report


def _metadata_paths(species, selection=None):
    return [Path(path) for path in _selection(species, selection).metadata_paths]


def pin_paths(species, selection=None):
    """Every sealed input that must remain unchanged after a task is queued."""
    paths = []
    for path in _metadata_paths(species, selection):
        if path.is_file() and not path.is_symlink():
            paths.append(str(path.resolve()))
    return sorted(set(paths))


def pins(species, selection=None):
    selected = _selection(species, selection)
    if selected.pinned_files:
        return dict(selected.pinned_files)
    return {path: _sha(path) for path in pin_paths(species, selected)}


def verify_pins(species, expected, selection=None):
    """Reject source, registry or manifest changes between enqueue and execution."""
    if not isinstance(expected, dict) or not expected:
        raise GeneralReferenceError(
            'reference_pins_missing',
            'General reference dispatch pins are missing',
            status=409,
        )
    required = pins(species, selection)
    for path, digest in expected.items():
        if not isinstance(path, str) or not isinstance(digest, str) \
                or not re.fullmatch(r'[a-f0-9]{64}', digest):
            raise GeneralReferenceError(
                'reference_pins_invalid',
                'General reference dispatch pin is invalid',
                status=409,
            )
        source = Path(path)
        if source.is_symlink() or not source.is_file() or _sha(source) != digest:
            raise GeneralReferenceError(
                'reference_changed_after_submission',
                f'General reference changed after submission: {source.name}',
                status=409,
                details={'path': str(source)},
            )
    missing = set(required) - set(expected)
    if missing:
        raise GeneralReferenceError(
            'reference_pins_missing',
            'General reference dispatch is missing a sealed input: '
            + sorted(Path(path).name for path in missing)[0],
            status=409,
        )
    return True


def reproduction_receipt(species, selection=None):
    """Internal provenance needed to rebuild or audit a published General example."""
    selected = _selection(species, selection)
    if selected.receipt:
        return dict(selected.receipt)
    state = validate_selection(species=species)
    return _receipt_from_state(_species(species), state)


def summary():
    state = validate_selection()
    return dict(
        registry_kind=REGISTRY_KIND,
        registry_directory=state['registry_directory'],
        unified_root=state['unified_root'],
        reference_snapshot=REFERENCE_SNAPSHOT,
        reference_revision=REFERENCE_REVISION,
        source_workflow_id='rpal',
        workflows=1,
        profiles=len(SPECIES),
        species=list(SPECIES),
    )


def startup_summary(path=None):
    """Compact startup receipt without repeating the full registry."""
    state = validate_selection(path)
    return dict(
        selection_path=state['path'],
        registry_kind=REGISTRY_KIND,
        registry_directory=state['registry_directory'],
        unified_root=state['unified_root'],
        registry_sha256=state['registry_sha256'],
        completion_sha256=state['completion_sha256'],
        reference_snapshot=REFERENCE_SNAPSHOT,
        reference_revision=REFERENCE_REVISION,
        source_workflow_id='rpal',
        workflows=1,
        profiles=len(SPECIES),
    )
