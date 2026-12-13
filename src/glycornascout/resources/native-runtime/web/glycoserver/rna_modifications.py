#!/usr/bin/env python3
# Purpose: Serve source-verified RNA modification observations by exact species-specific sequence
# Created: 2026-11-19
# Creator: Quasimodo
# Last modified: 2026-11-22
"""Load the compact modification catalog and match complete RNA sequences exactly."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import tempfile
from functools import lru_cache
from io import StringIO
from pathlib import Path
import re


DATA = Path(__file__).resolve().parents[1] / 'runtime/rna-modifications'
PROJECT = Path(__file__).resolve().parents[3]
EXPANDED_MANIFEST = (PROJECT / 'test/tool-other-mods/main/04-expanded-mapping'
                     / 'result/expanded-v1/manifest.json')
EXPANDED_TABLE = 'rna-modifications-expanded.tsv'
EXPANDED_INDEX = 'rna-modifications-expanded-index.json'
LEGACY_FILES = ('rna-modifications.tsv', 'rna-modification-sequences.json',
                'rna-modifications-manifest.json')
COORDINATES = 'mature-RNA-1-based'
EXPANDED_ROUTES = {
    'exact-genome-to-transcript-coordinate', 'exact-transcript-id-position',
    'exact-local-sequence-unique', 'exact-full-sequence-same-species',
}
SUPPORTED_SPECIES = {'human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis'}
RNA_ALPHABET = re.compile(r'^[ACGURYSWKMBDHVN]+$')
REQUIRED_FIELDS = {'species', 'sequence_sha256', 'rna_length', 'coordinate_system',
                   'position_1based', 'modification', 'assertion', 'source',
                   'source_record_id', 'track_id', 'canonical_base', 'mapping_status',
                   'source_data_sha256'}
FORBIDDEN_FIELDS = {
    'measurement_type', 'measurement_value', 'measurement_unit', 'value', 'value_unit',
    'coverage', 'score', 'score_status', 'numerator', 'denominator', 'fold_enrichment',
    'frequency', 'frequency_percent', 'fraction', 'modification_fraction', 'methy_level',
    'c_count', 'tpm', 'rpm', 'count', 'quantification', 'probability', 'pvalue', 'fdr',
    'log2fc', 'condition_ratio', 'condition_fraction', 'condition_proportion',
}


class ModificationCatalogError(ValueError):
    """The packaged source catalog does not satisfy its saved data contract."""


def _file_state(path: Path) -> tuple[int, int]:
    stat = path.stat()
    return stat.st_size, stat.st_mtime_ns


@lru_cache(maxsize=4)
def _load_catalog(directory: str, table_size: int, table_mtime: int,
                  index_size: int, index_mtime: int,
                  manifest_size: int, manifest_mtime: int) -> tuple[dict, dict[str, list[dict]], dict]:
    root = Path(directory)
    manifest_path = root / 'rna-modifications-manifest.json'
    table_path = root / 'rna-modifications.tsv'
    index_path = root / 'rna-modification-sequences.json'
    try:
        manifest_bytes = manifest_path.read_bytes()
        manifest = json.loads(manifest_bytes)
        if manifest.get('schema_version') != 1:
            raise ModificationCatalogError('Unsupported modification catalog schema')
        if manifest.get('coordinate_system') != 'mature-RNA-1-based':
            raise ModificationCatalogError('Unsupported modification catalog coordinate system')
        if not str(manifest.get('assertion_policy', '')).startswith('presence-only'):
            raise ModificationCatalogError('Modification catalog is not presence-only')
        for path in (table_path, index_path):
            artifact = manifest.get('artifacts', {}).get(path.name, {})
            with path.open('rb') as stream:
                actual_sha256 = hashlib.file_digest(stream, 'sha256').hexdigest()
            if (path.stat().st_size != int(artifact.get('bytes', -1))
                    or actual_sha256 != artifact.get('sha256')):
                raise ModificationCatalogError(f'Modification catalog checksum mismatch: {path.name}')
        sequence_index = json.loads(index_path.read_text(encoding='utf-8'))
        records_by_key: dict[str, list[dict]] = {}
        count = 0
        seen = set()
        with table_path.open(encoding='utf-8', newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            if not REQUIRED_FIELDS.issubset(reader.fieldnames or []):
                raise ModificationCatalogError('Modification catalog omits required observation fields')
            if FORBIDDEN_FIELDS.intersection(reader.fieldnames or []):
                raise ModificationCatalogError('Modification catalog contains quantitative observation fields')
            for row in reader:
                if (row.get('species') not in SUPPORTED_SPECIES
                        or not re.fullmatch('[0-9a-f]{64}', row.get('sequence_sha256', ''))):
                    raise ModificationCatalogError('Modification row has invalid species or sequence identity')
                key = f"{row.get('species', '')}:{row.get('sequence_sha256', '')}"
                reference = sequence_index.get(key)
                if not reference:
                    raise ModificationCatalogError('Modification row has no exact-sequence index entry')
                try:
                    length, position = int(row['rna_length']), int(row['position_1based'])
                except (KeyError, TypeError, ValueError) as error:
                    raise ModificationCatalogError('Modification row has invalid RNA coordinates') from error
                if not 1 <= position <= length or reference.get('rna_length') != length:
                    raise ModificationCatalogError('Modification row leaves its exact RNA sequence')
                if row.get('coordinate_system') != 'mature-RNA-1-based':
                    raise ModificationCatalogError('Unsupported modification coordinate system')
                if row.get('mapping_status') != 'exact-full-sequence-same-species':
                    raise ModificationCatalogError('Modification row lacks an exact species-specific mapping')
                identity = (key, row['track_id'], position, row['modification'])
                if identity in seen:
                    raise ModificationCatalogError('Modification catalog duplicates a source observation')
                seen.add(identity)
                if row.get('assertion') != 'present':
                    raise ModificationCatalogError('Modification catalog only accepts assertion=present')
                records_by_key.setdefault(key, []).append(row)
                count += 1
        if count != manifest.get('observation_count') or len(sequence_index) != manifest.get('sequence_count'):
            raise ModificationCatalogError('Modification catalog observation count differs from its manifest')
        for key, reference in sequence_index.items():
            if not records_by_key.get(key) or reference.get('species') + ':' + reference.get('sequence_sha256') != key:
                raise ModificationCatalogError('Modification sequence index has no matching observation rows')
        manifest['catalog_sha256'] = hashlib.sha256(manifest_bytes).hexdigest()
        return manifest, records_by_key, sequence_index
    except ModificationCatalogError:
        raise
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
        raise ModificationCatalogError(f'Could not load the RNA modification catalog: {error}') from error


def catalog(directory: Path | None = None) -> tuple[dict, dict[str, list[dict]], dict]:
    root = Path(directory or DATA)
    table, index, manifest = (root / name for name in LEGACY_FILES)
    try:
        table_state, index_state, manifest_state = _file_state(table), _file_state(index), _file_state(manifest)
    except OSError as error:
        raise ModificationCatalogError('The RNA modification catalog is not installed') from error
    return _load_catalog(str(root.resolve()), *table_state, *index_state, *manifest_state)


def sequence_key(species: str, sequence: str) -> str | None:
    if species not in SUPPORTED_SPECIES or not isinstance(sequence, str):
        return None
    normalized = ''.join(sequence.split()).upper().replace('T', 'U')
    if not normalized or not RNA_ALPHABET.fullmatch(normalized):
        return None
    return f'{species}:{hashlib.sha256(normalized.encode("ascii")).hexdigest()}'


def _source_identity(stat: os.stat_result) -> list[int]:
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]


def build_expanded_index(manifest_path: Path, directory: Path) -> dict:
    """Verify the sealed exchange table in one pass and publish its byte ranges."""
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    if (manifest.get('format') != 'glycorna-rna-modification-exchange'
            or manifest.get('schema_version') != 2
            or manifest.get('assertion_policy') != 'presence-only'
            or not manifest.get('data_version') or not manifest.get('reference_snapshot')):
        raise ModificationCatalogError('Unsupported expanded modification manifest')
    artifact = manifest['files'][EXPANDED_TABLE]
    table = (manifest_path.parent / EXPANDED_TABLE).resolve()
    digest = hashlib.sha256()
    ranges: dict[str, list[int]] = {}
    with table.open('rb') as stream:
        identity = _source_identity(os.fstat(stream.fileno()))

        def lines():
            for line in iter(stream.readline, b''):
                digest.update(line)
                yield line.decode('utf-8')

        reader = csv.reader(lines(), delimiter='\t', strict=True)
        fields = next(reader, [])
        if (len(fields) != len(set(fields)) or not REQUIRED_FIELDS.issubset(fields)
                or FORBIDDEN_FIELDS.intersection(fields)):
            raise ModificationCatalogError('Invalid expanded modification table columns')
        previous = ('', 0, '')
        count = 0
        offset = stream.tell()
        for values in reader:
            row = dict(zip(fields, values))
            species, sequence_sha = row['species'], row['sequence_sha256']
            key = f'{species}:{sequence_sha}'
            length, position = int(row['rna_length']), int(row['position_1based'])
            order = (key, position, row['modification'])
            if (len(values) != len(fields) or species not in SUPPORTED_SPECIES
                    or not re.fullmatch('[0-9a-f]{64}', sequence_sha)
                    or not 1 <= position <= length or not row['modification']
                    or row['coordinate_system'] != COORDINATES
                    or row['mapping_status'] not in EXPANDED_ROUTES
                    or row['canonical_base'] not in {'A', 'C', 'G', 'U', 'N'}
                    or not row['source'] or not row['source_record_id']
                    or row['assertion'] != 'present' or order <= previous):
                raise ModificationCatalogError(f'Invalid expanded modification record at row {count + 2}')
            end = stream.tell()
            entry = ranges.setdefault(key, [offset, end, length])
            if entry[2] != length:
                raise ModificationCatalogError('Inconsistent expanded RNA sequence length')
            entry[1] = end
            previous, offset = order, end
            count += 1
        if (_source_identity(os.fstat(stream.fileno())) != identity
                or identity != _source_identity(table.stat())
                or identity[2] != artifact['bytes'] or digest.hexdigest() != artifact['sha256']
                or count != manifest['expanded_presence_rows']):
            raise ModificationCatalogError('Expanded table differs from its sealed manifest')

    receipt = dict(data_version=manifest['data_version'], reference_snapshot=manifest['reference_snapshot'],
                   catalog_sha256=hashlib.sha256(manifest_bytes).hexdigest(), table_sha256=artifact['sha256'],
                   observation_count=count, sequence_count=len(ranges))
    # Use a path relative to the sidecar so the release can also be staged in place.
    index = dict(schema_version=1, table=os.path.relpath(table, directory.resolve()),
                 identity=identity, fields=fields, ranges=ranges, **receipt)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / EXPANDED_INDEX
    fd, name = tempfile.mkstemp(prefix='.rna-modifications-', dir=directory)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            json.dump(index, stream, separators=(',', ':'))
            stream.write('\n')
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)
    return {**receipt, 'index_bytes': path.stat().st_size}


@lru_cache(maxsize=4)
def _expanded_index(path: Path, identity: tuple[int, ...]) -> dict:
    with path.open(encoding='utf-8') as stream:
        if _source_identity(os.fstat(stream.fileno())) != list(identity):
            raise ModificationCatalogError('Expanded modification index changed while opening')
        index = json.load(stream)
    if index.get('schema_version') != 1:
        raise ModificationCatalogError('Unsupported expanded modification index')
    return index


def _expanded_observations(root: Path, key: str, sequence: str) -> tuple[dict, list[dict]]:
    path = root / EXPANDED_INDEX
    try:
        stat = path.stat()
    except FileNotFoundError:
        if root.resolve() == DATA.resolve():
            raise ModificationCatalogError('The expanded RNA modification index is not installed')
        return {}, []
    except OSError as error:
        raise ModificationCatalogError('Could not open the expanded RNA modification index') from error
    try:
        index = _expanded_index(path, tuple(_source_identity(stat)))
        table = path.parent / index['table']
        limits = index['ranges'].get(key)
        if _source_identity(table.stat()) != index['identity']:
            raise ModificationCatalogError('Expanded modification table changed since it was indexed')
        if limits is None:
            return index, []
        start, end, length = limits
        if length != len(sequence) or not 0 < start < end <= index['identity'][2]:
            raise ModificationCatalogError('Invalid expanded modification range for the resolved RNA')
        with table.open('rb') as stream:
            if _source_identity(os.fstat(stream.fileno())) != index['identity']:
                raise ModificationCatalogError('Expanded modification table changed while opening')
            stream.seek(start)
            data = stream.read(end - start)
            if len(data) != end - start or _source_identity(os.fstat(stream.fileno())) != index['identity']:
                raise ModificationCatalogError('Expanded modification table changed while reading')
        reader = csv.DictReader(StringIO(data.decode('utf-8'), newline=''), fieldnames=index['fields'],
                                delimiter='\t', strict=True)
        rows = list(reader)
        for row in rows:
            position = int(row['position_1based'])
            if (f"{row['species']}:{row['sequence_sha256']}" != key
                    or int(row['rna_length']) != length or not 1 <= position <= length
                    or row['canonical_base'] != sequence[position - 1]
                    or row['assertion'] != 'present'):
                raise ModificationCatalogError('Expanded modification row differs from the resolved RNA')
        return index, rows
    except ModificationCatalogError:
        raise
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as error:
        raise ModificationCatalogError('Could not read the expanded RNA modification catalog') from error


def observations_for_sequence(species: str, sequence: str,
                              directory: Path | None = None) -> dict:
    """Return source observations matching the resolved complete RNA and species."""
    key = sequence_key(species, sequence)
    if key is None:
        return dict(status='unsupported_sequence_or_species', observations=[],
                    observation_count=0, reference_occurrences=[])
    root = Path(directory or DATA)
    normalized = ''.join(sequence.split()).upper().replace('T', 'U')
    expanded, rows = _expanded_observations(root, key, normalized)
    if expanded and not any((root / name).exists() for name in LEGACY_FILES):
        manifest, records_by_key, sequence_index = {}, {}, {}
    else:
        manifest, records_by_key, sequence_index = catalog(root)
    legacy_rows = records_by_key.get(key, [])
    entry = sequence_index.get(key, {})
    # Keep source evidence from the earlier catalog unless the release represents that record.
    def source_site(row):
        return (row['source'], row['source_record_id'], row.get('dataset_id'), row.get('condition'),
                row['position_1based'], row['modification'])

    represented = {source_site(row) for row in rows}
    for row in legacy_rows:
        base = row.get('canonical_base', '')
        if (int(row['rna_length']) != len(normalized)
                or (base in {'A', 'C', 'G', 'U'} and base != normalized[int(row['position_1based']) - 1])):
            raise ModificationCatalogError('Modification base or length differs from the selected complete RNA')
        if source_site(row) not in represented:
            rows.append(row)
    return dict(status='matched' if rows else 'no_integrated_exact_match',
                observations=rows, observation_count=len(rows),
                sequence_sha256=key.split(':', 1)[1], rna_length=len(normalized),
                reference_occurrences=entry.get('reference_occurrences', []),
                data_version=expanded.get('data_version') or manifest.get('analysis_date'),
                catalog_sha256=(expanded or manifest)['catalog_sha256'],
                legacy_catalog_sha256=manifest.get('catalog_sha256'),
                mapping_reference_snapshot=(expanded or manifest).get('reference_snapshot'),
                coordinate_system=COORDINATES)
