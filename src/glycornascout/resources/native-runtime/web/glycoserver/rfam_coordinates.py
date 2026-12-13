"""Classify complete Rfam libraries from exact source-record metadata offline."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import sqlite3

DNA_TYPES = frozenset({'genomic DNA', 'DNA', 'ss-DNA', 'other DNA', 'unassigned DNA'})
RNA_TYPES = frozenset({'RNA', 'genomic RNA', 'ds-RNA', 'ss-cRNA', 'ss-RNA', 'mRNA',
                       'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'scRNA', 'pre-RNA',
                       'other RNA', 'unassigned RNA', 'viral cRNA', 'cRNA', 'transcribed RNA'})


def classify_molecule_type(molecule_type):
    """Use the upstream record's molecule annotation, never accession prefixes."""
    if molecule_type in DNA_TYPES:
        return 'genomic'
    if molecule_type in RNA_TYPES:
        return 'rna_reference'
    if molecule_type == 'protein':
        return 'reference_sequence'
    raise ValueError('Unrecognized Rfam source molecule type: '+str(molecule_type))


@lru_cache(maxsize=1)
def _source_records():
    """Explicit independently reviewed source corrections; not library coverage."""
    payload = json.loads(Path(__file__).with_name('rfam-source-types.json').read_text())
    if payload.get('schema_version') != 1:
        raise ValueError('Unsupported Rfam source classification schema')
    records = dict(payload['records'])
    supplement = json.loads(Path(__file__).with_name('rfam-supplements.json').read_text())
    records.update({key: value['record'] for key, value in supplement.get('extra_source_records', {}).items()})
    return records


def catalog_source_paths(server_root=None, require_catalog=False):
    """Files required to reproduce an offline source catalog and invalidate caches."""
    root = Path(server_root) if server_root else Path(__file__).resolve().parents[1]
    spec_path = Path(__file__).with_name('rfam-supplements.json')
    spec = json.loads(spec_path.read_text())
    catalog = root/spec['catalog_path']
    manifest = catalog.with_name('source-catalog.manifest.json')
    if not catalog.is_file() or not manifest.is_file():
        if require_catalog:
            raise ValueError('Missing complete Rfam source catalog; run scripts/fetch-rfam-source-catalog.py --download')
        return []
    _verify_catalog(str(catalog), str(manifest), catalog.stat().st_size,
                    catalog.stat().st_mtime_ns, manifest.stat().st_mtime_ns,
                    spec_path.stat().st_mtime_ns)
    supplemental_paths = [root/value['path'] for value in spec.get('extra_source_records', {}).values()]
    for path, extra in zip(supplemental_paths, spec.get('extra_source_records', {}).values()):
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != extra['sha256']:
            raise ValueError('Missing or changed Rfam source supplement: '+str(path))
    return [spec_path, catalog, manifest, Path(__file__).with_name('rfam-source-types.json'), Path(__file__), *supplemental_paths]


@lru_cache(maxsize=4)
def _verify_catalog(catalog, manifest, size, mtime, manifest_mtime, spec_mtime):
    spec = json.loads(Path(__file__).with_name('rfam-supplements.json').read_text())
    metadata = json.loads(Path(manifest).read_text())
    if metadata.get('release') != '14.0' or metadata.get('schema_version') != 1:
        raise ValueError('Rfam source catalog release/schema mismatch')
    for name, source in spec['sources'].items():
        if not source['sha256'] or metadata.get('sources', {}).get(name, {}).get('sha256') != source['sha256']:
            raise ValueError('Rfam source catalog input checksum mismatch: '+name)
    with open(catalog, 'rb') as handle:
        if hashlib.file_digest(handle, 'sha256').hexdigest() != metadata['catalog_sha256']:
            raise ValueError('Rfam source catalog checksum mismatch')


class SourceCatalog:
    """One read-only connection per reference-preparation pass, bounded lookup cache."""
    def __init__(self, path):
        self.path = Path(path)
        self.connection = sqlite3.connect(self.path.resolve().as_uri()+'?mode=ro', uri=True)
        self.connection.row_factory = sqlite3.Row
        self.lookup = lru_cache(maxsize=65536)(self._lookup)

    def _lookup(self, accession):
        row = self.connection.execute('SELECT * FROM sources WHERE accession_version=?', (accession,)).fetchone()
        if row is None:
            return None
        result = dict(row)
        if result['source_length'] == 0:
            result['source_length'] = None
        result['location_kind'] = classify_molecule_type(result['molecule_type'])
        result.update(source_type=result['molecule_type'], chromosome='',
                      url=('https://www.ebi.ac.uk/ena/browser/view/'+accession if re.search(r'\.\d+$', accession) else 'https://ftp.ebi.ac.uk/pub/databases/Rfam/14.0/database_files/rfamseq.txt.gz'),
                      source='Rfam 14.0 rfamseq source-record annotation',
                      verification='release_source_record',
                      reason=('Original source record is RNA; no direct chromosome projection is supplied by Rfam 14.0.'
                              if result['location_kind'] == 'rna_reference' else
                              'Original source record is DNA; coordinates remain on this exact genomic accession, without an inferred chromosome offset.'
                              if result['location_kind'] == 'genomic' else
                              'Source molecule does not provide a genomic interval.'))
        return result

    def close(self):
        self.lookup.cache_clear()
        self.connection.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


def accession_source_info(accession, catalog=None, require_catalog=False):
    """Resolve exact accession.version using release-wide annotations and corrections."""
    accession = str(accession)
    # Independently verified records correct erroneous release molecule labels.
    reviewed = _source_records().get(accession)
    if reviewed is not None:
        return dict(reviewed, source=reviewed.get('annotation_source', 'NCBI accession-version source annotation'), verification='verified_record')
    if catalog is not None:
        record = catalog.lookup(accession)
        if record is not None:
            if require_catalog and record['source_length'] is None:
                raise ValueError('Rfam source record has no source length: '+accession)
            return dict(record)
        if require_catalog:
            raise ValueError('Rfam source accession is absent from complete release catalog: '+accession)
    elif require_catalog:
        raise ValueError('Complete Rfam source catalog must be supplied during reference preparation')
    return dict(accession_version=accession, location_kind='reference_sequence',
                source_type='unverified source type', source_length=None, chromosome='', title='',
                url='https://www.ebi.ac.uk/ena/browser/view/'+accession,
                source='Rfam14.0-full source accession', verification='unverified',
                reason='No direct source annotation for this exact accession.version. Retained source interval without inferring genomic coordinates.')


def source_coordinate(canonical_id, catalog=None, require_catalog=False):
    """Convert literal 1-based Rfam bounds, preserving accession, strand and type."""
    match = re.fullmatch(r'([^/]+)/(\d+)-(\d+)', str(canonical_id))
    if match is None:
        return None
    accession, left, right = match.groups()
    left, right = int(left), int(right)
    if left < 1 or right < 1:
        raise ValueError('Rfam source coordinates must be 1-based positive integers')
    info = accession_source_info(accession, catalog=catalog, require_catalog=require_catalog)
    length = info.get('source_length')
    if length is not None and max(left, right) > length:
        raise ValueError('Rfam source interval exceeds reviewed accession length: '+str(canonical_id))
    kind = info['location_kind']
    return dict(reference_id=str(canonical_id), chrom=accession,
                start_0=min(left, right)-1, end_exclusive=max(left, right), strand='+' if left <= right else '-',
                assembly=('Source accession ' if re.search(r'\.\d+$', accession) else 'Source sequence ')+accession,
                location_scope=('Rfam genomic-source sequence interval' if kind == 'genomic' else
                                'Rfam RNA-source sequence interval' if kind == 'rna_reference' else 'Rfam source-sequence interval'),
                location_kind=kind, source=info['source']+' / '+info['url'], reason=info['reason'],
                mapping_method='direct_source_annotation')
