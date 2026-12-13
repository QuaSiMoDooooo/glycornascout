"""Resolve public RNA records from identifiers and the task's own source metadata.

Links are display metadata. This module never changes annotations or scientific
identities and makes no network requests.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
from functools import lru_cache
from pathlib import Path
import re
from threading import Lock
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[3]
SPECIES = {
    'human': ('9606', 'ENS'), 'mouse': ('10090', 'ENSMUS'),
    'rat': ('10116', 'ENSRNO'), 'zebrafish': ('7955', 'ENSDAR'),
    'fruit-fly': ('7227', 'FB'), 'arabidopsis': ('3702', 'AT'),
    'yeast': ('4932', 'Y'),
}
KEYS = ('reference_id', 'transcript_id', 'primary_rna_id', 'source_id', 'RNAname',
        'display_name', 'canonical_id', 'subject_id', 'source_transcript_id')
_RESULT_SOURCE_LOCKS = tuple(Lock() for _ in range(16))
TABLE_ROLES = ('metadata', 'reference_catalog', 'ncrna_metadata', 'rna_metadata',
               'transcripts_metadata', 'transcript_details', 'transcript_family',
               'blast_metadata', 'feature_map', 'tx2gene', 'tx2type', 'rna_coordinates')
MIR_NAME = re.compile(r'(?:hsa|mmu|rno|dre|dme|ath)-(?:miR|mir|let|lin|bantam|iab)[A-Za-z0-9.*-]*$')


def _link(label, database, accession, url, relation='identifier'):
    return dict(label=label, database=database, accession=accession,
                url=url, relation=relation)


def identifier_link(identifier: str, species: str = '') -> dict | None:
    """Recognize whole identifiers, never arbitrary substrings or gene symbols."""
    value = str(identifier).strip()
    taxid, prefix = SPECIES.get(species, ('', ''))
    match = re.fullmatch(r'(URS[0-9A-F]{10})(?:[_/](\d+))?', value)
    if match:
        if taxid and match[2] and taxid != match[2]:
            return None
        organism = match[2] or taxid
        path = match[1] + ('/' + organism if organism else '')
        return _link(identifier, 'RNAcentral', value, 'https://rnacentral.org/rna/' + path)
    if re.fullmatch(r'ENS(?:MUS|RNO|DAR)?[GT]\d{11}(?:\.\d+)?', value):
        expected = re.match(r'ENS(?:MUS|RNO|DAR)?', value)[0]
        if prefix and prefix != expected:
            return None
        stable = value.split('.')[0]
        return _link(identifier, 'Ensembl', value, 'https://www.ensembl.org/id/' + stable)
    if re.fullmatch(r'AT[1-5CM]G\d{5}(?:\.\d+)?', value) and species in ('', 'arabidopsis'):
        return _link(identifier, 'Ensembl Plants', value, 'https://plants.ensembl.org/id/' + value)
    if re.fullmatch(r'FB(?:ti|te)\d{7}', value) and species in ('', 'fruit-fly'):
        return _link(identifier, 'FlyBase', value, 'https://flybase.org/reports/' + value + '.html')
    if re.fullmatch(r'FB(?:gn|tr)\d{7}(?:\.\d+)?', value) and species in ('', 'fruit-fly'):
        return _link(identifier, 'Ensembl Metazoa', value, 'https://metazoa.ensembl.org/id/' + value.split('.')[0])
    if re.fullmatch(r'(?:Y[A-P][LR]\d{3}[WC](?:-[A-Z])?|Q\d{4})(?:\.\d+)?', value) and species in ('', 'yeast'):
        return _link(identifier, 'Ensembl Fungi', value, 'https://fungi.ensembl.org/id/' + value)
    if re.fullmatch(r'MIMAT\d{7,9}', value):
        return _link(identifier, 'miRBase', value, 'https://www.mirbase.org/mature/' + value)
    if re.fullmatch(r'MI\d{7,9}', value):
        return _link(identifier, 'miRBase', value, 'https://www.mirbase.org/hairpin/' + value)
    if re.fullmatch(r'RF\d{5}', value):
        return _link(identifier, 'Rfam', value, 'https://rfam.org/family/' + value)
    if re.fullmatch(r'(?:[NX][MR]_\d{6,9}|N[CGTWZ]_\d{6,9}|[A-Z]{1,2}\d{5,8}|[A-Z]{4}\d{8,10})(?:\.\d+)?', value):
        return _link(identifier, 'NCBI Nucleotide', value, 'https://www.ncbi.nlm.nih.gov/nuccore/' + value)
    family_hit = re.fullmatch(r'RF\d{5}:([^/\s]+)/(\d+)-(\d+)', value)
    if family_hit:
        link = identifier_link(family_hit[1], species)
        if link and link['database'] == 'NCBI Nucleotide':
            return dict(link, label=identifier, relation='source_sequence')
    # A Rfam hit identifier describes a sequence accession and interval, not RF family.
    interval = re.fullmatch(r'([^/\s]+)/\d+-\d+', value)
    if interval:
        link = identifier_link(interval[1], species)
        if link and link['database'] == 'NCBI Nucleotide':
            return dict(link, label=identifier, relation='source_sequence')
    return None


def _source_identifier(value, species):
    # Only decode the declared miRBase source field, never arbitrary substrings.
    wrapped = re.fullmatch(r'MIRBASE_(mature_MIMAT\d{7,9}|hairpin_MI\d{7,9})', value)
    if wrapped:
        value = wrapped[1].split('_', 1)[1]
    return identifier_link(value, species)


def _annotated_source_link(annotation, label, species):
    """Resolve a native label through its name-matched source record."""
    targets = {}
    records = annotation.get('source_records') or []
    selected = [row for row in records if row.get('rna_name') == annotation.get('rna_name')]
    if not selected:
        selected = [row for row in records if row.get('reference_id') == label]
    for row in selected:
        for key in ('accession', 'source_reference_id', 'source_id', 'ncbiID', 'ncbi_id'):
            candidate = _source_identifier(row.get(key, ''), species) if row.get(key) else None
            if candidate:
                targets[candidate['url']] = candidate
    if len(targets) == 1:
        return dict(next(iter(targets.values())), label=label, relation='source_mapping')
    genes = {}
    for row in selected:
        for value in re.split(r'[,;]', row.get('gene_id', '')):
            value = value.strip()
            if not value:
                continue
            if re.fullmatch(r'[1-9]\d*', value):
                candidate = _link(value, 'NCBI Gene', value,
                                   'https://www.ncbi.nlm.nih.gov/gene/' + value)
            else:
                family = re.fullmatch(r'(?:RFAM:)?(RF\d{5})', value)
                candidate = (identifier_link(family[1], species) if family
                             else _source_identifier(value, species))
            if candidate:
                genes[candidate['url']] = candidate
    if genes:
        gene_links = [candidate for candidate in genes.values()
                      if candidate['database'] == 'NCBI Gene']
        families = [candidate for candidate in genes.values()
                    if candidate['database'] == 'Rfam']
        selected_gene = gene_links if len(gene_links) == 1 else families if len(families) == 1 else []
        if len(selected_gene) == 1:
            candidate = selected_gene[0]
            relation = 'gene_reference' if candidate['database'] == 'NCBI Gene' else 'family_annotation'
            return dict(candidate, label=label, relation=relation)
        if len(gene_links) > 1 and len(gene_links) == len(genes):
            name = annotation.get('rna_name') or label
            return _link(label, 'NCBI Gene', name,
                         'https://www.ncbi.nlm.nih.gov/gene/?term=' + quote(name, safe=''),
                         relation='gene_search')
    return None


def _stamp(path):
    info = Path(path).stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


@lru_cache(maxsize=2)
def _mirbase_lookup(manifest_path, manifest_stamp, artifact_stamp):
    manifest = json.loads(Path(manifest_path).read_text())
    artifact = ROOT / manifest['artifact']
    payload = artifact.read_bytes()
    if hashlib.sha256(payload).hexdigest() != manifest['sha256']:
        raise ValueError('miRBase link dictionary checksum mismatch')
    return json.loads(payload)['records']


def mirbase_records():
    """A versioned display-only dictionary, checked against selected source sequences."""
    manifest = ROOT / 'main/webserver/workflow/rna-database-links.json'
    try:
        config = json.loads(manifest.read_text())
        artifact = ROOT / config['artifact']
        return _mirbase_lookup(str(manifest), _stamp(manifest), _stamp(artifact))
    except (OSError, ValueError, KeyError):
        return {}


def _open(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


@lru_cache(maxsize=24)
def _matching_rows(path, stamp, wanted, role):
    wanted = set(wanted)
    found = []
    csv.field_size_limit(64 * 1024 * 1024)
    with _open(path) as stream:
        delimiter = ',' if path.endswith('.csv') else '\t'
        rows = csv.DictReader(stream, delimiter=delimiter)
        if role == 'tx2type' and not set(KEYS).intersection(rows.fieldnames or []):
            width = len(rows.fieldnames or [])
            columns = {2: ['transcript_id', 'rna_type'],
                       5: ['transcript_id', 'gene_id', 'gene_name', 'gene_type', 'transcript_type']}.get(width)
            if columns is None:
                raise ValueError('Unsupported headerless transcript annotation columns')
            stream.seek(0)
            rows = csv.DictReader(stream, delimiter=delimiter, fieldnames=columns)
        for row in rows:
            if any(row.get(key) in wanted for key in KEYS):
                found.append(row)
    if _stamp(path) != stamp:
        raise ValueError('RNA link source changed while reading')
    return found


@lru_cache(maxsize=12)
def _matching_fasta(path, stamp, wanted):
    """Read accession-bearing headers only; do not infer mature/precursor identity."""
    wanted = set(wanted)
    found = []
    with _open(path) as stream:
        for line in stream:
            if not line.startswith('>'):
                continue
            fields = line[1:].strip().split()
            if not fields:
                continue
            accessions = [token for token in fields[1:] if re.fullmatch(r'MI(?:MAT)?\d{7,9}', token)]
            # Compiled miRBase headers put the stable accession after the
            # source name. Match either field so canonical IDs remain linkable
            # after the public annotation cleanup.
            if fields[0] in wanted or any(token in wanted for token in accessions):
                for token in accessions:
                    found.append(dict(reference_id=fields[0], accession=token))
    if _stamp(path) != stamp:
        raise ValueError('RNA link source changed while reading')
    return found


def _source_wanted(annotation):
    wanted = set(annotation.get('reference_ids') or [annotation['rna_id']])
    wanted.add(annotation['rna_id'])
    # Cell24 displays the declared first-record representative, including its
    # class/span wrapper. Match that exact source name instead of parsing a hash.
    if annotation.get('annotation_policy') == 'cell24-first-sequence-representative-v1':
        wanted.add(annotation.get('rna_name', ''))
    # Only these workflow-native class prefixes have a declared composite contract.
    kind, sep, record = annotation['rna_id'].partition('|')
    if sep and kind in {'miRNA', 'snoRNA', 'snRNA', 'rRNA', 'tRNA', 'lncRNA', 'other'}:
        wanted.add(record)
    wanted.discard('')
    return tuple(sorted(wanted))


def _source_rows(sources, wanted):
    rows = []
    for role in TABLE_ROLES:
        if role in sources:
            rows.extend(_matching_rows(str(sources[role]), _stamp(sources[role]), wanted, role))
    for role in ('mature', 'hairpin'):
        if role in sources:
            rows.extend(_matching_fasta(str(sources[role]), _stamp(sources[role]), wanted))
    return rows


def source_evidence(sources, annotation):
    return _source_rows(sources, _source_wanted(annotation)) + list(annotation.get('source_records') or [])


def _mirna_link(label, species, rows, lookup):
    if not MIR_NAME.fullmatch(label):
        return None
    expected = {'human': 'hsa', 'mouse': 'mmu', 'rat': 'rno',
                'zebrafish': 'dre', 'fruit-fly': 'dme', 'arabidopsis': 'ath'}.get(species)
    if expected and not label.startswith(expected + '-'):
        return None
    options = set()
    for row in rows:
        # Accession in an exact selected FASTA header is sufficient on its own.
        if row.get('reference_id') == label and re.fullmatch(r'MI(?:MAT)?\d{7,9}', row.get('accession', '')):
            options.add(row['accession'])
        # Supplementary dictionary requires exact name AND sequence digest.
        hashes = {row.get(key) for key in ('sequence_sha256', 'reference_sha256', 'source_rna_sha256')}
        for entry in lookup.get(label, []):
            if entry['sequence_sha256'] in hashes:
                options.add(entry['accession'])
    if len(options) != 1:
        return None
    link = identifier_link(next(iter(options)), species)
    return dict(link, label=label, relation='source_mapping')


def _mirbase_name_search(label, species, rows=()):
    """Link a source-confirmed miRBase name to its exact-name search results."""
    if not MIR_NAME.fullmatch(label):
        return None
    if not any(row.get(key) == label for row in rows
               for key in ('reference_id', 'transcript_id', 'RNAname', 'display_name',
                           'canonical_id', 'subject_id', 'source_transcript_id')):
        return None
    expected = {'human': 'hsa', 'mouse': 'mmu', 'rat': 'rno',
                'zebrafish': 'dre', 'fruit-fly': 'dme', 'arabidopsis': 'ath'}.get(species)
    if expected and not label.startswith(expected + '-'):
        return None
    return _link(label, 'miRBase', label,
                 'https://mirbase.org/results/?query=' + quote(label, safe=''),
                 relation='source_search')


def resolve_links(annotation, species='', rows=(), lookup=None):
    """Pure resolver shared by runtime, fixtures and the full-reference audit."""
    lookup = {} if lookup is None else lookup
    labels = annotation.get('reference_ids') or [annotation['rna_id']]
    links = []
    for label in labels:
        link = identifier_link(label, species) or _mirna_link(label, species, rows, lookup)
        if link is None:
            # Explicit primary source ID outranks secondary sequence accessions.
            for key in ('source_reference_id', 'source_id', 'source_transcript_id', 'ncbi_id', 'ncbiID', 'accession', 'source_gene_id', 'gene_id'):
                targets = {}
                for row in rows:
                    value = row.get(key, '')
                    candidate = _source_identifier(value, species) if value else None
                    if candidate:
                        targets[candidate['url']] = candidate
                if targets:
                    if len(targets) == 1:
                        link = dict(next(iter(targets.values())), label=label, relation='gene_reference' if key in {'gene_id', 'source_gene_id'} else 'source_mapping')
                    break
        if link is None:
            # Native synthetic IDs may carry a verified miRNA name in their row.
            candidates = {}
            for row in rows:
                for key in ('rna_name', 'gene_name', 'display_name'):
                    candidate = _mirna_link(row.get(key, ''), species, [row], lookup)
                    if candidate:
                        candidates[candidate['url']] = candidate
            if len(candidates) == 1:
                link = dict(next(iter(candidates.values())), label=label, relation='source_mapping')
        if link is None:
            link = _annotated_source_link(annotation, label, species)
        if link is None:
            link = _mirbase_name_search(label, species, rows)
        links.append(link or dict(label=label, url=None, database='', accession='', relation='unresolved'))
    name = annotation.get('rna_name') or ''
    name_link = identifier_link(name, species) or _mirna_link(name, species, rows, lookup)
    if name_link is None:
        name_link = _annotated_source_link(annotation, name, species)
    if name_link is None:
        name_link = _mirbase_name_search(name, species, rows)
    # AC123456.1-like gene symbols are not sufficient evidence for an INSDC record.
    if name_link and name_link['database'] == 'NCBI Nucleotide' and name not in labels:
        if not any(row.get(key) == name for row in rows for key in ('ncbi_id', 'ncbiID', 'accession', 'source_reference_id')):
            name_link = None
    if name_link is None and name and name not in {'Not annotated', 'N/A', '-'}:
        genes = {}
        for row in rows:
            if row.get('gene_name') != name:
                continue
            gene = row.get('gene_id', '')
            candidate = identifier_link(gene, species)
            if candidate is None and re.fullmatch(r'[1-9]\d*', gene):
                candidate = _link(name, 'NCBI Gene', gene, 'https://www.ncbi.nlm.nih.gov/gene/' + gene)
            if candidate:
                genes[candidate['url']] = candidate
        if len(genes) == 1:
            name_link = dict(next(iter(genes.values())), label=name, relation='gene_annotation')
        else:
            families = {}
            for row in rows:
                if row.get('rna_name') == name:
                    family = identifier_link(row.get('family', ''), species)
                    if family and family['database'] == 'Rfam':
                        families[family['url']] = family
            if len(families) == 1:
                name_link = dict(next(iter(families.values())), label=name, relation='family_annotation')
            targets = {link['url']: link for link in links if link['url']}
            if name_link is None and len(targets) == 1:
                name_link = dict(next(iter(targets.values())), label=name, relation='reference_annotation')
    return dict(rna_ids=links, rna_name=name_link or dict(
        label=name, url=None, database='', accession='', relation='unresolved'))


@lru_cache(maxsize=512)
def _verified_source_digest(path, stamp):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if _stamp(path) != stamp:
        raise ValueError('RNA link source changed while being verified')
    return digest


def _source_digest(path):
    path = Path(path)
    return _verified_source_digest(path, _stamp(path))


def database_links_many(directory, design, annotations, *, all_annotations=None):
    """Reuse matching source records across table pages and keep each RNA's evidence isolated."""
    from .result_annotations import reference_sources
    from .task_reference_sources import consumer
    if not annotations:
        return []
    wanted = [set(_source_wanted(annotation)) for annotation in annotations]
    all_keys = (set().union(*wanted) if all_annotations is None else
                {key for annotation in all_annotations for key in _source_wanted(annotation)})
    try:
        sources = {}
        with _RESULT_SOURCE_LOCKS[hash(directory) % len(_RESULT_SOURCE_LOCKS)]:
            if design.get('pipeline_id'):
                bound = consumer(directory)
                if bound is None:
                    sources = reference_sources(directory, design)
                else:
                    bound.digest = _source_digest
                    sources = bound.annotations(design)
            rows = _source_rows(sources, tuple(sorted(all_keys)))
    except (OSError, ValueError, KeyError, csv.Error, UnicodeError) as error:
        logging.getLogger(__name__).warning('RNA link source metadata unavailable: %s', error)
        rows = []
    lookup = mirbase_records()
    page_keys = set().union(*wanted)
    page_rows = [(row, page_keys.intersection(row.get(key) for key in KEYS)) for row in rows]
    page_rows = [(row, keys) for row, keys in page_rows if keys]
    result = []
    for annotation, keys in zip(annotations, wanted):
        matches = [row for row, matched in page_rows if not keys.isdisjoint(matched)]
        matches.extend(annotation.get('source_records') or [])
        result.append(resolve_links(annotation, design.get('species', ''), matches, lookup))
    return result


def database_links(directory, design, annotation):
    """Use the same source resolution for detail and paginated result views."""
    return database_links_many(directory, design, [annotation])[0]
