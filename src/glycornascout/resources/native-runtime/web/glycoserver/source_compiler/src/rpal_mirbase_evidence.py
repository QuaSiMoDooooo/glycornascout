# Purpose: Verify whole-library miRBase evidence and transfer only exact same-species direct source coordinates
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Curated admission evidence does not override RNAcentral QC or deduplication."""
from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re


def digest(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            value.update(chunk)
    return value.hexdigest()


def table(path):
    with Path(path).open(encoding='utf-8') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def full_source_index(records, prefix, role):
    """Official role/accession, never a display name, is the source identity."""
    if role not in {'mature', 'hairpin'}:
        raise ValueError('An explicit miRBase source role is required')
    identities = {}
    if not prefix:
        return identities
    pattern = r'MIMAT[0-9]+' if role == 'mature' else r'MI[0-9]+'
    for header, sequence in records:
        tokens = header.split()
        if not tokens or not tokens[0].startswith(prefix+'-'):
            continue
        if len(tokens) < 2 or not re.fullmatch(pattern, tokens[1]) or not sequence:
            raise ValueError('Invalid miRBase role/accession/sequence: '+header)
        key = role, tokens[1]
        if key in identities:
            raise ValueError('Duplicate official miRBase role/accession: '+tokens[1])
        identities[key] = dict(role=role, accession=tokens[1], rna_name=tokens[0],
            sequence_length=len(sequence), sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest())
    return identities


def join_catalog(raw, catalog):
    """Require the entire prepared catalog to equal the pinned raw source scope."""
    indexed, seen = {}, set()
    for row in catalog:
        key = row['reference_role'], row['accession']
        source = raw.get(key)
        if source is None or key in seen or not row['reference_id'] or row['reference_id'] in indexed:
            raise ValueError('Prepared miRBase catalog has a missing/duplicate source identity')
        if (row['rna_name'] != source['rna_name'] or row['sequence_sha256'] != source['sequence_sha256']
                or int(row['sequence_length']) != source['sequence_length']):
            raise ValueError('Prepared miRBase catalog differs from the complete pinned source')
        seen.add(key)
        indexed[row['reference_id']] = dict(source, prepared_reference_id=row['reference_id'],
            valid_genomic_occurrences=int(row['valid_genomic_occurrences']), reason=row['reason'])
    if seen != set(raw):
        raise ValueError('Prepared miRBase catalog omits current species source records')
    return indexed


def verify_coordinates(catalog, rows, assembly):
    """Use validated source annotations; never search the genome for a sequence."""
    found, genomic, coordinates = set(), defaultdict(int), defaultdict(list)
    for row in rows:
        source = catalog.get(row['reference_id'])
        if source is None or row['reference_role'] != source['role']:
            raise ValueError('miRBase coordinate identity/role differs from the catalog')
        if (row['reference_sha256'] != source['sequence_sha256']
                or int(row['sequence_length']) != source['sequence_length']):
            raise ValueError('miRBase direct coordinate full-sequence identity differs')
        if row['location_kind'] == 'genomic':
            blocks = json.loads(row['exon_blocks'])
            if (row['assembly'] != assembly or row['strand'] not in {'+', '-'} or not blocks
                    or any(len(b) != 2 or b[0] < 0 or b[1] <= b[0] for b in blocks)
                    or any(a[1] > b[0] for a, b in zip(blocks, blocks[1:]))
                    or sum(b[1]-b[0] for b in blocks) != source['sequence_length']
                    or int(row['start_0']) != blocks[0][0] or int(row['end_exclusive']) != blocks[-1][1]):
                raise ValueError('miRBase direct genomic annotation has an invalid assembly/exon span')
            genomic[row['reference_id']] += 1
        elif row['location_kind'] != 'rna_reference' or not row['reason']:
            raise ValueError('An unlocated miRBase source requires a specific reason')
        found.add(row['reference_id'])
        coordinates[source['sequence_sha256']].append(dict(row,
            source_reference_id=source['accession'], source_provider='MIRBASE',
            source_rna_name=source['rna_name'], source_rna_type=row['rna_type'],
            direct_source_annotations=json.dumps([dict(source, annotation_source=row['source'])], sort_keys=True),
            source=row['source']+'; miRBase '+source['accession']+' '+source['role']))
    if found != set(catalog) or any(genomic[key] != row['valid_genomic_occurrences'] for key, row in catalog.items()):
        raise ValueError('miRBase coordinate coverage/count differs from the entire catalog')
    return dict(coordinates)


def prepare_evidence(species, stage, specifications, ensembl):
    root = stage/'result/common/mirbase/direct-v1'/species['species']
    manifest = root/'complete.json'
    report = json.loads(manifest.read_text(encoding='utf-8'))
    if (report.get('status') != 'prepared' or report.get('species') != species['species']
            or report.get('selected_assembly_accession') != species['assembly_accession']):
        raise ValueError('Complete same-species and selected-assembly miRBase preparation is required')
    inputs = {str(manifest): digest(manifest)}
    for name, record in report['artifacts'].items():
        path = root/name
        if path.resolve().parent != root.resolve() or digest(path) != record['sha256'] or path.stat().st_size != record['bytes']:
            raise ValueError('Prepared miRBase artifact changed or escaped its directory: '+name)
        inputs[str(path)] = record['sha256']
    raw = {}
    for role in (['mature', 'hairpin'] if species.get('mirbase_prefix') else []):
        key = 'mirbase-'+role+'-fa'
        spec = specifications[key]
        if spec['database'] != 'miRBase' or spec['release'] != '23.1':
            raise ValueError('rPAL requires the selected cross-workflow miRBase 23.1 source')
        path, checksum = ensembl.validated_source(key, stage, specifications)
        if report['source_sha256'][role] != checksum:
            raise ValueError('Prepared miRBase library belongs to a different source revision')
        inputs[str(path)] = checksum
        raw.update(full_source_index(ensembl.fasta(path, strict=False), species.get('mirbase_prefix'), role))
    catalog = join_catalog(raw, table(root/'rna_catalog.tsv'))
    coordinates = verify_coordinates(catalog, table(root/'rna_coordinates.tsv'), species['assembly'])
    proofs = defaultdict(list)
    for source in catalog.values():
        proofs[source['sequence_sha256']].append(source)
    for records in proofs.values():
        records.sort(key=lambda row: (row['role'], row['accession']))
    return dict(proofs=dict(proofs), coordinates=coordinates, inputs=inputs, source_records=len(raw))


def decision_proof(row, evidence):
    records = evidence['proofs'].get(row['sequence_sha256'], [])
    if any(record['sequence_length'] != row['length'] for record in records):
        raise ValueError('rPAL complete-sequence evidence has a conflicting length')
    return records


def supplementary_coordinates(evidence, mapping, decisions):
    """Approximate family merges must never transfer a member's coordinates."""
    for identity, representative in sorted(mapping.items()):
        row = decisions[identity]
        if row['biotype'] != 'miRNA' or row['sequence_sha256'] != decisions[representative]['sequence_sha256']:
            continue
        for coordinate in evidence['coordinates'].get(row['sequence_sha256'], []):
            yield dict(coordinate, reference_id=identity)
