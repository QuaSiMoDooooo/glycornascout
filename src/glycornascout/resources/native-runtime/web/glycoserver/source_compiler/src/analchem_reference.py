# Purpose: Prepare complete species-local AnalChem RNA targets and sequence-bound direct source annotations
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Reference preparation only; no sample hits, author candidate lists or genome alignment."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
from itertools import chain
import json
from pathlib import Path
import sqlite3

from reference_model import normalize_sequence, sequence_digest


REVISION = 'native-target-v2'
POLICY = {
    'revision': REVISION,
    'target_classes': ['snoRNA', 'tRNA'],
    'ensembl_classes': {'snoRNA': 'snoRNA', 'tRNA': 'tRNA', 'Mt_tRNA': 'tRNA'},
    'rfam_classes': {'snoRNA': 'snoRNA', 'tRNA': 'tRNA'},
    'taxonomy': 'exact selected species plus explicitly configured annotation taxids',
    'source_priority': ['same-release Ensembl ncRNA', 'same-species Rfam complete family records'],
    'representative': 'source priority, genomic annotation availability, immutable source ID and record order',
    'collapse': 'identical complete sequence within the same native RNA class only',
    'coordinates': 'all directly annotated source occurrences; no sequence-to-genome alignment',
    'mirna': 'separate complete selected miRBase mature/hairpin roles; no cross-role collapse',
    'candidate_filter': 'none; no author IDs, sample queries or detected candidates are inputs',
}
METADATA_FIELDS = ['subject_id', 'canonical_id', 'rna_class', 'source', 'family', 'length',
                   'rna_name', 'gene_id', 'sequence_sha256', 'alternate_reference_ids',
                   'alternate_rna_names', 'source_record_count']
COORDINATE_FIELDS = ['reference_id', 'reference_role', 'reference_sha256', 'rna_name', 'rna_type',
                     'sequence_length', 'chrom', 'start_0', 'end_exclusive', 'strand', 'assembly',
                     'location_kind', 'location_scope', 'exon_blocks', 'source', 'reason',
                     'source_reference_id', 'source_taxid', 'source_assembly_accessions', 'assembly_reason']
SOURCE_FIELDS = ['source', 'source_reference_id', 'canonical_source_id', 'rna_name', 'gene_id',
                 'rna_class', 'source_rna_type', 'source_taxid', 'family', 'sequence_sha256',
                 'sequence_length', 'record_order', 'representative_id', 'subject_id',
                 'location_kinds', 'location_reasons']


def table(path):
    csv.field_size_limit(64 * 1024 * 1024)
    with Path(path).open(encoding='utf-8') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write_table(path, rows, fields):
    with Path(path).open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def fasta(path):
    header, parts = None, []
    with Path(path).open(encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header, normalize_sequence(''.join(parts))
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError('Empty source FASTA header')
            elif line.strip():
                if header is None:
                    raise ValueError('Source FASTA sequence precedes its header')
                parts.append(line.strip())
        if header is not None:
            yield header, normalize_sequence(''.join(parts))


def geometry(row, length, checksum):
    """Validate declared direct geometry and its binding to the complete RNA."""
    if int(row['sequence_length']) != length or row['reference_sha256'] != checksum:
        raise ValueError('Direct annotation sequence identity mismatch')
    start, end = int(row['start_0']), int(row['end_exclusive'])
    if not row['chrom'] or start < 0 or end <= start or row['strand'] not in {'+', '-'}:
        raise ValueError('Invalid direct source interval')
    kind = row['location_kind']
    if kind not in {'genomic', 'rna_reference', 'reference_sequence'}:
        raise ValueError('Unknown source coordinate kind')
    if not row['assembly'] or not row['source']:
        raise ValueError('Direct annotation lacks source/assembly identity')
    blocks = json.loads(row.get('exon_blocks') or '[]')
    if kind == 'genomic':
        if not blocks:
            raise ValueError('Genomic annotation requires full source blocks')
        previous = -1
        for left, right in blocks:
            if left < 0 or right <= left or left < previous:
                raise ValueError('Invalid source exon blocks')
            previous = right
        if blocks[0][0] != start or blocks[-1][1] != end or sum(b-a for a, b in blocks) != length:
            raise ValueError('Direct source blocks differ from full RNA length')
    elif not row.get('reason'):
        raise ValueError('Non-genomic source requires a concrete reason')


def ensembl_records(folder, spec):
    """Select by complete pinned source ontology, never a sample/author ID list."""
    locations = defaultdict(list)
    annotations = {}
    for row in table(Path(folder)/'rna_coordinates.tsv'):
        identity = row['reference_id']
        category = POLICY['ensembl_classes'].get(row['rna_type'])
        if category is None:
            continue
        geometry(row, int(row['sequence_length']), row['reference_sha256'])
        key = (row['rna_type'], row['gene_id'], row['rna_name'])
        if identity in annotations and annotations[identity] != key:
            raise ValueError('Conflicting Ensembl full-source annotation: '+identity)
        annotations[identity] = key
        locations[identity].append(dict(row, source_reference_id=identity, source_taxid=str(spec['taxid']),
            source_assembly_accessions=spec['assembly_accession'], assembly_reason=''))
    selected = {}
    sources = chain(fasta(Path(folder)/'ncrna.fa'), fasta(Path(folder)/'annotation_supplement.fa'))
    for order, (header, sequence) in enumerate(sources):
        identity = header.split()[0]
        declared = next((part.split(':', 1)[1] for part in header.split() if part.startswith('transcript_biotype:')), '')
        if declared in POLICY['ensembl_classes'] and identity not in annotations:
            raise ValueError('Target ncRNA lacks complete same-release annotation: '+identity)
        if identity not in annotations:
            continue
        if identity in selected:
            raise ValueError('Duplicate complete Ensembl source identity: '+identity)
        for row in locations[identity]:
            geometry(row, len(sequence), sequence_digest(sequence))
        selected[identity] = (sequence, order)
    if set(selected) != set(annotations):
        raise ValueError('Annotated target RNA is absent from complete source FASTA/supplement')
    result = []
    for identity, (biotype, gene, name) in annotations.items():
        sequence, order = selected[identity]
        result.append(dict(source=spec['provider']+' '+spec['release'], source_priority=0,
            source_reference_id=identity, canonical_source_id=identity, rna_name=name or gene or identity,
            gene_id=gene, rna_class=POLICY['ensembl_classes'][biotype], source_rna_type=biotype,
            source_taxid=str(spec['taxid']), family='', sequence=sequence, sequence_sha256=sequence_digest(sequence),
            sequence_length=len(sequence), record_order=order, locations=locations[identity]))
    return result


def rfam_records(library_path, origins_path, spec):
    """Join complete fixed-release families to exact taxonomy and original molecule."""
    taxids = {str(spec['taxid']), *(str(value) for value in spec.get('annotation_taxids', []))}
    connection = sqlite3.connect(Path(origins_path).resolve().as_uri()+'?mode=ro', uri=True)
    connection.row_factory = sqlite3.Row
    try:
        connection.execute('ATTACH DATABASE ? AS library', (Path(library_path).resolve().as_uri()+'?mode=ro',))
        connection.execute('PRAGMA query_only=ON')
        sql = '''SELECT l.*, f.name AS family_name, f.source_type, f.rna_type AS family_rna_type,
            r.source_accession AS origin_accession, r.source_reference_id AS origin_reference_id,
            r.sequence_sha256 AS origin_sha, r.sequence_length AS origin_length,
            r.alignment_eligible AS origin_eligible, r.rna_type AS origin_rna_type, r.location_kind, r.chrom, r.start_0,
            r.end_exclusive, r.strand, r.location_reason, r.assembly_reason,
            s.source_taxid, s.source_species FROM source s
            JOIN record r ON r.source_accession=s.source_accession
            JOIN library.sequence l ON l.record_order=r.record_order
            JOIN library.family f ON f.accession=l.family_accession
            WHERE s.source_taxid IN (TAXIDS) AND r.rna_type IN ('snoRNA','tRNA')
            ORDER BY l.record_order'''.replace('TAXIDS', ','.join('?' for _ in taxids))
        result, associations = [], {}
        for row in connection.execute(sql, sorted(taxids)):
            sequence = normalize_sequence(row['sequence'])
            checksum = sequence_digest(sequence)
            if (row['source_accession'] != row['origin_accession']
                    or row['source_reference_id'] != row['origin_reference_id']
                    or checksum != row['sequence_sha256'] or checksum != row['origin_sha']
                    or len(sequence) != row['sequence_length'] or len(sequence) != row['origin_length']
                    or row['alignment_eligible'] != 1 or row['origin_eligible'] != 1):
                raise ValueError('Rfam source/origin join identity mismatch')
            category = POLICY['rfam_classes'].get(row['family_rna_type'])
            if category is None or row['origin_rna_type'] != row['family_rna_type']:
                raise ValueError('Rfam family ontology differs from its selected origin')
            source_id = row['source_reference_id']
            identity = row['family_accession']+':'+source_id
            accession = row['source_accession']
            if accession not in associations:
                associations[accession] = [dict(r) for r in connection.execute(
                    'SELECT * FROM assembly WHERE source_accession=? ORDER BY assembly_accession,upid', (accession,))]
            assemblies = sorted({r['assembly_accession'] for r in associations[accession] if r['assembly_accession']})
            # Rfam source preparation and Web sidecars use distinct internal
            # names for the same unresolved original sequence coordinate type.
            kind = {'sequence_reference': 'reference_sequence'}.get(row['location_kind'], row['location_kind'])
            valid = row['start_0'] is not None and row['end_exclusive'] is not None and bool(row['chrom'])
            start, end = (row['start_0'], row['end_exclusive']) if valid else (0, len(sequence))
            loc = dict(reference_id=identity, reference_role='blast_fasta', reference_sha256=checksum,
                rna_name=row['family_name'], rna_type=category, sequence_length=len(sequence),
                chrom=row['chrom'] if valid else identity, start_0=start, end_exclusive=end,
                strand=row['strand'] if valid else '+', assembly='Rfam 15.1 original source accession',
                location_kind=kind, location_scope='Complete original Rfam source interval' if valid else 'Full RNA reference sequence',
                exon_blocks=json.dumps([[start, end]]) if kind == 'genomic' else '',
                source='Rfam 15.1 '+row['family_accession'], reason=row['location_reason'],
                source_reference_id=source_id, source_taxid=row['source_taxid'],
                source_assembly_accessions=json.dumps(assemblies), assembly_reason=row['assembly_reason'])
            # Assembly associations describe this accession; they do not license
            # replacing it with a chromosome name or a different assembly.
            geometry(loc, len(sequence), checksum)
            result.append(dict(source='Rfam 15.1', source_priority=1, source_reference_id=source_id,
                canonical_source_id=identity, rna_name=row['family_name'], gene_id='', rna_class=category,
                source_rna_type=row['source_type'], source_taxid=row['source_taxid'], family=row['family_accession'],
                sequence=sequence, sequence_sha256=checksum, sequence_length=len(sequence),
                record_order=row['record_order'], locations=[loc]))
        return result
    finally:
        connection.close()


def representatives(records):
    """Keep class units and all source occurrences, with one stable primary name."""
    groups = defaultdict(list)
    identities = {}
    for row in records:
        sequence = normalize_sequence(row['sequence'])
        checksum = sequence_digest(sequence)
        if checksum != row['sequence_sha256'] or len(sequence) != row['sequence_length']:
            raise ValueError('Target source sequence identity mismatch')
        key = (row['rna_class'], row['canonical_source_id'])
        if key in identities and identities[key] != checksum:
            raise ValueError('Source RNA identity has conflicting complete sequences')
        identities[key] = checksum
        groups[(row['rna_class'], checksum)].append(row)
    result = []
    for key, items in groups.items():
        ordered = sorted(items, key=lambda r: (r['source_priority'],
            not any(x['location_kind'] == 'genomic' for x in r['locations']),
            r['canonical_source_id'], r['record_order']))
        primary = ordered[0]
        result.append(dict(primary, members=ordered,
            alternate_reference_ids=sorted({r['canonical_source_id'] for r in ordered}-{primary['canonical_source_id']}),
            alternate_rna_names=sorted({r['rna_name'] for r in ordered}-{primary['rna_name']})))
    return sorted(result, key=lambda r: (r['rna_class'], r['source_priority'], r['canonical_source_id'], r['sequence_sha256']))


def write_library(folder, records, mirbase):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    selected = representatives(records)
    if not selected:
        raise ValueError('Selected AnalChem snoRNA/tRNA library is empty')
    metadata, coordinates, ledger = [], [], []
    for index, primary in enumerate(selected, 1):
        subject = f'r{index:09d}'
        identity = primary['canonical_source_id']
        metadata.append(dict(subject_id=subject, canonical_id=identity, rna_class=primary['rna_class'],
            source=primary['source'], family=primary['family'], length=primary['sequence_length'],
            rna_name=primary['rna_name'], gene_id=primary['gene_id'], sequence_sha256=primary['sequence_sha256'],
            alternate_reference_ids=json.dumps(primary['alternate_reference_ids']),
            alternate_rna_names=json.dumps(primary['alternate_rna_names']), source_record_count=len(primary['members'])))
        seen = set()
        for member in primary['members']:
            ledger.append({**member, 'representative_id': identity, 'subject_id': subject,
                'location_kinds': ';'.join(sorted({loc['location_kind'] for loc in member['locations']})),
                'location_reasons': ';'.join(sorted({loc['reason'] for loc in member['locations'] if loc['reason']}))})
            for loc in member['locations']:
                out = dict(loc, reference_id=identity, reference_role='blast_fasta', rna_name=primary['rna_name'],
                    rna_type=primary['rna_class'], sequence_length=primary['sequence_length'], reference_sha256=primary['sequence_sha256'])
                geometry(out, primary['sequence_length'], primary['sequence_sha256'])
                signature = json.dumps(out, sort_keys=True)
                if signature not in seen:
                    coordinates.append(out)
                    seen.add(signature)
    with (folder/'blast-target.fa').open('w', encoding='utf-8') as handle:
        for row, primary in zip(metadata, selected, strict=True):
            handle.write('>'+row['subject_id']+'\n'+primary['sequence']+'\n')
    mirna_keys = set()
    for role in ('mature', 'hairpin'):
        for header, sequence in fasta(Path(mirbase)/(role+'.fa')):
            mirna_keys.add((role, header.split()[0], sequence_digest(sequence)))
    for row in table(Path(mirbase)/'rna_coordinates.tsv'):
        key = (row['reference_role'], row['reference_id'], row['reference_sha256'])
        if key not in mirna_keys:
            raise ValueError('miRBase direct annotation is outside complete selected role/sequence library')
        geometry(row, int(row['sequence_length']), row['reference_sha256'])
        coordinates.append(row)
    if {(r['reference_role'], r['reference_id'], r['reference_sha256']) for r in coordinates if r['reference_role'] != 'blast_fasta'} != mirna_keys:
        raise ValueError('miRBase selected full library lacks role-specific direct annotation/reasons')
    write_table(folder/'blast-metadata.tsv', metadata, METADATA_FIELDS)
    write_table(folder/'rna-coordinates.tsv', coordinates, COORDINATE_FIELDS)
    write_table(folder/'source-records.tsv', ledger, SOURCE_FIELDS)
    write_table(folder/'reference-policy.tsv', [{'key': k, 'value': json.dumps(v, ensure_ascii=False)} for k, v in POLICY.items()], ['key', 'value'])
    locations = defaultdict(set)
    for row in coordinates:
        locations[(row['reference_role'], row['reference_id'])].add(row['location_kind'])
    return dict(source_records=len(records), target_sequences=len(selected),
        source_classes=dict(Counter(r['rna_class'] for r in records)),
        target_classes=dict(Counter(r['rna_class'] for r in selected)),
        source_class_nt=dict(Counter({kind: sum(r['sequence_length'] for r in records if r['rna_class'] == kind) for kind in POLICY['target_classes']})),
        target_class_nt={kind: sum(r['sequence_length'] for r in selected if r['rna_class'] == kind) for kind in POLICY['target_classes']},
        role_units=dict(Counter(role for role, _ in locations)),
        units_with_genomic=dict(Counter(role for (role, _), kinds in locations.items() if 'genomic' in kinds)),
        unresolved_reasons=dict(Counter(r['reason'] for r in coordinates if r['location_kind'] != 'genomic')))
