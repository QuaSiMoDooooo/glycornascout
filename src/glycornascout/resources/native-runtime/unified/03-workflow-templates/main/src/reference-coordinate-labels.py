# Purpose: Preserve exact RNA names and gene IDs from complete selected coordinate sidecars
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Join official source labels without changing native identities or geometry."""
from __future__ import annotations

import csv
import gzip
import re

WORKFLOWS = frozenset({'ont', 'amour', 'scoops', 'rpal', 'vegf'})
REQUIRED = {'reference_id', 'reference_role', 'reference_sha256', 'sequence_length', 'rna_name'}
GENE_FIELDS = ('gene_id', 'source_gene_id')
MISSING_LABELS = {'', '-', 'NA', 'nan', 'None'}


def source_labels(path):
    """Read every source record, including identities unused by current results."""
    csv.field_size_limit(max(csv.field_size_limit(), 64*1024*1024))
    records = {}
    rows = 0
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        gene_fields = tuple(field for field in GENE_FIELDS if field in (reader.fieldnames or ()))
        if (not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames))
                or not REQUIRED <= set(reader.fieldnames) or not gene_fields):
            raise ValueError('Coordinate source labels require the complete typed sidecar schema')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError('Coordinate source labels contain a malformed row')
            key = (row['reference_role'], row['reference_id'])
            if (not all(key) or not re.fullmatch('[a-f0-9]{64}', row['reference_sha256'])
                    or not row['sequence_length'].isdigit() or int(row['sequence_length']) <= 0):
                raise ValueError('Coordinate source labels lack an exact identity, sequence SHA or positive RNA length')
            item = records.setdefault(key, dict(reference_id=key[1], reference_role=key[0],
                reference_sha256=row['reference_sha256'], sequence_length=int(row['sequence_length']),
                names=[], gene_ids=[]))
            if (item['reference_sha256'] != row['reference_sha256']
                    or item['sequence_length'] != int(row['sequence_length'])):
                raise ValueError('Coordinate source assigns conflicting sequence identity/length: '+key[1])
            # Ensembl and RNAcentral-derived sidecars declare the same-record
            # relationship under different fields; an absent relation stays absent.
            genes = {row[field].strip() for field in gene_fields} - MISSING_LABELS
            if len(genes) > 1:
                raise ValueError('Coordinate source assigns conflicting gene fields: '+key[1])
            for field, value in [('names', row['rna_name'].strip()), ('gene_ids', next(iter(genes), ''))]:
                if value not in MISSING_LABELS and value not in item[field]:
                    item[field].append(value)
            rows += 1
    if not records:
        raise ValueError('Coordinate source labels contain no RNA records')
    return records, dict(scope='complete_selected_reference_library', source_rows=rows,
        reference_role_identities=len(records), official_rna_names=sum(bool(r['names']) for r in records.values()),
        stable_reference_id_labels=sum(not r['names'] for r in records.values()),
        with_gene_ids=sum(bool(r['gene_ids']) for r in records.values()), gene_id_fields=list(gene_fields))


def apply_labels(data, library, *, separate_precursors=True):
    """Fill missing source labels; preserve existing primary names and all coordinates."""
    links = {}
    for ident, item in data.items():
        for reference in {ident, *item['reference_ids']}:
            links.setdefault(reference, set()).add(ident)
    named, fallback, genes, matched = set(), set(), set(), set()
    for (role, reference), row in library.items():
        if separate_precursors and role == 'hairpin':
            continue
        for ident in links.get(reference, ()):
            item = data[ident]
            if item['reference_hashes'].get(reference) != row['reference_sha256']:
                raise ValueError('Coordinate source label sequence differs from the selected RNA: '+reference)
            matched.add(ident)
            if not item['names']:
                label = row['names'][0] if row['names'] else reference
                item['names'].add(label)
                item['name_order'].append(label)
                item['preferred_name'] = label
                item['sources'].add('rna_coordinates: official source RNA name' if row['names'] else
                                    'rna_coordinates: stable reference_id label; source RNA name absent')
                named.add(ident)
                if not row['names']:
                    fallback.add(ident)
            if not item['gene_ids'] and row['gene_ids']:
                item['gene_ids'].update(row['gene_ids'])
                item['sources'].add('rna_coordinates: official source gene_id')
                genes.add(ident)
            record = dict(reference_id=reference, rna_name=row['names'][0] if row['names'] else reference,
                          gene_id=row['gene_ids'][0] if row['gene_ids'] else '',
                          accession='', genomic_intervals=[], source='rna_coordinates')
            if record not in item['source_records']:
                item['source_records'].append(record)
    return dict(matched_rna_identities=len(matched), restored_rna_names=len(named),
                stable_reference_id_labels=len(fallback), restored_gene_ids=len(genes))
