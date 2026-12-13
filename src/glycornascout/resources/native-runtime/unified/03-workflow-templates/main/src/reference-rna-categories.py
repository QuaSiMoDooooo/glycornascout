# Purpose: Preserve selected-reference RNA categories while retaining native candidate identities and statistics
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Whole-library category resolver for staged unified result publication."""
from __future__ import annotations

import csv
import gzip
import hashlib
from pathlib import Path
import re

SOURCE_ROLES = {
    'surface': ('gtf',), 'merr': ('gtf',), 'ont': ('tx2gene',),
    'amour': ('rna_coordinates',), 'scoops': ('rna_coordinates',),
    'rpal': ('transcript_family',), 'vegf': ('transcripts_metadata',),
    'ev': ('feature_map',),
}
NATIVE_CATEGORIES = {'cell21', 'cell24', 'spcgrna', 'tnorna'}
EV_CLASSES = {'miRNA', 'rRNA', 'tRNA', 'snRNA', 'snoRNA'}
GENERIC = {'Gene', 'Transcript', 'gene', 'rnacentral', 'Unclassified RNA'}
RESULT_METRICS = {
    'rpal': ('umi_em_expected_molecules', 'Expected UMI molecules by RNA category'),
    'vegf': ('deduplicated_umi_molecules', 'Deduplicated UMI molecules by RNA category'),
}


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def table(path, columns, *, delimiter='\t'):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        if (not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames))
                or not set(columns) <= set(reader.fieldnames)):
            raise ValueError('RNA category source has an invalid header: '+str(path))
        for row in reader:
            if None in row or None in row.values():
                raise ValueError('RNA category source has a malformed row: '+str(path))
            yield row


def add(mapping, identity, category):
    if (not isinstance(identity, str) or not identity.strip()
            or not isinstance(category, str) or not category.strip() or category in GENERIC):
        raise ValueError('RNA category source lacks an explicit identity or biotype')
    if identity in mapping and mapping[identity] != category:
        raise ValueError('Selected RNA identity has conflicting source categories: '+identity)
    mapping[identity] = category


def gene_categories(path):
    mapping, seen = {}, set()
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError('RNA category source requires a nine-column GTF')
            if fields[2] not in {'gene', 'transcript', 'exon'}:
                continue
            attributes = dict(re.findall(r'(\S+)\s+"([^"]*)"', fields[8]))
            identity = attributes.get('gene_id')
            if not identity:
                raise ValueError('Selected GTF annotation lacks its gene identity')
            seen.add(identity)
            category = attributes.get('gene_type') or attributes.get('gene_biotype')
            if category:
                add(mapping, identity, category)
    if seen - set(mapping):
        raise ValueError('Selected GTF contains genes without an explicit source biotype')
    return mapping


def grouped_ev_categories(sources):
    genes = {}
    gene_rows = (table(sources['feature_gene_map'], ('feature_id', 'gene_id', 'feature_class'))
                 if 'feature_gene_map' in sources else ())
    for row in gene_rows:
        if not row['feature_id'] or not row['gene_id'] or row['feature_id'] in genes:
            raise ValueError('EV gene mapping has a missing or repeated feature identity')
        genes[row['feature_id']] = row
    mapping, seen = {}, set()
    for row in table(sources['feature_map'], ('feature_id', 'display_name', 'feature_class')):
        feature, category = row['feature_id'], row['feature_class']
        if not feature or feature in seen or category not in EV_CLASSES or not row['display_name']:
            raise ValueError('EV source has an invalid or repeated feature/category')
        seen.add(feature)
        if feature in genes:
            gene = genes[feature]
            if gene['feature_class'] != category:
                raise ValueError('EV gene mapping changes the source RNA category')
            identity = 'gene:'+gene['gene_id']
        else:
            identity = ('miRNA:'+row['display_name'] if category == 'miRNA' else
                        'rnacentral:'+category+'|'+row['display_name'])
        add(mapping, identity, category)
    if set(genes) - seen:
        raise ValueError('EV gene mapping refers to features outside the selected library')
    return mapping


def load_categories(pipeline_id, sources, expected_sha256):
    """Read the complete supplied library; no historical or network fallback."""
    if pipeline_id in NATIVE_CATEGORIES:
        return dict(pipeline_id=pipeline_id, mapping={}, input_sha256={},
                    policy='Retain explicit native assay RNA categories')
    if pipeline_id not in SOURCE_ROLES:
        raise ValueError('Unknown workflow for source RNA categories')
    roles = SOURCE_ROLES[pipeline_id]
    if pipeline_id == 'ont' and ('rna_coordinates' in sources or 'rna_coordinates' in expected_sha256):
        roles = ('rna_coordinates',)
    if pipeline_id == 'ev' and ('feature_gene_map' in sources or 'feature_gene_map' in expected_sha256):
        roles += ('feature_gene_map',)
    selected = {}
    for role in roles:
        if role not in sources or role not in expected_sha256:
            raise ValueError('Missing sealed RNA category source role: '+role)
        path = Path(sources[role])
        expected = expected_sha256[role]
        if not re.fullmatch('[a-f0-9]{64}', expected or '') or sha(path) != expected:
            raise ValueError('RNA category source differs from its selected manifest: '+role)
        selected[role] = path
    if pipeline_id in {'surface', 'merr'}:
        mapping = gene_categories(selected['gtf'])
    elif pipeline_id == 'ev':
        mapping = grouped_ev_categories(selected)
    else:
        role = roles[0]
        identity, category = {
            'ont': ('transcript_id', 'transcript_type'),
            'amour': ('reference_id', 'rna_type'), 'scoops': ('reference_id', 'rna_type'),
            'rpal': ('transcript_id', 'biotype'), 'vegf': ('transcript_id', 'type'),
        }[pipeline_id]
        if pipeline_id == 'ont' and role == 'rna_coordinates':
            identity, category = 'reference_id', 'rna_type'
        mapping = {}
        for row in table(selected[role], (identity, category),
                         delimiter=',' if pipeline_id == 'rpal' else '\t'):
            # Retain the same record's explicitly supplied gene type when its
            # transcript type is absent; never infer a category from an ID.
            value = row[category] or (row.get('gene_type') if pipeline_id == 'ont' else '')
            add(mapping, row[identity], value)
    if not mapping:
        raise ValueError('Selected reference has no RNA category annotations')
    if any(sha(path) != expected_sha256[role] for role, path in selected.items()):
        raise ValueError('RNA category source changed while reading the complete library')
    return dict(pipeline_id=pipeline_id, mapping=mapping,
                input_sha256={str(path): expected_sha256[role] for role, path in selected.items()},
                policy='Complete selected-reference biotypes; native RNA identity and statistics retained')


def category_for(identity, library):
    mapping = library['mapping']
    bare = identity.split('|', 1)[0]
    if identity in mapping and bare in mapping and mapping[identity] != mapping[bare]:
        raise ValueError('Exact RNA identity and source accession have conflicting categories: '+identity)
    key = identity if identity in mapping else bare
    if key not in mapping:
        raise ValueError('Candidate lacks a selected-reference RNA category: '+identity)
    return mapping[key]


def classify(row, library):
    """Change only the display category, preserving the native identity/sequence/unit."""
    identity = row.get('rna_id')
    if not identity:
        raise ValueError('Candidate lacks its native RNA identity')
    result = dict(row)
    if library['pipeline_id'] in NATIVE_CATEGORIES:
        add({}, identity, row.get('rna_type'))
    else:
        result['rna_type'] = category_for(identity, library)
    return result
