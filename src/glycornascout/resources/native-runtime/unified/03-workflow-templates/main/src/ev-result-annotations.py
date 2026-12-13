# Purpose: Bind EV result RNA lengths to the complete selected feature-map and RNA FASTA without changing native counting units
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Genomic source spans and full source RNA lengths have different semantics."""
from __future__ import annotations

from collections import Counter
import csv
import gzip
import hashlib
from pathlib import Path
import re

CATEGORIES = {'miRNA', 'rRNA', 'tRNA', 'snRNA', 'snoRNA'}


def text(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def native_identity(row):
    return ('miRNA:'+row['display_name'] if row['feature_class'] == 'miRNA' else
            'rnacentral:'+row['feature_class']+'|'+row['display_name'])


def source_lengths(sources):
    """Validate every supplied library member, including those absent from candidates."""
    features, groups, counts = {}, {}, Counter()
    with text(sources['feature_map']) as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        required = {'feature_id', 'display_name', 'feature_class', 'reference_id', 'rna_name',
                    'sequence_length', 'reference_sha256'}
        if (not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames)
                or not required <= set(reader.fieldnames)):
            raise ValueError('Unified EV feature map lacks its complete source RNA schema')
        for row in reader:
            if (None in row or None in row.values() or any(not row[key] for key in required)
                    or row['feature_id'] in features or row['feature_class'] not in CATEGORIES
                    or not re.fullmatch('[1-9][0-9]*', row['sequence_length'])
                    or not re.fullmatch('[a-f0-9]{64}', row['reference_sha256'])):
                raise ValueError('Unified EV feature map contains an invalid or duplicate source member')
            length, checksum = int(row['sequence_length']), row['reference_sha256']
            identity = native_identity(row)
            item = groups.setdefault(identity, dict(sequence_length=length, sequence_sha256=checksum))
            if (item['sequence_length'], item['sequence_sha256']) != (length, checksum):
                raise ValueError('Native EV RNA identity joins different source sequences: '+identity)
            features[row['feature_id']] = (length, checksum)
            counts[row['feature_class']] += 1
    if not features:
        raise ValueError('Unified EV feature map is empty')
    seen = set()
    def check(identity, length, checksum):
        if identity not in features or identity in seen or features[identity] != (length, checksum):
            raise ValueError('Complete EV source FASTA differs from feature-map identities, lengths or SHA: '+identity)
        seen.add(identity)
    with text(sources['rna_fasta']) as stream:
        identity, length, digest = None, 0, hashlib.sha256()
        for line in stream:
            if line.startswith('>'):
                if identity is not None:
                    check(identity, length, digest.hexdigest())
                fields = line[1:].split()
                if not fields:
                    raise ValueError('EV source FASTA contains an empty identity')
                identity, length, digest = fields[0], 0, hashlib.sha256()
            else:
                sequence = ''.join(line.split()).upper().replace('U', 'T')
                if not sequence:
                    continue
                if identity is None or re.search('[^ACGTRYSWKMBDHVN]', sequence):
                    raise ValueError('EV source FASTA contains unassigned or invalid RNA residues')
                length += len(sequence); digest.update(sequence.encode('ascii'))
        if identity is not None:
            check(identity, length, digest.hexdigest())
    if seen != set(features):
        raise ValueError('EV source FASTA omits complete feature-map members')
    return groups, dict(scope='complete_selected_reference_library', feature_ids=len(features),
                        native_rna_identities=len(groups), category_feature_ids=dict(counts))


def apply_source_lengths(data, library):
    """Keep gene merged-exonic lengths; replace only RNA length/basis from verified sources."""
    changed = Counter()
    for identity, item in data.items():
        if identity.startswith('gene:'):
            continue
        if identity not in library:
            raise ValueError('EV candidate identity is absent from the complete selected source library: '+identity)
        expected = library[identity]['sequence_length']
        changed['rna_identities'] += 1
        changed['changed_span_lengths'] += item['lengths'] != {expected}
        item['lengths'] = {expected}
        item['length_basis'] = 'Full source RNA sequence'
        item['sources'].add('feature_map / rna_fasta: full source RNA length')
    return dict(changed)


def verify_source_lengths(records, library):
    for identity, row in records.items():
        if identity.startswith('gene:'):
            if row.get('length_basis') != 'Merged exonic gene length':
                raise ValueError('EV gene result lost its native merged-exonic length basis')
            continue
        if (identity not in library or row.get('sequence_length') != library[identity]['sequence_length']
                or row.get('length_basis') != 'Full source RNA sequence'):
            raise ValueError('EV result length differs from its verified full source RNA: '+identity)
