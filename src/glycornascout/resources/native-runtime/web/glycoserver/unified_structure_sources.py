# Purpose: Enumerate complete selected unified RNA libraries for structure preparation
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-09
"""Keep full-library structure sources independent of demo hits and candidates."""
from __future__ import annotations

import re

from .reference_sequences import checked, context, normal, table, text


CELL24_TARGET_REASON = (
    'Cell24 alignment targets can contain genomic spans, introns and flanks; '
    'structure modeling uses the exact candidate sequence after analysis.'
)


def fasta_records(path):
    """Stream every exact FASTA record and reject duplicate or invalid identities."""
    identity, chunks, seen = None, [], set()
    with text(path) as stream:
        for line in stream:
            if line.startswith('>'):
                if identity is not None:
                    yield identity, normal(''.join(chunks))
                names = line[1:].split()
                if not names or names[0] in seen:
                    raise ValueError('Full RNA source has a missing or duplicate FASTA identity')
                identity, chunks = names[0], []
                seen.add(identity)
            elif line.strip():
                if identity is None:
                    raise ValueError('Full RNA FASTA contains sequence before an identity')
                chunks.append(line.strip())
    if identity is not None:
        yield identity, normal(''.join(chunks))


def record(identity, rna_type, item, role, *, model_status='eligible', reason=''):
    return dict(rna_id=identity, rna_type=rna_type, reference_role=role,
                model_status=model_status, model_reason=reason, **item)


def gene_types(reference, role):
    result, identities = {}, set()
    with text(reference.source(role)) as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError('Full gene source requires a nine-column GTF')
            if fields[2] not in {'gene', 'exon'}:
                continue
            attrs = dict(re.findall(r'(\S+)\s+"([^"]*)"', fields[8]))
            identity = attrs.get('gene_id')
            if not identity:
                raise ValueError('Full gene source omits a gene identity')
            identities.add(identity)
            kind = attrs.get('gene_biotype') or attrs.get('gene_type') or attrs.get('biotype')
            if kind:
                if identity in result and result[identity] != kind:
                    raise ValueError('Full gene source has conflicting RNA categories: '+identity)
                result[identity] = kind
    if identities-set(result):
        raise ValueError('Full gene source omits an RNA category: '+sorted(identities-set(result))[0])
    return result


def _gene_records(reference, role, identities=None):
    types = gene_types(reference, role)
    identities = sorted(types if identities is None else identities)
    missing = set(identities)-set(types)
    if missing:
        raise ValueError('Full gene source lacks a declared RNA category: '+sorted(missing)[0])
    candidates = [dict(rna_id=('gene:'+name if reference.manifest['pipeline_id']=='ev' else name))
                  for name in identities]
    for candidate, item in zip(candidates, reference.lookup(candidates), strict=True):
        name = candidate['rna_id'].removeprefix('gene:') if reference.manifest['pipeline_id']=='ev' else candidate['rna_id']
        yield record(candidate['rna_id'], types[name], item, role)


def full_reference_records(reference):
    """Yield all source RNA units, including unused and unlocated library members."""
    pid = reference.manifest['pipeline_id']
    if pid == 'cell21':
        catalog = {}
        for row in table(reference.source('reference_catalog')):
            key = 'RNA_'+row['sequence_sha256']
            primary = (row['primary_rna_id'], row['canonical_rna_type'])
            if key in catalog and catalog[key][:2] != primary:
                raise ValueError('Full Cell21 catalog has conflicting canonical identity or category')
            catalog[key] = (*primary, row)
        seen = set()
        for identity, sequence in fasta_records(reference.source('rna_fasta')):
            if identity not in catalog:
                raise ValueError('Full Cell21 RNA sequence lacks its source catalog entry')
            primary, kind, row = catalog[identity]
            item = checked(context(sequence, primary, 'full source RNA sequence',
                                   roles=('rna_fasta', 'reference_catalog')),
                           row['sequence_length'], row['sequence_sha256'])
            seen.add(identity)
            yield record(primary, kind, item, 'rna_fasta')
        if seen != set(catalog):
            raise ValueError('Full Cell21 catalog contains RNA without its complete sequence')
        return
    if pid == 'cell24':
        metadata = {}
        for row in table(reference.source('ncrna_metadata')):
            if row['reference_id'] in metadata:
                raise ValueError('Full Cell24 target metadata repeats a reference identity')
            metadata[row['reference_id']] = row
        seen = set()
        for identity, sequence in fasta_records(reference.source('ncrna_fasta')):
            if identity not in metadata:
                raise ValueError('Full Cell24 alignment target lacks metadata')
            row = metadata[identity]
            item = checked(context(sequence, identity, 'alignment target, not an RNA structure input',
                                   roles=('ncrna_fasta', 'ncrna_metadata')),
                           row['length'], row['sequence_sha256'])
            seen.add(identity)
            yield record(identity, row['type'], item, 'ncrna_fasta',
                         model_status='not_applicable', reason=CELL24_TARGET_REASON)
        if seen != set(metadata):
            raise ValueError('Full Cell24 metadata contains an absent alignment target')
        return
    if pid in {'surface', 'merr'}:
        yield from _gene_records(reference, 'gtf')
        return
    if pid in {'spcgrna', 'tnorna'}:
        candidates = {}
        for row in table(reference.source('blast_metadata')):
            identity = row['rna_class']+'|'+row['canonical_id']
            candidates[identity] = dict(rna_id=identity, rna_type=row['rna_class'])
        rows = list(candidates.values())
        for candidate, item in zip(rows, reference.lookup(rows), strict=True):
            yield record(candidate['rna_id'], candidate['rna_type'], item, 'blast_fasta')
        for role in ('mature', 'hairpin'):
            for identity, sequence in fasta_records(reference.source(role)):
                item = context(sequence, identity, 'full '+role+' miRNA sequence', roles=(role,))
                yield record(role+':'+identity, 'miRNA' if role=='mature' else 'pre_miRNA', item, role)
        return
    if pid == 'ev':
        gene_roles = {'feature_gene_map', 'gene_annotation'}
        selected_gene_roles = gene_roles.intersection(reference.files)
        if selected_gene_roles and selected_gene_roles != gene_roles:
            raise ValueError('Full EV gene sources require both aggregation and annotation roles')
        candidates, checksums = {}, {}
        for row in table(reference.source('feature_map')):
            identity = ('miRNA:'+row['display_name'] if row['feature_class']=='miRNA' else
                        'rnacentral:'+row['feature_class']+'|'+row['display_name'])
            if identity in checksums and checksums[identity] != row['reference_sha256']:
                raise ValueError('Full EV native identity has conflicting complete source sequences')
            checksums[identity] = row['reference_sha256']
            candidates[identity] = dict(rna_id=identity, rna_type=row['feature_class'])
        rows = list(candidates.values())
        for candidate, item in zip(rows, reference.lookup(rows), strict=True):
            yield record(candidate['rna_id'], candidate['rna_type'], item, 'rna_fasta')
        if selected_gene_roles:
            genes = {row['gene_id'] for row in table(reference.source('feature_gene_map'))}
            yield from _gene_records(reference, 'gene_annotation', genes)
        return
    if pid not in {'ont', 'amour', 'scoops', 'rpal', 'vegf'}:
        raise ValueError('Unknown full-library RNA structure workflow: '+pid)
    role = 'rna_metadata' if pid=='rpal' else 'transcripts_metadata' if pid=='vegf' else 'rna_coordinates'
    metadata = {}
    key = 'transcript_id' if role in {'rna_metadata', 'transcripts_metadata'} else 'reference_id'
    for row in table(reference.source(role)):
        identity = row[key]
        kind = row.get('rna_type') or row.get('type')
        if not kind:
            raise ValueError('Full transcript metadata omits its RNA category')
        checksum = row.get('sequence_sha256') or row.get('reference_sha256')
        length = row.get('length') or row.get('sequence_length')
        value = (kind, checksum, length)
        if identity in metadata and metadata[identity] != value:
            raise ValueError('Full transcript metadata has conflicting RNA identity: '+identity)
        metadata[identity] = value
    seen = set()
    for identity, sequence in fasta_records(reference.source('transcripts')):
        if identity not in metadata:
            raise ValueError('Full transcript RNA lacks source metadata: '+identity)
        kind, checksum, length = metadata[identity]
        item = checked(context(sequence, identity, 'full RNA sequence', roles=('transcripts', role)),
                       length, checksum)
        seen.add(identity)
        yield record(identity, kind, item, 'transcripts')
    if seen != set(metadata):
        raise ValueError('Full transcript metadata contains RNA absent from its sequence library')
