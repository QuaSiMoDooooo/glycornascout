"""Audit complete EV feature libraries and the paper's native gene aggregation."""
from __future__ import annotations

from bisect import bisect_right
from collections import defaultdict
import csv
import re

from .reference_integrity import _coverage, _unique, fasta_index, interval, table, text_file

GENE_CLASSES = {'rRNA', 'snRNA', 'snoRNA'}


def gene_index(path, genome):
    """Use direct GTF gene spans with native class, strand and tie conventions."""
    genes, exons = {}, set()
    groups = defaultdict(list)
    with text_file(path) as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            row = line.rstrip('\r\n').split('\t')
            if len(row) != 9:
                raise ValueError('EV gene annotation requires a nine-column GTF')
            attrs = dict(re.findall(r'(\S+)\s+"([^"]*)"', row[8]))
            kind = attrs.get('gene_biotype') or attrs.get('gene_type')
            if kind not in GENE_CLASSES or row[2] not in {'gene', 'exon'}:
                continue
            identity = attrs.get('gene_id')
            if not identity:
                raise ValueError('EV gene annotation lacks gene_id')
            start, end = int(row[3])-1, int(row[4])
            interval(row[0], start, end, row[6])
            if genome and (row[0] not in genome or end > genome[row[0]][0]):
                raise ValueError('EV GTF gene interval leaves the selected genome: '+identity)
            if row[2] == 'exon':
                exons.add(identity)
                continue
            if identity in genes:
                raise ValueError('Duplicate EV GTF gene_id: '+identity)
            gene = dict(gene_id=identity, gene_name=attrs.get('gene_name') or identity,
                        feature_class=kind, chrom=row[0], start=start, end=end, strand=row[6])
            genes[identity] = gene
            groups[row[0]].append(gene)
    index = {}
    for chrom, rows in groups.items():
        rows.sort(key=lambda row: (row['start'], row['end'], row['gene_id']))
        ends, running = [], -1
        for row in rows:
            running = max(running, row['end'])
            ends.append(running)
        index[chrom] = (rows, [row['start'] for row in rows], ends)
    return genes, exons, index


def select_gene(index, feature):
    entry = index.get(feature['chrom'])
    if entry is None:
        return None
    rows, starts, ends = entry
    start, end = feature['start'], feature['end']
    position = bisect_right(starts, end)-1
    hits = []
    while position >= 0 and ends[position] > start:
        row = rows[position]
        overlap = min(end, row['end'])-max(start, row['start'])
        if overlap > 0 and row['strand'] == feature['strand'] and row['feature_class'] == feature['feature_class']:
            hits.append((overlap, row))
        position -= 1
    hits.sort(key=lambda hit: (-hit[0], hit[1]['start']))
    return hits[0] if hits else None


def audit_ev(sources, *, unified=False):
    """Cover every BED feature, including records absent from demonstration reads."""
    mapping = _unique(table(sources['feature_map']), 'feature_id')
    genome = fasta_index(sources['genome']) if unified else {}
    features = defaultdict(list)
    occurrences = set()
    with text_file(sources['features']) as stream:
        for row in csv.reader(stream, delimiter='\t'):
            if len(row) != 8:
                raise ValueError('EV reference requires native BED8 features')
            interval(row[0], row[1], row[2], row[6])
            identity = row[3]
            if identity not in mapping:
                raise ValueError('EV feature lacks its RNA mapping: '+identity)
            info = mapping[identity]
            if not info.get('display_name') or row[5] != info.get('feature_class'):
                raise ValueError('EV feature class or display name is inconsistent: '+identity)
            start, end = int(row[1]), int(row[2])
            if unified:
                if row[0] not in genome or end > genome[row[0]][0]:
                    raise ValueError('EV feature interval leaves the selected genome: '+identity)
                if (not all(info.get(key) for key in ('reference_id', 'rna_name', 'source_provider'))
                        or int(info.get('sequence_length', 0)) <= 0
                        or not re.fullmatch('[0-9a-f]{64}', info.get('reference_sha256', ''))
                        or row[4] != info['display_name']):
                    raise ValueError('EV feature lacks complete source identity: '+identity)
                occurrence = (identity, row[0], start, end, row[6])
                if occurrence in occurrences:
                    raise ValueError('Duplicate EV feature occurrence: '+identity)
                occurrences.add(occurrence)
            features[identity].append(dict(chrom=row[0], start=start, end=end, strand=row[6],
                                           feature_class=row[5]))
    _coverage(mapping, features, 'EV feature coordinates')
    if 'rna_fasta' in sources:
        sequences = fasta_index(sources['rna_fasta'])
        _coverage(mapping, sequences, 'EV complete RNA source FASTA')
        _coverage(sequences, mapping, 'EV complete RNA source metadata')
        for identity, (length, checksum, _) in sequences.items():
            row = mapping[identity]
            if length != int(row['sequence_length']) or checksum != row['reference_sha256']:
                raise ValueError('EV complete RNA source checksum/length differs from its metadata: '+identity)
    if 'feature_author_map' in sources:
        _coverage(_unique(table(sources['feature_author_map']), 'feature_id'), features,
                  'EV author feature coordinates')
    if ('feature_gene_map' in sources) != ('gene_annotation' in sources):
        raise ValueError('EV gene aggregation requires both its complete feature map and GTF')
    if 'feature_gene_map' in sources:
        declared = _unique(table(sources['feature_gene_map']), 'feature_id')
        genes, exons, index = gene_index(sources['gene_annotation'], genome)
        expected = set()
        assemblies = set()
        for identity, loci in features.items():
            if mapping[identity]['feature_class'] not in GENE_CLASSES:
                continue
            if len(loci) != 1:
                raise ValueError('EV aggregated feature must have one native locus: '+identity)
            selected = select_gene(index, loci[0])
            if selected is None:
                continue  # Preserve the native RNAcentral fallback for unmatched features.
            expected.add(identity)
            if identity not in declared:
                raise ValueError('EV gene aggregation is missing a mappable feature: '+identity)
            overlap, gene = selected
            actual = declared[identity]
            if (any(actual.get(key) != gene[key] for key in ('gene_id', 'gene_name', 'feature_class', 'chrom', 'strand'))
                    or any(int(actual.get(key, -1)) != gene[key] for key in ('start', 'end'))
                    or int(actual.get('overlap', 0)) != overlap):
                raise ValueError('EV gene assignment differs from the native GTF overlap policy: '+identity)
            if gene['gene_id'] not in exons:
                raise ValueError('EV mapped gene lacks exonic length annotation: '+gene['gene_id'])
            if not actual.get('assembly') or not actual.get('annotation_source'):
                raise ValueError('EV gene assignment lacks assembly or source: '+identity)
            assemblies.add(actual['assembly'])
        _coverage(declared, expected, 'EV native gene assignments')
        if len(assemblies) > 1:
            raise ValueError('EV gene assignments contain inconsistent assemblies')
    return set(features)
