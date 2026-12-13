# Purpose: Join complete same-release Ensembl GTF and GFF3 transcript annotations by exact source identity
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Preserve every directly annotated exon, including records omitted from GTF."""
from __future__ import annotations

import gzip
import re
from urllib.parse import unquote


def versioned(identity, version):
    if version and not identity.endswith('.' + version):
        return identity + '.' + version
    return identity


def text_lines(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if not line.startswith('#') and line.strip():
                yield line.rstrip('\r\n').split('\t')


def read_gtf(path):
    result = {}
    for values in text_lines(path):
        if len(values) != 9:
            raise ValueError('GTF row must contain nine columns')
        if values[2] not in {'transcript', 'exon'}:
            continue
        attrs = dict(re.findall(r'(\S+) "([^"]*)"', values[8]))
        if not attrs.get('transcript_id'):
            raise ValueError('GTF exon/transcript lacks transcript_id')
        identity = versioned(attrs['transcript_id'], attrs.get('transcript_version'))
        gene = versioned(attrs.get('gene_id', ''), attrs.get('gene_version'))
        info = dict(reference_id=identity, gene_id=gene,
                    rna_name=attrs.get('transcript_name') or attrs.get('gene_name') or identity,
                    gene_name=attrs.get('gene_name') or gene,
                    rna_type=attrs.get('transcript_biotype') or attrs.get('gene_biotype') or attrs.get('gene_type') or 'unknown',
                    gene_type=attrs.get('gene_biotype') or attrs.get('gene_type') or 'unknown',
                    chrom=values[0], strand=values[6])
        row = result.setdefault(identity, dict(info, blocks=[], annotation_origin='gtf', source_annotations='gtf'))
        if any(row[k] != value for k, value in info.items()):
            raise ValueError('Inconsistent transcript identity across GTF: ' + identity)
        if values[2] == 'exon':
            row['blocks'].append((int(values[3]) - 1, int(values[4])))
    for row in result.values():
        row['blocks'] = tuple(sorted(set(row['blocks'])))
    return result


def gff_attributes(value):
    result = {}
    for entry in value.split(';'):
        if not entry:
            continue
        key, separator, text = entry.partition('=')
        if not separator or key in result:
            raise ValueError('Malformed or duplicate GFF3 attribute: ' + key)
        result[key] = unquote(text)
    return result


def read_gff(path):
    genes, transcripts, exons = {}, {}, {}
    for values in text_lines(path):
        if len(values) != 9:
            raise ValueError('GFF3 row must contain nine columns')
        attrs = gff_attributes(values[8])
        identity = attrs.get('ID', '')
        if identity.startswith('gene:'):
            if identity in genes:
                raise ValueError('Duplicate GFF3 gene ID: ' + identity)
            genes[identity] = attrs
        elif identity.startswith('transcript:'):
            if identity in transcripts:
                raise ValueError('Duplicate GFF3 transcript ID: ' + identity)
            transcripts[identity] = dict(attributes=attrs, chrom=values[0], strand=values[6])
        if values[2] == 'exon':
            for parent in attrs.get('Parent', '').split(','):
                if parent.startswith('transcript:'):
                    exons.setdefault(parent, []).append((values[0], values[6], int(values[3]) - 1, int(values[4])))
    result = {}
    for raw_id, record in transcripts.items():
        attrs = record['attributes']
        identity = versioned(attrs.get('transcript_id') or raw_id.removeprefix('transcript:'), attrs.get('version'))
        parents = attrs.get('Parent', '').split(',')
        if len(parents) != 1 or parents[0] not in genes:
            raise ValueError('GFF3 transcript requires one exact gene parent: ' + identity)
        gene = genes[parents[0]]
        gene_id = versioned(gene.get('gene_id') or parents[0].removeprefix('gene:'), gene.get('version'))
        blocks = exons.get(raw_id, [])
        issue = ''
        if any(chrom != record['chrom'] or strand != record['strand'] for chrom, strand, _, _ in blocks):
            issue = 'source_exons_span_multiple_contigs_or_strands'
        if identity in result:
            raise ValueError('Duplicate versioned GFF3 transcript ID: ' + identity)
        result[identity] = dict(reference_id=identity, gene_id=gene_id,
                               rna_name=attrs.get('Name') or gene.get('Name') or identity,
                               gene_name=gene.get('Name') or gene_id,
                               rna_type=attrs.get('biotype') or gene.get('biotype') or 'unknown',
                               gene_type=gene.get('biotype') or 'unknown', chrom=record['chrom'], strand=record['strand'],
                               blocks=tuple(sorted(set((a, b) for _, _, a, b in blocks))) if not issue else (),
                               annotation_issue=issue, annotation_origin='gff3', source_annotations='gff3')
    orphaned = set(exons) - set(transcripts)
    if orphaned:
        raise ValueError('GFF3 exons lack transcript definitions: ' + ','.join(sorted(orphaned)[:5]))
    return result


def merge_annotations(gtf, gff):
    result = {key: dict(row) for key, row in gtf.items()}
    for identity, incoming in gff.items():
        if identity not in result:
            result[identity] = dict(incoming)
            continue
        row = result[identity]
        if row['blocks'] and incoming['blocks']:
            if any(row[key] != incoming[key] for key in ('chrom', 'strand', 'blocks')):
                raise ValueError('Same-release GTF/GFF3 disagree on exact transcript exons: ' + identity)
        elif not row['blocks'] and incoming['blocks']:
            row.update(incoming)
        row['source_annotations'] = 'gtf,gff3'
    return result


def fasta_metadata(header):
    tokens = dict(value.split(':', 1) for value in header.split()[1:] if ':' in value)
    identity = header.split()[0]
    return dict(reference_id=identity, gene_id=tokens.get('gene', identity),
                rna_name=tokens.get('gene_symbol') or identity,
                gene_name=tokens.get('gene_symbol') or tokens.get('gene', identity),
                rna_type=tokens.get('transcript_biotype') or tokens.get('gene_biotype') or 'unknown',
                gene_type=tokens.get('gene_biotype') or 'unknown', annotation_origin='fasta_header', source_annotations='')


def supplementary_gtf(records):
    """Serialize exact GFF-only exons so STAR and transcript indexes see the same model."""
    def quote(value):
        return str(value).replace('\\', '\\\\').replace('"', '\\"')

    for identity, row in sorted(records.items()):
        if not row['blocks']:
            continue
        attrs = {'gene_id': row['gene_id'], 'transcript_id': identity, 'gene_name': row['gene_name'],
                 'transcript_name': row['rna_name'], 'gene_biotype': row['gene_type'], 'transcript_biotype': row['rna_type']}
        encoded = ' '.join(key + ' "' + quote(value) + '";' for key, value in attrs.items())
        yield '\t'.join([row['chrom'], 'Ensembl_GFF3', 'transcript', str(row['blocks'][0][0] + 1),
                         str(row['blocks'][-1][1]), '.', row['strand'], '.', encoded]) + '\n'
        for first, last in row['blocks']:
            yield '\t'.join([row['chrom'], 'Ensembl_GFF3', 'exon', str(first + 1), str(last), '.', row['strand'], '.', encoded]) + '\n'
