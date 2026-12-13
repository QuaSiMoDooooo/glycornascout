# Purpose: Define versioned RNA identities and direct splice-aware genomic annotations for complete reference libraries
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Coordinates come from direct annotations; no sequence-to-genome alignment."""
from __future__ import annotations
from dataclasses import dataclass
import hashlib
import re


DNA = str.maketrans('ACGTNRYKMSWBDHV', 'TGCANYRMKSWVHDB')


def normalize_sequence(sequence):
    result=''.join(sequence.split()).upper().replace('U','T')
    if not result or re.search('[^ACGTNRYKMSWBDHV]',result):
        raise ValueError('Empty or invalid reference RNA sequence')
    return result


def sequence_digest(sequence):
    return hashlib.sha256(normalize_sequence(sequence).encode('ascii')).hexdigest()


@dataclass(frozen=True)
class Locus:
    chrom: str
    strand: str
    blocks: tuple[tuple[int,int],...]
    assembly: str
    source: str

    def __post_init__(self):
        if not self.chrom or self.strand not in {'+','-'} or not self.blocks or not self.assembly or not self.source:
            raise ValueError('Direct locus requires chromosome, strand, assembly, source and blocks')
        previous=-1
        for start,end in self.blocks:
            if start<0 or end<=start or start<previous:
                raise ValueError('Invalid or overlapping genomic exon blocks')
            previous=end

    @property
    def sequence_length(self):
        return sum(end-start for start,end in self.blocks)

    def project(self,start,end):
        """Project a 0-based half-open RNA fragment through transcript-order exons."""
        if start<0 or end<=start or end>self.sequence_length:
            raise ValueError('RNA interval extends outside the directly annotated sequence')
        result=[];offset=0
        ordered=self.blocks if self.strand=='+' else self.blocks[::-1]
        for left,right in ordered:
            width=right-left
            first=max(start,offset);last=min(end,offset+width)
            if first<last:
                a,b=first-offset,last-offset
                result.append((left+a,left+b) if self.strand=='+' else (right-b,right-a))
            offset+=width
        return tuple(sorted(result))

    def sequence(self,genome):
        sequences=[]
        for start,end in self.blocks:
            part=genome.fetch(self.chrom,start,end).upper()
            if len(part)!=end-start:
                raise ValueError('Source annotation exceeds chromosome length')
            sequences.append(part)
        result=''.join(sequences)
        return result if self.strand=='+' else result.translate(DNA)[::-1]


def compound_locations(value,assembly,source):
    """Parse native chrom:start..end,start..end:strand groups without losing blocks."""
    if value in {'','not available','NA'}:return []
    expression=r'([^:,\s]+):((?:\d+\.\.\d+)(?:,\d+\.\.\d+)*):([+-])'
    result=[];consumed=[]
    for match in re.finditer(expression,value):
        chrom,intervals,strand=match.groups()
        blocks=tuple(sorted((int(a)-1,int(b)) for a,b in (x.split('..') for x in intervals.split(','))))
        result.append(Locus(chrom,strand,blocks,assembly,source));consumed.append(match.span())
    remaining=value
    for first,last in reversed(consumed):remaining=remaining[:first]+remaining[last:]
    if remaining.strip(' ,;') or not result:
        raise ValueError('Unrecognized direct source location: '+value)
    return result


def bed12_locus(fields,assembly,source):
    if len(fields)<12:raise ValueError('Direct RNAcentral annotation requires BED12')
    chrom,start,end,_,_,strand=fields[:6];start,end=int(start),int(end)
    sizes=[int(x) for x in fields[10].rstrip(',').split(',')]
    offsets=[int(x) for x in fields[11].rstrip(',').split(',')]
    if len(sizes)!=int(fields[9]) or len(sizes)!=len(offsets):
        raise ValueError('BED12 exon count mismatch')
    if any(a<0 or n<=0 or a+n>end-start for a,n in zip(offsets,sizes)):
        raise ValueError('BED12 exon outside source span')
    locus=Locus(chrom,strand,tuple((start+a,start+a+n) for a,n in zip(offsets,sizes)),assembly,source)
    if locus.blocks[0][0]!=start or locus.blocks[-1][1]!=end:
        raise ValueError('BED12 source bounds differ from exon bounds')
    return locus


def canonical_representatives(records):
    """One deterministic primary ID/name per exact sequence; retain source aliases.

    Input rank must be defined by immutable reference source priority and order,
    never by which sample happened to align first. No counts are summed here.
    """
    groups={}
    for record in records:
        sequence=normalize_sequence(record['sequence'])
        key=hashlib.sha256(sequence.encode('ascii')).hexdigest()
        if not record.get('reference_id') or not record.get('rna_name'):
            raise ValueError('Reference record requires one primary ID/name')
        if not isinstance(record.get('rank'),int):
            raise ValueError('Stable reference rank is required')
        groups.setdefault(key,[]).append(record)
    result=[]
    for digest,items in sorted(groups.items()):
        ordered=sorted(items,key=lambda r:(r['rank'],r['reference_id']))
        primary=ordered[0]
        if len({(r['rank'],r['reference_id']) for r in ordered})!=len(ordered):
            raise ValueError('Duplicate source identity/rank for the same sequence')
        result.append(dict(sequence_sha256=digest,reference_id=primary['reference_id'],rna_name=primary['rna_name'],
                           alternate_reference_ids=sorted({r['reference_id'] for r in ordered}-{primary['reference_id']}),
                           alternate_rna_names=sorted({r['rna_name'] for r in ordered}-{primary['rna_name']}),
                           source_records=ordered))
    return result


def direct_reason(locus,reference_length,reference_assembly,genome_lengths):
    """Distinguish missing annotations from incompatible available coordinates."""
    if locus.assembly!=reference_assembly:return 'source_assembly_differs_from_selected_genome'
    if locus.chrom not in genome_lengths:return 'source_contig_absent_from_selected_genome'
    if locus.blocks[-1][1]>genome_lengths[locus.chrom]:return 'source_coordinates_exceed_selected_genome'
    if locus.sequence_length!=reference_length:return 'spliced_length_differs_from_reference'
    return ''
