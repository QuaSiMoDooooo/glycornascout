#!/usr/bin/env python3
# Purpose: Prepare shared Ensembl transcript libraries with exact exon coordinates and sequence-integrity auditing
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Extract only through direct GTF annotation; do not align RNA sequences to genomes."""
from __future__ import annotations
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import tempfile
import pysam

MAIN=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(MAIN/'src'))
from reference_model import Locus, direct_reason, normalize_sequence, sequence_digest
from ensembl_annotation import read_gtf as transcripts, read_gff, merge_annotations, fasta_metadata, supplementary_gtf

PREPARATION_REVISION = 'complete-v2'
ANNOTATION_FASTA_TYPES = {'snoRNA','tRNA','Mt_tRNA'}


def digest(path):
    value=hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            value.update(chunk)
    return value.hexdigest()


def fasta(path,strict=True):
    opener=gzip.open if str(path).endswith('.gz') else open
    header=None;parts=[]
    with opener(path,'rt') as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:yield header,normalize_sequence(''.join(parts)) if strict else ''.join(parts).upper().replace('U','T')
                header=line[1:].strip();parts=[]
            else:parts.append(line.strip())
    if header is not None:yield header,normalize_sequence(''.join(parts)) if strict else ''.join(parts).upper().replace('U','T')


def validated_source(identifier,stage,specs):
    spec=specs[identifier]
    receipt=stage/'result/source-receipts'/(identifier+'.json')
    if not receipt.is_file():raise FileNotFoundError('Source fetch not verified yet: '+identifier)
    report=json.loads(receipt.read_text());path=Path(report['path'])
    if report['spec']!=spec or digest(path)!=report['sha256']:raise ValueError('Verified source changed: '+identifier)
    return path,report['sha256']


def prepare(spec,stage,sources,revision=PREPARATION_REVISION,annotation_only=False):
    if not re.fullmatch(r'[a-z0-9][a-z0-9-]*',revision):raise ValueError('Invalid preparation revision')
    sp=spec['species'];root=stage/'result/common/ensembl'/revision/sp
    root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        inputs={};hashes={}
        roles=['genome','gtf'] + ([] if annotation_only else ['cdna','ncrna'])
        if f'ensembl-{sp}-gff3' in sources:roles.append('gff3')
        for role in roles:
            inputs[role],hashes[role]=validated_source(f'ensembl-{sp}-{role}',stage,sources)
        complete=root/'complete.json'
        if complete.is_file():
            report=json.loads(complete.read_text())
            if (report['source_sha256'] != hashes
                    or report.get('preparation_revision') != revision
                    or report.get('annotation_only', False) != annotation_only
                    or (annotation_only and report.get('exported_fasta_types') != sorted(ANNOTATION_FASTA_TYPES))):
                raise ValueError('Prepared Ensembl input revision changed: '+sp)
            for key,entry in report['artifacts'].items():
                if digest(root/entry['path'])!=entry['sha256']:raise ValueError('Prepared artifact changed: '+key)
            return report
        if root.exists():raise ValueError('Incomplete preparation exists; inspect it before retrying: '+str(root))
        temporary=Path(tempfile.mkdtemp(prefix=sp+'-',dir=root.parent))
        genome=temporary/'genome.fa'
        with gzip.open(inputs['genome'],'rb') as inp,genome.open('wb') as out:shutil.copyfileobj(inp,out,8*1024*1024)
        pysam.faidx(str(genome))
        gtf=transcripts(inputs['gtf'])
        gff=read_gff(inputs['gff3']) if 'gff3' in inputs else {}
        annotation=merge_annotations(gtf,gff)
        with gzip.open(inputs['gtf'],'rb') as inp,(temporary/'annotation.gtf').open('wb') as out:shutil.copyfileobj(inp,out,8*1024*1024)
        with (temporary/'annotation.gtf').open('a') as out:
            for line in supplementary_gtf({k:v for k,v in annotation.items() if k not in gtf}):out.write(line)
        seen=set();types=Counter();reasons=Counter();records=0;official_records=0;supplemented=Counter();supplement_failures=Counter()
        fields=['reference_id','reference_role','reference_sha256','gene_id','rna_name','rna_type','sequence_length',
                'chrom','start_0','end_exclusive','strand','assembly','location_kind','location_scope','exon_blocks','source','reason',
                'sequence_origin','source_annotations']
        with pysam.FastaFile(str(genome)) as reference,\
             (temporary/'transcripts.fa').open('w') as all_out,\
             (temporary/'ncrna.fa').open('w') as nc_out,\
             (temporary/'annotation_supplement.fa').open('w') as supplement_out,\
             (temporary/'rna_coordinates.tsv').open('w') as coordinates,\
             (temporary/'annotation_coverage.tsv').open('w') as coverage,\
             (temporary/'tx2gene.tsv').open('w') as genes,\
             (temporary/'tx2type.tsv').open('w') as biotypes:
            genome_lengths=dict(zip(reference.references,reference.lengths))
            writer=csv.DictWriter(coordinates,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader()
            coverage_writer=csv.DictWriter(coverage,fieldnames=['reference_id','rna_type','source_annotations','sequence_origin','status','reason'],delimiter='\t',lineterminator='\n')
            coverage_writer.writeheader()
            def emit(header,sequence,info,origin,ncrna=False):
                nonlocal records
                identity=header.split()[0]
                if identity in seen:raise ValueError('Duplicate transcript across reference sources: '+identity)
                seen.add(identity);records+=1
                info=info or fasta_metadata(header)
                kind=info['rna_type'];types[kind]+=1
                reason=info.get('annotation_issue','');locus=None
                if not info.get('blocks'):
                    reason=reason or 'exact_transcript_version_missing_exons_in_same_release_annotations'
                else:
                    locus=Locus(info['chrom'],info['strand'],info['blocks'],spec['assembly'],f"{spec['provider']} {spec['release']} {info['annotation_origin']}")
                    reason=direct_reason(locus,len(sequence),spec['assembly'],genome_lengths)
                    if not reason and normalize_sequence(locus.sequence(reference))!=sequence:
                        reason='source_fasta_sequence_differs_from_direct_spliced_genome'
                if reason:reasons[reason]+=1
                if not annotation_only or kind in ANNOTATION_FASTA_TYPES:
                    all_out.write(f'>{header}\n{sequence}\n')
                    if ncrna:nc_out.write(f'>{header}\n{sequence}\n')
                if origin=='direct_annotation_extraction' and not annotation_only:supplement_out.write(f'>{header}\n{sequence}\n')
                gene=info['gene_id']
                genes.write(f'{identity}\t{gene}\n');biotypes.write(f'{identity}\t{kind}\n')
                located=locus is not None and not reason
                writer.writerow(dict(reference_id=identity,reference_role='transcripts',reference_sha256=sequence_digest(sequence),
                    gene_id=gene,rna_name=info['rna_name'],rna_type=kind,sequence_length=len(sequence),
                    chrom=locus.chrom if located else identity,start_0=locus.blocks[0][0] if located else 0,
                    end_exclusive=locus.blocks[-1][1] if located else len(sequence),strand=locus.strand if located else '+',
                    assembly=spec['assembly'] if located else f"{spec['provider']} {spec['release']} RNA",
                    location_kind='genomic' if located else 'rna_reference',location_scope='Direct spliced transcript; exon blocks retained' if located else 'Full RNA reference sequence',
                    exon_blocks=json.dumps(locus.blocks) if located else '',source=f"{spec['provider']} {spec['release']} {info['annotation_origin']}",reason=reason,
                    sequence_origin=origin,source_annotations=info['source_annotations']))
                coverage_writer.writerow(dict(reference_id=identity,rna_type=kind,source_annotations=info['source_annotations'],sequence_origin=origin,
                                               status='genomic' if located else 'rna_reference',reason=reason))
            for role in ([] if annotation_only else ['cdna','ncrna']):
                for header,sequence in fasta(inputs[role]):
                    emit(header,sequence,annotation.get(header.split()[0]),'official_'+role,ncrna=role=='ncrna');official_records+=1
            official_seen=set(seen)
            for identity,info in sorted(annotation.items()):
                if identity in seen:continue
                reason=info.get('annotation_issue','')
                if not info['blocks']:reason=reason or 'source_annotation_has_no_exons'
                else:
                    locus=Locus(info['chrom'],info['strand'],info['blocks'],spec['assembly'],info['annotation_origin'])
                    reason=direct_reason(locus,locus.sequence_length,spec['assembly'],genome_lengths)
                if reason:
                    supplement_failures[reason]+=1
                    coverage_writer.writerow(dict(reference_id=identity,rna_type=info['rna_type'],source_annotations=info['source_annotations'],
                                                   sequence_origin='unavailable',status='no_reference_sequence',reason=reason))
                    continue
                sequence=normalize_sequence(locus.sequence(reference))
                header=f"{identity} direct_annotation gene:{info['gene_id']} transcript_biotype:{info['rna_type']}"
                emit(header,sequence,info,'direct_annotation_extraction',ncrna=annotation_only)
                supplemented[info['rna_type']]+=1
        report=dict(status='prepared',preparation_revision=revision,species=sp,assembly=spec['assembly'],assembly_accession=spec['assembly_accession'],
                    release=spec['release'],source_sha256=hashes,records=records,type_counts=dict(types),unresolved_reasons=dict(reasons),
                    official_fasta_records=official_records,annotation_only=annotation_only,
                    exported_fasta_types=sorted(ANNOTATION_FASTA_TYPES) if annotation_only else 'all',annotation_supplement_types=dict(supplemented),annotation_supplement_failures=dict(supplement_failures),
                    gtf_transcripts=len(gtf),gff_transcripts=len(gff),annotation_transcripts=len(annotation),
                    gff_only_transcripts=len(set(gff)-set(gtf)),gtf_transcripts_without_official_fasta=len(set(gtf)-official_seen),
                    annotation_transcripts_without_reference_sequence=len(set(annotation)-seen),
                    completed_at=datetime.now(timezone.utc).isoformat(),artifacts={})
        for path in sorted(temporary.iterdir()):
            if path.is_file():report['artifacts'][path.name]=dict(path=path.name,bytes=path.stat().st_size,sha256=digest(path))
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n')
        temporary.rename(root)
        print(json.dumps({k:v for k,v in report.items() if k!='artifacts'}),flush=True)
        return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True)
    parser.add_argument('--revision',default=PREPARATION_REVISION)
    args=parser.parse_args();stage=Path(__file__).resolve().parents[1]
    sources={r['id']:r for r in json.loads((MAIN/'config/sources.json').read_text())['sources']}
    species={r['species']:r for r in json.loads((MAIN/'config/species.json').read_text())}
    for name in args.species:prepare(species[name],stage,sources,args.revision)


if __name__=='__main__':main()
