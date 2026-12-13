#!/usr/bin/env python3
# Purpose: Build miRBase mature and hairpin libraries with exact role-specific direct genomic annotations
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Do not infer mature coordinates from hairpins or align miRNAs to the genome."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import importlib.util
import json
from pathlib import Path
import re
import sqlite3
import sys
import tempfile

import pysam

MAIN=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(MAIN/'src'))
from ensembl_annotation import gff_attributes
from genome_aliases import assembly_aliases
from reference_model import Locus, direct_reason, normalize_sequence, sequence_digest

_spec=importlib.util.spec_from_file_location('mirbase_ensembl_preparation',Path(__file__).with_name('prepare-ensembl.py'))
ensembl=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(ensembl)
REVISION='direct-v1'


def direct_gff(path):
    records=defaultdict(list);build=None;assembly=None;version=None
    with path.open(encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('#'):
                if 'genome-build-id:' in line:build=line.split(':',1)[1].strip()
                if 'genome-build-accession:' in line:
                    match=re.search(r'GCA_\d+\.\d+',line);assembly=match[0] if match else None
                if 'microRNAs:' in line:
                    match=re.search(r'miRBase v([0-9.]+)',line);version=match[1] if match else None
                continue
            if not line.strip():continue
            values=line.rstrip('\r\n').split('\t')
            if len(values)!=9:raise ValueError('miRBase GFF3 requires nine columns')
            attrs=gff_attributes(values[8])
            if values[2] not in {'miRNA','miRNA_primary_transcript'}:
                raise ValueError('Unexpected miRBase feature type: '+values[2])
            role='mature' if values[2]=='miRNA' else 'hairpin'
            if not attrs.get('ID') or not attrs.get('Name'):raise ValueError('miRBase feature lacks exact accession/name')
            records[(role,attrs['ID'])].append(dict(chrom=values[0],start=int(values[3])-1,end=int(values[4]),strand=values[6],name=attrs['Name'],parent=attrs.get('Derives_from','')))
    if not build or not assembly or version!='23.1':raise ValueError('miRBase GFF3 does not declare the selected release and assembly')
    return records,build,assembly


def same_coordinate_system(source_build,source_accession,spec):
    return source_accession==spec['assembly_accession'] or (source_build=='GRCh38' and source_accession=='GCA_000001405.15' and spec['assembly_accession']=='GCA_000001405.29')


def prepare(spec,stage,sources,ensembl_root,rnacentral_root):
    species=spec['species'];root=stage/'result/common/mirbase'/REVISION/species
    root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        paths={};hashes={}
        prefix=spec.get('mirbase_prefix')
        for role,identifier in [('mature','mirbase-mature-fa'),('hairpin','mirbase-hairpin-fa')]:
            if prefix and identifier in sources:
                paths[role],hashes[role]=ensembl.validated_source(identifier,stage,sources)
        if prefix:
            paths['gff'],hashes['gff']=ensembl.validated_source('mirbase-'+species+'-gff',stage,sources)
            paths['assembly_report'],hashes['assembly_report']=ensembl.validated_source('ncbi-'+species+'-assembly-report',stage,sources)
            report=json.loads((ensembl_root/'complete.json').read_text())
            hashes['genome']=ensembl.digest(ensembl_root/'genome.fa')
            if report['assembly_accession']!=spec['assembly_accession'] or hashes['genome']!=report['artifacts']['genome.fa']['sha256']:
                raise ValueError('Prepared genome content/assembly differs from selected source')
            central=json.loads((rnacentral_root/'complete.json').read_text())
            for role in ['reference.sqlite','rna_coordinates.tsv']:
                hashes['rnacentral_'+role]=ensembl.digest(rnacentral_root/role)
                if hashes['rnacentral_'+role]!=central['artifacts'][role]['sha256']:
                    raise ValueError('RNAcentral annotation changed: '+role)
            providers=rnacentral_root.parent/'providers/providers.sqlite'
            hashes['providers']=ensembl.digest(providers)
            if hashes['providers']!=central['source_sha256']['providers']:raise ValueError('RNAcentral provider identities changed')
        if (root/'complete.json').is_file():
            report=json.loads((root/'complete.json').read_text())
            if report['source_sha256']!=hashes:raise ValueError('miRBase input source revision changed')
            for entry in report['artifacts'].values():
                if ensembl.digest(root/entry['path'])!=entry['sha256']:raise ValueError('miRBase artifact changed: '+entry['path'])
            return report
        if root.exists():raise ValueError('Incomplete miRBase preparation requires inspection')
        temporary=Path(tempfile.mkdtemp(prefix=species+'-',dir=root.parent))
        records,build,accession=direct_gff(paths['gff']) if prefix else ({},None,None)
        # Expert accession joins only supplement a current miRBase sequence when
        # RNAcentral's exact source accession AND full-sequence hash agree.
        fallback=defaultdict(list)
        if prefix:
            with sqlite3.connect(rnacentral_root/'reference.sqlite') as conn,sqlite3.connect(providers) as expert:
                mapping=defaultdict(list)
                for urs,source_accession in expert.execute('SELECT urs,accession FROM expert WHERE provider=? AND taxid=?',('MIRBASE',spec['taxid'])):
                    sequence=conn.execute('SELECT reference_id,sequence_sha256 FROM sequence WHERE reference_id=? AND exclusion_reason=?',(urs+'_'+str(spec['taxid']),'')).fetchone()
                    if sequence:mapping[sequence[0]].append((source_accession,sequence[1]))
                with (rnacentral_root/'rna_coordinates.tsv').open() as stream:
                    for row in csv.DictReader(stream,delimiter='\t'):
                        if row['location_kind']!='genomic':continue
                        for source_accession,sha in mapping.get(row['reference_id'],[]):fallback[(source_accession,sha)].append(row)
        counts=Counter();reasons=Counter();seen=set()
        genome=pysam.FastaFile(str(ensembl_root/'genome.fa')) if prefix else None
        try:
            lengths=dict(zip(genome.references,genome.lengths)) if genome else {}
            aliases=assembly_aliases(paths['assembly_report'],lengths,spec['assembly_accession']) if prefix else {}
            with (temporary/'rna_coordinates.tsv').open('w') as coord_out,(temporary/'rna_catalog.tsv').open('w') as cat_out,(temporary/'source_occurrences.tsv').open('w') as src_out:
                fields=['reference_id','reference_role','reference_sha256','rna_name','rna_type','sequence_length','chrom','start_0','end_exclusive','strand','assembly','location_kind','location_scope','exon_blocks','source','reason']
                coordinates=csv.DictWriter(coord_out,fieldnames=fields,delimiter='\t',lineterminator='\n');coordinates.writeheader()
                catalog=csv.DictWriter(cat_out,fieldnames=['reference_id','reference_role','accession','rna_name','sequence_sha256','sequence_length','valid_genomic_occurrences','reason'],delimiter='\t',lineterminator='\n');catalog.writeheader()
                origins=csv.DictWriter(src_out,fieldnames=['accession','reference_role','chrom','start_0','end_exclusive','strand','source_build','source_assembly_accession','parent','reason'],delimiter='\t',lineterminator='\n');origins.writeheader()
                for role in ['mature','hairpin']:
                    with (temporary/(role+'.fa')).open('w') as fasta_out:
                        if not prefix or role not in paths:continue
                        selected=[(header,seq) for header,seq in ensembl.fasta(paths[role]) if header.split()[0].startswith(prefix+'-')]
                        name_counts=Counter(header.split()[0] for header,_ in selected)
                        for header,sequence in selected:
                            tokens=header.split();name=tokens[0]
                            if not name.startswith(prefix+'-'):continue
                            accession_id=tokens[1]
                            if not re.fullmatch('MIMAT[0-9]+' if role=='mature' else 'MI[0-9]+',accession_id):raise ValueError('miRBase FASTA lacks expected role accession')
                            if (role,accession_id) in seen:raise ValueError('Duplicate miRBase role/accession: '+accession_id)
                            seen.add((role,accession_id));sha=sequence_digest(sequence);valid={};rejected=set()
                            identity=name if name_counts[name]==1 else name+'__'+accession_id
                            counts[role+'_name_collisions_disambiguated']+=name_counts[name]>1
                            for record in records.get((role,accession_id),[]):
                                reason='';locus=None
                                if record['name']!=name:reason='same_accession_name_differs_between_mirbase_fasta_and_gff'
                                elif not same_coordinate_system(build,accession,spec):reason='source_assembly_differs_from_selected_genome'
                                elif record['strand'] not in {'+','-'}:reason='source_mirbase_strand_not_specified'
                                elif record['start']<0 or record['end']<=record['start']:reason='source_mirbase_interval_invalid'
                                elif record['chrom'] not in aliases:reason='source_contig_absent_from_selected_genome'
                                else:
                                    locus=Locus(aliases[record['chrom']],record['strand'],((record['start'],record['end']),),spec['assembly'],'miRBase 23.1 GFF3')
                                    reason=direct_reason(locus,len(sequence),spec['assembly'],lengths)
                                    if not reason and normalize_sequence(locus.sequence(genome))!=sequence:reason='source_mirbase_sequence_differs_from_direct_genome'
                                    if not reason:valid[(locus.chrom,locus.strand,locus.blocks)]=(locus,'miRBase 23.1 GFF3')
                                origins.writerow(dict(accession=accession_id,reference_role=role,chrom=record['chrom'],start_0=record['start'],end_exclusive=record['end'],strand=record['strand'],source_build=build,source_assembly_accession=accession,parent=record['parent'],reason=reason))
                                if reason:rejected.add(reason)
                            for row in fallback.get((accession_id,sha),[]):
                                locus=Locus(row['chrom'],row['strand'],tuple(tuple(b) for b in json.loads(row['exon_blocks'])),spec['assembly'],'RNAcentral 28.0 exact miRBase accession/sequence')
                                valid.setdefault((locus.chrom,locus.strand,locus.blocks),(locus,locus.source))
                            reason='' if valid else ';'.join(sorted(rejected)) if rejected else 'no_direct_mirbase_gff_or_exact_accession_sequence_rnacentral_locus'
                            counts[role+'_sequences']+=1;counts[role+'_with_genomic_coordinates']+=bool(valid)
                            if reason:reasons[role+':'+reason]+=1
                            fasta_out.write('>'+identity+' '+accession_id+' original_name:'+name+'\n'+sequence+'\n')
                            catalog.writerow(dict(reference_id=identity,reference_role=role,accession=accession_id,rna_name=name,sequence_sha256=sha,sequence_length=len(sequence),valid_genomic_occurrences=len(valid),reason=reason))
                            for locus,source in valid.values() if valid else [(None,'miRBase 23.1 FASTA')]:
                                coordinates.writerow(dict(reference_id=identity,reference_role=role,reference_sha256=sha,rna_name=name,rna_type='miRNA' if role=='mature' else 'pre_miRNA',sequence_length=len(sequence),
                                    chrom=locus.chrom if locus else identity,start_0=locus.blocks[0][0] if locus else 0,end_exclusive=locus.blocks[-1][1] if locus else len(sequence),strand=locus.strand if locus else '+',
                                    assembly=spec['assembly'] if locus else 'miRBase 23.1 RNA',location_kind='genomic' if locus else 'rna_reference',location_scope='Exact miRNA source occurrence' if locus else 'Full RNA reference sequence',
                                    exon_blocks=json.dumps(locus.blocks) if locus else '',source=source,reason=reason))
        finally:
            if genome:genome.close()
        report=dict(status='prepared',species=species,preparation_revision=REVISION,source_sha256=hashes,counts=dict(counts),unresolved_reasons=dict(reasons),
                    source_gff_assembly_accession=accession,selected_assembly_accession=spec['assembly_accession'],completed_at=datetime.now(timezone.utc).isoformat(),artifacts={})
        for p in sorted(temporary.iterdir()):report['artifacts'][p.name]=dict(path=p.name,bytes=p.stat().st_size,sha256=ensembl.digest(p))
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temporary.rename(root)
        print(json.dumps({k:v for k,v in report.items() if k!='artifacts'}),flush=True)
        return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True);args=parser.parse_args()
    stage=Path(__file__).resolve().parents[1]
    sources={r['id']:r for r in json.loads((MAIN/'config/sources.json').read_text())['sources']}
    species={r['species']:r for r in json.loads((MAIN/'config/species.json').read_text())}
    for name in args.species:
        prepare(species[name],stage,sources,stage/'result/common/ensembl'/ensembl.PREPARATION_REVISION/name,stage/'result/common/rnacentral/direct-v3'/name)


if __name__=='__main__':main()
