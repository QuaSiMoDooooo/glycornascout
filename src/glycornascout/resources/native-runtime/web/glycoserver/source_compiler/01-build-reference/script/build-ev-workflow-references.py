#!/usr/bin/env python3
# Purpose: Build unified EV locus references from whole direct-source annotations while preserving native class assignment
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Prepare all native RNA classes; do not read samples or legacy references."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime,timezone
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import tempfile

_spec=importlib.util.spec_from_file_location('ev_unified_reference_tools',Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(builder)
CLASSES=('miRNA','rRNA','tRNA','snRNA','snoRNA')
PRIORITY={name:i+1 for i,name in enumerate(CLASSES)}
REVISION='sources-v1'


def table(path):
    with Path(path).open() as stream:
        yield from csv.DictReader(stream,delimiter='\t')


def native_class(value):
    return 'snoRNA' if value=='scaRNA' else value if value in CLASSES else None


def chromosome_aliases(path):
    """Read the verified RNAcentral alias contract without silent conflicts."""
    aliases = {}
    for row in table(path):
        name, contig = row['source_name'], row['genome_contig']
        if not name or not contig:
            raise ValueError('EV genome aliases must not be empty')
        if name in aliases and aliases[name] != contig:
            raise ValueError('Conflicting EV genome alias: '+name)
        aliases[name] = contig
    return aliases


def primary_contigs(report,aliases,lengths):
    """Keep only assembled molecules with an exact local alias and length."""
    result=set()
    with Path(report).open() as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():continue
            row=line.rstrip('\r\n').split('\t')
            if len(row)!=10:raise ValueError('NCBI assembly report requires ten columns')
            if row[1]!='assembled-molecule':continue
            indices=(0,4,9,6) if row[5]=='=' else (0,4,9)
            found={aliases[name] for i in indices if (name:=row[i]) in aliases}
            if len(found)>1:raise ValueError('Primary sequence has ambiguous local genome aliases')
            for name in found:
                if lengths[name]!=int(row[8]):
                    raise ValueError('Primary genome length differs from its verified assembly alias: '+name)
                result.add(name)
    if not result:raise ValueError('No directly verified primary genome contigs')
    return result


def feature_rows(catalog,coordinates,mirna_catalog,mirna_coordinates,assembly,lengths,primary=None):
    """Preserve native locus units and span overlap; retain exact RNA metadata."""
    selected={};counts=Counter();decisions=[]
    for row in catalog:
        category=native_class(row['rna_type'])
        counts['whole_rnacentral_records']+=1
        if category is None or category=='miRNA':
            counts['outside_native_nonmirna_classes']+=1
            continue
        if row['reference_id'] in selected:raise ValueError('Duplicate RNAcentral catalog ID')
        selected[row['reference_id']]=dict(row,feature_class=category)
    mature={}
    for row in mirna_catalog:
        if row['reference_role']=='mature':
            if row['reference_id'] in mature:raise ValueError('Duplicate mature miRBase identity')
            mature[row['reference_id']]=row
    features={};located=set();rejections=defaultdict(Counter)
    def add(row,record,category,provider):
        identity=row['reference_id'];kind=row['location_kind']
        reason=''
        if kind!='genomic':reason=row.get('reason') or 'no_direct_genomic_source_annotation'
        elif row['assembly']!=assembly:reason='direct_source_assembly_differs_from_selected_genome'
        elif row['chrom'] not in lengths:reason='direct_source_contig_absent_from_selected_genome'
        elif primary is not None and row['chrom'] not in primary:reason='outside_native_primary_assembled_molecules'
        elif not 0<=int(row['start_0'])<int(row['end_exclusive'])<=lengths[row['chrom']]:
            raise ValueError('Verified EV coordinate is outside its selected genome: '+identity)
        elif row['strand'] not in {'+','-'}:raise ValueError('EV source lacks explicit strand: '+identity)
        expected=record['sequence_sha256']
        if row['reference_sha256']!=expected or int(row['sequence_length'])!=int(record['sequence_length']):
            raise ValueError('EV direct annotation sequence identity differs from catalog: '+identity)
        if reason:
            rejections[(provider,identity)][reason]+=1
            return
        located.add((provider,identity))
        start,end=int(row['start_0']),int(row['end_exclusive'])
        fid=identity if category=='miRNA' else f'{category}:{identity}:{row["chrom"]}_{start}_{end}_{row["strand"]}'
        item=dict(chrom=row['chrom'],start=start,end=end,feature_id=fid,
                  display_name=identity if category=='miRNA' else fid,feature_class=category,
                  strand=row['strand'],priority=PRIORITY[category],reference_id=identity,
                  rna_name=record['rna_name'],sequence_length=record['sequence_length'],
                  reference_sha256=expected,exon_blocks=row['exon_blocks'],assembly=assembly,
                  source=row['source'],source_provider=provider)
        key=(fid,item['chrom'],start,end,item['strand'])
        if key in features:
            # A native BED8 unit is a locus span; retain all direct exon/source
            # alternatives separately instead of double counting that feature.
            existing=features[key]
            extra=json.loads(existing['source_annotations'])
            extra.append(dict(exon_blocks=row['exon_blocks'],source=row['source'],
                              direct_source_annotations=row.get('direct_source_annotations','')))
            existing['source_annotations']=json.dumps(sorted({json.dumps(x,sort_keys=True):x for x in extra}.values(),key=lambda x:json.dumps(x,sort_keys=True)),sort_keys=True)
            counts['duplicate_native_feature_rows_collapsed']+=1
        else:
            item['source_annotations']=json.dumps([dict(exon_blocks=row['exon_blocks'],source=row['source'],
                direct_source_annotations=row.get('direct_source_annotations',''))],sort_keys=True)
            features[key]=item
    for row in coordinates:
        record=selected.get(row['reference_id'])
        if record is not None:add(row,record,record['feature_class'],'RNAcentral')
    for row in mirna_coordinates:
        if row['reference_role']!='mature':continue
        record=mature.get(row['reference_id'])
        if record is None:raise ValueError('miRBase coordinate lacks mature catalog record')
        add(row,record,'miRNA','miRBase')
    for provider,records in [('RNAcentral',selected),('miRBase',mature)]:
        for identity,record in sorted(records.items()):
            admitted=(provider,identity) in located
            own_rejections=rejections[(provider,identity)]
            if not admitted and not own_rejections:
                own_rejections[record.get('reason') or 'source_catalog_has_no_direct_coordinate_rows']+=1
            own=sorted(own_rejections)
            decisions.append(dict(source_provider=provider,reference_id=identity,rna_type=record.get('feature_class','miRNA'),
                rna_name=record['rna_name'],included=str(admitted),reason='' if admitted else '; '.join(own),
                rejected_occurrence_reasons=json.dumps(own),reference_sha256=record['sequence_sha256']))
    for item in features.values():counts['feature_loci_'+item['feature_class']]+=1
    counts['native_feature_loci']=len(features)
    counts['native_feature_ids']=len({row['feature_id'] for row in features.values()})
    counts['source_rnas_included']=len(located)
    return sorted(features.values(),key=lambda r:(r['chrom'],r['start'],r['end'],r['priority'],r['feature_id'])),decisions,dict(counts)


def write_table(path,rows,fields):
    with Path(path).open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        writer.writeheader();writer.writerows(rows)


def source_library(species,stage,sources):
    name=species['species'];common=stage/'result/common'
    folders=dict(rnacentral=common/'rnacentral/direct-joined-v2'/name,
                 mirbase=common/'mirbase/direct-v1'/name,ensembl=common/'ensembl'/builder.ensembl.PREPARATION_REVISION/name)
    reports={k:json.loads((folder/'complete.json').read_text()) for k,folder in folders.items()}
    files={};hashes={}
    for kind,names in dict(rnacentral=['rna_catalog.tsv','rna_coordinates.tsv'],mirbase=['rna_catalog.tsv','rna_coordinates.tsv'],ensembl=['genome.fa','genome.fa.fai']).items():
        for filename in names:
            path=folders[kind]/filename;checksum=builder.ensembl.digest(path)
            if checksum!=reports[kind]['artifacts'][filename]['sha256']:raise ValueError('EV source preparation changed: '+str(path))
            key=kind+'/'+filename;files[key]=path;hashes[key]=checksum
    assembly_report,hashes['assembly_report']=builder.ensembl.validated_source('ncbi-'+name+'-assembly-report',stage,sources)
    aliases_path=common/'rnacentral/direct-v3'/name/'chromosome_aliases.tsv'
    base_report=json.loads((aliases_path.parent/'complete.json').read_text())
    hashes['chromosome_aliases']=builder.ensembl.digest(aliases_path)
    if hashes['chromosome_aliases']!=base_report['artifacts']['chromosome_aliases.tsv']['sha256']:
        raise ValueError('Verified source contig aliases changed')
    identity=dict(species=name,assembly=species['assembly'],source_sha256=hashes,
        reference_snapshot=builder.SNAPSHOT,preparation_script_sha256=builder.ensembl.digest(Path(__file__)),
        policy=dict(classes=list(CLASSES),scaRNA='snoRNA',primary_only=name!='human',counting='native locus span; no exon split or cluster merging'))
    root=common/'ev'/REVISION/name;root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete EV source library requires inspection: '+str(root))
        temp=Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent))
        lengths={r[0]:int(r[1]) for r in csv.reader(files['ensembl/genome.fa.fai'].open(),delimiter='\t')}
        aliases=chromosome_aliases(aliases_path)
        primary=primary_contigs(assembly_report,aliases,lengths) if name!='human' else None
        features,decisions,counts=feature_rows(table(files['rnacentral/rna_catalog.tsv']),table(files['rnacentral/rna_coordinates.tsv']),
            table(files['mirbase/rna_catalog.tsv']),table(files['mirbase/rna_coordinates.tsv']),species['assembly'],lengths,primary)
        if not features:raise ValueError('Unified EV reference has no directly annotated native RNA classes')
        with (temp/'features.bed').open('w') as stream:
            for row in features:stream.write('\t'.join(str(row[k]) for k in ('chrom','start','end','feature_id','display_name','feature_class','strand','priority'))+'\n')
        write_table(temp/'features.annotation.tsv',features,list(features[0]))
        mapping={}
        for row in features:
            entry={k:row[k] for k in ('feature_id','display_name','feature_class','reference_id','rna_name','sequence_length','reference_sha256','source_provider')}
            if row['feature_id'] in mapping and mapping[row['feature_id']]!=entry:raise ValueError('Conflicting EV feature identity')
            mapping[row['feature_id']]=entry
        write_table(temp/'feature-map.tsv',sorted(mapping.values(),key=lambda r:r['feature_id']),list(next(iter(mapping.values()))))
        write_table(temp/'source-eligibility.tsv',decisions,['source_provider','reference_id','rna_type','rna_name','included','reason','rejected_occurrence_reasons','reference_sha256'])
        report=dict(status='native_ev_sources_prepared_not_execution_accepted',identity=identity,counts=counts,
                    completed_at=datetime.now(timezone.utc).isoformat(),artifacts=builder.artifacts(temp))
        (temp/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temp.rename(root)
        return root,report


def genome_index(species,stage,item,threads):
    common=stage/'result/common/ensembl'/builder.ensembl.PREPARATION_REVISION/species['species']
    source=json.loads((common/'complete.json').read_text());config=item['legacy_config']
    software=Path(config['environment_prefix'])/'bin/bowtie2-build'
    version=subprocess.check_output([str(software),'--version'],text=True).splitlines()[0]
    binaries={name:builder.ensembl.digest(software.with_name(name).resolve())
              for name in ('bowtie2-build-s','bowtie2-build-l')}
    identity=dict(reference_snapshot=builder.SNAPSHOT,species=species['species'],assembly=species['assembly'],
                  genome_sha256=source['artifacts']['genome.fa']['sha256'],tool=str(software),tool_sha256=builder.ensembl.digest(software.resolve()),binary_sha256=binaries,version=version)
    key=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()[:16]
    root=stage/'result/common/indexes'/species['species']/('bowtie2-'+key);root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete genome index requires inspection: '+str(root))
        if builder.ensembl.digest(common/'genome.fa')!=identity['genome_sha256']:raise ValueError('Unified genome changed')
        temp=Path(tempfile.mkdtemp(prefix='bowtie2-',dir=root.parent))
        command=[str(software),'--threads',str(threads),str(common/'genome.fa'),str(temp/'genome')]
        env=dict(os.environ,PATH=config['environment_prefix']+'/bin:'+os.environ.get('PATH',''))
        with (temp/'build.log').open('w') as log:subprocess.run(command,check=True,env=env,stdout=log,stderr=log)
        for suffix in ('1','2','3','4','rev.1','rev.2'):
            if not any((part:=temp/('genome.'+suffix+extension)).is_file() and part.stat().st_size>0 for extension in ('.bt2','.bt2l')):
                raise ValueError('Bowtie2 build lacks a required index component')
        report=dict(status='index_built',identity=identity,command=command,artifacts=builder.artifacts(temp),completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temp.rename(root)
        return root,report


def build(species,stage,sources,item,threads):
    name=species['species'];library,report=source_library(species,stage,sources)
    index,index_report=genome_index(species,stage,item,threads)
    common=stage/'result/common/ensembl'/builder.ensembl.PREPARATION_REVISION/name
    roles=dict(genome=common/'genome.fa',features=library/'features.bed',feature_map=library/'feature-map.tsv')
    identity=dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='ev',species=name,assembly=species['assembly'],assembly_accession=species['assembly_accession'],
                  source_library=report['identity'],index=index_report['identity'],sources={key:dict(origin=str(path),sha256=builder.ensembl.digest(path)) for key,path in roles.items()})
    root=stage/'result/workflows/ev'/name;root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete EV workflow reference requires inspection')
        temp=Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent));paths={}
        for role,path in roles.items():
            paths[role]='sources/'+role+path.suffix;builder.link_file(path,temp/paths[role])
        builder.link_file(common/'genome.fa.fai',temp/(paths['genome']+'.fai'))
        for filename in index_report['artifacts']:builder.link_file(index/filename,temp/'indexes/bowtie2'/filename)
        for filename in report['artifacts']:builder.link_file(library/filename,temp/'annotation'/filename)
        assets=dict(bowtie2='indexes/bowtie2/genome',genome_fasta=paths['genome'],features=paths['features'],feature_map=paths['feature_map'])
        (temp/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='ev',species=name,assets=assets),indent=2)+'\n')
        (temp/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='ev',species=name,
            files=[dict(role=role,path=path,sha256=identity['sources'][role]['sha256']) for role,path in paths.items()]),indent=2)+'\n')
        result=dict(status='reference_built_not_workflow_execution_accepted',identity=identity,counts=report['counts'],artifacts=builder.artifacts(temp),completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(result,indent=2)+'\n');temp.rename(root)
        print(json.dumps(dict(pipeline_id='ev',species=name,path=str(root),counts=report['counts'])),flush=True)
        return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True)
    parser.add_argument('--threads',type=int,default=4);parser.add_argument('--sources-only',action='store_true');args=parser.parse_args()
    if args.threads<1:parser.error('Threads must be positive')
    stage=Path(__file__).resolve().parents[1];main=stage.parent
    species={r['species']:r for r in json.loads((main/'config/species.json').read_text())}
    sources={r['id']:r for r in json.loads((main/'config/sources.json').read_text())['sources']}
    item=next(r for r in json.loads((main.parents[1]/'03-workflow-templates/main/config/workflows.json').read_text())['workflows'] if r['pipeline_id']=='ev')
    for name in args.species:
        if name not in species or not species[name]['core']:parser.error('Unknown core species: '+name)
        if args.sources_only:
            folder,report=source_library(species[name],stage,sources);print(json.dumps(dict(species=name,path=str(folder),counts=report['counts'])),flush=True)
        else:build(species[name],stage,sources,item,args.threads)


if __name__=='__main__':main()
