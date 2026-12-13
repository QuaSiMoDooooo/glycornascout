#!/usr/bin/env python3
# Purpose: Build self-contained unified references for Ensembl-based literature workflows with their native index software
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Build immutable shared indexes, then materialize independent workflow bundles."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

MAIN=Path(__file__).resolve().parents[2]
ROOT=MAIN.parents[1]
_spec=importlib.util.spec_from_file_location('index_ensembl_sources',Path(__file__).with_name('prepare-ensembl.py'))
ensembl=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(ensembl)
SNAPSHOT='unified-2026-11-07-v1'


def artifacts(root):
    return {str(p.relative_to(root)):dict(bytes=p.stat().st_size,sha256=ensembl.digest(p)) for p in sorted(root.rglob('*')) if p.is_file() and p.name!='complete.json'}


def verify(root,expected):
    report=json.loads((root/'complete.json').read_text())
    if report['identity']!=expected:raise ValueError('Reference/index identity changed: '+str(root))
    for name,item in report['artifacts'].items():
        p=root/name
        if not p.is_file() or p.stat().st_size!=item['bytes'] or ensembl.digest(p)!=item['sha256']:
            raise ValueError('Reference/index artifact changed: '+str(p))
    return report


def link_file(source,destination):
    if source.is_symlink():source=source.resolve(strict=True)
    destination.parent.mkdir(parents=True,exist_ok=True)
    try:os.link(source,destination)
    except OSError:shutil.copyfile(source,destination)


def transcript_metadata(common, common_report, stage):
    """Provide ONT's headered gene/name table from the selected direct annotation."""
    identity = {name: common_report['artifacts'][name]['sha256']
                for name in ('annotation.gtf', 'rna_coordinates.tsv')}
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:16]
    root = stage/'result/common/transcript-metadata'/common_report['species']/key
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            verify(root, identity)
            return root/'transcript-to-gene.tsv'
        for name, checksum in identity.items():
            if ensembl.digest(common/name) != checksum:
                raise ValueError('Prepared transcript metadata input changed: '+name)
        if root.exists():
            raise ValueError('Incomplete transcript metadata requires inspection: '+str(root))
        temporary = Path(tempfile.mkdtemp(prefix='metadata-', dir=root.parent))
        annotation = ensembl.transcripts(common/'annotation.gtf')
        seen = set()
        with (common/'rna_coordinates.tsv').open() as source, (temporary/'transcript-to-gene.tsv').open('w') as out:
            writer = csv.DictWriter(out, fieldnames=['transcript_id','gene_id','gene_name'], delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for row in csv.DictReader(source, delimiter='\t'):
                identifier = row['reference_id']
                if identifier in seen:
                    continue
                seen.add(identifier)
                info = annotation.get(identifier)
                if info is None or info['gene_id'] != row['gene_id']:
                    raise ValueError('ONT transcript lacks exact same-release gene annotation: '+identifier)
                writer.writerow(dict(transcript_id=identifier,gene_id=info['gene_id'],gene_name=info['gene_name']))
        (temporary/'complete.json').write_text(json.dumps(dict(identity=identity,records=len(seen),artifacts=artifacts(temporary)),indent=2)+'\n')
        temporary.rename(root)
        return root/'transcript-to-gene.tsv'


def publish_index(species,kind,config,common,common_report,stage,threads):
    if kind=='kallisto':tool=Path(config['tools']['kallisto'])
    else:tool=Path(config['environment_prefix'])/'bin'/dict(star='STAR',hisat2='hisat2-build',ont_transcript='minimap2',ont_genome='minimap2')[kind]
    if not tool.is_file():raise FileNotFoundError('Native index tool absent: '+str(tool))
    tool_sha=ensembl.digest(tool.resolve())
    overhang=74 if species=='human' else 99 if species=='mouse' else 100
    parameters=dict(k=31) if kind=='kallisto' else dict(sjdbOverhang=overhang) if kind=='star' else dict(preset='map-ont') if kind=='ont_transcript' else dict(preset='splice',k=14) if kind=='ont_genome' else {}
    input_names=['transcripts.fa'] if kind in {'kallisto','ont_transcript'} else ['genome.fa']+(['annotation.gtf'] if kind=='star' else [])
    identity=dict(species=species,kind=kind,tool=str(tool),tool_sha256=tool_sha,parameters=parameters,
                  inputs={name:common_report['artifacts'][name]['sha256'] for name in input_names})
    key=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()[:16]
    root=stage/'result/common/indexes'/species/(kind+'-'+key);root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,verify(root,identity)
        if root.exists():raise ValueError('Incomplete native index requires inspection: '+str(root))
        temporary=Path(tempfile.mkdtemp(prefix=kind+'-',dir=root.parent))
        env=dict(os.environ,PATH=config['environment_prefix']+'/bin:'+os.environ.get('PATH',''),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        if kind=='kallisto':command=[str(tool),'index','-k','31','-i',str(temporary/'transcripts.idx'),str(common/'transcripts.fa')]
        elif kind=='star':
            genome_length=sum(int(line.split('\t')[1]) for line in (common/'genome.fa.fai').read_text().splitlines())
            nbase=min(14,max(1,int(math.log2(genome_length)/2-1)))
            command=[str(tool),'--runMode','genomeGenerate','--runThreadN',str(threads),'--genomeDir',str(temporary),
                     '--genomeFastaFiles',str(common/'genome.fa'),'--sjdbGTFfile',str(common/'annotation.gtf'),'--sjdbOverhang',str(overhang),'--genomeSAindexNbases',str(nbase)]
        elif kind=='hisat2':command=[str(tool),'-p',str(threads),str(common/'genome.fa'),str(temporary/'genome')]
        else:
            options=['-x','map-ont'] if kind=='ont_transcript' else ['-x','splice','-k14']
            command=[str(tool),*options,'-t',str(threads),'-d',str(temporary/('transcripts.mmi' if kind=='ont_transcript' else 'genome.mmi')),str(common/('transcripts.fa' if kind=='ont_transcript' else 'genome.fa'))]
        with (temporary/'build.log').open('w') as log:
            subprocess.run(command,check=True,env=env,stdout=log,stderr=log)
        required={'kallisto':['transcripts.idx'],'star':['Genome','SA','SAindex'],'hisat2':['genome.1.ht2'],'ont_transcript':['transcripts.mmi'],'ont_genome':['genome.mmi']}[kind]
        for name in required:
            if not (temporary/name).is_file() or (temporary/name).stat().st_size==0:raise ValueError('Native index omitted required artifact: '+name)
        report=dict(status='index_built',identity=identity,command=command,completed_at=datetime.now(timezone.utc).isoformat(),artifacts=artifacts(temporary))
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temporary.rename(root)
        return root,report


def build(pid,species,item,stage,threads):
    common=stage/'result/common/ensembl'/ensembl.PREPARATION_REVISION/species
    report=json.loads((common/'complete.json').read_text())
    if report['species']!=species or report['annotation_transcripts_without_reference_sequence']:
        raise ValueError('Ensembl full-source preparation has incomplete annotation coverage')
    config=item['legacy_config'];sources={};indexes={}
    def source(role,name):
        p=common/name
        if ensembl.digest(p)!=report['artifacts'][name]['sha256']:raise ValueError('Prepared reference source changed: '+str(p))
        sources[role]=p
    if pid in {'amour','scoops','ont'}:
        for role,name in [('transcripts','transcripts.fa'),('tx2gene','tx2gene.tsv')]:source(role,name)
    if pid=='ont':
        sources['tx2gene']=transcript_metadata(common,report,stage)
        source('rna_coordinates','rna_coordinates.tsv')
    if pid in {'amour','scoops'}:
        source('tx2type','tx2type.tsv');source('rna_coordinates','rna_coordinates.tsv')
        indexes['kallisto']=publish_index(species,'kallisto',config,common,report,stage,threads)
    if pid in {'surface','merr','ont'}:source('genome','genome.fa')
    if pid in {'surface','merr'}:source('gtf','annotation.gtf')
    if pid=='surface':
        adapter=Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/20 GB Surface-seq/GSE150237/reference/surface_seq_3prime_adapter.fa')
        if not adapter.is_file():raise FileNotFoundError('Surface-seq methodological adapter sequence absent')
        sources['adapter']=adapter;indexes['star']=publish_index(species,'star',config,common,report,stage,threads)
    if pid=='merr':indexes['hisat2']=publish_index(species,'hisat2',config,common,report,stage,threads)
    if pid=='ont':
        indexes['ont_transcript']=publish_index(species,'ont_transcript',config,common,report,stage,threads)
        indexes['ont_genome']=publish_index(species,'ont_genome',config,common,report,stage,threads)
    identity=dict(reference_snapshot=SNAPSHOT,pipeline_id=pid,species=species,assembly=report['assembly'],assembly_accession=report['assembly_accession'],
                  sources={role:dict(sha256=ensembl.digest(p),origin=str(p)) for role,p in sources.items()},
                  indexes={kind:value[1]['identity'] for kind,value in indexes.items()})
    root=stage/'result/workflows'/pid/species;root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return verify(root,identity)
        if root.exists():raise ValueError('Incomplete workflow reference requires inspection: '+str(root))
        temporary=Path(tempfile.mkdtemp(prefix=species+'-',dir=root.parent));roles={}
        for role,p in sources.items():
            relative='sources/'+role+p.suffix;link_file(p,temporary/relative);roles[role]=relative
        for kind,(folder,index_report) in indexes.items():
            for name in index_report['artifacts']:
                link_file(folder/name,temporary/'indexes'/kind/name)
        assets={}
        if pid in {'amour','scoops'}:assets=dict(kallisto='indexes/kallisto/transcripts.idx',transcripts=roles['transcripts'],tx2gene=roles['tx2gene'],tx2type=roles['tx2type'])
        if pid=='surface':assets=dict(star='indexes/star',gtf=roles['gtf'],adapter=roles['adapter'],genome_fasta=roles['genome'])
        if pid=='merr':assets=dict(hisat2='indexes/hisat2/genome',gtf=roles['gtf'],genome_fasta=roles['genome'])
        if pid=='ont':assets=dict(transcript_index='indexes/ont_transcript/transcripts.mmi',genome_index='indexes/ont_genome/genome.mmi',transcripts=roles['transcripts'],genome_fasta=roles['genome'],tx2gene=roles['tx2gene'])
        (temporary/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=SNAPSHOT,pipeline_id=pid,species=species,assets=assets),indent=2)+'\n')
        (temporary/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=SNAPSHOT,pipeline_id=pid,species=species,files=[dict(role=role,path=relative,sha256=identity['sources'][role]['sha256']) for role,relative in roles.items()]),indent=2)+'\n')
        result=dict(status='reference_built_not_workflow_execution_accepted',identity=identity,completed_at=datetime.now(timezone.utc).isoformat(),artifacts=artifacts(temporary))
        (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n');temporary.rename(root)
        print(json.dumps(dict(pipeline_id=pid,species=species,status=result['status'],path=str(root))),flush=True);return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True)
    parser.add_argument('--workflow',choices=['surface','merr','amour','scoops','ont'],action='append',required=True)
    parser.add_argument('--threads',type=int,default=4);args=parser.parse_args()
    if args.threads<1:parser.error('--threads must be positive')
    workflows={r['pipeline_id']:r for r in json.loads((ROOT/'03-workflow-templates/main/config/workflows.json').read_text())['workflows']}
    stage=Path(__file__).resolve().parents[1]
    for species in args.species:
        for pid in args.workflow:build(pid,species,workflows[pid],stage,args.threads)


if __name__=='__main__':main()
