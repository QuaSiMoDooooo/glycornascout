#!/usr/bin/env python3
# Purpose: Identify RNA candidates using each source study's own cohort and statistical definitions
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-11-06

import argparse
import collections
import csv
import gzip
import importlib.util
import json
import logging
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from effect_size import fold_at_least, log2_ratio, ratio_columns
import pandas as pd

spec=importlib.util.spec_from_file_location('runtime',Path(__file__).with_name('workflow-runtime.py'))
runtime=importlib.util.module_from_spec(spec);spec.loader.exec_module(runtime)

def link(source,destination):
    source=Path(source).absolute();destination=Path(destination);destination.parent.mkdir(parents=True,exist_ok=True)
    if destination.is_symlink() and destination.resolve()==source.resolve():return
    if destination.exists() or destination.is_symlink():raise FileExistsError(destination)
    destination.symlink_to(source)

def long_rrna_annotation(assets):
    """Translate explicit nuclear/cytosolic long-rRNA metadata, retaining family labels."""
    original={'45S ribosomal RNA','45S pre-ribosomal RNA','28S ribosomal RNA',
              '28S pre-ribosomal RNA','18S ribosomal RNA','18S pre-ribosomal RNA','l-rRNA','s-rRNA'}
    with Path(assets['transcript_family']).open() as handle:
        families=list(csv.DictReader(handle))
    details=Path(assets['transcript_family']).parent/'transcripts.tsv'
    metadata={row['transcript_id']:row for row in runtime.read_table(details)} if details.is_file() else {}
    records=[]
    for row in families:
        family=row['family']
        if family in original:
            records.append(dict(transcript_id=row['transcript_id'],family=family,
                                source='unchanged_author_long_rrna_family'))
            continue
        parts=family.split(':')
        if len(parts)<3 or parts[:2]!=['rRNA','nuclear_or_cytosolic']:
            continue
        if parts[2] not in {'18S','25S','26S','28S','45S','47S','SSU','LSU'}:
            continue
        detail=metadata.get(row['transcript_id'])
        if detail is None or detail['rna_type']!='rRNA' or detail['compartment']!='nuclear_or_cytosolic':
            raise ValueError('Missing explicit rPAL long-rRNA metadata: '+row['transcript_id'])
        records.append(dict(transcript_id=row['transcript_id'],family=family,
                            source='rebuilt_reference_nuclear_cytosolic_long_subunit_metadata'))
    if not records:
        raise ValueError('Selected rPAL reference has no metadata-supported long rRNA')
    return records

def identification_groups(rows):
    """Keep feature spaces and source comparisons independent across species/cohorts."""
    groups=collections.OrderedDict();samples=set();tags=set()
    for row in rows:
        if row['sample'] in samples:raise ValueError('Duplicate sample identifier: '+row['sample'])
        samples.add(row['sample'])
        groups.setdefault((row['species'],row['cohort']),[]).append(row)
    for species,cohort in groups:
        tag=species+'-'+re.sub('[^A-Za-z0-9-]','-',cohort)
        if tag in tags:raise ValueError('Species/cohort output-name collision: '+tag)
        tags.add(tag)
        yield species,cohort,tag,groups[(species,cohort)]

def scoops_statistics(matrix,rows):
    """Apply the source eight-library, two-replicate normalization unchanged."""
    order=['Input_WT','Input_KO','SCOOPS_WT','SCOOPS_KO']
    replicates={condition:[r['replicate'] for r in rows if r['condition']==condition] for condition in order}
    if len(rows)!=8 or set(r['condition'] for r in rows)!=set(order):
        raise ValueError('SCOOPS requires all four source RNA conditions and two replicates each')
    if any(len(values)!=2 or len(set(values))!=2 for values in replicates.values()):
        raise ValueError('SCOOPS requires two distinct original replicates per condition')
    if any(set(values)!=set(replicates[order[0]]) for values in replicates.values()):
        raise ValueError('SCOOPS condition replicate identifiers must match')
    rows=sorted(rows,key=lambda r:(order.index(r['condition']),r['replicate']))
    count=matrix[[r['sample'] for r in rows]].to_numpy(dtype=float)
    if not np.isfinite(count).all() or (count<0).any():raise ValueError('Invalid SCOOPS counts')
    rounded=np.round(count);valid=(rounded>0).all(axis=1)
    if not valid.any():raise ValueError('SCOOPS median-of-ratios requires shared positive transcripts in the original libraries')
    logs=np.log(rounded[valid]);sf=np.exp(np.median(logs-logs.mean(axis=1)[:,None],axis=0))
    normalized=rounded/sf;s=normalized[:,4:];wt=s[:,:2].mean(axis=1);ko=s[:,2:].mean(axis=1)
    background=(wt<ko/2)&(s>=32).all(axis=1)
    if not background.any():raise ValueError('No SCOOPS background satisfies the original threshold in this species/cohort')
    b=s[background];bf=np.median(b/np.exp(np.log(b).mean(axis=1))[:,None],axis=0);adjusted=s/bf
    fc, fold_status = log2_ratio(adjusted[:,:2].mean(axis=1), adjusted[:,2:].mean(axis=1) + 1)
    calls=pd.DataFrame({'transcript_id':matrix.index,'log2FC':fc,'fold_change_status':fold_status,'background':background,
                        'high_confidence':(fc>2)&(adjusted[:,:2]>32).all(axis=1)})
    normalization={'samples':[r['sample'] for r in rows],'library_factors':sf.tolist(),
                   'background_factors':bf.tolist(),'background_transcripts':int(background.sum())}
    return calls,normalization

class Cohort:
    def __init__(self,config,samples,output):
        self.c=config;self.rows=runtime.read_table(samples);self.samples=Path(samples)
        if config.get('species'):
            for row in self.rows:row['species']=config['species']
        self.out=Path(output).absolute();self.dest=self.out/'cohort';self.dest.mkdir(parents=True,exist_ok=True)
        self.study=config['study'];self.source=Path(config['source_workflow']);self.commands=[]
        self.env=os.environ.copy();prefix=Path(config['environment_prefix'])
        self.env['PATH']=str(prefix/'bin')+os.pathsep+self.env.get('PATH','')
        self.env['OPENBLAS_NUM_THREADS']='1';self.env['OMP_NUM_THREADS']='1'

    def execute(self,cmd):
        cmd=list(map(str,cmd));self.commands.append(cmd)
        with (self.dest/'commands.log').open('a',buffering=1) as log:
            log.write(json.dumps(cmd,ensure_ascii=False)+'\n')
            subprocess.run(cmd,stdout=log,stderr=log,env=self.env,check=True)

    def group_matrix(self,rows,name):
        cols=[]
        for r in rows:
            tab=pd.read_csv(self.out/'samples'/r['sample']/'counts.tsv',sep='\t').set_index('feature_id')
            if not tab.index.is_unique:raise ValueError('Duplicate counted feature')
            cols.append(tab['count'].rename(r['sample']))
        matrix=pd.concat(cols,axis=1).fillna(0);matrix.index.name='feature_id'
        matrix.to_csv(self.dest/(name+'.counts.tsv'),sep='\t');return matrix

    def run(self):
        scope_path=Path(__file__).parents[1]/'config/assay-scope.json'
        allowed=json.loads(scope_path.read_text())['allowed'] if scope_path.is_file() else self.c.get('allowed_assays')
        if allowed and any(r['assay'] not in allowed for r in self.rows):
            raise ValueError('Cohort contains an excluded non-identification assay')
        method={'20 GB Surface-seq':self.surface,'25-proteincell-AMOUR':self.amour,
            '25-MolCell-SCOOPS-seq':self.scoops,'23-AcsBiochem-MERR-HRP-seq':self.merr,
            '26 NSMB EV':self.ev,'26 Nature VEGF':self.vegf,
            '25 NCB GalNAz-seq exosome ONT':self.ont,'25 biorixv rPAL-seq':self.rpal,
            '24-Cell-rerun-GSE224128':self.cell24,'21-Cell-GSE136967':self.cell21,
            '23-AnalChem-N-glycosylated-SPCgRNA':self.analchem,
            '25-AnalChem-O‑Glycosylated-TnORNA':self.analchem}[self.study]
        method()
        for r in self.rows:
            q=json.loads((self.out/'samples'/r['sample']/'quantification.json').read_text())
            if q['stage']!='quantification_complete':raise ValueError('Incomplete quantification')
        outputs=[{'path':str(p.relative_to(self.dest)),'bytes':p.stat().st_size,'sha256':runtime.sha(p)}
                 for p in sorted(self.dest.rglob('*')) if p.is_file() and p.name not in ['complete.json','commands.log']]
        if not outputs:raise ValueError('No cohort outputs')
        runtime.save_json(self.dest/'complete.json',{'study':self.study,'status':'completed',
            'samples':len(self.rows),'commands':self.commands,'outputs':outputs,'source_workflow':str(self.source)})

    def surface(self):
        for (species,assay,cohort),frame in pd.DataFrame(self.rows).groupby(['species','assay','cohort'],sort=False):
            rows=frame.to_dict('records');tag=species+'-'+re.sub('[^A-Za-z0-9-]','-',cohort)
            meta=[]
            for r in rows:
                original=json.loads(r['source_record_json']);original.update(sample=r['sample'],counts_file=str(self.out/'samples'/r['sample']/'featureCounts.txt'))
                meta.append(original)
            manifest=self.dest/(tag+'.samples.tsv');runtime.write_table(manifest,meta)
            if assay=='surface-seq':
                assets=runtime.resolve_assets(self.study,self.c['references'][species],species)
                self.execute(['Rscript',Path(__file__).with_name('surface-el4.R'),manifest,assets['gtf'],self.dest/tag,'0.05'])
            else:self.execute(['Rscript',self.source/'scripts/10_deseq2_pbmc.R',manifest,cohort,self.dest/tag,'0.15','~condition'])

    def amour(self):
        groups=list(identification_groups(self.rows));calls=[]
        for species,cohort,tag,rows in groups:
            name='transcript' if len(groups)==1 else tag+'.transcript'
            matrix=self.group_matrix(rows,name);tpms=[]
            for r in rows:
                q=pd.read_csv(self.out/'samples'/r['sample']/'kallisto/abundance.tsv',sep='\t').set_index('target_id')
                if not q.index.is_unique:raise ValueError('Duplicate AMOUR transcript identifier: '+r['sample'])
                if set(q.index)!=set(matrix.index):raise ValueError('AMOUR count/TPM transcript identifiers differ: '+r['sample'])
                if not np.isfinite(q.tpm).all() or (q.tpm<0).any():raise ValueError('Invalid AMOUR TPM: '+r['sample'])
                tpms.append(q.tpm.rename(r['sample']))
            tpm=pd.concat(tpms,axis=1).fillna(0);tpm.index.name='transcript_id'
            tpm.to_csv(self.dest/(name+'-tpm.tsv'),sep='\t')
            ids=[r['sample'] for r in rows];chosen=tpm.loc[(tpm[ids]>50).any(axis=1)]
            for idx,r in chosen.iterrows():calls.append({'species':species,'cohort':cohort,'transcript_id':idx,
                'mean_TPM':r[ids].mean(),'replicates':len(ids)})
        runtime.write_table(self.dest/'surface-rna-candidates.tsv',calls,['species','cohort','transcript_id','mean_TPM','replicates'])

    def scoops(self):
        if any(r['assay']!='scoops' for r in self.rows):
            raise ValueError('SCOOPS RNA identification excludes CRISPR guide libraries')
        groups=list(identification_groups(self.rows));all_calls=[];normalizations=[]
        for species,cohort,tag,rows in groups:
            matrix=self.group_matrix(rows,'scoops' if len(groups)==1 else tag+'.scoops')
            calls,normalization=scoops_statistics(matrix,rows)
            calls.insert(0,'cohort',cohort);calls.insert(0,'species',species);all_calls.append(calls)
            normalization.update(species=species,cohort=cohort);normalizations.append(normalization)
        calls=pd.concat(all_calls,ignore_index=True)
        calls.to_csv(self.dest/'scoops-transcripts.tsv',sep='\t',index=False)
        calls.loc[calls.high_confidence].to_csv(self.dest/'heprna-candidates.tsv',sep='\t',index=False)
        runtime.save_json(self.dest/'normalization.json',normalizations[0] if len(normalizations)==1 else {'groups':normalizations})

    def merr(self):
        workspace=self.dest/'source-layout';folder=workspace/'main/03-differential-compare/result';folder.mkdir(parents=True,exist_ok=True)
        original=[]
        for r in self.rows:
            x=json.loads(r['source_record_json'])
            x.update(species=r['species'],cohort=r['cohort'],group=r['condition'],replicate=r['replicate'])
            original.append(x)
        runtime.write_table(workspace/'main/config/samples.tsv',original)
        comparisons=[]
        for (species,cohort),frame in pd.DataFrame(self.rows).groupby(['species','cohort'],sort=False):
            conditions=set(frame.condition)
            if conditions=={'label_enriched','control_enriched'}:
                case,control,kind='label_enriched','control_enriched','small'
            elif conditions=={'HRP_ER','no_HRP_ER'}:
                case,control,kind='HRP_ER','no_HRP_ER','small'
            elif conditions=={'label_enriched','label_input'}:
                case,control,kind='label_enriched','label_input','total_input'
            else:raise ValueError(f'MERR cohort must specify a source-defined comparison: {cohort}/{conditions}')
            name=cohort+('_input' if kind=='total_input' else '')
            if sum(c['name']==name for c in comparisons):name=species+'-'+name
            comparisons.append(dict(name=name,species=species,cohort=cohort,case=case,control=control,kind=kind))
        runtime.write_table(workspace/'main/config/contrasts.tsv',comparisons)
        for sp in sorted({r['species'] for r in self.rows}):
            rows=[r for r in self.rows if r['species']==sp]
            m=self.group_matrix(rows,sp)
            m.columns=[json.loads(r['source_record_json'])['count_column'] for r in rows]
            m.to_csv(folder/(sp+'.fresh-counts.tsv'),sep='\t')
        self.execute(['Rscript',Path(__file__).with_name('merr-deseq2.R'),workspace,'fresh'])

    def ev(self):
        for species,frame in pd.DataFrame(self.rows).groupby('species',sort=False):
            rows=frame.to_dict('records');m=self.group_matrix(rows,species)
            assets=runtime.resolve_assets(self.study,self.c['references'][species],species)
            fmap={r['feature_id']:r for r in runtime.read_table(assets['feature_map'])}
            amap={r['feature_id']:r for r in runtime.read_table(assets['feature_author_map'])} if 'feature_author_map' in assets else {}
            grouped=collections.defaultdict(lambda:np.zeros(len(rows)))
            for fid,value in m.iterrows():
                info=fmap.get(fid,{})
                if fid in amap:name='author:'+amap[fid]['author_id']
                elif info.get('feature_class')=='miRNA':name='miRNA:'+info['display_name']
                elif info:name='rnacentral:'+info['feature_class']+'|'+info['display_name']
                else:raise ValueError(f'Counted EV feature absent from selected annotation: {fid}')
                grouped[name]+=value.to_numpy()
            gene=pd.DataFrame.from_dict(grouped,orient='index',columns=m.columns);gene.index.name='feature_id'
            if not np.allclose(gene.sum().to_numpy(),m.sum().to_numpy()):raise ValueError('EV feature-to-gene conservation failed')
            path=self.dest/(species+'.gene-counts.tsv');gene.to_csv(path,sep='\t')
            meta=self.dest/(species+'.samples.tsv');runtime.write_table(meta,rows)
            self.execute(['Rscript',self.source/'main/03-differential-compare/script/fit-edger.R',path,meta,self.dest/(species+'-edger')])

    def vegf(self):
        for species,frame in pd.DataFrame(self.rows).groupby('species',sort=False):
            rows=frame.to_dict('records');self.group_matrix(rows,species)
            meta=self.dest/(species+'.samples.tsv');runtime.write_table(meta,[dict(r,sample_id=r['sample']) for r in rows])
            assets=runtime.resolve_assets(self.study,self.c['references'][species],species)
            self.execute(['Rscript',Path(__file__).with_name('vegf-deseq2.R'),
                self.dest/(species+'.counts.tsv'),meta,assets['transcripts_metadata'],self.dest/(species+'-deseq2')])

    def analchem(self):
        species=list(dict.fromkeys(row['species'] for row in self.rows))
        if len(species)>1:
            # Class normalization is sample-local, but a cross-species union
            # injects absent reference IDs. Keep independent source matrices.
            import copy
            combined={name:[] for name in ['identified-rna-counts.tsv','rna-class-normalization.tsv','identification-summary.tsv']}
            for sp in species:
                child=copy.copy(self)
                child.rows=[row for row in self.rows if row['species']==sp]
                child.dest=self.dest/sp
                child.dest.mkdir(parents=True,exist_ok=True)
                child.analchem()
                matrix=pd.read_csv(child.dest/'identified-rna-counts.tsv',sep='\t').set_index('feature_id')
                for sample in matrix.columns:
                    combined['identified-rna-counts.tsv'].extend(
                        dict(species=sp,sample=sample,feature_id=feature,count=float(count))
                        for feature,count in matrix[sample].items())
                for name in ['rna-class-normalization.tsv','identification-summary.tsv']:
                    combined[name].extend(dict(species=sp,**row) for row in runtime.read_table(child.dest/name))
            for name,records in combined.items():
                if records:runtime.write_table(self.dest/name,records)
                else:raise ValueError('No species-local AnalChem output: '+name)
            return
        obsolete=self.dest/'identified-rna-rpm.tsv'
        if obsolete.is_file():
            archive=self.out/'data/obsolete-normalization/identified-rna-rpm.tsv'
            archive.parent.mkdir(parents=True,exist_ok=True)
            if archive.exists():raise FileExistsError(archive)
            obsolete.replace(archive)
        matrix=self.group_matrix(self.rows,'rna')
        matrix.to_csv(self.dest/'identified-rna-counts.tsv',sep='\t')
        total=matrix.sum(axis=0)
        normalized=[]
        for row in self.rows:
            assets=runtime.resolve_assets(self.study,self.c['references'][row['species']],row['species'])
            lengths={}
            for r in runtime.read_table(assets['blast_metadata']):
                key=r['rna_class']+'|'+r['canonical_id'];length=int(r['length'])
                if key in lengths and lengths[key]!=length:raise ValueError('Inconsistent full reference lengths: '+key)
                lengths[key]=length
            name=None;sequence=[]
            with Path(assets['mature']).open() as handle:
                for line in handle:
                    if line.startswith('>'):
                        if name is not None:lengths['miRNA|'+name]=len(''.join(sequence))
                        name=line[1:].split()[0];sequence=[]
                    else:sequence.append(line.strip())
                if name is not None:lengths['miRNA|'+name]=len(''.join(sequence))
            for kind in ['miRNA','snoRNA','tRNA']:
                values=matrix.loc[[str(x).startswith(kind+'|') for x in matrix.index],row['sample']]
                if any(x not in lengths or lengths[x]<=0 for x in values.index):
                    raise ValueError('Counted RNA lacks a positive full-reference length')
                class_total=float(values.sum());rpk_total=sum(v/lengths[k] for k,v in values.items())
                for key,count in values.items():
                    normalized.append(dict(sample=row['sample'],condition=row['condition'],rna_class=kind,
                        reference_id=key.split('|',1)[1],count=count,length=lengths[key],
                        class_count_total=class_total,
                        class_TPM=count/lengths[key]/rpk_total*1e6 if rpk_total else 0,
                        class_CPM=count/class_total*1e6 if class_total else 0,
                        class_RPKM=count/lengths[key]/class_total*1e9 if class_total else 0))
        runtime.write_table(self.dest/'rna-class-normalization.tsv',normalized,
            ['sample','condition','rna_class','reference_id','count','length','class_count_total','class_TPM','class_CPM','class_RPKM'])
        runtime.write_table(self.dest/'identification-summary.tsv',[
            {'sample':r['sample'],'condition':r['condition'],'detected_ids':int((matrix[r['sample']]>0).sum()),
             'sum_independently_quantified_class_counts':float(total[r['sample']]),
             'replication':r['replicate']} for r in self.rows])

    def cell24(self):
        module = runtime.load_module(Path(__file__).with_name('cell24-analysis.py'), 'cell24_analysis')
        module.analyze(self, runtime)

    def ont(self):
        for species,frame in pd.DataFrame(self.rows).groupby('species',sort=False):
            rows=frame.to_dict('records');folder=self.dest/species;folder.mkdir(exist_ok=True)
            assets=runtime.resolve_assets(self.study,self.c['references'][species],species)
            annotation=pd.read_csv(assets['tx2gene'],sep='\t',dtype=str).set_index('transcript_id')
            if not annotation.index.is_unique:raise ValueError('Duplicate reference transcript IDs')
            matrices={}
            for measure,column in [('numreads','NumReads'),('tpm','TPM')]:
                columns=[]
                for row in rows:
                    tab=pd.read_csv(self.out/'samples'/row['sample']/'salmon/quant.sf',sep='\t')
                    tab['Name']=tab['Name'].str.split('|',regex=False).str[0]
                    if tab.Name.duplicated().any():raise ValueError('Nonunique ONT transcript IDs after source pipe parsing')
                    columns.append(tab.set_index('Name')[column].rename(row['sample']))
                values=pd.concat(columns,axis=1).fillna(0)
                missing=values.index.difference(annotation.index)
                if len(missing):raise ValueError(f'ONT transcripts absent from selected reference metadata: {missing[:5].tolist()}')
                meta=annotation.loc[values.index]
                tx=values.copy();tx.insert(0,'gene_name',meta.gene_name.to_numpy());tx.insert(0,'gene_id',meta.gene_id.to_numpy())
                tx.index.name='feature_id';tx.to_csv(folder/f'transcript_{measure}.tsv',sep='\t',float_format='%.6f')
                genes=values.groupby(meta.gene_id.to_numpy(),sort=True).sum()
                names=meta.drop_duplicates('gene_id').set_index('gene_id').gene_name.reindex(genes.index)
                gene=genes.copy();gene.insert(0,'gene_name',names.to_numpy());gene.index.name='feature_id'
                gene.to_csv(folder/('gene_numreads.tsv' if measure=='numreads' else 'gene_tpm_sum.tsv'),sep='\t',float_format='%.6f')
                if not np.allclose(genes.sum().to_numpy(),values.sum().to_numpy(),rtol=1e-10,atol=1e-5):
                    raise ValueError('ONT transcript-to-gene count conservation failed')
                if measure=='numreads':
                    labels=genes.groupby(names.to_numpy(),sort=True).sum();labels.index.name='feature_id'
                    labels.insert(0,'gene_name',labels.index)
                    labels.to_csv(folder/'label_numreads.tsv',sep='\t',float_format='%.6f')
                    matrices['genes']=len(genes);matrices['transcripts']=len(values)
            manifest=[]
            for row in rows:
                original=json.loads(row['source_record_json'])
                original.update(run_accession=row['sample'],cell_material=row['cohort'],label_capture=row['condition'])
                manifest.append(original)
            samples=folder/'samples.tsv';runtime.write_table(samples,manifest)
            self.execute(['Rscript',Path(__file__).with_name('ont-edger.R'),samples,folder/'transcript_numreads.tsv',
                          folder/'gene_numreads.tsv',folder/'edger'])
            runtime.save_json(folder/'aggregation.json',dict(matrices,reference=self.c['references'][species],
                tx2gene=assets['tx2gene'],sample_order=[r['sample'] for r in rows],count_conservation=True))

    def rpal(self):
        workspace=self.dest/'source-layout'
        manifests=[];references=[]
        for row in self.rows:
            original=json.loads(row['source_record_json'])
            original.update(library_name=row['sample'],species=row['species'],
                            experiment_group=row['cohort'],condition=row['condition'],replicate=row['replicate'])
            manifests.append(original)
        runtime.write_table(workspace/'main/config/GSE308686_sample_manifest.tsv',manifests)
        for species,frame in pd.DataFrame(self.rows).groupby('species',sort=False):
            rows=frame.to_dict('records');matrix=self.group_matrix(rows,species)
            folder=workspace/'main/02-align-quantify/result';folder.mkdir(parents=True,exist_ok=True)
            matrix.to_csv(folder/f'count-matrix-{species}.csv.gz',compression='gzip')
            assets=runtime.resolve_assets(self.study,self.c['references'][species],species)
            rrna=workspace/'main/config'/(species+'.long-rrna.tsv')
            runtime.write_table(rrna,long_rrna_annotation(assets),['transcript_id','family','source'])
            references.append(dict(species=species,transcript_family=assets['transcript_family'],
                                   long_rrna_ids=str(rrna)))
        runtime.write_table(workspace/'main/config/reference-assets.tsv',references)
        self.execute(['Rscript',Path(__file__).with_name('rpal-enrichment.R'),workspace,'raw','enrichment'])
        sites=runtime.load_module(Path(__file__).with_name('rpal-sites.py'),'rpal_sites')
        sites.run(self)

    def cell21(self):
        module=runtime.load_module(Path(__file__).with_name('cell21-analysis.py'),'cell21_analysis')
        module.analyze(self)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--samples',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cell24-settings',type=Path,help='Cell24 identification settings JSON; affects cohort identification only')
    args=parser.parse_args();config=json.loads(args.config.read_text())
    if args.cell24_settings:
        if config['study']!='24-Cell-rerun-GSE224128':parser.error('--cell24-settings is specific to Cell24')
        config['cell24_identification']=json.loads(args.cell24_settings.read_text())
    Cohort(config,args.samples,args.output).run()

import web_replicates

if __name__=='__main__':main()
