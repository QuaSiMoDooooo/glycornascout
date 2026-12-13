#!/usr/bin/env python3
# Purpose: Execute source paired rPAL site identification on selected original libraries
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30

import collections
import gzip
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


HEM={'AML2','AML3','Molm13','Jurkat','Jeko1','Nalm6'}
NONHEM={'HeLa','293T','A549','Huh7','DiFi','LPS853','LN308'}


def memberships(rows):
    groups=collections.OrderedDict()
    for row in rows:
        if row['condition'] not in {'IP','Input'}:continue
        original=json.loads(row['source_record_json'])
        explicit=original.get('variant_super_group','')
        if row['species']=='human' and row['cohort'] in HEM|NONHEM:
            supergroup='hematopoietic' if row['cohort'] in HEM else 'non-hematopoietic'
            if explicit and explicit!=supergroup:
                raise ValueError('Explicit variant supergroup conflicts with source cellular design')
        elif explicit:
            if explicit not in {'hematopoietic','non-hematopoietic'}:
                raise ValueError('Unsupported rPAL source variant supergroup: '+explicit)
            supergroup=explicit
        else:
            continue
        groups.setdefault((row['species'],supergroup),[]).append(row)
    for key,selected in groups.items():
        pairs=collections.defaultdict(dict)
        for row in selected:
            pair=(row['cohort'],row['replicate'])
            if row['condition'] in pairs[pair]:raise ValueError('Duplicate rPAL biological pair condition')
            pairs[pair][row['condition']]=row['sample']
        if any(set(conditions)!={'IP','Input'} for conditions in pairs.values()):
            raise ValueError('Missing original rPAL IP/Input pair in '+str(key))
    return groups


def read_pileup(path,row,supergroup,excluded):
    records=[]
    with gzip.open(path,'rt') as handle:
        if next(handle).rstrip().split('\t')[:3]!=['chr','pos','ref_base']:
            raise ValueError('Unexpected original cpup schema')
        for line in handle:
            fields=line.rstrip().split('\t')
            if len(fields)!=4:raise ValueError('Invalid cpup row')
            chrom,pos,ref,packed=fields
            values=np.fromstring(packed,sep=',',dtype=np.int64)
            if len(values)!=19 or (values<0).any() or int(pos)<1:
                raise ValueError('Invalid cpup counts or coordinate')
            if chrom in excluded:continue
            depth,a,c,g,t,n,skip,gap,ins,deletion=values[:10]
            sgid=int(skip+gap+ins+deletion)
            mismatch=int(a+c+g+t-{'A':a,'C':c,'G':g,'T':t}.get(ref,0))
            records.append((chrom+'_'+pos,int(depth),sgid,mismatch+sgid,ref))
    frame=pd.DataFrame(records,columns=['chr_pos','depth_raw','SGID','total_variant','ref_base'])
    frame['condition']=row['condition']
    frame['pair_id']=row['cohort']+'_'+row['replicate']
    frame['super_group']=supergroup
    frame['sample']=row['sample']
    if frame.chr_pos.duplicated().any():raise ValueError('Duplicate cpup transcript position')
    return frame


def paired_matrices(combined,test):
    """The source empirical logits, clipping, weights and coverage rules unchanged."""
    combined=combined.groupby(['chr_pos','pair_id','condition'],sort=False)[['depth_raw','SGID','total_variant']].sum()
    wide=combined.unstack('condition',fill_value=0)
    kcol,ncol,min_pairs=('total_variant','depth_raw',4) if test=='total' else ('SGID','total_variant',2)
    for column in ['Input','IP']:
        if (ncol,column) not in wide.columns:raise ValueError('Missing source Input/IP condition')
    ki=np.minimum(wide[(kcol,'Input')],wide[(ncol,'Input')])
    kp=np.minimum(wide[(kcol,'IP')],wide[(ncol,'IP')])
    ni,np_=wide[(ncol,'Input')],wide[(ncol,'IP')]
    keep=((ni>=20)&(np_>=20)) if test=='total' else ((ni>0)&(np_>0))
    ki,kp,ni,np_=[value[keep] for value in [ki,kp,ni,np_]]
    delta=np.log((kp+.5)/(np_-kp+.5))-np.log((ki+.5)/(ni-ki+.5))
    pi,pp=(ki+.5)/(ni+1),(kp+.5)/(np_+1)
    weight=(np.maximum(ni*pi*(1-pi),1e-6)+np.maximum(np_*pp*(1-pp),1e-6))/2
    d=delta.unstack('pair_id')
    w=weight.unstack('pair_id').reindex(index=d.index,columns=d.columns)
    enough=w.gt(0).sum(axis=1)>=min_pairs
    d,w=d.loc[enough].fillna(0),w.loc[enough].fillna(0)
    if not np.isfinite(d.to_numpy()).all() or not np.isfinite(w.to_numpy()).all():
        raise ValueError('Nonfinite rPAL source variant matrix')
    return d,w,min_pairs


def selected_transcript_fasta(assets):
    selected=assets.get('transcripts')
    if not selected:
        raise FileNotFoundError('rPAL reference manifest has no selected transcripts FASTA')
    fasta=Path(selected)
    fai=Path(str(fasta)+'.fai')
    if not fasta.is_file() or not fai.is_file():
        raise FileNotFoundError('rPAL sites require the selected transcript FASTA and existing FAI: '+str(fasta))
    return fasta


def run(cohort):
    rt=cohort_runtime(cohort)
    groups=memberships(cohort.rows)
    base=cohort.dest/'site-identification'
    base.mkdir(parents=True,exist_ok=True)
    status=[]
    source=rt.load_module(cohort.source/'main/03-differential-compare/script/prepare-variant-matrices.py','rpal_source_variant_definitions')
    for (species,supergroup),rows in groups.items():
        folder=base/species
        pileups=folder/'pileup'
        pileups.mkdir(parents=True,exist_ok=True)
        assets=rt.resolve_assets(cohort.study,cohort.c['references'][species],species)
        fasta=selected_transcript_fasta(assets)
        exclusions=source.LONG_RRNA if species=='human' else {r['transcript_id'] for r in
            rt.read_table(cohort.dest/'source-layout/main/config'/(species+'.long-rrna.tsv'))}
        frames=[]
        for row in rows:
            target=pileups/(row['sample']+'.cpup.tsv.gz')
            bam=cohort.out/'samples'/row['sample']/'hard.coord.bam'
            if not bam.is_file() or not Path(str(bam)+'.bai').is_file():
                raise FileNotFoundError('Missing actual hard-assigned rPAL BAM/BAI: '+str(bam))
            runner=rt.Runner(cohort.c,row,cohort.out,1)
            commands=[['samtools','mpileup',*cohort.c['parameters']['mpileup'],'-f',fasta,bam],
                      [Path(cohort.c['project_root'])/'bin/rpal-cpup-source/cpup'],['pigz','-n','-p','1','-c']]
            runner.pipeline(commands,stdout=target)
            cohort.commands.extend(runner.commands)
            frames.append(read_pileup(target,row,supergroup,exclusions))
        combined=pd.concat(frames,ignore_index=True)
        if combined.empty:raise ValueError('No retained rPAL original pileup site in '+str((species,supergroup)))
        refs=combined[['chr_pos','ref_base']].drop_duplicates()
        if refs.chr_pos.duplicated().any():raise ValueError('Conflicting rPAL reference base across original paired libraries')
        refs.to_csv(folder/(supergroup+'.site-reference.csv.gz'),index=False,compression='gzip')
        matrices=folder/'matrices'
        matrices.mkdir(exist_ok=True)
        summaries=[]
        for test in ['total','sgidshare']:
            delta,weight,minimum=paired_matrices(combined,test)
            stem=supergroup+'.'+test
            delta.to_csv(matrices/(stem+'.delta.csv.gz'),index_label='chr_pos',compression='gzip')
            weight.to_csv(matrices/(stem+'.weight.csv.gz'),index_label='chr_pos',compression='gzip')
            summaries.append(dict(species=species,super_group=supergroup,test=test,sites=len(delta),
                                  pairs=len(delta.columns),min_pairs=minimum))
        rt.save_json(folder/(supergroup+'.matrices.json'),summaries)
        cohort.execute(['Rscript',Path(__file__).with_name('rpal-sites.R'),matrices,folder/'results',supergroup])
        status.extend(summaries)
    rt.save_json(base/'summary.json',dict(groups=status,scope='source human cellular supergroups; other species only with explicit source variant_super_group',
                                        actual_original_bams=True,read_depth_subsampling=False))


def cohort_runtime(cohort):
    # Resolve the same shared/deployed runtime as the parent cohort, without a new environment.
    import importlib.util
    spec=importlib.util.spec_from_file_location('rpal_site_runtime',Path(__file__).with_name('workflow-runtime.py'))
    runtime=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runtime)
    return runtime
