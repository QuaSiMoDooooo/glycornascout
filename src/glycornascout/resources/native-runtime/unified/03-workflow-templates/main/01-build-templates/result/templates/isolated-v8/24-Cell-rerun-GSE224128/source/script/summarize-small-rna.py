#!/usr/bin/env python3
# Purpose: Summarize weighted alignments, reproduce RPM/Fisher/BH, and compare GEO/S2
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import collections
import concurrent.futures
import csv
import json
import pathlib
import re
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, pearsonr, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
SAMPLES=['HoxB8_Input','HoxB8_Bio','HoxB8_WGA','DiffHoxB8_Input','DiffHoxB8_Bio','DiffHoxB8_WGA','DiffHoxB8_BioPNG','pMN_Input','pMN_WGA']
PAIRS=[('HoxB8_Input','HoxB8_Bio'),('HoxB8_Input','HoxB8_WGA'),('DiffHoxB8_Input','DiffHoxB8_Bio'),('DiffHoxB8_Input','DiffHoxB8_WGA'),('DiffHoxB8_Input','DiffHoxB8_BioPNG'),('pMN_Input','pMN_WGA')]
def parse_sample(sample):
    out=ROOT/'data'/f'{sample}.mapped.tsv'
    summary=collections.Counter()
    with out.open('w') as dest:
        dest.write('ReadSeq\tcount\tstage\tRNAname\tRNAtype\tStart\tEnd\tReverseStrand\tNumOfMatch\n')
        for stage in ['ncrna','genome']:
            last=None;first=None;matches=0
            def emit(first,matches):
                if first is None:return
                p=first;count=int(p[0].rsplit('_x',1)[1]);flag=int(p[1]);seq=p[9]
                if flag&16:seq=seq.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
                name=re.sub(r'__locus\d+$','',p[2]);typ=name.split('__')[0] if stage=='ncrna' else 'Genome'
                dest.write('\t'.join(map(str,[seq,count,stage,name,typ,int(p[3]),int(p[3])+len(seq)-1,int(bool(flag&16)),matches]))+'\n')
                summary[stage]+=count;summary['mapped_unique']+=1;summary['type_'+typ]+=count
            with (ROOT/'data'/f'{sample}.{stage}.sam').open() as f:
                for line in f:
                    if line.startswith('@'):continue
                    p=line.rstrip().split('\t');qname=p[0]
                    if qname!=last:
                        emit(first,matches);first=None;matches=0;last=qname
                    if int(p[1])&4:continue
                    matches+=1
                    if first is None:first=p
                emit(first,matches)
    seen=set()
    with (ROOT/'data'/f'{sample}.adapters.bwt').open() as f:
        for line in f:
            q=line.split('\t',1)[0]
            if q not in seen:summary['adapter_reads']+=int(q.rsplit('_x',1)[1]);seen.add(q)
    summary['sample']=sample;summary['total_mapped']=summary['ncrna']+summary['genome']
    with (ROOT/'data'/f'{sample}.unmapped.fa').open() as f:
        while h:=f.readline():
            f.readline();summary['unmapped_reads']+=int(h.rsplit('_x',1)[1])
    with (ROOT/'result'/f'{sample}.preprocess.tsv').open() as f:
        prep={r['metric']:int(r['value']) for r in csv.DictReader(f,delimiter='\t')}
    summary['retained_reads']=prep['retained_reads']
    assert summary['total_mapped']+summary['unmapped_reads']+summary['adapter_reads']==summary['retained_reads'], f'{sample}: reads not conserved'
    return dict(summary)
def bh(p):
    n=len(p);order=np.argsort(p,kind='stable');q=np.empty(n)
    q[order]=np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1].clip(0,1)
    return q
def main():
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:summary=list(pool.map(parse_sample,SAMPLES))
    qc=pd.DataFrame(summary).fillna(0).set_index('sample');qc.to_csv(ROOT/'result/small-rna-mapping-qc.tsv',sep='\t')
    # Any total >100 over nine samples must contain at least one count >=12.
    candidates=set()
    for sample in SAMPLES:
        with (ROOT/'data'/f'{sample}.mapped.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if int(r['count'])>=12:candidates.add(r['ReadSeq'])
    counts={s:np.zeros(9,dtype=np.int64) for s in candidates};annotations={}
    for i,sample in enumerate(SAMPLES):
        with (ROOT/'data'/f'{sample}.mapped.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                seq=r['ReadSeq']
                if seq in counts:
                    counts[seq][i]=max(counts[seq][i],int(r['count']))
                    if seq not in annotations or (annotations[seq]['stage']=='genome' and r['stage']=='ncrna'):annotations[seq]=r
    seqs=sorted(s for s,c in counts.items() if c.sum()>100)
    raw=pd.DataFrame([counts[s] for s in seqs],index=seqs,columns=SAMPLES);raw.index.name='ReadSeq'
    raw.to_csv(ROOT/'result/small-rna-raw-counts.tsv.gz',sep='\t')
    norm=raw.div(qc.loc[SAMPLES,'total_mapped'],axis=1)*1e6
    anno=pd.DataFrame([annotations[s] for s in seqs]).set_index('ReadSeq').drop(columns=['count'])
    norm=anno.join(norm)
    calls=[]
    for inp,pur in PAIRS:
        a=raw[pur].to_numpy();c=raw[inp].to_numpy();nt=int(qc.loc[pur,'total_mapped']);ni=int(qc.loc[inp,'total_mapped'])
        p=hypergeom.sf(a-1,nt+ni,a+c,nt);fdr=bh(p)
        ratio=np.divide(norm[pur],norm[inp],out=np.full(len(norm),np.inf),where=norm[inp].to_numpy()!=0)
        ratio[(norm[inp]==0)&(norm[pur]==0)]=np.nan
        norm[pur+'_P']=p;norm[pur+'_FDR']=fdr;norm[pur+'_fold']=ratio;norm[pur+'_Enriched']=(fdr<.05)&(ratio>=4)
        for seq in norm.index[norm[pur+'_Enriched']]:calls.append({'ReadSeq':seq,'comparison':pur,'RPM':norm.loc[seq,pur],'input_RPM':norm.loc[seq,inp],'fold':norm.loc[seq,pur+'_fold'],'FDR':norm.loc[seq,pur+'_FDR']})
    norm.to_csv(ROOT/'result/small-rna-normalized-and-tests.tsv.gz',sep='\t')
    pd.DataFrame(calls).to_csv(ROOT/'result/glycorna-enriched-by-comparison.tsv',sep='\t',index=False)
    norm.loc[norm.index.isin({x['ReadSeq'] for x in calls})].to_csv(ROOT/'result/glycorna-enriched-union.tsv',sep='\t')
    for label,chosen in [('union',{x['ReadSeq'] for x in calls}),('pmn-wga',{x['ReadSeq'] for x in calls if x['comparison']=='pMN_WGA'})]:
        with (ROOT/'result'/f'glycorna-enriched-{label}.fasta').open('w') as f:
            for i,seq in enumerate(sorted(chosen),1):f.write('>isoform_'+str(i)+' RNAname='+str(norm.loc[seq,'RNAname'])+' RNAtype='+str(norm.loc[seq,'RNAtype'])+'\n'+seq+'\n')
    geo=pd.read_csv(SOURCE/'GSE224128/processed/GSE224128_Mouse_nonmiR_isoform_Normalized_Unique_Seq_summary_f100.txt.gz',sep='\t').set_index('ReadSeq')
    overlap=geo.index.intersection(norm.index);metrics=[]
    fig,axes=plt.subplots(3,3,figsize=(12,11))
    for sample,ax in zip(SAMPLES,axes.flat):
        x=geo.loc[overlap,sample].to_numpy();y=norm.loc[overlap,sample].to_numpy();lx=np.log2(x+1);ly=np.log2(y+1)
        metrics.append({'sample':sample,'author_sequences':len(geo),'rerun_sequences':len(norm),'shared_sequences':len(overlap),'author_recall':len(overlap)/len(geo),'RPM_pearson':pearsonr(x,y).statistic,'log2_RPM_pearson':pearsonr(lx,ly).statistic,'RPM_spearman':spearmanr(x,y).statistic,'RPM_least_squares_scale':float(np.dot(x,y)/np.dot(x,x)),'median_absolute_RPM_error':np.median(abs(x-y)),'max_absolute_RPM_error':max(abs(x-y)),'cells_within_0.0001_RPM':int(np.sum(abs(x-y)<=.0001))})
        ax.scatter(lx,ly,s=2,c='#83639f',alpha=.3);ax.plot([0,20],[0,20],color='#ea7827');ax.set_title(sample);ax.set_xlabel('Author log2(RPM+1)');ax.set_ylabel('Rerun log2(RPM+1)')
    fig.tight_layout();fig.savefig(ROOT/'figure/small-rna-author-rpm.png',dpi=160);plt.close(fig)
    pd.DataFrame(metrics).to_csv(ROOT/'result/small-rna-geo-comparison.tsv',sep='\t',index=False)
    s2=pd.read_csv(SOURCE/'author-results/table-s2-all-sequence-isoforms.tsv',sep='\t').set_index('ReadSeq')
    s2.join(norm[SAMPLES+[p+suffix for i,p in PAIRS for suffix in ['_P','_FDR','_fold','_Enriched']]].rename(columns=lambda c:'rerun_'+c),how='left').to_csv(ROOT/'result/s2-per-sequence-comparison.tsv',sep='\t')
    comparisons=[];uniona=set();unionr=set()
    for inp,pur in PAIRS:
        col=pur.replace('pMN','PMN');a=set(s2.index[pd.to_numeric(s2[col+'_Enriched'],errors='coerce')==1]);r=set(norm.index[norm[pur+'_Enriched']]);rs=r&set(s2.index)
        uniona|=a;unionr|=rs
        comparisons.append({'comparison':pur,'author_S2_calls':len(a),'rerun_all_calls':len(r),'rerun_S2_calls':len(rs),'intersection':len(a&rs),'recall':len(a&rs)/len(a),'precision':len(a&rs)/len(rs) if rs else 0,'jaccard':len(a&rs)/len(a|rs)})
    comparisons.append({'comparison':'union_S2','author_S2_calls':len(uniona),'rerun_all_calls':len({x['ReadSeq'] for x in calls}),'rerun_S2_calls':len(unionr),'intersection':len(uniona&unionr),'recall':len(uniona&unionr)/len(uniona),'precision':len(uniona&unionr)/len(unionr),'jaccard':len(uniona&unionr)/len(uniona|unionr)})
    pd.DataFrame(comparisons).to_csv(ROOT/'result/small-rna-s2-call-comparison.tsv',sep='\t',index=False)
    disagreements=[]
    for inp,pur in PAIRS:
        col=pur.replace('pMN','PMN');inputcol=inp.replace('pMN','PMN')
        for seq,row in s2.iterrows():
            flag=pd.to_numeric(row[col+'_Enriched'],errors='coerce')
            new=bool(norm.loc[seq,pur+'_Enriched']) if seq in norm.index else False
            if pd.isna(flag) or bool(flag)!=new:
                disagreements.append({'ReadSeq':seq,'comparison':col,'author_flag':row[col+'_Enriched'],'rerun_flag':int(new),'input_RPM':row[inputcol],'purified_RPM':row[col]})
    pd.DataFrame(disagreements).to_csv(ROOT/'result/s2-call-disagreements.tsv',sep='\t',index=False)

    missing=geo.loc[~geo.index.isin(norm.index)];missing.to_csv(ROOT/'result/author-sequences-missing.tsv',sep='\t')
    key=['TCTTAGATCGATGTGGTGCTC','CTCTTAGATCGATGTGGTGCTC'];norm.loc[key].to_csv(ROOT/'result/45s-key-isoforms.tsv',sep='\t')
    report={'rerun_sequences':len(norm),'author_sequences':len(geo),'shared_sequences':len(overlap),'rerun_glycorna_union':len({x['ReadSeq'] for x in calls}),'S2_sequence_recovery':int(s2.index.isin(norm.index).sum()),'45s_PMN_WGA_percent':float(norm.loc[key,'pMN_WGA'].sum()/10000)}
    (ROOT/'result/small-rna-summary.json').write_text(json.dumps(report,indent=2));print(report)
if __name__=='__main__':main()
