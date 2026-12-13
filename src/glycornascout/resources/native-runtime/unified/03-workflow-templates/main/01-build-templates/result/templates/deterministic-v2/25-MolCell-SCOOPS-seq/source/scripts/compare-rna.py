#!/usr/bin/env python3
# Purpose: Independently normalize RNA counts and compare all transcripts to published tables
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json,gzip,logging,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
SAMPLES=['Input_WT_rep1','Input_WT_rep2','Input_KO_rep1','Input_KO_rep2','SCOOPS_WT_rep1','SCOOPS_WT_rep2','SCOOPS_KO_rep1','SCOOPS_KO_rep2']
def background(a):
    s=a[:,4:];wt=s[:,:2].mean(axis=1);ko=s[:,2:].mean(axis=1)
    mask=(wt<ko/2)&(s>=32).all(axis=1)
    if not mask.any():raise ValueError('No background transcript satisfies all-library threshold and WT/KO fold change')
    b=s[mask];sf=np.median(b/np.exp(np.log(b).mean(axis=1))[:,None],axis=0)
    n=s/sf
    with np.errstate(divide='ignore'):fc=np.log2(n[:,:2].mean(axis=1)/(n[:,2:].mean(axis=1)+1))
    return mask,sf,n,fc
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--normalization',choices=['rpm','author-recovered'],default='rpm');args=parser.parse_args()
    out=ROOT/('results/rna-comparison' if args.normalization=='rpm' else 'results/rna-author-recovered');out.mkdir(parents=True,exist_ok=True)
    author=np.load(ROOT/'work/author-s5.npz');a=author['rpm'];ids=author['ids'];names=author['names']
    am,af,an,afc=background(a)
    published_sf=np.array([.7017638266141369,.4993167238074445,1.598988377588417,2.2676467114763117])
    assert np.allclose(af,published_sf,rtol=1e-13)
    candidate=pd.read_csv(RAW/'author-results/author-hepRNA-candidates.tsv',sep=chr(9))
    cids=set(candidate['transcript_id.version'] if 'transcript_id.version' in candidate else candidate.iloc[:,0])
    assert set(ids[(afc>2)&(an[:,:2]>32).all(axis=1)])==cids, 'Author S6 selection reconstruction failed'
    header={}
    with gzip.open(RAW/'reference/gencode.v47.transcripts.fa.gz','rt') as f:
        for l in f:
            if l.startswith('>'):
                parts=l[1:].strip().split('|');header[parts[0]]=parts
    count=[];metrics=[];qids=None
    for i in range(8):
        sid='ERR'+str(14836181+i);p=ROOT/'results/rna-quant'/sid
        q=pd.read_csv(p/'abundance.tsv',sep=chr(9));q['id']=q.target_id.str.split('|').str[0]
        if qids is None:qids=q.id.tolist()
        assert q.id.tolist()==qids
        count.append(q.est_counts.values)
        info=json.loads((p/'run_info.json').read_text());info.update(sample=SAMPLES[i],run=sid);metrics.append(info)
    counts=np.array(count).T
    if args.normalization=='rpm':
        rpm=counts/counts.sum(axis=0)*1e6;library_factors=counts.sum(axis=0)/1e6
    else:
        rounded=np.round(counts);valid=(rounded>0).all(axis=1);logs=np.log(rounded[valid]);library_factors=np.exp(np.median(logs-logs.mean(axis=1)[:,None],axis=0));rpm=rounded/library_factors
        pd.DataFrame({'sample':SAMPLES,'independently_inferred_library_size_factor':library_factors,'author_factor_recovered_from_grid':[1/a[a[:,i]>0,i].min() for i in range(8)]}).to_csv(out/'library-size-factors.tsv',sep=chr(9),index=False)
    measure='RPM' if args.normalization=='rpm' else 'S5_normalized_count'
    base=pd.DataFrame({'transcript_id':qids,'transcript_name':[header[x][4] for x in qids],'gene_id':[header[x][1] for x in qids],'gene_name':[header[x][5] for x in qids],'biotype':[header[x][7] for x in qids]})
    for i,s in enumerate(SAMPLES):base['count__'+s]=counts[:,i];base[measure+'__'+s]=rpm[:,i]
    bm,sf,n,fc=background(rpm);hc=(fc>2)&(n[:,:2]>32).all(axis=1);base['background']=bm;base['log2FC']=fc;base['high_confidence_FC_only']=fc>2;base['high_confidence']=hc
    for i,s in enumerate(SAMPLES[4:]):base['background_corrected_'+measure+'__'+s]=n[:,i]
    base.to_csv(out/'transcript-quantification.tsv.gz',sep=chr(9),index=False)
    base.loc[hc].sort_values('log2FC',ascending=False).to_csv(out/'hepRNA-candidates.tsv',sep=chr(9),index=False)
    lookup=pd.Index(qids);ix=lookup.get_indexer(ids);assert (ix>=0).all();r=rpm[ix]
    correlations=[]
    fig,axes=plt.subplots(2,4,figsize=(16,8))
    for i,(s,ax) in enumerate(zip(SAMPLES,axes.flat)):
        x=np.log2(a[:,i]+1);y=np.log2(r[:,i]+1);ratio=np.median(a[a[:,i]>0,i]/r[a[:,i]>0,i].clip(1e-300))
        correlations.append({'sample':s,'pearson_log2_abundance':pearsonr(x,y).statistic,'spearman_abundance':spearmanr(a[:,i],r[:,i]).statistic,'author_S5_column_sum':a[:,i].sum(),'reproduction_abundance_sum_all_reference':rpm[:,i].sum(),'pearson_log2_rounded_count':pearsonr(np.log2(np.round(a[:,i]/a[a[:,i]>0,i].min())+1),np.log2(np.round(counts[ix,i])+1)).statistic,'fraction_rounded_counts_exact':float(np.mean(np.round(a[:,i]/a[a[:,i]>0,i].min())==np.round(counts[ix,i]))),'median_author_over_reproduced':ratio})
        ax.hexbin(x,y,gridsize=65,mincnt=1,cmap='Blues');ax.set_title(s);ax.set_xlabel('Author log2(S5 abundance+1)');ax.set_ylabel('Reproduced log2('+measure+'+1)')
    fig.tight_layout();fig.savefig(out/'rpm-comparison.png',dpi=170);plt.close(fig)
    pd.DataFrame(correlations).to_csv(out/'rpm-correlations.tsv',sep=chr(9),index=False)
    ccol=next((c for c in candidate.columns if 'transcript_id' in c),None)
    if ccol is None:raise ValueError(candidate.columns.tolist())
    cids=set(candidate[ccol]);new=set(base.loc[hc,'transcript_id']);shared=cids&new
    union=cids|new;cmp=base.loc[base.transcript_id.isin(union),['transcript_id','transcript_name','gene_name','biotype','log2FC','high_confidence']].copy();cmp['author_candidate']=cmp.transcript_id.isin(cids);cmp['category']=np.select([cmp.author_candidate&cmp.high_confidence,cmp.author_candidate],['shared','author_only'],default='reproduction_only')
    cmp['author_log2FC']=cmp.transcript_id.map(pd.Series(afc,index=ids));cmp['author_min_corrected_WT']=cmp.transcript_id.map(pd.Series(an[:,:2].min(axis=1),index=ids));cmp['reproduction_min_corrected_WT']=n[cmp.index,:2].min(axis=1)
    cmp['reproduction_failed_FC']=cmp.log2FC<=2;cmp['reproduction_failed_WT']=cmp.reproduction_min_corrected_WT<=32
    cmp.to_csv(out/'candidate-comparison.tsv',sep=chr(9),index=False)
    allcmp=pd.DataFrame({'transcript_id':ids,'transcript_name':names,'author_log2FC':afc,'reproduction_log2FC':fc[ix]});allcmp.to_csv(out/'fold-change-comparison.tsv.gz',sep=chr(9),index=False)
    pd.DataFrame({'sample':SAMPLES[4:],'author_factor':published_sf,'recomputed_author_factor':af,'reproduction_factor':sf,'relative_factor_difference':sf/published_sf-1}).to_csv(out/'background-scaling.tsv',sep=chr(9),index=False)
    pd.DataFrame(metrics).to_csv(out/'kallisto-qc.tsv',sep=chr(9),index=False)
    summary={'normalization':args.normalization,'library_factors':library_factors.tolist(),'author_transcripts':len(ids),'reference_transcripts':len(qids),'author_candidates':len(cids),'reproduction_candidates':len(new),'shared_candidates':len(shared),'recall':len(shared)/len(cids),'precision':len(shared)/len(new) if new else 0.0,'jaccard':len(shared)/len(union),'author_background_transcripts':int(am.sum()),'reproduction_background_transcripts':int(bm.sum()),'author_factors_exactly_recovered':True,'author_snoRNA_candidates':int(((base.biotype=='snoRNA')&base.transcript_id.isin(cids)).sum()),'reproduction_snoRNA_candidates':int(((base.biotype=='snoRNA')&hc).sum()),'rna_libraries_completed':len(metrics),'reproduction_candidate_genes':int(base.loc[hc,'gene_id'].nunique()),'reproduction_SNORD_candidates':int((hc&base.transcript_name.str.startswith('SNORD')).sum()),'reproduction_SNORA_candidates':int((hc&base.transcript_name.str.startswith('SNORA')).sum()),'shared_snoRNA_candidates':int(((base.biotype=='snoRNA')&hc&base.transcript_id.isin(cids)).sum()),'FC_only_candidates':int((fc>2).sum()),'author_only_candidates':len(cids-new),'reproduction_only_candidates':len(new-cids),'author_only_failed_FC':int(((cmp.category=='author_only')&cmp.reproduction_failed_FC).sum()),'author_only_failed_WT':int(((cmp.category=='author_only')&cmp.reproduction_failed_WT).sum())}
    (out/'README.md').write_text('本目录单位：'+('标准RPM，全部参考转录本计数归一到1e6。' if args.normalization=='rpm' else 'S5口径归一化计数，由本次整数化计数独立估计八库median-of-ratios，再对SCOOPS进行背景归一化；不是标准RPM。')+'完整结果、比较与方法见工作目录根README。')
    (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
