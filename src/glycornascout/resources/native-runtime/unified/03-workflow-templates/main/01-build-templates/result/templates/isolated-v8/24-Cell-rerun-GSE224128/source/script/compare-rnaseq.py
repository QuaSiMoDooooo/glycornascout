#!/usr/bin/env python3
# Purpose: Compare independent STAR/RSEM gene expression and author Figure S1C metrics
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import json
import pathlib
import re
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
def main():
    rows=[r for r in csv.DictReader((ROOT/'config/samples.tsv').open(),delimiter='\t') if r['assay']=='RNA-Seq']
    matrices={name:[] for name in ['rerun_tpm','author_tpm','rerun_counts','author_counts']};metrics=[];qc=[]
    fig,axes=plt.subplots(2,2,figsize=(10,9))
    for row,ax in zip(rows,axes.flat):
        run=row['SRR'];a=pd.read_csv(next((SOURCE/'GSE224128/processed').glob(row['GSM']+'*.genes.results.gz')),sep='\t').set_index('gene_id');r=pd.read_csv(ROOT/'data/rnaseq-ucsc'/f'{run}.genes.results',sep='\t').set_index('gene_id')
        assert a.index.is_unique and r.index.is_unique
        assert set(a.index)==set(r.index), f'{run}: corrected M21 must retain the complete author gene universe'
        shared=a.index.intersection(r.index);x=a.loc[shared,'TPM'].to_numpy();y=r.loc[shared,'TPM'].to_numpy()
        metrics.append({'run':run,'title':row['title'],'author_genes':len(a),'rerun_genes':len(r),'shared_genes':len(shared),'TPM_pearson':pearsonr(x,y).statistic,'log2_TPM_pearson':pearsonr(np.log2(x+1),np.log2(y+1)).statistic,'TPM_spearman':spearmanr(x,y).statistic,'expected_count_pearson':pearsonr(a.loc[shared,'expected_count'],r.loc[shared,'expected_count']).statistic,'median_abs_TPM_error':np.median(abs(x-y))})
        delta=np.log2(y+1)-np.log2(x+1)
        metrics[-1].update({'mean_abs_TPM_error':np.mean(abs(x-y)),
                           'max_abs_TPM_error':np.max(abs(x-y)),
                           'log2_TPM_RMSE':np.sqrt(np.mean(delta**2)),
                           'exact_TPM_genes':int(np.count_nonzero(x==y)),
                           'expected_count_MAE':np.mean(abs(a.loc[shared,'expected_count']-r.loc[shared,'expected_count']))})
        detail=pd.DataFrame({'author_TPM':x,'rerun_TPM':y,'rerun_minus_author_log2TPM':delta,
                             'author_expected_count':a.loc[shared,'expected_count'],
                             'rerun_expected_count':r.loc[shared,'expected_count']},index=shared)
        detail.to_csv(ROOT/'result'/f'{run}.gene-comparison.tsv.gz',sep='\t')
        for label,table,col in [('rerun_tpm',r,'TPM'),('author_tpm',a,'TPM'),('rerun_counts',r,'expected_count'),('author_counts',a,'expected_count')]:matrices[label].append(table[col].rename(run))
        ax.scatter(np.log2(x+1),np.log2(y+1),s=2,alpha=.3,color='#83639f');ax.plot([0,16],[0,16],color='#ea7827');ax.set_title(row['title']);ax.set_xlabel('Author log2(TPM+1)');ax.set_ylabel('Rerun log2(TPM+1)')
        log=ROOT/'data/rnaseq-ucsc'/f'{run}.Log.final.out'
        d={p[0].strip():p[1].strip() for line in log.read_text().splitlines() if len(p:=line.split('|'))==2};d['run']=run;d['ENA_pairs']=row['ENA_read_count_spots_or_pairs'];qc.append(d)
    fig.tight_layout();fig.savefig(ROOT/'figure/rnaseq-author-tpm.png',dpi=160);plt.close(fig)
    pd.DataFrame(metrics).to_csv(ROOT/'result/rnaseq-author-comparison.tsv',sep='\t',index=False)
    pd.DataFrame(qc).to_csv(ROOT/'result/rnaseq-mapping-qc.tsv',sep='\t',index=False)
    for name,series in matrices.items():
        matrices[name]=pd.concat(series,axis=1);matrices[name].index.name='gene_id';matrices[name].to_csv(ROOT/'result'/f'rnaseq-{name.replace("_","-")}.tsv.gz',sep='\t')
    names={}
    with (ROOT/'reference/gencode.vM21.primary_assembly.annotation.gtf').open() as f:
        for line in f:
            if line.startswith('#'):continue
            p=line.split('\t')
            if p[2]!='gene':continue
            gid=re.search(r'gene_id "([^"]+)"',p[8]);name=re.search(r'gene_name "([^"]+)"',p[8])
            if gid and name:names[gid[1]]=name[1]
    control=[r['SRR'] for r in rows if r['title'].startswith('Control')];treated=[r['SRR'] for r in rows if not r['title'].startswith('Control')]
    tests=[];fig,axes=plt.subplots(2,2,figsize=(10,9))
    for typ,axesrow in zip(['author','rerun'],axes):
        table=matrices[typ+'_tpm'];log=np.log2(table+1)
        corr=log.corr();corr.to_csv(ROOT/'result'/f'rnaseq-{typ}-sample-correlations.tsv',sep='\t')
        for filtered,ax in zip([False,True],axesrow):
            sub=table.loc[[g for g in table.index if g in names and 'Gm' not in names[g]]] if filtered else table
            x=np.log2(sub[control].mean(axis=1)+1);y=np.log2(sub[treated].mean(axis=1)+1);r=pearsonr(x,y).statistic
            tests.append({'source':typ,'gene_filter':'exclude_gene_names_containing_Gm' if filtered else 'all_genes','n_genes':len(sub),'group_mean_log2TPM_R2':r*r})
            ax.scatter(x,y,s=2,alpha=.3,color='#1f70a9');ax.set_title(f'{typ}, {"no Gm" if filtered else "all genes"}, R²={r*r:.6f}');ax.set_xlabel('Mock log2(mean TPM+1)');ax.set_ylabel('exRNaseA log2(mean TPM+1)')
    fig.tight_layout();fig.savefig(ROOT/'figure/rnaseq-mock-exrnase.png',dpi=160);plt.close(fig)
    pd.DataFrame(tests).to_csv(ROOT/'result/rnaseq-s1c-comparison.tsv',sep='\t',index=False)
    print(json.dumps({'per_sample':metrics,'s1c':tests},indent=2))
if __name__=='__main__':main()
