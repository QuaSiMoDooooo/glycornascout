#!/usr/bin/env python3
# Purpose: Compare GRCm39 DESeq2 expression with original GEO counts by stable gene ID
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import json
import pathlib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
ROOT=pathlib.Path(__file__).resolve().parents[1]
def main():
    runs=['SRR23286303','SRR23286302','SRR23286301','SRR23286300']
    original=pd.read_csv(ROOT/'result/rnaseq-author-counts.tsv.gz',sep='\t',index_col=0)
    original.index=original.index.str.replace(r'\.\d+$','',regex=True)
    raw=pd.read_csv(ROOT/'result/grcm39-raw-counts.tsv.gz',sep='\t',index_col=0)
    assert original.index.is_unique and raw.index.is_unique
    shared=original.index.intersection(raw.index);metrics=[];qc=[]
    for sample in runs:
        x=original.loc[shared,sample];y=raw.loc[shared,sample]
        metrics.append({'run':sample,'author_mm10_genes':len(original),'paper_grcm39_genes':len(raw),'shared_stable_gene_ids':len(shared),'raw_count_pearson':pearsonr(x,y).statistic,'log2_count_pearson':pearsonr(np.log2(x+1),np.log2(y+1)).statistic,'raw_count_spearman':spearmanr(x,y).statistic})
        p=ROOT/'data/grcm39'/f'{sample}.Log.final.out'
        d={z[0].strip():z[1].strip() for line in p.read_text().splitlines() if len(z:=line.split('|'))==2};d['run']=sample;qc.append(d)
    pd.DataFrame(metrics).to_csv(ROOT/'result/grcm39-author-count-comparison.tsv',sep='\t',index=False)
    pd.DataFrame(qc).to_csv(ROOT/'result/grcm39-mapping-qc.tsv',sep='\t',index=False)
    norm=pd.read_csv(ROOT/'result/grcm39-deseq2-normalized-counts.tsv.gz',sep='\t',index_col=0)
    x=np.log2(norm[runs[:2]].mean(axis=1)+1);y=np.log2(norm[runs[2:]].mean(axis=1)+1)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(6,5))
    ax.scatter(x,y,s=2,alpha=.3,color='#449945')
    ax.set_xlabel('Mock log2(mean DESeq2 normalized count+1)')
    ax.set_ylabel('exRNaseA log2(mean DESeq2 normalized count+1)')
    ax.set_title('GRCm39 / Ensembl113 / DESeq2')
    fig.tight_layout();fig.savefig(ROOT/'figure/grcm39-deseq2-mock-exrnase.png',dpi=160);plt.close(fig)
    result={'GRCm39_annotation':'Ensembl113 (paper annotation release unspecified)','quantification':'STAR GeneCounts unstranded; uniquely mapped, unambiguous reads','DESeq2_group_mean_log2_normalized_counts_R2':pearsonr(x,y).statistic**2,'n_genes':len(norm),'cross_build_comparison':'stable ENSMUSG IDs after stripping version; no coordinate liftover; method differs from RSEM expected counts'}
    (ROOT/'result/grcm39-summary.json').write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':main()
