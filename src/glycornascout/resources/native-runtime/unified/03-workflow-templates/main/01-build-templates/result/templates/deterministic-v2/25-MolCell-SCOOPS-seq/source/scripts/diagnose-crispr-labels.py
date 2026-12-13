#!/usr/bin/env python3
# Purpose: Diagnose sequencing label consistency using guide count correlations and published gene scores
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
def main():
 out=ROOT/'results/crispr-label-sensitivity';out.mkdir(exist_ok=True)
 c=pd.read_csv(ROOT/'results/crispr-comparison/guide-count-matrix.tsv.gz',sep=chr(9));runs=c.columns[3:].tolist();x=c[runs].values.astype(float);cpm=x/x.sum(axis=0)*1e6
 corr=pd.DataFrame(np.corrcoef(np.log2(cpm+1).T),index=runs,columns=runs);corr.to_csv(out/'guide-cpm-correlation.tsv',sep=chr(9))
 rows=[]
 for contrast in ['low','high']:
  a=pd.read_csv(ROOT/f'results/crispr-comparison/{contrast}.gene-comparison.tsv',sep=chr(9)).set_index('gene')
  for r in runs:
   for scenario in ['crispr-comparison','crispr-label-sensitivity']:
    p=ROOT/f'results/{scenario}/{r}.gene-scores.tsv'
    if not p.exists():continue
    s=pd.read_csv(p,sep=chr(9)).set_index('gene').sigmaFC.reindex(a.index)
    for rep in [1,2]:rows.append({'contrast':contrast,'author_replicate':rep,'run':r,'normalization_scenario':scenario,'pearson_sigmaFC':np.corrcoef(a[f'author_rep{rep}'],s)[0,1]})
 pd.DataFrame(rows).to_csv(out/'run-to-author-replicate-correlations.tsv',sep=chr(9),index=False)
 fig,ax=plt.subplots(figsize=(8,7));im=ax.imshow(corr.values,vmin=0,vmax=1,cmap='Blues');ax.set_xticks(range(6),runs,rotation=50,ha='right');ax.set_yticks(range(6),runs)
 for i in range(6):
  for j in range(6):ax.text(j,i,f'{corr.iloc[i,j]:.2f}',ha='center',va='center',color='white' if corr.iloc[i,j]>.6 else 'black')
 fig.colorbar(im,ax=ax,label='Pearson log2(CPM+1)');fig.tight_layout();fig.savefig(out/'guide-cpm-correlation.png',dpi=170);plt.close(fig)
 annotations=pd.DataFrame({'run':['ERR14838495','ERR14838496','ERR14838497','ERR14838498','ERR14838499','ERR14838500'],'ENA_label':['control_rep2','control_rep1','low_rep2','low_rep1','high_rep2','high_rep1'],'evidence_scenario_role':['control_A','high_B','high_A','low_B','low_A','control_B'],'status':['diagnostic hypothesis; original ENA labels preserved']*6})
 annotations.to_csv(out/'label-hypothesis.tsv',sep=chr(9),index=False)
 print(corr)
if __name__=='__main__':main()
