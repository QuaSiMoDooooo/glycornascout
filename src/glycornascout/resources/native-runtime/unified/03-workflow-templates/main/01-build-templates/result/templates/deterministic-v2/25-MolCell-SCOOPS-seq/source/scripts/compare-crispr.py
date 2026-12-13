#!/usr/bin/env python3
# Purpose: Reproduce PinAPL-Py statistical scoring and compare CRISPR gene ranks to S1/S2
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--scenario',choices=['metadata','evidence'],default='metadata');parser.add_argument('--normalization',choices=['total','cpm'],default='total');args=parser.parse_args()
 out=ROOT/(('results/crispr-comparison' if args.scenario=='metadata' else 'results/crispr-label-sensitivity')+('-cpm' if args.normalization=='cpm' else ''));out.mkdir(parents=True,exist_ok=True)
 runs=['ERR14838496','ERR14838495','ERR14838498','ERR14838497','ERR14838500','ERR14838499'] if args.scenario=='metadata' else ['ERR14838495','ERR14838500','ERR14838499','ERR14838498','ERR14838497','ERR14838496']
 tables=[pd.read_csv(ROOT/f'results/crispr-counts/{r}.tsv',sep=chr(9)) for r in runs]
 lib=tables[0][['gene','ID','seq']].copy()
 for t in tables:assert t.ID.tolist()==lib.ID.tolist()
 c=np.array([t['count'].values for t in tables]).T.astype(float);assert (c.sum(axis=0)>0).all()
 normalized=c/c.sum(axis=0)*(c.sum(axis=0).mean() if args.normalization=='total' else 1e6)
 for i,r in enumerate(runs):lib[r]=c[:,i]
 lib.to_csv(out/'guide-count-matrix.tsv.gz',sep=chr(9),index=False)
 mu=normalized[:,:2].mean(axis=1);v=normalized[:,:2].var(axis=1);present=mu>0
 wil=stats.wilcoxon(v[present],mu[present]);model='Poisson' if wil.pvalue>=.05 else 'Neg. Binomial'
 over=present&(v>mu);disp=np.exp(np.mean(np.log(v[over]-mu[over])-2*np.log(mu[over])))
 variance=mu+disp*mu**2;p=np.divide(mu,variance,out=np.full_like(mu,.5),where=variance>0);n=np.divide(mu**2,variance-mu,out=np.ones_like(mu),where=variance>mu)
 gene_codes,genes=pd.factorize(lib.gene,sort=True);ng=len(genes);rng=np.random.default_rng(20261028)
 allmetrics=[];summary={'scenario':args.scenario,'normalization':args.normalization,'run_order_control1_control2_low1_low2_high1_high2':runs,'control_model':model,'wilcoxon_p':float(wil.pvalue),'dispersion':float(disp),'permutations':10000,'seed':20261028,'mapping':{},'contrasts':{}}
 for i,r in enumerate(runs):
  qc=json.loads((ROOT/f'results/crispr-counts/{r}.qc.json').read_text());qc['accepted_fraction']=qc.get('accepted',0)/qc['alignment_records'];summary['mapping'][r]=qc
 scores={};sigcounts={}
 for i,r in enumerate(runs[2:],2):
  x=normalized[:,i];pv=1-stats.nbinom.cdf(x,n,p) if model=='Neg. Binomial' else 1-stats.poisson.cdf(x,np.where(mu>0,mu,1))
  mask=((x!=0)|(mu!=0))&np.isfinite(pv);sig=np.zeros(len(x),bool);sig[mask]=multipletests(pv[mask],alpha=.01,method='sidak')[0]
  logfc=np.log10((x+1)/(mu+1));ks=np.bincount(gene_codes,weights=sig,minlength=ng);score=ks*np.bincount(gene_codes,weights=np.where(sig,logfc,0),minlength=ng)
  perm=rng.choice(len(x),size=(10000,4),replace=True);null=sig[perm].sum(axis=1)*(np.where(sig[perm],logfc[perm],0).sum(axis=1));null.sort();gp=1-np.searchsorted(null,score,side='left')/len(null)
  gt=pd.DataFrame({'gene':genes,'sigmaFC':score,'significant_guides':ks.astype(int),'gene_permutation_p':gp,'gene_significant':gp<.01});gt.sort_values('sigmaFC',ascending=False).to_csv(out/f'{r}.gene-scores.tsv',sep=chr(9),index=False)
  scores[r]=pd.Series(score,index=genes);sigcounts[r]=pd.Series(ks,index=genes)
 for contrast,rep,mmc,cols in [('low',runs[2:4],2,(0,1,5,6,10)),('high',runs[4:6],3,(1,2,9,10,15))]:
  book=openpyxl.load_workbook(next((RAW/'supplementary').glob(f'*mmc{mmc}.xlsx')),read_only=True,data_only=True)
  rows=[]
  for row in list(book.active.values)[2:]:
   if row[cols[0]] is not None:rows.append({'gene':row[cols[0]],'author_rep1':row[cols[1]],'gene_rep2':row[cols[2]],'author_rep2':row[cols[3]],'author_combined':row[cols[4]]})
  auth=pd.DataFrame(rows);assert auth.gene.is_unique
  auth2=auth.set_index('gene_rep2').author_rep2
  auth['author_rep2']=auth.gene.map(auth2);auth['reproduction_rep1']=auth.gene.map(scores[rep[0]]);auth['reproduction_rep2']=auth.gene.map(scores[rep[1]])
  auth['reproduction_combined']=np.sqrt(auth.reproduction_rep1*auth.reproduction_rep2);auth['author_rank']=auth.author_combined.rank(method='min',ascending=False);auth['reproduction_rank']=auth.reproduction_combined.rank(method='min',ascending=False)
  auth.sort_values('reproduction_combined',ascending=False).to_csv(out/f'{contrast}.gene-comparison.tsv',sep=chr(9),index=False)
  finite=auth[['author_combined','reproduction_combined']].notna().all(axis=1);a=auth.loc[finite];top=set(a.loc[a.author_combined>0].nlargest(20,'author_combined').gene);new=set(a.loc[a.reproduction_combined>0].nlargest(20,'reproduction_combined').gene)
  summary['contrasts'][contrast]={'genes_in_author_table':len(auth),'genes_matched':int(finite.sum()),'pearson_sigmaFC':float(stats.pearsonr(a.author_combined,a.reproduction_combined).statistic),'spearman_sigmaFC':float(stats.spearmanr(a.author_combined,a.reproduction_combined).statistic),'top20_shared':len(top&new),'top20_recovery':len(top&new)/20,'reproduction_positive_genes':int((a.reproduction_combined>0).sum()),'top10_reproduction':a.nlargest(10,'reproduction_combined').gene.tolist()}
  fig,ax=plt.subplots(figsize=(6,5));ax.scatter(a.author_combined,a.reproduction_combined,s=8,alpha=.4,color='#83639f');ax.set_xlabel('Author combined SigmaFC');ax.set_ylabel('Reproduced combined SigmaFC');ax.set_title('TLR7-'+contrast)
  for _,r in a.nlargest(8,'author_combined').iterrows():ax.annotate(r.gene,(r.author_combined,r.reproduction_combined),fontsize=8)
  fig.tight_layout();fig.savefig(out/f'{contrast}.sigmafc-comparison.png',dpi=170);plt.close(fig)
 (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
