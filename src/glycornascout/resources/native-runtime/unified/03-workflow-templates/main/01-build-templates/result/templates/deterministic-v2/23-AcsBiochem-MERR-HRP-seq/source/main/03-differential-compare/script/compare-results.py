#!/usr/bin/env python3
# Purpose: Quantify read processing count and differential agreement against original results
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
import json
import re
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'main/03-differential-compare/result'
FIG = ROOT / 'main/03-differential-compare/figure'
COLORS = ['#83639f', '#ea7827', '#c22f2f', '#449945', '#1f70a9']

def read(name):
    return pd.read_csv(OUT / name, sep=chr(9))

def write(frame, name):
    frame.to_csv(OUT / name, sep=chr(9), index=False)

def corr(x, y):
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[valid], np.asarray(y)[valid]
    return {'n': len(x), 'pearson': float(pearsonr(x, y).statistic), 'spearman': float(spearmanr(x, y).statistic)}

def set_metrics(a, b):
    return {'original_n': len(a), 'reproduced_n': len(b), 'intersection': len(a & b), 'original_only': len(a-b), 'reproduced_only': len(b-a), 'recall': len(a & b)/len(a) if a else None, 'precision': len(a & b)/len(b) if b else None, 'jaccard': len(a & b)/len(a | b) if a | b else 1.0}

def qc_summary(samples):
    rows=[]
    for s in samples.itertuples():
        run=s.run
        for stage in ['align', 'count']:
            assert (ROOT/'main/02-align-count/result'/f'{run}.{stage}.done.json').is_file(), f'Incomplete {stage}: {run}'
        cut=json.loads((ROOT/'main/01-preprocess/result'/f'{run}.cutadapt.json').read_text())
        log=(ROOT/'logs'/f'{run}.hisat2.log').read_text()
        mapped=float(re.search(r'([0-9.]+)% overall alignment rate',log).group(1))
        count=pd.read_csv(ROOT/'main/02-align-count/result'/f'{run}.counts.tsv',sep=chr(9),header=None,names=['GeneID','count']).set_index('GeneID')['count']
        n=int(cut['read_counts']['input'])
        assert n==int(s.ena_spots) and int(cut['read_counts']['output'])==n
        specials=count[count.index.str.startswith('__')]
        assigned=int(count[~count.index.str.startswith('__')].sum())
        assert assigned+int(specials.sum())==n, f'HTSeq conservation failed {run}'
        row={'run':run,'sample':s.count_column,'cohort':s.cohort,'raw_pairs':n,'trimmed_pairs':int(cut['read_counts']['output']),'r1_adapter_fraction':cut['read_counts']['read1_with_adapter']/n,'r2_adapter_fraction':cut['read_counts']['read2_with_adapter']/n,'hisat2_alignment_pct':mapped,'assigned_fragments':assigned,'assigned_fraction':assigned/n}
        row.update({k:int(v) for k,v in specials.items()});rows.append(row)
    table=pd.DataFrame(rows);write(table,'processing-qc.tsv');return table

def compare_counts(samples):
    metrics=[];identifiers=[];largest=[]
    fig,axes=plt.subplots(4,4,figsize=(15,14),constrained_layout=True)
    for ax in axes.flat: ax.set_visible(False)
    panel=0
    for species in ['human','rat']:
        a=read(species+'.author-counts.tsv').set_index('GeneID')
        b=read(species+'.fresh-counts.tsv').set_index('GeneID')
        common=a.index.intersection(b.index)
        identifiers.append({'species':species,'original_genes':len(a),'fresh_genes':len(b),'shared_genes':len(common),'original_only_genes':len(a.index.difference(b.index)),'fresh_only_genes':len(b.index.difference(a.index))})
        pd.Series(a.index.difference(b.index),name='GeneID').to_csv(OUT/(species+'.original-only-genes.tsv'),index=False,sep=chr(9))
        pd.Series(b.index.difference(a.index),name='GeneID').to_csv(OUT/(species+'.fresh-only-genes.tsv'),index=False,sep=chr(9))
        annotation=read(species+'.author-statistics.tsv').set_index('GeneID')
        length=annotation['Transcript_length_bp'].apply(pd.to_numeric,errors='coerce')
        length=length.where(length.gt(0))
        fpkms={}
        for mode,counts in [('author',a),('fresh',b)]:
            sizes=counts.sum(axis=0)
            fpkm=counts.div(length.reindex(counts.index),axis=0).div(sizes,axis=1)*1e9
            fpkm.to_csv(OUT/(species+'.'+mode+'.fpkm.tsv'),sep=chr(9))
            np.log2(fpkm+1).corr().to_csv(OUT/(species+'.'+mode+'.log2-fpkm-correlations.tsv'),sep=chr(9))
            meta=samples[samples.species.eq('Homo sapiens' if species=='human' else 'Rattus norvegicus')]
            averages={}
            for (cohort,group),group_meta in meta.groupby(['cohort','group']):
                averages[cohort+'.'+group]=fpkm[group_meta.count_column.tolist()].mean(axis=1)
            averages=pd.DataFrame(averages)
            averages.to_csv(OUT/(species+'.'+mode+'.group-mean-fpkm.tsv'),sep=chr(9))
            np.log2(averages+1).corr().to_csv(OUT/(species+'.'+mode+'.group-mean-log2-fpkm-correlations.tsv'),sep=chr(9))
            fpkms[mode]=fpkm
        for sample in a.columns:
            x=a.loc[common,sample];y=b.loc[common,sample]
            active=(x+y)>0
            stats=corr(np.log2(x+1),np.log2(y+1))
            stats_active=corr(np.log2(x[active]+1),np.log2(y[active]+1))
            delta=y-x
            for gene in delta.abs().nlargest(20).index:
                largest.append({'species':species,'sample':sample,'GeneID':gene,'GeneName':annotation.loc[gene,'GeneName'],'GeneType':annotation.loc[gene,'GeneType'],'original_count':int(x.loc[gene]),'fresh_count':int(y.loc[gene]),'count_difference':int(delta.loc[gene])})
            row={'species':species,'sample':sample,'shared_genes':len(common),'original_assigned':int(a[sample].sum()),'fresh_assigned':int(b[sample].sum()),'library_ratio':float(b[sample].sum()/a[sample].sum()),'exact_count_fraction':float((delta==0).mean()),'exact_active_fraction':float((delta[active]==0).mean()),'median_abs_count_difference':float(delta.abs().median()),'raw_pearson':corr(x,y)['pearson'],'log2p1_pearson':stats['pearson'],'log2p1_spearman':stats['spearman'],'active_log2p1_pearson':stats_active['pearson']}
            valid_length=length.reindex(common).gt(0)
            row['log2_fpkm_pearson']=corr(np.log2(fpkms['author'].loc[common[valid_length],sample]+1),np.log2(fpkms['fresh'].loc[common[valid_length],sample]+1))['pearson']
            metrics.append(row)
            ax=axes.flat[panel];ax.set_visible(True);panel+=1
            ax.hexbin(np.log2(x+1),np.log2(y+1),gridsize=50,mincnt=1,bins='log',cmap='Purples')
            lim=max(np.log2(x.max()+1),np.log2(y.max()+1));ax.plot([0,lim],[0,lim],color=COLORS[1],lw=1)
            ax.set_title(sample+' | r='+format(stats['pearson'],'.4f'),fontsize=9)
            ax.set_xlabel('Original log2(count+1)',fontsize=8);ax.set_ylabel('Fresh log2(count+1)',fontsize=8)
        delta=b.reindex(a.index).subtract(a)
        delta.to_csv(OUT/(species+'.count-differences.tsv'),sep=chr(9))
    fig.savefig(FIG/'count-agreement.png',dpi=180);plt.close(fig)
    write(pd.DataFrame(metrics),'count-agreement.tsv');write(pd.DataFrame(identifiers),'gene-universe-agreement.tsv')
    write(pd.DataFrame(largest),'largest-count-differences.tsv')
    return metrics,identifiers

def compare_de():
    statistics=[];overlaps=[];candidates=[];baselines=[]
    fig,axes=plt.subplots(2,2,figsize=(12,10),constrained_layout=True)
    for row,species in enumerate(['human','rat']):
        original=read(species+'.author-statistics.tsv').set_index('GeneID')
        threshold=(pd.to_numeric(original.small_log2FC,errors='coerce')>2)&(pd.to_numeric(original.small_pvalue,errors='coerce')<.05)
        published_all=set(original.index[original.author_enrich_small.eq(1)])
        published_nc=set(original.index[original.author_ncrna_small.eq(1)])
        for mode in ['author','fresh']:
            result=read(species+'_small.'+mode+'.deseq2.tsv').set_index('GeneID')
            joined=original.join(result,how='inner',validate='one_to_one')
            x=pd.to_numeric(joined.small_log2FC,errors='coerce');y=joined.log2FoldChange
            valid=x.notna()&y.notna()
            stats={'species':species,'mode':mode,**corr(x,y),'lfc_median_absolute_error':float((x[valid]-y[valid]).abs().median()),'lfc_sign_agreement':float((np.sign(x[valid])==np.sign(y[valid])).mean())}
            p=pd.to_numeric(joined.small_pvalue,errors='coerce');q=joined.pvalue
            ok=p.gt(0)&q.gt(0)&p.notna()&q.notna()
            stats['neglog10_p_pearson']=corr(-np.log10(p[ok]),-np.log10(q[ok]))['pearson'];statistics.append(stats)
            selected=set(result.index[(result.log2FoldChange>2)&(result.pvalue<.05)])
            allowed=~original.GeneType.str.contains('pseudogene|protein_coding',case=False,na=False)
            selected_nc=selected&set(original.index[allowed])
            if mode=='author':
                baselines.append({'species':species,'finite_lfc':int(valid.sum()),'lfc_pearson':stats['pearson'],'lfc_median_abs_error':stats['lfc_median_absolute_error'],'original_all':len(published_all),'refit_all':len(selected),'shared_all':len(published_all & selected),'original_nc':len(published_nc),'refit_nc':len(selected_nc),'shared_nc':len(published_nc & selected_nc)})
            for kind,a,b in [('all-RNA-author-flag',published_all,selected),('ncRNA-author-flag',published_nc,selected_nc),('all-RNA-recomputed-original-threshold',set(original.index[threshold]),selected)]:
                overlaps.append({'species':species,'mode':mode,'set':kind,**set_metrics(a,b)})
            comparison=joined.copy()
            comparison['fresh_or_refit_enriched']=comparison.index.isin(selected)
            comparison['published_enriched']=comparison.index.isin(published_all)
            comparison['published_ncrna']=comparison.index.isin(published_nc)
            comparison['lfc_difference']=comparison.log2FoldChange-pd.to_numeric(comparison.small_log2FC,errors='coerce')
            comparison.to_csv(OUT/(species+'.'+mode+'.differential-comparison.tsv'),sep=chr(9))
            if mode=='fresh':
                table=comparison.loc[comparison.index.isin(published_nc|selected_nc)].copy()
                table['acceptance']=np.where(table.index.isin(published_nc & selected_nc),'shared',np.where(table.index.isin(published_nc),'original_only','fresh_only'))
                table['fresh_threshold_status']=np.where(table.baseMean.eq(0),'all_zero_counts',np.where(table.pvalue.isna(),'pvalue_NA',np.where(table.log2FoldChange.le(2),'log2FC_at_or_below_2',np.where(table.pvalue.ge(.05),'pvalue_at_or_above_0.05','selected'))))
                table.to_csv(OUT/(species+'.ncrna-candidate-comparison.tsv'),sep=chr(9))
                y_rna=comparison.GeneName.str.match('(?i)^rny[134]$',na=False)|comparison.GeneType.str.contains('Y RNA|Y_RNA',case=False,na=False)
                comparison.loc[y_rna].to_csv(OUT/(species+'.y-rna-comparison.tsv'),sep=chr(9))
                candidates.append({'species':species,'published_ncrna':len(published_nc),'fresh_ncrna':len(selected_nc),'shared_ncrna':len(published_nc & selected_nc)})
                ax=axes[row,0];ax.hexbin(x[valid],y[valid],gridsize=60,mincnt=1,bins='log',cmap='Purples');ax.plot([-15,15],[-15,15],color=COLORS[1]);ax.set(xlabel='Published log2FC',ylabel='Fresh log2FC',title=species+' small RNA')
                ax=axes[row,1];pos=result.log2FoldChange;pv=result.pvalue.clip(lower=1e-300)
                ax.scatter(pos,-np.log10(pv),s=4,c=COLORS[0],alpha=.3)
                sel=result.index.isin(selected_nc);ax.scatter(pos[sel],-np.log10(pv[sel]),s=12,c=COLORS[1],alpha=.8)
                ax.axvline(2,color=COLORS[2],lw=1);ax.axhline(-np.log10(.05),color=COLORS[2],lw=1);ax.set(xlabel='Fresh log2FC',ylabel='-log10(raw p)',title=species+'; selected ncRNA='+str(len(selected_nc)))
        # Published total-positive set can annotate small candidates, but is not a fresh total contrast.
        if species=='human':
            published_total=set(original.index[original.author_ncrna_total.eq(1)])
            fresh=read('human_small.fresh.deseq2.tsv').set_index('GeneID')
            selected=set(fresh.index[(fresh.log2FoldChange>2)&(fresh.pvalue<.05)])
            overlap=original.loc[original.index.isin(published_total & selected)].join(fresh)
            overlap.to_csv(OUT/'human.published-total-fresh-small-overlap.tsv',sep=chr(9))
    fig.savefig(FIG/'differential-agreement.png',dpi=180);plt.close(fig)
    write(pd.DataFrame(statistics),'differential-agreement.tsv');write(pd.DataFrame(overlaps),'candidate-set-agreement.tsv')
    (OUT/'author-refit-baseline.json').write_text(json.dumps(baselines,indent=2,allow_nan=False))
    return statistics,overlaps,candidates

def main():
    samples=pd.read_csv(ROOT/'main/config/samples.tsv',sep=chr(9))
    qc=qc_summary(samples)
    metrics,universes=compare_counts(samples)
    stats,sets,candidates=compare_de()
    diagnostic=[]
    for mode in ['author','fresh']:
        total=read('human_total_input.'+mode+'.deseq2.tsv')
        diagnostic.append({'mode':mode,'contrast':'HRP_ER_enriched_vs_input','genes':len(total),'enriched_log2FC_gt4_padj_lt0.05':int(((total.log2FoldChange>4)&(total.padj<.05)).sum()),'depleted_log2FC_lt_minus4_padj_lt0.05':int(((total.log2FoldChange< -4)&(total.padj<.05)).sum()),'status':'diagnostic_only_missing_ERM_controls'})
    write(pd.DataFrame(diagnostic),'total-input-diagnostic-summary.tsv')
    audit=pd.read_csv(ROOT/'main/01-preprocess/result/input-audit.tsv',sep=chr(9))
    acceptance={'input_files':len(audit),'input_md5_all_pass':bool(audit.md5_pass.all()),'libraries_processed':len(qc),'raw_pairs':int(qc.raw_pairs.sum()),'pair_retention_all_pass':bool(qc.raw_pairs.eq(qc.trimmed_pairs).all()),'count_conservation_all_pass':True,'count_log2p1_pearson_min':min(x['log2p1_pearson'] for x in metrics),'count_log2p1_pearson_max':max(x['log2p1_pearson'] for x in metrics),'alignment_pct_min':float(qc.hisat2_alignment_pct.min()),'alignment_pct_max':float(qc.hisat2_alignment_pct.max()),'universes':universes,'candidate_summary':candidates,'sets':sets,'de':stats,'total_ER_vs_ERM_status':'not_identifiable_from_GSE227266_missing_APEX2_ERM_controls','biological_scope':'ER-proximity enriched RNA, not glycosylation-confirmed RNA'}
    acceptance['execution_complete']=len(qc)==14 and len(audit)==28 and bool(audit.md5_pass.all())
    acceptance['exact_count_reproduction_all_samples']=all(x['exact_count_fraction']==1 and x['library_ratio']==1 for x in metrics) and all(x['original_only_genes']==x['fresh_only_genes']==0 for x in universes)
    acceptance['exact_ncrna_set_reproduction']=all(x['original_only']==x['reproduced_only']==0 for x in sets if x['mode']=='fresh' and x['set']=='ncRNA-author-flag')
    acceptance['total_input_diagnostic']=diagnostic
    (OUT/'acceptance-summary.json').write_text(json.dumps(acceptance,indent=2,allow_nan=False))
    print(json.dumps(acceptance,indent=2,allow_nan=False))

if __name__=='__main__':
    main()
