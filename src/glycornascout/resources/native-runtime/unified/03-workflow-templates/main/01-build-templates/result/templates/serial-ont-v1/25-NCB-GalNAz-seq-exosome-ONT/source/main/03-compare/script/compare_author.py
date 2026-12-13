#!/usr/bin/env python3
# Purpose: Audit paper gene-set recovery and plot independent enrichment comparisons
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26
from __future__ import annotations
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
import math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
STAGE = ROOT/'main/03-compare'
COLORS = {'cell_unique':'#83639f','shared':'#449945','exosome_unique':'#ea7827','neither':'#999999'}

def read(path):
    with path.open(newline='',encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write(path, records):
    if not records: raise ValueError(f'Empty records for {path}')
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)

def classify(cell,exo):
    return 'shared' if cell and exo else 'cell_unique' if cell else 'exosome_unique' if exo else 'neither'

def result_map(folder, material, filtering='nonzero'):
    records=read(folder/f'edgeR_label_{material}_{filtering}.tsv')
    if len({r['feature_id'] for r in records}) != len(records): raise ValueError('Duplicate edgeR labels')
    return {r['feature_id']:r for r in records}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--result-dir',type=Path,default=STAGE/'result')
    args=parser.parse_args()
    out=args.result_dir
    author=read(ROOT/'main/config/author_gencode43_mapping.tsv')
    samples=read(ROOT/'main/config/samples.tsv')
    counts=read(ROOT/'main/02-align-count/data/label_numreads.tsv')
    counts={r['feature_id']:r for r in counts}
    if len(author)!=112 or len({r['author_label'] for r in author})!=112:raise ValueError('Article figure transcription must contain 112 unique labels')
    mats=['HeLa','HeLaExosome','HEK293T']
    main_results={m:result_map(out,m) for m in mats}
    expected={m:{r['author_label'] for r in author if r['author_group'] in (['shared','cell_unique'] if m=='HeLa' else ['shared','exosome_unique'])} for m in ['HeLa','HeLaExosome']}
    detail=[]
    for a in author:
        label=a['author_label']
        row={k:a[k] for k in ['author_label','author_group','match_type','gene_ids','gene_names']}
        for material in mats:
            d=main_results[material].get(label,{})
            row[f'{material}_log2FC']=d.get('logFC','NA')
            row[f'{material}_FDR']=d.get('FDR','NA')
            for group in ['IP','negCtrl']:
                runs=[s['run_accession'] for s in samples if s['cell_material']==material and s['label_capture']==group]
                row[f'{material}_{group}_sum_NumReads']=sum(float(counts.get(label,{}).get(r,0)) for r in runs)
                row[f'{material}_{group}_nonzero_replicates']=sum(float(counts.get(label,{}).get(r,0))>0 for r in runs)
        for cutoff in [4,3]:
            predicted=classify(float(main_results['HeLa'].get(label,{}).get('logFC','-inf'))>cutoff,float(main_results['HeLaExosome'].get(label,{}).get('logFC','-inf'))>cutoff)
            row[f'reproduced_class_log2FC_gt{cutoff}']=predicted
            row[f'class_matches_author_log2FC_gt{cutoff}']=predicted==a['author_group']
        detail.append(row)
    write(out/'author_recovery.tsv',detail)
    hek=[]
    for a in read(ROOT/'main/config/author_figure3c_hek293t.tsv'):
        label=a['author_label'];d=main_results['HEK293T'].get(label,{})
        row=dict(a)
        row['reproduced_HEK293T_log2FC']=d.get('logFC','NA')
        row['reproduced_HEK293T_FDR']=d.get('FDR','NA')
        for group in ['IP','negCtrl']:
            runs=[s['run_accession'] for s in samples if s['cell_material']=='HEK293T' and s['label_capture']==group]
            row[f'{group}_sum_NumReads']=sum(float(counts.get(label,{}).get(run,0)) for run in runs)
        row['positive_enrichment']=bool(d and float(d['logFC'])>0)
        row['above_8fold']=bool(d and float(d['logFC'])>3)
        hek.append(row)
    write(out/'author_HEK293T_figure3c.tsv',hek)
    print('HEK293T Fig.3c: labels',len(hek),'detected',sum(r['IP_sum_NumReads']>0 for r in hek),'positive log2FC',sum(r['positive_enrichment'] for r in hek),'log2FC>3',sum(r['above_8fold'] for r in hek))


    comparisons=[]; metrics=[]
    for mode,folder in [('ont',out),('default',out/'salmon_default')]:
        for filtering in ['nonzero','filterByExpr']:
            cell=result_map(folder,'HeLa',filtering)
            exo=result_map(folder,'HeLaExosome',filtering)
            for cutoff in [4,3]:
                cset={n for n,r in cell.items() if float(r['logFC'])>cutoff}
                eset={n for n,r in exo.items() if float(r['logFC'])>cutoff}
                correct=sum(classify(a['author_label'] in cset,a['author_label'] in eset)==a['author_group'] for a in author)
                comparisons.append(dict(mode=mode,filter=filtering,log2FC_cutoff=cutoff,author_cell_only=44,author_shared=52,author_exosome_only=16,reproduced_cell_only=len(cset-eset),reproduced_shared=len(cset&eset),reproduced_exosome_only=len(eset-cset),reproduced_cell_total=len(cset),reproduced_exosome_total=len(eset),author_112_class_matches=correct))
                for mat,pred in [('HeLa',cset),('HeLaExosome',eset)]:
                    exp=expected[mat];inter=exp&pred
                    metrics.append(dict(mode=mode,filter=filtering,log2FC_cutoff=cutoff,material=mat,author_set_size=len(exp),reproduced_set_size=len(pred),overlap=len(inter),precision=len(inter)/len(pred) if pred else 0,recall=len(inter)/len(exp),jaccard=len(inter)/len(exp|pred)))
                if mode=='ont' and filtering=='nonzero' and cutoff==4:
                    write(out/'reproduced_venn_labels.tsv',[{'label':n,'reproduced_class':classify(n in cset,n in eset),'HeLa_log2FC':cell.get(n,{}).get('logFC','NA'),'HeLaExosome_log2FC':exo.get(n,{}).get('logFC','NA')} for n in sorted(cset|eset)])
    write(out/'venn_comparison.tsv',comparisons)
    write(out/'set_recovery_metrics.tsv',metrics)
    key={'RNY1','RNY3','RNY4','VTRNA1-1','VTRNA1-3','SNORA33','SNORA51','SNORA66','RMRP','RN7SL1','RNA5S8','5S_rRNA','5_8S_rRNA'}
    write(out/'key_rna_evidence.tsv',[r for r in detail if r['author_label'] in key])

    figdir=STAGE/'figure';figdir.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'ps.fonttype':42})
    fig,axs=plt.subplots(1,2,figsize=(11,5),gridspec_kw={'width_ratios':[1.15,1]})
    ax=axs[0]
    for group in ['cell_unique','shared','exosome_unique']:
        rs=[r for r in detail if r['author_group']==group and r['HeLa_log2FC']!='NA' and r['HeLaExosome_log2FC']!='NA']
        ax.scatter([float(r['HeLa_log2FC']) for r in rs],[float(r['HeLaExosome_log2FC']) for r in rs],label=f'{group} (paper)',s=28,alpha=.8,c=COLORS[group])
    for r in detail:
        if r['author_label'] in ['RNY3','RNY4','VTRNA1-1','SNORA33'] and r['HeLa_log2FC']!='NA' and r['HeLaExosome_log2FC']!='NA':
            ax.annotate(r['author_label'],(float(r['HeLa_log2FC']),float(r['HeLaExosome_log2FC'])),xytext=(3,3),textcoords='offset points',fontsize=8)
    ax.axhline(4,c='#777777',ls='--',lw=1);ax.axvline(4,c='#777777',ls='--',lw=1)
    ax.set(xlabel='HeLa cell: IP / unlabelled log2FC',ylabel='HeLa exosome: IP / unlabelled log2FC',title='Independent Salmon --ont + edgeR/TMM')
    ax.legend(fontsize=8,loc='best')
    main=next(r for r in comparisons if r['mode']=='ont' and r['filter']=='nonzero' and r['log2FC_cutoff']==4)
    ax=axs[1];x=np.arange(3)
    ax.bar(x-.18,[44,52,16],.36,label='Paper',color='#83639f')
    vals=[main['reproduced_cell_only'],main['reproduced_shared'],main['reproduced_exosome_only']]
    ax.bar(x+.18,vals,.36,label='Reproduced',color='#ea7827')
    ax.set_xticks(x,['Cell only','Shared','Exosome only']);ax.set(ylabel='Gene labels',title='Fig. 2f set sizes (log2FC > 4)')
    for xi,ys in [(x-.18,[44,52,16]),(x+.18,vals)]:
        for xx,yy in zip(xi,ys): ax.text(xx,yy+1,str(yy),ha='center',va='bottom',fontsize=9)
    ax.legend();fig.tight_layout()
    fig.savefig(figdir/'paper_comparison.pdf');fig.savefig(figdir/'paper_comparison.png',dpi=180);plt.close(fig)
    print('Primary set comparison:',main)
    print('Primary recovery:',[r for r in metrics if r['mode']=='ont' and r['filter']=='nonzero' and r['log2FC_cutoff']==4])
    print('Author-labelled exosomal RNAs detected in exosome IP:',sum(float(r['HeLaExosome_IP_sum_NumReads'])>0 for r in detail if r['author_group'] in ['shared','exosome_unique']),'/68')

if __name__=='__main__':main()
