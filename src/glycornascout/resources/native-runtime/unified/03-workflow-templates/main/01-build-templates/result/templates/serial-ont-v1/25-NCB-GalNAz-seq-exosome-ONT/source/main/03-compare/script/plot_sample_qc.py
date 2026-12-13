#!/usr/bin/env python3
# Purpose: Visualize sample mapping rates and representative glycoRNA abundance without altering inference
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26
from __future__ import annotations
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[3]

def main():
    with (ROOT/'main/02-align-count/result/alignment_summary.tsv').open() as f:
        samples=list(csv.DictReader(f,delimiter='\t'))
    samples.sort(key=lambda r:(r['cell_material'],r['label_capture'],r['run_accession']))
    keys=['RNY1','RNY3','RNY4','VTRNA1-1','VTRNA1-3','RNA5S8','RMRP','SNORA51','RN7SL1']
    with (ROOT/'main/02-align-count/data/label_numreads.tsv').open() as f:
        data={r['feature_id']:r for r in csv.DictReader(f,delimiter='\t') if r['feature_id'] in keys}
    matrix=np.array([[np.log2(float(data[k][s['run_accession']])/float(s['ont_assigned_NumReads'])*1e6+1) for s in samples] for k in keys])
    fig,(ax,bx)=plt.subplots(2,1,figsize=(13,8),gridspec_kw={'height_ratios':[1,1.4]})
    x=np.arange(len(samples))
    ax.bar(x-.2,[float(s['genome_mapped_percent']) for s in samples],.4,label='Genome primary alignment',color='#83639f')
    ax.bar(x+.2,[float(s['transcriptome_mapped_percent']) for s in samples],.4,label='Transcriptome primary alignment',color='#ea7827')
    ax.set(ylabel='Reads mapped (%)',ylim=(0,55));ax.set_xticks([]);ax.legend(fontsize=9)
    im=bx.imshow(matrix,aspect='auto',cmap='viridis',vmin=0,vmax=18)
    bx.set_yticks(np.arange(len(keys)),keys)
    labels=[s['run_accession']+' '+s['cell_material']+' '+s['label_capture'] for s in samples]
    bx.set_xticks(x,labels,rotation=65,ha='right',fontsize=8)
    bx.set_title('Representative RNA signal: log2(CPM + 1); descriptive assigned-read normalization')
    fig.colorbar(im,ax=bx,label='log2(CPM + 1)',pad=.01)
    fig.tight_layout()
    target=ROOT/'main/03-compare/figure/sample_qc'
    fig.savefig(target.with_suffix('.png'),dpi=180);fig.savefig(target.with_suffix('.pdf'));plt.close(fig)

if __name__=='__main__':main()
