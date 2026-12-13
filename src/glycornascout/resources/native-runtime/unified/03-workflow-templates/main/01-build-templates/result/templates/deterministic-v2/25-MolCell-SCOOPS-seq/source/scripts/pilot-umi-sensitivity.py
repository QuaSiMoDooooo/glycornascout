#!/usr/bin/env python3
# Purpose: Measure unspecified UMI placement and adapter sensitivity on fixed diagnostic paired reads
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import concurrent.futures,subprocess,os,json
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin');os.environ['PATH']=str(ROOT.parents[1]/'bin/scoops-kallisto-0.51.1/kallisto')+os.pathsep+str(ENV)+os.pathsep+os.environ['PATH']
def test(mode):
 w=ROOT/'work/pilot/ERR14836185';p=w/mode;p.mkdir(exist_ok=True);q=p/'quant'
 opt={'no_umi':[],'R2_umi':['-U','5'],'both_umi':['-u','5','-U','5'],'R1_umi_adapter_symmetric':['-u','5']}[mode]
 adapter2='AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT' if 'symmetric' in mode else 'GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT'
 cmds=[['cutadapt','-j','2',*opt,'-a','AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC','-A',adapter2,'-o',p/'trim.1.fastq.gz','-p',p/'trim.2.fastq.gz',w/'raw.1.fastq.gz',w/'raw.2.fastq.gz'],['kallisto','quant','-i',ROOT/'reference/gencode-v47.k31.idx','-o',q,'-t','2',p/'trim.1.fastq.gz',p/'trim.2.fastq.gz']]
 if not (q/'abundance.tsv').exists():
  with (ROOT/f'logs/pilot-umi-{mode}.log').open('w') as f:
   for c in cmds:subprocess.run([str(x) for x in c],stdout=f,stderr=subprocess.STDOUT,check=True)
 info=json.loads((q/'run_info.json').read_text());return {'mode':mode,'pairs':info['n_processed'],'pseudoaligned':info['n_pseudoaligned'],'pseudoaligned_percent':info['p_pseudoaligned']}
def main():
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(test,['no_umi','R2_umi','both_umi','R1_umi_adapter_symmetric']))
 pd.DataFrame(rows).to_csv(ROOT/'results/rna-pilot/umi-placement-sensitivity.tsv',sep=chr(9),index=False);print(rows)
if __name__=='__main__':main()
