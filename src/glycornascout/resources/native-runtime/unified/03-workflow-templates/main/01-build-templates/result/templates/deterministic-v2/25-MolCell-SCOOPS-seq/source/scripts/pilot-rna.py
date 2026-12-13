#!/usr/bin/env python3
# Purpose: Evaluate published RNA preprocessing on a fixed 20k-pair diagnostic subset
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import concurrent.futures,csv,json,os,subprocess
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin');os.environ['PATH']=str(ROOT.parents[1]/'bin/scoops-kallisto-0.51.1/kallisto')+os.pathsep+str(ENV)+os.pathsep+os.environ['PATH']
def sample(i):
 sid='ERR'+str(14836181+i);w=ROOT/'work/pilot'/sid;out=w/'quant';out.mkdir(exist_ok=True);log=ROOT/f'logs/{sid}.pilot.log'
 if not (out/'abundance.tsv').exists():
  cmds=[['umi_tools','extract','--ignore-read-pair-suffixes','--bc-pattern=NNNNN','--stdin',w/'raw.1.fastq.gz','--read2-in',w/'raw.2.fastq.gz','--stdout',w/'umi.1.fastq.gz','--read2-out',w/'umi.2.fastq.gz','--log',w/'umi.log'],['cutadapt','-j','2','-a','AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC','-A','GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT','-o',w/'trim.1.fastq.gz','-p',w/'trim.2.fastq.gz',w/'umi.1.fastq.gz',w/'umi.2.fastq.gz'],['kallisto','quant','-i',ROOT/'reference/gencode-v47.k31.idx','-o',out,'-t','2',w/'trim.1.fastq.gz',w/'trim.2.fastq.gz']]
  with log.open('w') as f:
   for c in cmds:subprocess.run([str(x) for x in c],stdout=f,stderr=subprocess.STDOUT,check=True)
 return sid
def main():
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:print(list(pool.map(sample,range(8))))
 author=np.load(ROOT/'work/author-s5.npz');refids=author['ids'];a=author['rpm'];vectors=[];infos=[]
 for i in range(8):
  sid='ERR'+str(14836181+i);p=ROOT/'work/pilot'/sid/'quant';q=pd.read_csv(p/'abundance.tsv',sep=chr(9));q.index=q.target_id.str.split('|').str[0];x=q.est_counts.reindex(refids).values;vectors.append(x);infos.append(json.loads((p/'run_info.json').read_text()))
 correlation=np.array([[np.corrcoef(np.log2(a[:,i]+1),np.log2(vectors[j]+1))[0,1] for j in range(8)] for i in range(8)])
 dest=ROOT/'results/rna-pilot';dest.mkdir(exist_ok=True);pd.DataFrame(correlation,index=['author_'+str(i+1) for i in range(8)],columns=['ERR'+str(14836181+i) for i in range(8)]).to_csv(dest/'sample-correlation.tsv',sep=chr(9));(dest/'mapping.json').write_text(json.dumps(infos,indent=2));print(correlation)
if __name__=='__main__':main()
