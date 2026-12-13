#!/usr/bin/env python3
# Purpose: Recover a failed UMI extraction with ordered paired shards and concatenate identical FASTQ streams
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import argparse,concurrent.futures,gzip,logging,os,shutil,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq';ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin');os.environ['PATH']=str(ENV)+os.pathsep+os.environ['PATH']
def part(pair):
 r1,r2=pair;tag=r1.stem.replace('.fastq','');w=r1.parent/'umi';w.mkdir(exist_ok=True);o1=w/(tag+'.umi.1.fastq.gz');o2=w/(tag+'.umi.2.fastq.gz');mark=w/(tag+'.done')
 if not mark.exists():
  with (ROOT/'logs'/(tag+'.shard-umi.log')).open('w') as f:subprocess.run(['umi_tools','extract','--bc-pattern=NNNNN','--ignore-read-pair-suffixes','--compresslevel=1','--stdin',str(r1),'--read2-in',str(r2),'--stdout',str(o1),'--read2-out',str(o2),'--log2stderr'],stdout=f,stderr=subprocess.STDOUT,check=True)
  mark.write_text('complete')
 return o1,o2
def main():
 parser=argparse.ArgumentParser();parser.add_argument('run');parser.add_argument('--split-done',action='store_true');args=parser.parse_args();sid=args.run;assert sid in [f'ERR{14836181+i}' for i in range(8)]
 w=ROOT/'work/rna-shards'/sid;w.mkdir(parents=True,exist_ok=True)
 if not args.split_done:subprocess.run(['seqkit','split2','-s','6000000','-1',str(RAW/f'PRJEB88260/fastq/{sid}_1.fastq.gz'),'-2',str(RAW/f'PRJEB88260/fastq/{sid}_2.fastq.gz'),'--compress-level','1','-j','4','-O',str(w)],check=True)
 r1=sorted(w.glob(sid+'_1.part_*.fastq.gz'));r2=sorted(w.glob(sid+'_2.part_*.fastq.gz'));assert len(r1)==len(r2)>0
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:outputs=list(pool.map(part,zip(r1,r2)))
 dest=ROOT/'work/rna'/sid;dest.mkdir(exist_ok=True)
 for i in [0,1]:
  final=dest/f'umi.{i+1}.fastq.gz';tmp=dest/f'umi.{i+1}.recovered.fastq.gz'
  with tmp.open('wb') as f:
   for pair in outputs:
    with pair[i].open('rb') as src:shutil.copyfileobj(src,f,8*1024*1024)
  subprocess.run(['pigz','-t',str(tmp)],check=True);tmp.replace(final)
 (dest/'umi.done').write_text('complete via ordered shards');print('COMPLETE',sid,len(outputs))
if __name__=='__main__':main()
