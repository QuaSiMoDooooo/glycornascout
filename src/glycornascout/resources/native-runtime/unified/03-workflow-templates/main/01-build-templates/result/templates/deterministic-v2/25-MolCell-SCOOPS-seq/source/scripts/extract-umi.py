#!/usr/bin/env python3
# Purpose: Extract 5nt UMI with UMI-tools using fast compression and validated paired read IDs
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import argparse,csv,concurrent.futures,logging,os,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
os.environ['PATH']=str(ENV)+os.pathsep+os.environ['PATH']
def extract(row):
 sid=row['run'];w=ROOT/'work/rna'/sid;w.mkdir(parents=True,exist_ok=True)
 if (w/'umi.done').exists():return sid
 cmd=['umi_tools','extract','--extract-method=string','--ignore-read-pair-suffixes','--bc-pattern=NNNNN','--compresslevel=1','--stdin',str(RAW/f'PRJEB88260/fastq/{sid}_1.fastq.gz'),'--read2-in',str(RAW/f'PRJEB88260/fastq/{sid}_2.fastq.gz'),'--stdout',str(w/'umi.1.fastq.gz'),'--read2-out',str(w/'umi.2.fastq.gz'),'--log',str(ROOT/f'logs/{sid}.umi.log')]
 with (ROOT/f'logs/{sid}.umi-command.log').open('a') as f:
  print(cmd,file=f,flush=True);subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
 (w/'umi.done').write_text('complete');logging.info('COMPLETE %s',sid);return sid
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--first-four',action='store_true');args=parser.parse_args()
 logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
 with (RAW/'metadata/PRJEB88260-sample-sheet.tsv').open() as f:rows=list(csv.DictReader(f,delimiter=chr(9)))
 if args.first_four:rows=rows[:4]
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(extract,rows))
if __name__=='__main__':main()
