#!/usr/bin/env python3
# Purpose: Reproduce SCOOPS RNA processing from paired FASTQ with recorded commands
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import argparse,concurrent.futures,csv,gzip,json,logging,os,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
os.environ['PATH']=str(ROOT.parents[1]/'bin/scoops-kallisto-0.51.1/kallisto')+os.pathsep+str(ENV)+os.pathsep+os.environ['PATH']
def run(cmd,log):
    logging.info('Running %s',cmd)
    with (ROOT/'logs'/log).open('a') as f:
        print('COMMAND '+json.dumps([str(x) for x in cmd]),file=f,flush=True)
        subprocess.run([str(x) for x in cmd],stdout=f,stderr=subprocess.STDOUT,check=True)
def sample(row,threads,wait_umi=False):
    sid=row['run'];out=ROOT/'results/rna-quant'/sid;work=ROOT/'work/rna'/sid;work.mkdir(parents=True,exist_ok=True);out.parent.mkdir(parents=True,exist_ok=True)
    if (out/'run_info.json').exists():
        info=json.loads((out/'run_info.json').read_text())
        if info['n_processed']==int(row['reads'])//2:return sid
    r=[RAW/f'PRJEB88260/fastq/{sid}_{m}.fastq.gz' for m in [1,2]]
    u=[work/f'umi.{m}.fastq.gz' for m in [1,2]];t=[work/f'trimmed.{m}.fastq.gz' for m in [1,2]]
    while wait_umi and not (work/'umi.done').exists():time.sleep(5)
    if not (work/'umi.done').exists():
        run(['umi_tools','extract','--extract-method=string','--compresslevel=1','--ignore-read-pair-suffixes','--bc-pattern=NNNNN','--stdin',r[0],'--read2-in',r[1],'--stdout',u[0],'--read2-out',u[1],'--log',ROOT/f'logs/{sid}.umi.log'],f'{sid}.umi-command.log')
        (work/'umi.done').write_text('complete')
    if not (work/'trim.done').exists():
        run(['cutadapt','-j',str(threads),'-a','AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC','-A','GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT','--json',ROOT/f'logs/{sid}.cutadapt.json','-o',t[0],'-p',t[1],u[0],u[1]],f'{sid}.cutadapt.log')
        (work/'trim.done').write_text('complete')
    run(['kallisto','quant','-i',ROOT/'reference/gencode-v47.k31.idx','-o',out,'-t',str(threads),t[0],t[1]],f'{sid}.kallisto.log')
    info=json.loads((out/'run_info.json').read_text());assert info['n_processed']==int(row['reads'])//2,(sid,info)
    return sid
def main():
    a=argparse.ArgumentParser();a.add_argument('--jobs',type=int,default=4);a.add_argument('--threads',type=int,default=8);a.add_argument('--wait-umi',action='store_true');args=a.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    idx=ROOT/'reference/gencode-v47.k31.idx'
    if not idx.exists():run(['kallisto','index','-i',idx,'-k','31','-t','16',RAW/'reference/gencode.v47.transcripts.fa.gz'],'kallisto-index.log')
    with (RAW/'metadata/PRJEB88260-sample-sheet.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='	'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures=[pool.submit(sample,row,args.threads,args.wait_umi) for row in rows]
        for f in concurrent.futures.as_completed(futures):logging.info('COMPLETE %s',f.result())
    (ROOT/'results/rna-run-complete.json').write_text(json.dumps({'runs':[r['run'] for r in rows],'completed_at':time.strftime('%Y-%m-%dT%H:%M:%S%z'),'jobs':args.jobs,'threads':args.threads},indent=2))
if __name__=='__main__':main()
