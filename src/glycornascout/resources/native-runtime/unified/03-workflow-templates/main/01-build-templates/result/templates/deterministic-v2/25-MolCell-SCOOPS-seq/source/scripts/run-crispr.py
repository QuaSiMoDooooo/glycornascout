#!/usr/bin/env python3
# Purpose: Reproduce PinAPL-Py trimming and guide counting with upstream mapping thresholds
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import collections,concurrent.futures,csv,json,logging,os,subprocess
from pathlib import Path
import pandas as pd
import pysam
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
ENV=Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
os.environ['PATH']=str(ENV)+os.pathsep+os.environ['PATH']
def run(cmd,log):
    with (ROOT/'logs'/log).open('a') as f:
        print('COMMAND',json.dumps([str(x) for x in cmd]),file=f,flush=True)
        subprocess.run([str(x) for x in cmd],stdout=f,stderr=subprocess.STDOUT,check=True)
def sample(row):
    sid=row['run'];w=ROOT/'work/crispr'/sid;w.mkdir(parents=True,exist_ok=True);dest=ROOT/f'results/crispr-counts/{sid}.tsv';dest.parent.mkdir(exist_ok=True)
    if dest.exists():return sid
    trimmed=w/'guides.fastq.gz';bam=w/'guides.bam'
    if not trimmed.exists():run(['cutadapt','-j','4','-g','TCTTGTGGAAAGGACGAAACACCN','-e','0.1','-m','20','-l','20','--json',ROOT/f'logs/{sid}.crispr-cutadapt.json','-o',trimmed,RAW/f'PRJEB88327/fastq/{sid}.fastq.gz'],f'{sid}.crispr-cutadapt.log')
    if not bam.exists():
        cmd=['bowtie2','--local','--score-min','L,40,0','-L','11','-N','1','-i','S,1,0.75','-p','4','-x',str(ROOT/'reference/brunello'),'-U',str(trimmed)]
        with (ROOT/f'logs/{sid}.bowtie2.log').open('w') as log:
            print('COMMAND',json.dumps(cmd),file=log,flush=True)
            p=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log)
            q=subprocess.run(['samtools','view','-b','-o',str(bam)],stdin=p.stdout,stderr=log);p.stdout.close();ret=p.wait()
            if ret or q.returncode:raise RuntimeError(f'Alignment failed {sid}: {ret}, {q.returncode}')
    counts=collections.Counter();qc=collections.Counter()
    with pysam.AlignmentFile(bam,'rb',check_sq=False) as f:
        for r in f.fetch(until_eof=True):
            qc['alignment_records']+=1
            if not r.has_tag('AS') or r.get_tag('AS')<40:qc['failed']+=1;continue
            if r.has_tag('XS') and r.get_tag('XS')>r.get_tag('AS')-2:qc['ambiguous']+=1;continue
            counts[r.reference_name]+=1;qc['accepted']+=1
    lib=pd.read_csv(ROOT/'reference/Brunello_genome-wide.tsv',sep=chr(9));lib['count']=lib.ID.map(counts).fillna(0).astype(int);assert lib['count'].sum()>0, f'No accepted reads: {sid}';lib.to_csv(dest,sep=chr(9),index=False)
    (ROOT/f'results/crispr-counts/{sid}.qc.json').write_text(json.dumps(qc,indent=2));return sid
def main():
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    lib=pd.read_csv(ROOT/'reference/Brunello_genome-wide.tsv',sep=chr(9));fa=ROOT/'reference/brunello.fa'
    if not fa.exists():
        with fa.open('w') as f:
            for r in lib.itertuples():print('>'+r.ID,r.seq,sep=chr(10),file=f)
    if not (ROOT/'reference/brunello.1.bt2').exists():run(['bowtie2-build',fa,ROOT/'reference/brunello'],'brunello-index.log')
    with (RAW/'metadata/PRJEB88327-sample-sheet.tsv').open() as f:rows=list(csv.DictReader(f,delimiter=chr(9)))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for sid in pool.map(sample,rows):logging.info('COMPLETE %s',sid)
if __name__=='__main__':main()
