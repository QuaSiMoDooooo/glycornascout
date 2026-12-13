#!/usr/bin/env python3
# Purpose: Run independent raw-read QC, genome and transcriptome alignments, and Salmon estimates
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26
from __future__ import annotations
import argparse
import concurrent.futures
import csv
import datetime
import gzip
import json
import logging
from pathlib import Path
import subprocess
import sys
import threading

ROOT = Path(__file__).resolve().parents[3]
PROJECT = ROOT.parents[1]
RAW = PROJECT / 'rawdata/newdata/25 NCB GalNAz-seq exosome ONT/SRA'
STAGE = ROOT / 'main/02-align-count'
DATA = STAGE / 'data'
RESULT = STAGE / 'result'
REF = DATA / 'reference'
COMMAND_LOCK = threading.Lock()

def execute(command, log, stdout=None):
    log.parent.mkdir(parents=True, exist_ok=True)
    with COMMAND_LOCK:
        with (ROOT / 'docs/commands.jsonl').open('a') as f:
            f.write(json.dumps({'time': datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(), 'argv': [str(x) for x in command], 'log': str(log)}, ensure_ascii=False) + '\n')
    logging.info('Running %s', ' '.join(map(str, command)))
    with log.open('w') as error:
        if stdout:
            with stdout.open('wb') as output:
                subprocess.run(list(map(str, command)), check=True, stderr=error, stdout=output)
        else:
            subprocess.run(list(map(str, command)), check=True, stderr=error, stdout=error)

def prepare(threads):
    REF.mkdir(parents=True, exist_ok=True)
    fasta = REF / 'gencode.v43.transcripts.fa'
    if not fasta.exists():
        temp = fasta.with_suffix('.fa.part')
        with gzip.open(RAW / 'reference/gencode.v43.transcripts.fa.gz', 'rt') as inp, temp.open('w') as out:
            for line in inp:
                out.write('>' + line[1:].split('|')[0].strip() + '\n' if line.startswith('>') else line)
        temp.replace(fasta)
    index = REF / 'transcripts.mapont.mmi'
    if not index.exists():
        execute(['minimap2','-x','map-ont','-t',threads,'-d',str(index)+'.part',fasta], REF/'transcript-index.log')
        Path(str(index)+'.part').replace(index)

def genome_index(threads):
    genome = REF/'GRCh38.primary_assembly.genome.fa.gz'
    if not genome.exists():
        raise FileNotFoundError(f'Download GENCODE v43 primary assembly first: {genome}')
    index = REF/'genome.splice-k14.mmi'
    if not index.exists():
        execute(['minimap2','-x','splice','-k14','-t',threads,'-d',str(index)+'.part',genome],REF/'genome-index.log')
        Path(str(index)+'.part').replace(index)

def qc(run):
    out = RESULT/'nanoqc'/run
    out.mkdir(parents=True, exist_ok=True)
    if not (out/'nanoQC.html').exists():
        execute(['nanoQC',RAW/'fastq'/f'{run}_1.fastq.gz','-o',out],out/'run.log')

def align(run, threads, genome=False):
    out=RESULT/('genome_bam' if genome else 'transcript_bam')
    out.mkdir(parents=True,exist_ok=True)
    bam=out/f'{run}.bam'
    if not bam.exists():
        sam=out/f'{run}.sam.part'
        params=['-ax','splice','-k14'] if genome else ['-ax','map-ont','-N','100','--secondary=yes']
        index=REF/('genome.splice-k14.mmi' if genome else 'transcripts.mapont.mmi')
        execute(['minimap2',*params,'-t',threads,index,RAW/'fastq'/f'{run}_1.fastq.gz'],out/f'{run}.minimap2.log',sam)
        execute(['samtools','sort',*([] if genome else ['-n']),'-@',threads,'-o',str(bam)+'.part',sam],out/f'{run}.sort.log')
        execute(['samtools','quickcheck','-v',str(bam)+'.part'],out/f'{run}.quickcheck.log')
        Path(str(bam)+'.part').replace(bam)
        sam.unlink()
    if genome and not Path(str(bam)+'.bai').exists():
        execute(['samtools','index','-@',threads,bam],out/f'{run}.index.log')
    execute(['samtools','flagstat',bam],out/f'{run}.flagstat.log',out/f'{run}.flagstat.txt')

def quant(run, threads, salmon, mode):
    out=RESULT/('salmon' if mode=='ont' else 'salmon_default')/run
    if not (out/'quant.sf').exists():
        execute([salmon,'quant',*(['--ont'] if mode=='ont' else []),'-t',REF/'gencode.v43.transcripts.fa','-a',RESULT/'transcript_bam'/f'{run}.bam','-l','U','-p',threads,'-o',out],out.parent/f'{run}.run.log')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--steps',nargs='+',choices=['prepare','qc','align','genome','quant','summarize','all'],default=['all'])
    parser.add_argument('--threads',type=int,default=8)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--salmon',default=str(PROJECT/'bin/salmon-1.10.0-release/bin/salmon'))
    parser.add_argument('--salmon-mode',choices=['ont','default'],default='ont')
    parser.add_argument('--runs',nargs='+')
    args=parser.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    with (ROOT/'main/config/samples.tsv').open() as f:
        samples=list(csv.DictReader(f,delimiter='\t'))
    runs=args.runs or [s['run_accession'] for s in samples]
    if not set(runs) <= {s['run_accession'] for s in samples}: raise ValueError('Unknown run requested')
    steps=['prepare','qc','align','genome','quant','summarize'] if 'all' in args.steps else args.steps
    for step in steps:
        if step=='prepare': prepare(args.threads); continue
        if step=='summarize':
            execute([sys.executable,Path(__file__).with_name('summarize_salmon.py'),'--samples',ROOT/'main/config/samples.tsv','--quant-dir',RESULT/'salmon','--gtf',RAW/'reference/gencode.v43.annotation.gtf.gz','--output-dir',DATA],RESULT/'matrix.log')
            continue
        if step=='genome': genome_index(args.threads)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            jobs=[]
            for run in runs:
                if step=='qc': jobs.append(pool.submit(qc,run))
                elif step=='quant': jobs.append(pool.submit(quant,run,args.threads,args.salmon,args.salmon_mode))
                else: jobs.append(pool.submit(align,run,args.threads,step=='genome'))
            for job in concurrent.futures.as_completed(jobs): job.result()

if __name__=='__main__': main()
