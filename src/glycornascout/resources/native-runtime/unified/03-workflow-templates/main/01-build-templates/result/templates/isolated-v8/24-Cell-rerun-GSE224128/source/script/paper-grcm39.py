#!/usr/bin/env python3
# Purpose: Reproduce the paper GRCm39/DESeq2 branch independently of GEO mm10/RSEM
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import concurrent.futures
import csv
import gzip
import json
import os
import pathlib
import shutil
import subprocess
import time
ROOT=pathlib.Path(__file__).resolve().parents[1]
PROJECT=ROOT.parents[1]
SOURCE=PROJECT/'rawdata/newdata/24-Cell-rerun-GSE224128'
BIN=pathlib.Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
THREADS=int(os.environ.get('GRCM39_THREADS','12'))
def run(row):
    sample=row['SRR'];out=ROOT/'data/grcm39'/sample
    cmd=[str(BIN/'STAR'),'--genomeDir',str(ROOT/'reference/star-grcm39'),'--runThreadN',str(THREADS),'--readFilesIn',*[str(SOURCE/x) for x in row['fastq_files'].split(';')],'--readFilesCommand','zcat','--outFileNamePrefix',str(out)+'.','--outSAMtype','None','--quantMode','GeneCounts','--outFilterType','BySJout','--outFilterMultimapNmax','20','--outFilterMismatchNmax','999','--outFilterMismatchNoverLmax','0.04','--alignIntronMin','20','--alignIntronMax','1000000','--alignMatesGapMax','1000000','--alignSJoverhangMin','8','--alignSJDBoverhangMin','1','--sjdbScore','1']
    with (ROOT/'logs'/f'{sample}.grcm39.log').open('w') as f:subprocess.run(cmd,check=True,stdout=f,stderr=f)
    (ROOT/'config'/f'{sample}.grcm39-commands.json').write_text(json.dumps(cmd,indent=2))
    return sample
def main():
    (ROOT/'reference/star-grcm39').mkdir(exist_ok=True);(ROOT/'data/grcm39').mkdir(exist_ok=True)
    gtf=ROOT/'reference/Mus_musculus.GRCm39.113.gtf'
    if not gtf.exists():
        with gzip.open(PROJECT/'rawdata/FAST-iCLIP-reference/mm39/Mus_musculus.GRCm39.113.gtf.gz','rb') as a,gtf.open('wb') as b:shutil.copyfileobj(a,b)
    cmd=[str(BIN/'STAR'),'--runMode','genomeGenerate','--runThreadN','24','--genomeDir',str(ROOT/'reference/star-grcm39'),'--genomeFastaFiles',str(ROOT/'reference/GRCm39.fa'),'--sjdbGTFfile',str(gtf),'--sjdbOverhang','100','--outFileNamePrefix',str(ROOT/'reference/star-grcm39/')+'/']
    with (ROOT/'logs/build-grcm39.log').open('w') as f:subprocess.run(cmd,check=True,stdout=f,stderr=f)
    rows=[r for r in csv.DictReader((ROOT/'config/samples.tsv').open(),delimiter='\t') if r['assay']=='RNA-Seq']
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for s in pool.map(run,rows):print(s,'GRCm39 completed',flush=True)
    subprocess.run([str(BIN/'Rscript'),str(ROOT/'script/normalize-grcm39.R'),str(ROOT)],check=True)
    while not (ROOT/'result/rnaseq-author-counts.tsv.gz').exists():time.sleep(10)
    subprocess.run([str(BIN/'python'),str(ROOT/'script/compare-grcm39.py')],check=True)
    (ROOT/'config/grcm39-completed.json').write_text(json.dumps({'exit_code':0,'libraries':4}))
if __name__=='__main__':main()
