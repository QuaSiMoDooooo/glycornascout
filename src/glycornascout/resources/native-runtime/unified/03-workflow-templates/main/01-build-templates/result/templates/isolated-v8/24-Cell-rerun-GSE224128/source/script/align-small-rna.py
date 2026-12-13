#!/usr/bin/env python3
# Purpose: Reproduce sequential adapter/ncRNA/mm10 mapping with author Bowtie settings
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import concurrent.futures
import csv
import json
import os
import pathlib
import subprocess
import time
THREADS=int(os.environ.get('SMALL_RNA_THREADS','8'))
JOBS=int(os.environ.get('SMALL_RNA_JOBS','9'))
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
BIN=pathlib.Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
def wait_for(p):
    while not p.exists():time.sleep(10)
def run(row):
    sample=row['GEO_RPM_column']
    base=ROOT/'data'/sample
    commands=[]
    with (ROOT/'logs'/f'{sample}.align.log').open('w') as log:
        cmd=[str(BIN/'bowtie'),'-f','-p','4','-v','1','-k','3','--best','--norc','--un',str(base)+'.adapter-unmapped.fa','-x',str(ROOT/'reference/adapters'),str(base)+'.collapsed.fa',str(base)+'.adapters.bwt']
        commands.append(cmd);subprocess.run(cmd,check=True,stdout=log,stderr=log)
        common=['-f','-p',str(THREADS),'-D','20','-R','3','-N','0','-L','18','-i','S,1,0.50','--score-min','L,0,-0.6']
        cmd=[str(BIN/'bowtie2'),*common,'-k','3','--norc','--un',str(base)+'.ncrna-unmapped.fa','-x',str(ROOT/'reference/ncrna'),'-U',str(base)+'.adapter-unmapped.fa','-S',str(base)+'.ncrna.sam']
        commands.append(cmd);subprocess.run(cmd,check=True,stdout=log,stderr=log)
        wait_for(ROOT/'reference/mm10.rev.2.bt2')
        cmd=[str(BIN/'bowtie2'),*common,'-k','10','--un',str(base)+'.unmapped.fa','-x',str(ROOT/'reference/mm10'),'-U',str(base)+'.ncrna-unmapped.fa','-S',str(base)+'.genome.sam']
        commands.append(cmd);subprocess.run(cmd,check=True,stdout=log,stderr=log)
    (ROOT/'config'/f'{sample}.commands.json').write_text(json.dumps(commands,indent=2))
    return sample
if __name__=='__main__':
    wait_for(ROOT/'reference/ncrna.rev.2.bt2')
    time.sleep(10)
    adapters={'TruSeq_small_3prime':'TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC','TruSeq_small_5prime':'GTTCAGAGTTCTACAGTCCGACGATC','TruSeq_universal':'AATGATACGGCGACCACCGAGATCTACAC','TruSeq_P7':'CAAGCAGAAGACGGCATACGAGAT'}
    with (ROOT/'reference/adapters.fa').open('w') as f:
        for name,s in adapters.items():f.write('>'+name+'\n'+s+'\n')
    with (ROOT/'logs/build-adapters.log').open('w') as log:subprocess.run([str(BIN/'bowtie-build'),str(ROOT/'reference/adapters.fa'),str(ROOT/'reference/adapters')],check=True,stdout=log,stderr=log)
    rows=list(csv.DictReader((SOURCE/'metadata/sample-manifest.tsv').open(),delimiter='\t'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=JOBS) as pool:
        for sample in pool.map(run,[r for r in rows if r['assay']=='ncRNA-Seq']):print(sample,'mapped',flush=True)
