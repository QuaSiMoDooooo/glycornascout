#!/usr/bin/env python3
# Purpose: Reproduce four paired-end polyA libraries with STAR and RSEM mm10/M21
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
THREADS=int(os.environ.get('RNASEQ_THREADS','16'))
JOBS=int(os.environ.get('RNASEQ_JOBS','2'))
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
BIN='/mnt/raid/wutian/.conda/envs/glycorna/bin'
def run(row):
    sample=row['SRR'];out=ROOT/'data/rnaseq'/sample
    cmd=[BIN+'/rsem-calculate-expression','--star','--star-path',BIN,'--star-gzipped-read-file','--paired-end','--strandedness','none','--no-bam-output','-p',str(THREADS),*[str(SOURCE/x) for x in row['fastq_files'].split(';')],str(ROOT/'reference/rsem-mm10-m21'),str(out)]
    (ROOT/'config'/f'{sample}.commands.json').write_text(json.dumps(cmd,indent=2))
    with (ROOT/'logs'/f'{sample}.rnaseq.log').open('w') as log:subprocess.run(cmd,check=True,stdout=log,stderr=log)
    (ROOT/'config'/f'{sample}.completed.json').write_text(json.dumps({'run':sample,'exit_code':0}))
    return sample
if __name__=='__main__':
    (ROOT/'data/rnaseq').mkdir(exist_ok=True)
    while not (ROOT/'reference/SAindex').exists():time.sleep(10)
    time.sleep(20)
    rows=list(csv.DictReader((SOURCE/'metadata/sample-manifest.tsv').open(),delimiter='\t'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=JOBS) as pool:
        for sample in pool.map(run,[r for r in rows if r['assay']=='RNA-Seq']):print(sample,'quantified',flush=True)
