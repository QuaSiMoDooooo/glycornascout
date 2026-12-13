#!/usr/bin/env python3
# Purpose: Process all nine small-RNA FASTQs from scratch with weighted collapse
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import concurrent.futures
import csv
import pathlib
import subprocess
ROOT = pathlib.Path(__file__).resolve().parents[1]
SOURCE = ROOT.parents[1] / 'rawdata/newdata/24-Cell-rerun-GSE224128'
def run(row):
    sample = row['GEO_RPM_column']
    with (ROOT / 'logs' / f'{sample}.preprocess.log').open('w') as log:
        subprocess.run([str(ROOT/'data/collapse-fastq'), str(SOURCE/row['fastq_files']), str(ROOT/'data'/f'{sample}.collapsed.fa'), str(ROOT/'result'/f'{sample}.preprocess.tsv')],check=True,stdout=log,stderr=log)
    return sample
if __name__ == '__main__':
    rows = list(csv.DictReader((SOURCE/'metadata/sample-manifest.tsv').open(),delimiter='	'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=9) as pool:
        for sample in pool.map(run,[r for r in rows if r['assay']=='ncRNA-Seq']):
            print(sample, 'completed', flush=True)
