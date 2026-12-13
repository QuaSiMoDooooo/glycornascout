#!/usr/bin/env python3
# Purpose: Independently hash all raw FASTQs against frozen official ENA metadata
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import concurrent.futures
import csv
import hashlib
import pathlib
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
def check(task):
    p,expected=task;m=hashlib.md5();s=hashlib.sha256();size=0
    with p.open('rb') as f:
        while chunk:=f.read(4<<20):m.update(chunk);s.update(chunk);size+=len(chunk)
    return {'file':str(p.relative_to(SOURCE)),'bytes':size,'expected_bytes':int(expected['bytes']),'md5':m.hexdigest(),'expected_md5':expected['md5'],'sha256':s.hexdigest(),'PASS':size==int(expected['bytes']) and m.hexdigest()==expected['md5']}
def main():
    tasks=[]
    with (SOURCE/'metadata/PRJNA929946-ena.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t',lineterminator='\n'):
            for name,md5,size in zip(row['fastq_ftp'].split(';'),row['fastq_md5'].split(';'),row['fastq_bytes'].split(';')):
                tasks.append((SOURCE/'GSE224128/fastq'/pathlib.Path(name).name,{'md5':md5,'bytes':size}))
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:rows=list(pool.map(check,tasks))
    with (ROOT/'config/input-checksums.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    assert len(rows)==17 and all(x['PASS'] for x in rows)
    print('PASS',len(rows),'FASTQs',sum(x['bytes'] for x in rows),'bytes',flush=True)
if __name__=='__main__':main()
