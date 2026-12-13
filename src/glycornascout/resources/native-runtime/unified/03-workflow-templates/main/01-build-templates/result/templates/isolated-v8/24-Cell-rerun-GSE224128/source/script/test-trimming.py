#!/usr/bin/env python3
# Purpose: Verify optimized adapter clipping against unmodified author Perl code
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import collections
import csv
import gzip
import json
import pathlib
import subprocess
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
seqs=[]
for p in sorted((SOURCE/'GSE224128/fastq').glob('SRR270*.fastq.gz')):
    with gzip.open(p,'rt') as f:
        for i in range(1000):
            f.readline();seqs.append(f.readline().strip());f.readline();f.readline()
ad='TGGAATTCTCGGGTGCCAAGG'
for n in range(0,102):
    for k in range(0,22):seqs.append('C'*n+ad[:k])
seqs += ['C'*20+ad+'A'*5+ad, 'N'*18+ad[:5],ad+'C'*20,'C'*101]
with (ROOT/'data/clip-test.fa').open('w') as fa,gzip.open(ROOT/'data/clip-test.fastq.gz','wt') as fq:
    for i,s in enumerate(seqs):
        if not s:continue
        fa.write(f'>s{i}\n{s}\n');fq.write(f'@s{i}\n{s}\n+\n'+('I'*len(s))+'\n')
subprocess.run(['perl',str(SOURCE/'code/Neutrophil_RNA/Perl_Codes/DeepSeq_clip_adaptors.pl'),'-f',str(ROOT/'data/clip-test.fa'),'-o',str(ROOT/'data/clip-test.author.fa')],check=True)
subprocess.run([str(ROOT/'data/collapse-fastq'),str(ROOT/'data/clip-test.fastq.gz'),str(ROOT/'data/clip-test.optimized.fa'),str(ROOT/'data/clip-test.qc.tsv')],check=True)
def load(p,weighted):
    c=collections.Counter()
    with p.open() as f:
        while h:=f.readline():
            s=f.readline().strip()
            if len(s)>=16:c[s]+=int(h.rsplit('_x',1)[1]) if weighted else 1
    return c
a=load(ROOT/'data/clip-test.author.fa',False);b=load(ROOT/'data/clip-test.optimized.fa',True)
assert a==b, str((a-b,b-a))[:1000]
(ROOT/'config/trimming-test.json').write_text(json.dumps({'tested_records':len(seqs)-1,'sampled_real_records':9000,'synthetic_boundary_records':len(seqs)-9001,'exact_weighted_counts_equal':a==b},indent=2))
print('PASS',len(seqs)-1,'records')
