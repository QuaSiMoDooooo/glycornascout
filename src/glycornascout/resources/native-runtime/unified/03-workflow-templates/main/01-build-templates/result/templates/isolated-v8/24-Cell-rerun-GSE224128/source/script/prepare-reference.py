#!/usr/bin/env python3
# Purpose: Rebuild RNAcentral20 with strand-aware 50-nt flanks and mm10 references
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import collections
import gzip
import json
import pathlib
import shutil
import pysam
ROOT=pathlib.Path(__file__).resolve().parents[1]
PROJECT=ROOT.parents[1]
REF=ROOT/'reference'
def decompress(src,dst):
    if not dst.exists():
        with gzip.open(src,'rb') as a,dst.open('wb') as b: shutil.copyfileobj(a,b)
def main():
    decompress(PROJECT/'rawdata/FAST-iCLIP-reference/mm39/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz',REF/'GRCm39.fa')
    decompress(PROJECT/'rawdata/reference-bundles/ucsc-mm10/mm10.fa.gz',REF/'mm10.fa')
    for name in ['GRCm39.fa','mm10.fa']:
        if not (REF/(name+'.fai')).exists():pysam.faidx(str(REF/name))
    genome=pysam.FastaFile(str(REF/'GRCm39.fa'))
    rows=[]
    with gzip.open(PROJECT/'rawdata/RNAcentral-20/mus_musculus.GRCm39.gff3.gz','rt') as f:
        for line in f:
            if line.startswith('#'):continue
            p=line.rstrip().split('\t')
            if p[2]!='transcript':continue
            a=dict(x.split('=',1) for x in p[8].split(';') if '=' in x)
            typ=a.get('type','misc_RNA')
            if typ.lower() in {'lncrna','pirna','misc','misc_rna'}:continue
            rows.append((p,a,typ))
    types=collections.Counter();seen=collections.Counter()
    with (REF/'rnacentral20-mouse-50flank-45s.fa').open('w') as out,(ROOT/'config/ncrna-reference-records.tsv').open('w') as meta:
        meta.write('reference_id\tRNAname\ttype\tchrom\tstart_0\tend_exclusive\tstrand\tlength\n')
        for p,a,typ in rows:
            chrom=p[0]
            if chrom not in genome.references:raise ValueError('unavailable GRCm39 contig '+chrom)
            start=max(0,int(p[3])-1-50);end=min(genome.get_reference_length(chrom),int(p[4])+50)
            seq=genome.fetch(chrom,start,end).upper()
            if p[6]=='-':seq=seq.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
            name=typ+'__'+a['Name'];seen[name]+=1
            rid=name+'__locus'+str(seen[name])
            out.write('>'+rid+'\n'+seq+'\n')
            meta.write('\t'.join(map(str,[rid,name,typ,chrom,start,end,p[6],len(seq)]))+'\n');types[typ]+=1
        path=PROJECT/'rawdata/RNAcentral-20/NR_046233.1.fa'
        seq=''.join(path.read_text().splitlines()[1:]).upper()
        out.write('>rRNA__45S_rRNA_NR046233\n'+seq+'\n')
        meta.write(f'rRNA__45S_rRNA_NR046233\trRNA__45S_rRNA_NR046233\trRNA\tNR_046233.1\t0\t{len(seq)}\t+\t{len(seq)}\n')
    (ROOT/'config/reference-summary.json').write_text(json.dumps({'rnacentral_transcript_records':len(rows),'rna_types':types,'flank_nt':50,'45s_accession':'NR_046233.1','genome':'GRCm39 primary assembly Ensembl113','fallback':'UCSC mm10'},indent=2))
    print('reference complete',len(rows),types,flush=True)
if __name__=='__main__': main()
