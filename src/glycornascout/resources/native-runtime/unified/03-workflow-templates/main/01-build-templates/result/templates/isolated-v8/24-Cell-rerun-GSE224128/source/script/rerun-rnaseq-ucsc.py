#!/usr/bin/env python3
# Purpose: Correct M21 contig aliases and quantify all 55536 genes with STAR/RSEM
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import concurrent.futures
import csv
import ctypes
import gzip
import hashlib
import json
import os
import pathlib
import re
import subprocess
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
BIN=pathlib.Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
THREADS=int(os.environ.get('RNASEQ_THREADS','12'))
JOBS=int(os.environ.get('RNASEQ_JOBS','4'))
def corrected_gtf():
    fasta={line.split('\t')[0] for line in (ROOT/'reference/mm10.fa.fai').read_text().splitlines()}
    aliases={}
    for chrom in fasta:
        if m:=re.search(r'((?:GL|JH)\d+)',chrom):
            assert m[1] not in aliases;aliases[m[1]]=chrom
    libc=ctypes.CDLL(None,use_errno=True)
    fd=libc.memfd_create(b'gencode-m21-ucsc',0)
    if fd<0:raise OSError(ctypes.get_errno(),'memfd_create failed')
    mapping={}
    with (ROOT/'reference/gencode.vM21.primary_assembly.annotation.gtf').open() as src,os.fdopen(os.dup(fd),'w') as dst:
        for line in src:
            if line.startswith('#'):dst.write(line);continue
            p=line.rstrip('\n').split('\t');old=p[0]
            if old not in fasta:p[0]=aliases[old.split('.')[0]];mapping[old]=p[0]
            assert p[0] in fasta
            dst.write('\t'.join(p)+'\n')
    os.lseek(fd,0,0)
    # Anonymous RAM file avoids an extra 800-MB filesystem write; no external directory is used.
    with os.fdopen(os.dup(fd),'rb') as src,gzip.open(ROOT/'reference/gencode.vM21.primary_assembly.annotation.ucsc.gtf.gz','wb',compresslevel=1) as dst:
        while b:=src.read(4<<20):dst.write(b)
    os.lseek(fd,0,0)
    with (ROOT/'config/m21-contig-aliases.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['M21_contig','UCSC_mm10_contig']);w.writerows(sorted(mapping.items()))
    return fd,f'/proc/{os.getpid()}/fd/{fd}'
def star_cmd(gtf,reads,prefix):
    return [str(BIN/'STAR'),'--genomeDir',str(ROOT/'reference'),'--sjdbGTFfile',gtf,'--runThreadN',str(THREADS),'--readFilesIn',*reads,'--readFilesCommand','zcat','--outFileNamePrefix',prefix,'--outSAMunmapped','Within','--outSAMtype','BAM','Unsorted','--quantMode','TranscriptomeSAM','--outFilterType','BySJout','--outSAMattributes','NH','HI','AS','NM','MD','--outFilterMultimapNmax','20','--outFilterMismatchNmax','999','--outFilterMismatchNoverLmax','0.04','--alignIntronMin','20','--alignIntronMax','1000000','--alignMatesGapMax','1000000','--alignSJoverhangMin','8','--alignSJDBoverhangMin','1','--sjdbScore','1']
def main():
    ref=ROOT/'reference/mm10-m21-ucsc/rsem';ref.parent.mkdir(exist_ok=True)
    fd,gtf=corrected_gtf()
    with (ROOT/'logs/build-rsem-ucsc.log').open('a') as log:
        if not pathlib.Path(str(ref)+'.ti').exists():subprocess.run([str(BIN/'rsem-prepare-reference'),'--gtf',gtf,str(ROOT/'reference/mm10.fa'),str(ref)],check=True,stdout=log,stderr=log)
    # Validate on-the-fly GTF insertion with a real 1000-pair fixture before production.
    fixture=ROOT/'data/ucsc-fixture';fixture.mkdir(exist_ok=True)
    reads=[]
    for mate in [1,2]:
        p=fixture/f'read{mate}.fastq.gz';reads.append(str(p))
        with gzip.open(SOURCE/f'GSE224128/fastq/SRR23286303_{mate}.fastq.gz','rt') as a,gzip.open(p,'wt') as b:
            for _ in range(4000):b.write(a.readline())
    if not (ROOT/'config/ucsc-fixture-test.json').exists():
        with (ROOT/'logs/ucsc-fixture.log').open('w') as log:subprocess.run(star_cmd(gtf,reads,str(fixture)+'/'),check=True,stdout=log,stderr=log)
    import pysam
    with pysam.AlignmentFile(str(fixture/'Aligned.toTranscriptome.out.bam'),'rb') as bam:actual=set(bam.references)
    expected=set()
    with pathlib.Path(str(ref)+'.transcripts.fa').open() as f:
        for line in f:
            if line.startswith('>'):expected.add(line[1:].strip().split()[0])
    assert actual==expected,(len(actual),len(expected),list(expected-actual)[:10])
    (ROOT/'config/ucsc-fixture-test.json').write_text(json.dumps({'STAR_transcripts':len(actual),'RSEM_transcripts':len(expected),'transcript_ids_exactly_equal':True,'input_pairs':1000,'strategy':'complete corrected GTF supplied during STAR alignment; original genome index retained'},indent=2))
    def run(row):
        sample=row['SRR'];base=ROOT/'data/rnaseq-ucsc'/sample;base.parent.mkdir(exist_ok=True)
        (ROOT/'config'/f'{sample}.ucsc-completed.json').unlink(missing_ok=True)
        libc=ctypes.CDLL(None,use_errno=True)
        memory_files=[]
        def ramfile(path):
            path=pathlib.Path(path);path.parent.mkdir(exist_ok=True,parents=True)
            fd=libc.memfd_create(path.name.encode(),0)
            if fd<0:raise OSError(ctypes.get_errno(),'memfd failed')
            if path.is_symlink():path.unlink()
            path.symlink_to(f'/proc/{os.getpid()}/fd/{fd}')
            memory_files.append((path,fd))
        for suffix in ['.Aligned.out.bam','.Aligned.toTranscriptome.out.bam']:
            ramfile(str(base)+suffix)
        for suffix in ['.dat','_alignable_1.fq','_alignable_2.fq','_unalignable_1.fq','_unalignable_2.fq','_alignable_1.fq.ridx','_alignable_2.fq.ridx']:
            ramfile(base.parent/(sample+'.temp')/(sample+suffix))
        cmds=[star_cmd(gtf,[str(SOURCE/x) for x in row['fastq_files'].split(';')],str(base)+'.')]
        cmds.append([str(BIN/'rsem-calculate-expression'),'--alignments','--paired-end','--strandedness','none','--no-bam-output','-p',str(THREADS),str(base)+'.Aligned.toTranscriptome.out.bam',str(ref),str(base)])
        with (ROOT/'logs'/f'{sample}.ucsc.log').open('w') as log:
            for cmd in cmds:subprocess.run(cmd,check=True,stdout=log,stderr=log)
        (ROOT/'config'/f'{sample}.ucsc-commands.json').write_text(json.dumps({'commands':cmds,'gtf_fd_source':'reference/gencode.vM21.primary_assembly.annotation.ucsc.gtf.gz'},indent=2))
        ephemeral=[]
        for path,fd in memory_files:
            ephemeral.append({'temporary_path':str(path.relative_to(ROOT)),'bytes':os.fstat(fd).st_size,'storage':'anonymous RAM file, regenerated by exact command'})
            if path.is_symlink():path.unlink()
            os.close(fd)
        (ROOT/'config'/f'{sample}.memory-temporaries.json').write_text(json.dumps(ephemeral,indent=2))
        (ROOT/'config'/f'{sample}.ucsc-completed.json').write_text(json.dumps({'run':sample,'exit_code':0}))
        return sample
    rows=[r for r in csv.DictReader((ROOT/'config/samples.tsv').open(),delimiter='\t',lineterminator='\n') if r['assay']=='RNA-Seq']
    with concurrent.futures.ThreadPoolExecutor(max_workers=JOBS) as pool:
        for runid in pool.map(run,rows):print(runid,'corrected M21/RSEM completed',flush=True)
    os.close(fd)
if __name__=='__main__':main()
