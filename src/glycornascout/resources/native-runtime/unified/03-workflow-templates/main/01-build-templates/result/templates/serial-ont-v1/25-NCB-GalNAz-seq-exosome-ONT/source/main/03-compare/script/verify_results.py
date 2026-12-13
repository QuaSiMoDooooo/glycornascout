#!/usr/bin/env python3
# Purpose: Validate independent ONT outputs, mass conservation, and sample-level provenance
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26
from __future__ import annotations
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from collections import defaultdict
import sys

ROOT=Path(__file__).resolve().parents[3]
RAW=ROOT.parents[1]/'rawdata/newdata/25 NCB GalNAz-seq exosome ONT/SRA'
RESULT=ROOT/'main/02-align-count/result'
DATA=ROOT/'main/02-align-count/data'
OUT=ROOT/'main/03-compare/result'

def read(path):
    with path.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))

def write(path,records):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)

def number(*args):
    return int(subprocess.run(['samtools','view','-c',*args],capture_output=True,text=True,check=True).stdout)

def main():
    checks=[]
    def check(name,observed,expected,passed):
        checks.append(dict(check=name,observed=observed,expected=expected,status='PASS' if passed else 'FAIL'))
    samples=read(ROOT/'main/config/samples.tsv')
    audit=read(ROOT/'main/01-input-audit/result/input_fastq_audit.tsv')
    audit={r['run_accession']:r for r in audit}
    check('sample_count',len(samples),18,len(samples)==18 and len({s['run_accession'] for s in samples})==18)
    check('input_validation',sum(r['status']=='PASS' for r in audit.values()),18,len(audit)==18 and all(r['status']=='PASS' for r in audit.values()))
    official={}
    for line in (ROOT/'main/config/gencode43_MD5SUMS.txt').read_text().splitlines():
        fields=line.split()
        if len(fields)==2:official[fields[1]]=fields[0]
    refs=[DATA/'reference/GRCh38.primary_assembly.genome.fa.gz',RAW/'reference/gencode.v43.annotation.gtf.gz',RAW/'reference/gencode.v43.transcripts.fa.gz']
    fingerprints=[]
    for p in refs:
        md5=hashlib.md5();sha=hashlib.sha256()
        with p.open('rb') as f:
            for b in iter(lambda:f.read(2**20),b''):md5.update(b);sha.update(b)
        check(p.name+'_official_MD5',md5.hexdigest(),official[p.name],md5.hexdigest()==official[p.name])
        fingerprints.append(dict(file=str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p),bytes=p.stat().st_size,md5=md5.hexdigest(),sha256=sha.hexdigest(),source='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_43/'+p.name))
    write(OUT/'reference_checksums.tsv',fingerprints)
    summaries=[]
    sums={}
    for mode,folder in [('ont',DATA),('default',DATA/'salmon_default')]:
        for level in ['transcript','gene','label']:
            totals=defaultdict(float);seen=set()
            for row in read(folder/f'{level}_numreads.tsv'):
                if row['feature_id'] in seen:raise ValueError('Duplicate matrix identifier')
                seen.add(row['feature_id'])
                for s in samples:
                    run=s['run_accession'];v=float(row[run])
                    if not math.isfinite(v) or v<0:raise ValueError('Invalid matrix value')
                    totals[run]+=v
            sums[mode,level]=totals
    for s in samples:
        run=s['run_accession'];total=int(audit[run]['read_count'])
        row={'run_accession':run,'cell_material':s['cell_material'],'label_capture':s['label_capture'],'input_reads':total,'bases':int(audit[run]['base_count']),'length_mean':float(audit[run]['length_mean']),'length_median':audit[run]['length_median']}
        qc=RESULT/'nanoqc'/run/'nanoQC.html'
        check(run+'_nanoQC_report',qc.is_file(),True,qc.is_file() and qc.stat().st_size>1000)
        for ref,subdir in [('genome','genome_bam'),('transcriptome','transcript_bam')]:
            bam=RESULT/subdir/f'{run}.bam'
            r=subprocess.run(['samtools','quickcheck','-v',str(bam)],capture_output=True,text=True)
            check(run+'_'+ref+'_BAM',r.returncode,0,r.returncode==0)
            primary=number('-F','2304',str(bam));mapped=number('-F','2308',str(bam));unmapped=number('-f','4','-F','2304',str(bam))
            check(run+'_'+ref+'_read_conservation',primary,total,primary==total and mapped+unmapped==total)
            row[ref+'_mapped_reads']=mapped;row[ref+'_mapped_percent']=100*mapped/total
            header=subprocess.run(['samtools','view','-H',str(bam)],capture_output=True,text=True,check=True).stdout.splitlines()[0]
            required='SO:coordinate' if ref=='genome' else 'SO:queryname'
            check(run+'_'+ref+'_sort_order',header,required,required in header)
        for mode,subdir in [('ont','salmon'),('default','salmon_default')]:
            quant=RESULT/subdir/run
            meta=json.loads((quant/'aux_info/meta_info.json').read_text())
            check(run+'_'+mode+'_salmon_processed',meta['num_processed'],total,meta['num_processed']==total)
            cmd=json.loads((quant/'cmd_info.json').read_text())
            check(run+'_'+mode+'_salmon_mode','ont' in cmd,mode=='ont',('ont' in cmd)==(mode=='ont'))
            rows=read(quant/'quant.sf');assigned=sum(float(r['NumReads']) for r in rows);tpm=sum(float(r['TPM']) for r in rows)
            check(run+'_'+mode+'_TPM_sum',round(tpm,5),1000000,abs(tpm-1e6)<1)
            for level in ['transcript','gene','label']:
                matrix_total=sums[mode,level][run]
                check(run+'_'+mode+'_'+level+'_mass_conservation',round(matrix_total-assigned,6),'absolute difference < 0.01',abs(matrix_total-assigned)<.01)
            row[mode+'_assigned_NumReads']=assigned
        check(run+'_genome_index',Path(str(RESULT/'genome_bam'/f'{run}.bam')+'.bai').is_file(),True,Path(str(RESULT/'genome_bam'/f'{run}.bam')+'.bai').is_file())
        summaries.append(row)
    write(RESULT/'alignment_summary.tsv',summaries)
    expected_rows=112
    recovery=read(OUT/'author_recovery.tsv')
    check('author_comparison_row_count',len(recovery),expected_rows,len(recovery)==expected_rows)
    hek=read(OUT/'author_HEK293T_figure3c.tsv')
    check('author_HEK293T_figure3c_row_count',len(hek),36,len(hek)==36)
    edge_files=list(OUT.glob('edgeR_*_*.tsv'))+list((OUT/'salmon_default').glob('edgeR_*_*.tsv'))
    check('edgeR_analysis_output_count',len(edge_files),36,len(edge_files)==36)
    primary=next(r for r in read(OUT/'venn_comparison.tsv') if r['mode']=='ont' and r['filter']=='nonzero' and r['log2FC_cutoff']=='4')
    counts=[int(primary[k]) for k in ['reproduced_cell_only','reproduced_shared','reproduced_exosome_only']]
    checks.append(dict(check='paper_Fig2f_exact_set_counts',observed='/'.join(map(str,counts)),expected='44/52/16',status='EXACT' if counts==[44,52,16] else 'NOT_EXACT'))
    write(OUT/'validation_checks.tsv',checks)
    failed=[r for r in checks if r['status']=='FAIL']
    print(f'Technical checks PASS={sum(r["status"]=="PASS" for r in checks)} FAIL={len(failed)}')
    print('Scientific set counts:',counts,'paper [44,52,16]')
    if failed:
        for r in failed:print(r)
        raise SystemExit(1)

if __name__=='__main__':main()
