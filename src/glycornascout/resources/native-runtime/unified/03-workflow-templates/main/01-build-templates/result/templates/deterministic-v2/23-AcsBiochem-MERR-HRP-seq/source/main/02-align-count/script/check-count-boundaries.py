#!/usr/bin/env python3
# Purpose: Verify paired unstranded HTSeq counting and fragment conservation on scientific boundary cases
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json
from pathlib import Path
import subprocess
import pysam
from importlib.machinery import SourceFileLoader

ROOT=Path(__file__).resolve().parents[3]

def main():
    fixture=ROOT/'main/02-align-count/result/count-fixture'
    fixture.mkdir(exist_ok=True)
    gtf=fixture/'fixture.gtf'
    gtf.write_text('chr1'+chr(9)+'fixture'+chr(9)+'exon'+chr(9)+'100'+chr(9)+'300'+chr(9)+'.'+chr(9)+'+'+chr(9)+'.'+chr(9)+'gene_id "A"; transcript_id "A1";'+chr(10)+'chr1'+chr(9)+'fixture'+chr(9)+'exon'+chr(9)+'200'+chr(9)+'250'+chr(9)+'.'+chr(9)+'-'+chr(9)+'.'+chr(9)+'gene_id "B"; transcript_id "B1";'+chr(10))
    lines=['@HD'+chr(9)+'VN:1.6'+chr(9)+'SO:queryname','@SQ'+chr(9)+'SN:chr1'+chr(9)+'LN:1000']
    for name,pos,mapq,nh in [('a_unique',101,60,1),('b_ambiguous',201,60,1),('c_lowmapq',101,0,1),('d_multimap',101,60,2),('e_nofeature',501,60,1)]:
        for mate,p,mp,flag in [(1,pos,pos+40,99),(2,pos+40,pos,147)]:
            fields=[name,str(flag),'chr1',str(p),str(mapq),'20M','=',str(mp),'60' if mate==1 else '-60','A'*20,'I'*20,'NH:i:'+str(nh)]
            lines.append(chr(9).join(fields))
        if nh==2:
            for mate,p,mp,flag in [(1,601,641,355),(2,641,601,403)]:
                lines.append(chr(9).join([name,str(flag),'chr1',str(p),'60','20M','=',str(mp),'60' if mate==1 else '-60','A'*20,'I'*20,'NH:i:2']))
    for flag in [77,141]:
        lines.append(chr(9).join(['f_unmapped',str(flag),'*','0','0','*','*','0','0','A'*20,'I'*20]))
    sam=fixture/'fixture.sam';sam.write_text(chr(10).join(lines)+chr(10))
    cmd=['/mnt/raid/wutian/.conda/envs/glycorna/bin/htseq-count','-s','no','-r','name','-m','union','-t','exon','-i','gene_id','-a','10','--nonunique','none',str(sam),str(gtf)]
    result=subprocess.run(cmd,text=True,capture_output=True,check=True)
    observed={line.split(chr(9))[0]:int(line.split(chr(9))[1]) for line in result.stdout.splitlines()}
    expected={'A':1,'B':0,'__no_feature':1,'__ambiguous':1,'__too_low_aQual':1,'__not_aligned':1,'__alignment_not_unique':1}
    assert observed==expected,(observed,expected)
    assert sum(observed.values())==6
    safe_cmd=['/mnt/raid/wutian/.conda/envs/glycorna/bin/python',str(ROOT/'main/02-align-count/script/htseq-safe-quality.py'),*cmd[1:]]
    safe=subprocess.run(safe_cmd,text=True,capture_output=True,check=True)
    assert safe.stdout==result.stdout,(safe.stdout,result.stdout)
    module=SourceFileLoader('safe_quality',str(ROOT/'main/02-align-count/script/htseq-safe-quality.py')).load_module()
    qualities=[]
    for n in [1,2,3,150]:
        alignment=pysam.AlignedSegment();alignment.query_name='quality-boundary';alignment.flag=4
        alignment.query_sequence='G'*n;alignment.query_qualities=[37]*n
        proxy=module.StableQuality(alignment)
        for repetition in range(100):
            assert proxy.qual=='F'*n
        qualities.append({'length':n,'repetitions':100,'passed':True})
    (ROOT/'main/02-align-count/result/count-boundary-validation.json').write_text(json.dumps({'command':cmd,'safe_command':safe_cmd,'observed':observed,'expected':expected,'fragment_count':6,'standard_and_adapted_count_byte_equal':True,'quality_conversion':qualities,'passed':True},indent=2))
    print('HTSeq paired fragment boundaries: PASS',flush=True)

if __name__=='__main__':
    main()
