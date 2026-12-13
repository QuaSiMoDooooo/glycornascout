#!/usr/bin/env python3
# Purpose: Build the curated RNVU1-18 BLAST example from a saved RNA detail response
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
from pathlib import Path
import argparse
import hashlib
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from glycoserver.blast_analysis import run_analysis,save_json

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--detail',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--blastn',required=True)
    args=parser.parse_args()
    detail=json.loads(args.detail.read_text())
    target=next(iter(detail['sequences'].values()))['sequence']
    assert detail['rna_id']=='URS000032B6B6_9606' and len(target)==164
    # Target positions 15–150, two substitutions, insertion after target 84.
    fragment=list(target[14:150])
    changes=[]
    for position in [45,114]:
        original=target[position-1];replacement='A' if original!='A' else 'C'
        fragment[position-15]=replacement
        changes.append(dict(target_position_1based=position,original=original,replacement=replacement))
    query=''.join(fragment[:70])+'AAC'+''.join(fragment[70:])
    args.output.mkdir(parents=True,exist_ok=True)
    save_json(args.output/'request.json',dict(query=f'>query\n{query}\n',target=f'>URS000032B6B6_9606 RNVU1-18\n{target}\n',task='blastn-short',evalue=10))
    result=run_analysis(args.output,args.blastn)
    assert result['hsps'] and result['hsps'][0]['mismatch']>=2 and result['hsps'][0]['gaps']>=3,result['hsps'][:1]
    save_json(args.output/'example-source.json',dict(source_job='21-Cell-GSE136967-demo',rna_id=detail['rna_id'],rna_name=detail['rna_name'],
      source_route='#/jobs/21-Cell-GSE136967-demo/rna/URS000032B6B6_9606',target_source=next(iter(detail['sequences'].values()))['source'],
      target_sha256=hashlib.sha256(target.encode()).hexdigest(),query_fragment_1based=[15,150],substitutions=changes,insertion=dict(after_target_position_1based=84,sequence='AAC')))
    for name in ['query.fasta','target.fasta','alignments.raw.tsv','blast.log']:
        (args.output/name).unlink(missing_ok=True)
    print(json.dumps(result['summary']));print(result['hsps'][0])

if __name__=='__main__':main()
