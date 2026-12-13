#!/usr/bin/env python3
# Purpose: Validate the O-derived N primary workflow, weighted unique assignment and outputs
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))


def fixture_checks(directory):
    fastq=directory/'fixture.fastq.gz'
    with gzip.open(fastq,'wt') as handle:
        handle.write('@one\nACGT\n+\nIIII\n@two\nTGCA\n+\nIIII\n@three\nACGT\n+\nIIII\n')
    prefix=directory/'fixture.adapter'
    subprocess.run([sys.executable,str(ROOT/'script/collapse-reads.py'),str(fastq),str(prefix)],check=True)
    weights=read(Path(str(prefix)+'.weights.tsv'))
    assert {r['sequence']:int(r['count']) for r in weights}=={'ACGT':2,'TGCA':1}
    with gzip.open(fastq,'wt') as handle:
        handle.write('@broken\nACGT\n+\nIII\n')
    assert subprocess.run([sys.executable,str(ROOT/'script/collapse-reads.py'),str(fastq),str(prefix)],capture_output=True).returncode != 0
    spec=importlib.util.spec_from_file_location('unique_fixture',ROOT/'script/run-blast-short-unique.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # Exercise the O ranking: pident, qcovs, qcovhsp, bitscore, then lexical subject ID.
    lines=[]
    for q,s,identity,coverage,score in [('q1','r2',100,100,50),('q1','r1',100,100,50),
                                       ('q2','r1',99,100,70),('q2','r3',100,90,40)]:
        lines.append(f'{q},{s},{identity},30,{coverage},{coverage},{coverage},0,0,1,30,1,30,.001,{score}\n')
    class FakeProcess:
        stdout=lines
        def wait(self):
            return 0
    metadata={x:{'canonical_id':x,'rna_class':'tRNA'} for x in ['r1','r2','r3']}
    output=directory/'fixture.assignment.tsv'
    query=directory/'query.fa'
    with patch.object(module.subprocess,'Popen',return_value=FakeProcess()):
        diagnostic=module.run_query(query,output,{'q1':3,'q2':2},metadata,100,'fixture-db')
    rows=read(output)
    assert [(x['query_id'],x['subject_id'],int(x['count'])) for x in rows]==[('q1','r1',3),('q2','r3',2)]
    assert diagnostic['assigned_reads']==5 and diagnostic['tied_best_queries']==1
    class FailedProcess(FakeProcess):
        def wait(self):
            return -9
    with patch.object(module.subprocess,'Popen',return_value=FailedProcess()):
        try:
            module.run_query(query,output,{'q1':3,'q2':2},metadata,100,'fixture-db')
        except RuntimeError:
            pass
        else:
            raise AssertionError('Nonzero BLAST exit must fail validation')


def scan_fastq(path):
    records=0
    with gzip.open(path,'rt',encoding='ascii') as handle:
        while True:
            name=handle.readline()
            if not name:
                break
            sequence,plus,quality=handle.readline(),handle.readline(),handle.readline()
            assert name.startswith('@') and plus.startswith('+')
            assert len(sequence.rstrip())==len(quality.rstrip()) and sequence.strip()
            records+=1
    return records


def main():
    with tempfile.TemporaryDirectory(prefix='validate-',dir=ROOT/'data') as temp:
        fixture_checks(Path(temp))
    assert json.loads((ROOT/'result/input-validation.json').read_text())['status']=='PASS'
    target=json.loads((ROOT/'reference/short-target-manifest.json').read_text())
    assert target['class_counts']=={'snoRNA':1993,'tRNA':549}
    assert target['author_sequence_fallbacks']==0 and target['sequence_count']==2542
    mirna=json.loads((ROOT/'reference/mirna-reference-manifest.json').read_text())
    assert mirna['author_rows']==mirna['author_name_length_matches']==599
    metadata={r['subject_id']:r for r in read(ROOT/'reference/short-target-metadata.tsv')}
    assert len(metadata)==2542
    qc={r['run']:r for r in read(ROOT/'result/read-qc.tsv')}
    total_chunks=0
    for run,raw in [('SRR30750802',10507453),('SRR30750801',16101892)]:
        metrics=json.loads((ROOT/f'data/{run}.adapter.json').read_text())
        for branch,key in [('clean','quality_trimmed_reads'),('adapter','adapter_filtered_reads')]:
            assert scan_fastq(ROOT/f'data/{run}.{branch}.fastq.gz')==int(qc[run][key])<=raw
        weights={r['query_id']:int(r['count']) for r in read(ROOT/f'data/{run}.adapter.weights.tsv')}
        assert len(weights)==metrics['unique_sequences'] and sum(weights.values())==metrics['reads']
        success=json.loads((ROOT/f'result/mirdeep/adapter/{run}/success.json').read_text())
        fingerprint=success['input_fingerprint']
        with (ROOT/f'data/{run}.adapter.weights.tsv').open('rb') as handle:
            assert fingerprint['weights_sha256']==hashlib.file_digest(handle,'sha256').hexdigest()
        for kind in ['mature','hairpin']:
            assert fingerprint[f'{kind}_sha256']==mirna['human_files'][kind]['sha256']
        directory=ROOT/f'data/blast-short-unique-target/{run}.adapter'
        chunks=json.loads((directory/'chunks.json').read_text())
        assert len(chunks)==(metrics['unique_sequences']+4999)//5000
        counts=collections.Counter()
        assigned=set()
        for name in chunks:
            query=directory/name
            done=json.loads(query.with_suffix('.done.json').read_text())
            assert done['returncode']==0 and not done.get('terminated_after_stdout',False)
            cmd=done['command']
            for parameter,value in [('-task','blastn-short'),('-evalue','0.01'),('-max_target_seqs','100'),('-max_hsps','1'),('-num_threads','4')]:
                assert cmd[cmd.index(parameter)+1]==value
            rows=read(query.with_suffix('.assignment.tsv'))
            assert len(rows)==done['assigned_queries']
            assert sum(int(r['count']) for r in rows)==done['assigned_reads']
            for row in rows:
                assert row['query_id'] not in assigned
                assigned.add(row['query_id'])
                assert weights[row['query_id']]==int(row['count'])
                meta=metadata[row['subject_id']]
                assert (meta['canonical_id'],meta['rna_class'])==(row['canonical_id'],row['rna_class'])
                counts[(row['rna_class'],row['canonical_id'])]+=int(row['count'])
        assert sum(counts.values())<=metrics['reads']
        for kind in ['snoRNA','tRNA']:
            comparison=read(ROOT/f'result/short-unique-target-{run}.adapter.{kind}.comparison.tsv')
            assert all(float(x['reproduced_count'])==counts[(kind,x['rna_id'])] for x in comparison)
        total_chunks+=len(chunks)
    acceptance=read(ROOT/'result/mainline-acceptance.tsv')
    assert len(acceptance)==6
    for row in acceptance:
        comparison=read(ROOT/row['source_comparison'])
        assert len({x['rna_id'] for x in comparison})==len(comparison)
        assert all(x['author_count']=='NA' for x in comparison if x['author_present']=='0')
        observed=sum(float(x['reproduced_count'])>0 for x in comparison)
        assert observed==int(row['detected_ids'])
    candidates=read(ROOT/'result/reproduced-n-glycorna-long.tsv')
    assert len({(x['sample'],x['rna_class'],x['rna_id']) for x in candidates})==len(candidates)
    assert all(float(x['counts'])>0 for x in candidates)
    result={'status':'PASS','checks':['weighted_collapse_and_malformed_fastq','unique_ranking_tie_and_nonzero_exit_fixture',
        '8_immutable_inputs_and_4_reference_copies','2542_independent_target_sequences_without_author_fallback',
        '599_miRNA_author_name_lengths','four_full_processed_FASTQ_integrity_scans','all_short_BLAST_exits_zero_and_weighted_unique_assignments',
        'two_current_miRDeep2_checkpoints','six_mainline_comparisons_and_positive_unique_candidates'],
        'completed_blast_chunks':total_chunks,'numerical_equivalence':{r['sample']+':'+r['rna_class']:r['numerical_acceptance'] for r in acceptance}}
    (ROOT/'result/validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
