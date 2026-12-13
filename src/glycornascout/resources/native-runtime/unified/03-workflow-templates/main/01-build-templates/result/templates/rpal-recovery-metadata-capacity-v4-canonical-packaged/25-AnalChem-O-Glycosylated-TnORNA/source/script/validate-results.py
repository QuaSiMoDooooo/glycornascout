#!/usr/bin/env python3
# Purpose: Validate complete FASTQ processing, reference provenance and comparison invariants
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    checks = []
    with tempfile.TemporaryDirectory(prefix='validation-', dir=ROOT / 'data') as temp:
        directory = Path(temp)
        fastq = directory / 'fixture.fastq.gz'
        with gzip.open(fastq, 'wt') as out:
            out.write('@one\nACGT\n+\nIIII\n@two\nTGCA\n+\nIIII\n@three\nACGT\n+\nIIII\n')
        prefix = directory / 'fixture.branch'
        subprocess.run([sys.executable, str(ROOT/'script/collapse-reads.py'), str(fastq), str(prefix)], check=True)
        result = json.loads(Path(str(prefix)+'.json').read_text())
        assert result['reads'] == 3 and result['unique_sequences'] == 2
        assert result['bases'] == 12 and result['q30_bases'] == 12
        with Path(str(prefix)+'.weights.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        assert {r['sequence']: int(r['count']) for r in rows} == {'ACGT':2, 'TGCA':1}
        with gzip.open(fastq, 'wt') as out:
            out.write('@broken\nACGT\n+\nIII\n')
        failed = subprocess.run([sys.executable, str(ROOT/'script/collapse-reads.py'),str(fastq),str(prefix)], capture_output=True)
        assert failed.returncode != 0
        checks.extend(['collapse_preserves_abundance','collapse_validates_fastq','dotted_output_prefix_preserved'])
        spec=importlib.util.spec_from_file_location('compare_fixture',ROOT/'script/compare-results.py')
        module=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.ROOT=directory
        (directory/'result').mkdir()
        chunkdir=directory/'data/blast/fixture'
        chunkdir.mkdir(parents=True)
        (directory/'data/fixture.weights.tsv').write_text('query_id\tcount\tsequence\nq1\t3\tAAAA\nq2\t2\tCCCC\n')
        (chunkdir/'chunks.json').write_text('["chunk.fa"]')
        (chunkdir/'chunk.done.json').write_text('{}')
        with gzip.open(chunkdir/'chunk.csv.gz','wt') as out:
            for query,subject,score in [('q1','r1',50),('q1','r1',49),('q1','r2',45),('q1','r3',50),('q2','r1',60)]:
                out.write(f'{query},{subject},100,4,100,100,100,0,0,1,4,1,4,0.001,{score}\n')
        meta={'r1':{'rna_class':'tRNA','canonical_id':'A'},'r2':{'rna_class':'tRNA','canonical_id':'A'},'r3':{'rna_class':'tRNA','canonical_id':'B'}}
        all_hits,best,fractional=module.count_blast('fixture','literal',meta)
        assert all_hits=={('tRNA','A'):5,('tRNA','B'):3}
        assert best=={('tRNA','A'):5,('tRNA','B'):3}
        assert fractional=={('tRNA','A'):3.5,('tRNA','B'):1.5}
        checks.append('blast_hsp_and_alias_deduplication_and_tie_weighting')
    with (ROOT/'config/input-checksums.tsv').open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            digest=hashlib.sha256()
            with Path(row['path']).open('rb') as inp:
                for block in iter(lambda:inp.read(8*1024*1024),b''):
                    digest.update(block)
            assert digest.hexdigest()==row['sha256'], row['path']
    checks.append('all_raw_inputs_and_original_tables_unchanged')
    metadata = {}
    with (ROOT/'reference/ncrna-metadata.tsv').open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            assert row['subject_id'] not in metadata
            metadata[row['subject_id']]=row
    assert len(list((ROOT/'reference/rfam-full').glob('RF*.fa.gz')))==2791
    checks.append('independent_reference_2791_families_and_unique_subject_ids')
    mirna_config = json.loads((ROOT / 'config/mirna-reference.json').read_text())
    mirna_reference = json.loads((ROOT / 'reference/mirna-reference-manifest.json').read_text())
    assert mirna_config['release'] == mirna_reference['release'] == '22.1'
    assert mirna_config['sources'] == mirna_reference['source_files']
    assert mirna_reference['author_rows'] == mirna_reference['author_name_length_matches'] == 559
    for kind in ('mature', 'hairpin'):
        source = mirna_config['sources'][kind]
        assert hashlib.sha256((ROOT / source['path']).read_bytes()).hexdigest() == source['sha256']
        human = mirna_reference['human_files'][kind]
        assert hashlib.sha256((ROOT / human['path']).read_bytes()).hexdigest() == human['sha256']
    checks.append('mirbase_22_1_sources_and_human_references_pinned')
    for run, raw in [('SRR30750800',14329837),('SRR30750799',14624117)]:
        clean=json.loads((ROOT/f'data/{run}.json').read_text())
        trimmed=json.loads((ROOT/f'data/{run}.adapter.json').read_text())
        assert clean['reads'] <= raw and trimmed['reads'] <= clean['reads']
        assert sum(clean['lengths'].values())==clean['reads']
        assert sum(trimmed['lengths'].values())==trimmed['reads']
        for prefix in [run,run+'.adapter']:
            directory=ROOT/'data/blast'/prefix
            paths=json.loads((directory/'chunks.json').read_text())
            assert paths
            for name in paths:
                done=json.loads((directory/name).with_suffix('.done.json').read_text())
                assert done['returncode']==0
                assert done['command'][done['command'].index('-evalue')+1]=='0.01'
                assert '-task' not in done['command']
            branch='adapter' if prefix.endswith('.adapter') else 'literal'
            success = json.loads((ROOT/f'result/mirdeep/{branch}/{run}/success.json').read_text())
            fingerprint = success['input_fingerprint']
            assert fingerprint['mirbase_release'] == '22.1'
            for kind in ('mature', 'hairpin'):
                assert fingerprint[f'{kind}_sha256'] == mirna_reference['human_files'][kind]['sha256']
            with (ROOT / f'data/{prefix}.weights.tsv').open('rb') as handle:
                assert fingerprint['weights_sha256'] == hashlib.file_digest(handle, 'sha256').hexdigest()
            for kind in ['miRNA','snoRNA','tRNA']:
                with (ROOT/f'result/{run}.{branch}.{kind}.comparison.tsv').open() as handle:
                    rows=list(csv.DictReader(handle,delimiter='\t'))
                assert rows and len({r['rna_id'] for r in rows})==len(rows)
                tpm_sum=sum(float(r['reproduced_class_tpm']) for r in rows)
                assert abs(tpm_sum-1e6)<1e-4
                assert all(float(r['reproduced_count'])>=0 for r in rows)
    checks.extend(['all_full_library_stages_completed','comparison_ids_unique_and_tpm_sums_valid'])
    checks.append('all_mirdeep_runs_use_current_reference_and_weighted_inputs')
    with (ROOT/'result/acceptance-metrics.tsv').open() as handle:
        metrics=list(csv.DictReader(handle,delimiter='\t'))
    assert len(metrics)==12
    checks.append('twelve_sample_branch_class_comparisons_present')
    (ROOT/'result/validation.json').write_text(json.dumps(dict(status='PASS',checks=checks),indent=2)+'\n')
    print(json.dumps(dict(status='PASS',checks=checks),indent=2))


if __name__=='__main__':
    main()
