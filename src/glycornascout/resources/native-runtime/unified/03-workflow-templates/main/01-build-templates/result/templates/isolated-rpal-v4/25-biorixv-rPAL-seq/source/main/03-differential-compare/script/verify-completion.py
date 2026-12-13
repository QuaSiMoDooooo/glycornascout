#!/usr/bin/env python3
# Purpose: Independently validate complete library, pileup and statistical output contracts
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-26
import concurrent.futures
import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[3]
PRE = ROOT / 'main/01-preprocess'
ALIGN = ROOT / 'main/02-align-quantify'
DE = ROOT / 'main/03-differential-compare'
SAMTOOLS = '/mnt/raid/wutian/.conda/envs/glycorna/bin/samtools'
# Operational snapshots continue changing after scientific outputs are frozen.
MANIFEST_EXCLUSIONS = frozenset({
    'final-validation.json', 'output-sha256.tsv', 'workflow.log',
    'io-control-state.json', 'scheduled-monitor-status.json', 'workflow-complete.json',
})
sys.path.insert(0, str(ALIGN / 'script'))
from recovery_gates import recovery_gate


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_sha256(path):
    sha = hashlib.sha256()
    with path.open('rb') as handle:
        while block := handle.read(8 * 1024 * 1024):
            sha.update(block)
    return sha.hexdigest()


def digest(path):
    return dict(path=str(path.relative_to(ROOT)), bytes=path.stat().st_size, sha256=file_sha256(path))


def validate_library(sm):
    name = sm['library_name']
    result = ALIGN / 'result' / name
    status = json.loads((result / 'complete.json').read_text())
    diagnostics = (result / 'commands.log').read_text().lower()
    if 'file exists' in diagnostics or 'failed to create' in diagnostics:
        # Only the two independently replayed coordinate BAMs retain their old
        # command logs; name-sort replays must have clean current command logs.
        affected = json.loads((ALIGN / 'result/sort-collision-affected-libraries.json').read_text())
        require(any(row['library'] == name and row['stage'] == 'coordsort' for row in affected),
                f'Unresolved sort diagnostic in current library log: {name}')
        receipt = json.loads((result / 'hard-repair-verification.json').read_text())
        require(receipt['status'] == 'PASS' and receipt['direct_fingerprint'] == receipt['sorted_fingerprint'],
                f'Unverified coordinate replay for historical sort diagnostic: {name}')
    em = json.loads((result / 'em-meta.json').read_text())
    expected = dict(beta=.1, gamma=1., max_iters=30, tol=.001, min_mapq=0, umi_length=12, shards=64)
    for key, value in expected.items():
        require(float(em[key]) == value, f'EM scientific parameter mismatch: {name}/{key}')
    require(em['weight_mode'] == 'AS' and em['umi_from'] == 'qname' and em['qname_split'] == '_', f'EM definition mismatch: {name}')
    c1 = json.loads((PRE / 'result' / name / 'pass1.json').read_text())['read_counts']
    c2 = json.loads((PRE / 'result' / name / 'pass2.json').read_text())['read_counts']
    require(status['sample'] == name and status['species'] == sm['species'], f'Library identity mismatch: {name}')
    require(c1['input'] == int(sm['expected_reads']) == status['raw_reads'], f'Raw reads mismatch: {name}')
    require(c1['output'] == c2['input'] and c2['output'] == status['trimmed_reads'], f'Trimming continuity mismatch: {name}')
    counts = pd.read_csv(result / 'counts.tsv', sep='\t')
    require(not counts.iloc[:, 0].duplicated().any(), f'Duplicate transcript: {name}')
    require(np.isfinite(counts['count']).all() and counts['count'].ge(0).all(), f'Invalid EM counts: {name}')
    require(abs(counts['count'].sum() - status['umi_groups']) < .02, f'EM conservation mismatch: {name}')
    bam = result / 'hard.coord.bam'
    subprocess.run([SAMTOOLS, 'quickcheck', '-v', str(bam)], check=True)
    with pysam.AlignmentFile(str(bam), 'rb') as handle:
        require(handle.has_index(), f'Missing BAM index: {name}')
        require(handle.header.to_dict()['HD']['SO'] == 'coordinate', f'Unsorted hard BAM: {name}')
        indexed_records = handle.mapped + handle.unmapped
    require(indexed_records == status['umi_groups'] == status['hard_bam_reads'], f'BAM index conservation mismatch: {name}')
    pileup = json.loads((DE / 'data/pileup' / f'{name}.complete.json').read_text())
    require(pileup['status'] == 'PASS' and pileup['library'] == name and pileup['positions'] > 0, f'Invalid pileup: {name}')
    require((DE / 'data/pileup' / f'{name}.cpup.tsv.gz').stat().st_size == pileup['bytes'], f'Pileup file changed: {name}')
    return dict(library=name, raw_reads=status['raw_reads'], umi_groups=status['umi_groups'], indexed_records=indexed_records)


def main():
    repairs = recovery_gate(ROOT)
    require(repairs['status'] == 'PASS', f'Collision recovery incomplete: {repairs}')
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    input_status = json.loads((PRE / 'result/input-verification.json').read_text())
    require(len(samples) == 244 and input_status['runs'] == input_status['passed'] == 624, 'Input scope incomplete')
    streamed = json.loads((ALIGN / 'result/streamed-sort-verification.json').read_text())
    adaptations = json.loads((ROOT / 'main/config/em-adaptations.json').read_text())
    live_sha = hashlib.sha256((ALIGN / 'script/umi-em-dedup.py').read_bytes()).hexdigest()
    require(streamed['status'] == 'PASS' and streamed['prefix_reduced_shards_byte_identical'] == 64
            and streamed['counts_byte_identical'] and streamed['all_hard_SAM_records_identical'],
            'Streamed-sort equivalence verification incomplete')
    require(live_sha == adaptations['live_sha256'] == streamed['candidate_sha256'], 'Validated EM source has changed')
    for row in json.loads((ROOT / 'main/config/streamed-sort-fixture.json').read_text()):
        require(file_sha256(ALIGN / 'data/streamed-sort-validation' / row['raw_path']) == row['raw_sha256'],
                f'Preserved sort-verification input changed: {row["raw_path"]}')
    for row in pd.read_csv(ROOT / 'main/config/reference-manifest.tsv', sep='\t').itertuples():
        require(file_sha256(ROOT / row.path) == row.sha256, f'Reference changed: {row.species}')
    for row in pd.read_csv(ROOT / 'main/config/source-documents.tsv', sep='\t').itertuples():
        require(file_sha256(Path(row.path)) == row.sha256, f'Source document changed: {row.path}')
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        libraries = list(pool.map(validate_library, samples))
    require(sum(x['raw_reads'] for x in libraries) == 8053285560, 'Raw read sum mismatch')
    diagnostic = json.loads((ALIGN / 'result/VA3h-technical-run-diagnostic.json').read_text())
    va3h = next(x for x in libraries if x['library'] == 'VA3h')
    require(diagnostic['independent_union_groups'] == diagnostic['whole_library_groups'] == va3h['umi_groups'],
            'VA3h independent union does not match whole-library UMI groups')
    require(sum(x['raw_reads'] for x in diagnostic['runs']) == va3h['raw_reads'], 'VA3h diagnostic input scope mismatch')
    require(sum(x['unique_umi_sequence'] for x in diagnostic['runs']) == diagnostic['summed_per_run_groups'],
            'VA3h diagnostic per-run sum mismatch')
    groups = {s['experiment_group'] for s in samples}
    for source in ['raw-reanalysis', 'author-paper-reanalysis']:
        summary = pd.read_csv(DE / 'result' / source / 'group-summary.csv')
        require(set(summary.group) == groups and len(summary) == 23, f'DE groups incomplete: {source}')
        for row in summary.itertuples():
            folder = DE / 'result' / source / row.group_id
            normal = pd.read_csv(folder / 'normalization.csv')
            wide = normal.pivot(index='replicate', columns='condition', values='size_factor')
            offset = np.log2(wide.IP / wide.Control).mean()
            require(abs(offset - row.correction_offset) < 1e-10, f'Mean offset mismatch: {source}/{row.group}')
            wald = pd.read_csv(folder / 'wald-all.csv')
            require(len(wald) == row.transcripts_tested and not wald.transcript_id.duplicated().any(), f'DE table incomplete: {source}/{row.group}')
            strict = pd.read_csv(folder / 'wald-tp.csv')
            require(set(strict.transcript_id) == set(wald.loc[wald.true_positive, 'transcript_id']), f'Strict TP mismatch: {source}/{row.group}')
            require(len(pd.read_csv(folder / 'family-tp.csv')) == row.family_hits, f'Family summary mismatch: {source}/{row.group}')
        clustering = pd.read_csv(DE / 'result' / f'{source}-clustering/statistics.csv')
        require(len(clustering) == 4 and np.isfinite(clustering.manova_Wilks_p).all(), f'Clustering incomplete: {source}')
    for source in ['raw', 'author']:
        for sg in ['hematopoietic', 'non-hematopoietic']:
            for test in ['total', 'sgidshare']:
                stem = DE / 'result' / f'{source}-variants' / f'{sg}.{test}'
                table = pd.read_csv(str(stem) + '.all.csv')
                hits = pd.read_csv(str(stem) + '.hits.csv')
                require(len(table) > 0 and not table.chr_pos.duplicated().any(), f'Invalid variant table: {stem}')
                require(table.padj.between(0, 1).all(), f'Invalid variant FDR: {stem}')
                require(set(hits.chr_pos) == set(table.loc[table.hit, 'chr_pos']), f'Variant hit mismatch: {stem}')
        gc = pd.read_csv(DE / 'result' / f'{source}-sequence-context/delta-gc.csv')
        require(len(gc) == 22 and gc.permutation_q.between(0, 1).all(), f'Sequence context incomplete: {source}')
    files = set()
    for name in ['01-preprocess', '02-align-quantify', '03-differential-compare']:
        stage = ROOT / 'main' / name
        for role in ['script', 'result', 'figure']:
            for path in (stage / role).rglob('*'):
                if not path.is_file() or '__pycache__' in path.parts or path.name in MANIFEST_EXCLUSIONS:
                    continue
                if path.suffix in ['.bam', '.bai', '.gz', '.tsv', '.csv', '.pdf', '.png', '.R', '.py', '.json']:
                    files.add(path)
    with concurrent.futures.ThreadPoolExecutor(1) as pool:
        manifest = list(pool.map(digest, sorted(files)))
    pd.DataFrame(manifest).to_csv(DE / 'result/output-sha256.tsv', sep='\t', index=False)
    report = dict(status='PASS', verified_at=datetime.datetime.now().astimezone().isoformat(),
                  libraries=len(libraries), input_runs=624, recovery_gate=repairs,
                  raw_reads=sum(x['raw_reads'] for x in libraries),
                  umi_groups=sum(x['umi_groups'] for x in libraries), pileups=244, deseq2_groups=23,
                  variant_tables=8, clustering_embeddings=8, sequence_context_supergroups=4,
                  hashed_outputs=len(manifest), hashed_bytes=sum(x['bytes'] for x in manifest),
                  manifest_exclusions=sorted(MANIFEST_EXCLUSIONS),
                  checks=['input SHA256 completion', 'sample identity', 'two-pass trimming continuity',
                          'independent EM count sum', 'BAM quickcheck and fresh BAI counts',
                          'pileup schema-validation checkpoint and size', 'DE group scope and offset mean',
                          'strict family summaries', 'variant FDR and hit membership',
                          'clustering and 11-mer output completeness', 'VA3h independent technical-run union',
                          'validated streamed-sort EM source SHA256'])
    (DE / 'result/final-validation.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
