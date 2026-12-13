#!/usr/bin/env python3
# Purpose: Diagnose per-run versus whole-library UMI-sequence membership for count-total outliers
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import hashlib
import json
import logging
from pathlib import Path
import subprocess

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[3]
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
RAW = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq')
PARAMETERS = json.loads((ROOT / 'main/config/parameters.json').read_text())


def run(command, log):
    log.write(json.dumps([str(x) for x in command]) + '\n')
    log.flush()
    subprocess.run([str(x) for x in command], stdout=log, stderr=subprocess.STDOUT, check=True)


def pipe(left, right, log):
    log.write(json.dumps([[str(x) for x in left], [str(x) for x in right]]) + '\n')
    log.flush()
    a = subprocess.Popen([str(x) for x in left], stdout=subprocess.PIPE, stderr=log)
    b = subprocess.Popen([str(x) for x in right], stdin=a.stdout, stdout=log, stderr=log)
    a.stdout.close()
    codes = (b.wait(), a.wait())
    if any(codes):
        raise RuntimeError(f'Diagnostic pipeline failed: {codes}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', default='VA3h')
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    matches = [x for x in samples if x['library_name'] == args.library]
    if len(matches) != 1:
        parser.error('Unknown library')
    sm = matches[0]
    out = ROOT / 'main/02-align-quantify/data' / f'{args.library}-run-group-diagnostic'
    out.mkdir(parents=True, exist_ok=True)
    groups, rows = [], []
    for filename in sm['fastq_paths']:
        path = Path(filename)
        run_id = path.name.removesuffix('.fastq.gz')
        directory = out / run_id
        directory.mkdir(exist_ok=True)
        first, trimmed, primary = [directory / x for x in ['pass1.fastq.gz', 'trimmed.fastq.gz', 'primary.bam']]
        with (directory / 'commands.log').open('w') as log:
            pipe([ENV / 'pigz', '-dc', path], [ENV / 'cutadapt', '-j', '4', *PARAMETERS['cutadapt_pass1'], '--json', directory / 'pass1.json', '-o', first, '-'], log)
            run([ENV / 'cutadapt', '-j', '4', *PARAMETERS['cutadapt_pass2'], '--json', directory / 'pass2.json', '-o', trimmed, first], log)
            first.unlink()
            pipe([ENV / 'bowtie2', *PARAMETERS['bowtie2'], '-p', '4', '-x', ROOT / 'main/02-align-quantify/data/reference' / sm['species'], '-U', trimmed],
                 [ENV / 'samtools', 'view', '-b', '-F', '256', '-o', primary, '-'], log)
            run([ENV / 'samtools', 'quickcheck', '-v', primary], log)
        members = set()
        records = 0
        with pysam.AlignmentFile(str(primary), 'rb') as bam:
            for record in bam:
                if record.is_unmapped or not record.has_tag('AS'):
                    continue
                sequence = record.query_sequence
                umi = record.query_name.rsplit('_', 1)[-1]
                if not sequence or len(umi) != 12:
                    continue
                members.add(hashlib.blake2b((umi + '\t' + sequence).encode(), digest_size=16).digest())
                records += 1
        c1 = json.loads((directory / 'pass1.json').read_text())['read_counts']
        c2 = json.loads((directory / 'pass2.json').read_text())['read_counts']
        rows.append(dict(run=run_id, raw_reads=c1['input'], trimmed_reads=c2['output'], primary_mapped_records=records, unique_umi_sequence=len(members)))
        groups.append(members)
        trimmed.unlink()
        logging.info('%s reads=%d unique=%d', run_id, c1['input'], len(members))
    union = set().union(*groups)
    main_status = json.loads((ROOT / 'main/02-align-quantify/result' / args.library / 'complete.json').read_text())
    if len(union) != main_status['umi_groups']:
        raise ValueError(f'Independent per-run union {len(union)} differs from whole-library groups {main_status["umi_groups"]}')
    matrix = pd.read_csv(RAW / 'GSE308686/processed' / f'GSE308686_count_matrix_{sm["species"]}.csv.gz', index_col=0)
    paper = matrix[args.library]
    total = int(paper.sum())
    per_run_sum = sum(len(x) for x in groups)
    references = pd.read_csv(ROOT / 'main/config/reference-manifest.tsv', sep='\t')
    reference_transcripts = int(references.set_index('species').loc[sm['species'], 'transcripts'])
    rounding_bound = reference_transcripts / 2
    run_sum_compatible = abs(per_run_sum - total) <= rounding_bound
    report = dict(library=args.library, scope='diagnostic only; primary counts unchanged', runs=rows,
                  independent_union_groups=len(union), whole_library_groups=main_status['umi_groups'],
                  summed_per_run_groups=per_run_sum, between_run_duplicate_contributions=per_run_sum - len(union),
                  public_rounded_umi_total=total, sum_per_run_minus_public=per_run_sum - total,
                  union_minus_public=len(union) - total,
                  public_matrix_transcripts=len(paper), reference_transcripts=reference_transcripts,
                  maximum_rounding_error_bound=rounding_bound,
                  per_run_sum_compatible_with_public_within_rounding=run_sum_compatible,
                  interpretation=('Independent per-run union exactly reproduces the whole-library UMI count. '
                                  + ('Per-run aggregation is numerically compatible with the public total within rounding; '
                                     'this does not establish undocumented author processing. '
                                     if run_sum_compatible else
                                     'Per-run aggregation alone cannot explain the public-total discrepancy. '
                                     'The remaining source is unresolved. ')
                                  + 'Primary counts are unchanged.'))
    target = ROOT / 'main/02-align-quantify/result' / f'{args.library}-technical-run-diagnostic.json'
    target.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
