#!/usr/bin/env python3
# Purpose: Present multi-species site workflow outputs in the web result contract
# Created: 2026-10-14
# Creator: Quasimodo
# Last modified: 2026-10-15
"""Run the archived multi-species site statistics and convert their result tables."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from glycoserver.references import ROOT
sys.path.insert(0, str(Path(__file__).resolve().parent))
from site_statistics import passes_significance, significance_by_site, site_key

STEPS = ROOT / 'site-level/src/steps.py'


def read_tsv(path):
    with Path(path).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def call(*arguments):
    subprocess.run([sys.executable, str(STEPS), *map(str, arguments)], check=True)


def summarize(config, output):
    out = Path(output)
    design = config['design']
    signal_paths = {sample['run_id']: out / 'mapping' / sample['run_id'] / 'genome.signal.json.gz'
                    for sample in design['samples']}
    groups = sorted({sample['group_id'] for sample in design['samples']})
    merged_dir, sites_dir = out / 'merged', out / 'sites'
    merged_dir.mkdir(parents=True, exist_ok=True)
    sites_dir.mkdir(parents=True, exist_ok=True)
    mapq = config['signal']['mapq']
    mode = config['signal'].get('significance_filter', 'none')
    cutoff = config['signal'].get('significance_cutoff', .05)
    significance = {}
    for group in groups:
        samples = [sample for sample in design['samples'] if sample['group_id'] == group]
        for condition in ('Input', 'Enriched'):
            chosen = [sample for sample in samples if (sample['condition'] == 'enriched') == (condition == 'Enriched')]
            if not chosen:
                raise ValueError(f'{group}: both enriched and input/control samples are required')
            command = ['merge', '--inputs', *(signal_paths[sample['run_id']] for sample in chosen),
                       '--group', group, '--condition', condition,
                       '--output', merged_dir / f'{group}.{condition}.json', '--mapq', mapq]
            if config['signal']['mask'] == 'masked':
                command.append('--masked')
            call(*command)
        totals = {condition: sum(sum(sites.values()) for sites in json.loads(
            (merged_dir / f'{group}.{condition}.json').read_text())['strands'].values())
            for condition in ('Input', 'Enriched')}
        if not all(totals.values()):
            raise ValueError(f'{group}: no mapped RT-stop reads for {", ".join(condition for condition, count in totals.items() if not count)}; check the reference, read orientation and input files')
        input_by_strand = json.loads((merged_dir / f'{group}.Input.json').read_text())['strands']
        enriched_by_strand = json.loads((merged_dir / f'{group}.Enriched.json').read_text())['strands']
        significance[group] = significance_by_site(input_by_strand, enriched_by_strand)
        if mode != 'none' and not significance[group]:
            raise ValueError(f'{group}: no RT-stop sites have positive enriched and input/control strand depths for Fisher testing')
        for strand, name in (('+', 'plus'), ('-', 'minus')):
            target = sites_dir / f'{group}.{name}.rpm-log2fc.tsv'
            counts = [sum(json.loads((merged_dir / f'{group}.{condition}.json').read_text())['strands'][strand].values())
                      for condition in ('Input', 'Enriched')]
            if min(counts) == 0:
                write_tsv(target, ['chrom', 'start', 'end', 'reads_input', 'RPM_input',
                                   'reads_enriched', 'RPM_enriched', 'log2FC'], [])
            else:
                call('site-table', '--input', merged_dir / f'{group}.Input.json',
                     '--enriched', merged_dir / f'{group}.Enriched.json', '--strand', strand,
                     '--pseudocount', config['signal']['pseudocount'], '--output', target)
    # The archived converter produces unfiltered annotation matches. Keep
    # those working tables outside the public result directory.
    original = out / 'work/generic-annotation/multispecies-rtstop-sites.tsv'
    rna = out / 'work/generic-annotation/multispecies-rna.tsv'
    original.parent.mkdir(parents=True, exist_ok=True)
    call('generic-final', '--sites', sites_dir, '--work', out / 'work/generic-annotation',
         '--output', original, '--rna-output', rna, '--manifest', config['references']['manifest'],
         '--groups', *groups, '--threshold', config['signal']['log2fc_threshold'])
    # Keep lncRNA out of site-level result tables until its glycosylation
    # interpretation is supported by the project evidence policy.
    rows = [row for row in read_tsv(original)
            if str(row.get('rna_type', '')).casefold() != 'lncrna' and
            passes_significance(significance[row['group']].get(
                (row['strand'], site_key(row['chrom'], row['start']))), mode, cutoff)]
    candidates, evidence, signals, qc = [], [], [], []
    raw = {}
    for sample in design['samples']:
        run = sample['run_id']
        with gzip.open(signal_paths[run], 'rt', encoding='utf-8') as stream:
            signal_section = 'rtstops' if config['signal']['mask'] == 'masked' else 'rtstops_unmasked'
            raw[run] = json.load(stream)['signal'][signal_section][str(mapq)]
        for strand, sites in raw[run].items():
            depth = sum(sites.values())
            for site, count in sites.items():
                signals.append(dict(sample_id=sample['sample_id'], run_id=run,
                                    replicate_id=sample['replicate_id'], group_id=sample['group_id'],
                                    condition=sample['condition'], strand=strand, site=site,
                                    count=count, rpm=round(count * 1_000_000 / depth, 4) if depth else 0,
                                    count_unit='collapsed_sequence_record'))
        for path in sorted((out / 'mapping' / run).glob('*.accounting.tsv')):
            for account in read_tsv(path):
                qc.append(dict(sample_id=sample['sample_id'], run_id=run, input_format='fastq',
                               quality_available='True', note='', **account))
    for row in rows:
        locus = f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})"
        p_value, fdr = significance[row['group']].get(
            (row['strand'], site_key(row['chrom'], row['start'])), ('', ''))
        identifier = hashlib.sha256(f"{design['species']}|{design['reference']}|{row['group']}|{locus}|{row['rna_id']}".encode()).hexdigest()[:20]
        candidates.append(dict(candidate_id='GR-' + identifier, locus=locus, annotation_locus='',
                               rna_id=row['rna_id'], description=row['source_id'],
                               rna_type=row['rna_type'], sources=row['annotation_source'],
                               evidence_state='rtstop_candidate'))
        evidence.append(dict(candidate_id='GR-' + identifier, group_id=row['group'],
                             condition='enriched_vs_input', site=locus,
                             reads_input=row['reads_input'], rpm_input=row['rpm_input'],
                             reads_enriched=row['reads_enriched'], rpm_enriched=row['rpm_enriched'],
                             log2fc=row['log2fc'], p_value=p_value, fdr=fdr,
                             evidence_state='rtstop_candidate'))
        key = f"{row['chrom']}:{row['start']}"
        for sample in [item for item in design['samples'] if item['group_id'] == row['group']]:
            sites = raw[sample['run_id']][row['strand']]
            depth = sum(sites.values())
            count = sites.get(key, 0)
            evidence.append(dict(candidate_id='GR-' + identifier, group_id=row['group'],
                                 sample_id=sample['sample_id'], run_id=sample['run_id'],
                                 replicate_id=sample['replicate_id'], condition=sample['condition'],
                                 site=locus, count=count,
                                 rpm=round(count * 1_000_000 / depth, 4) if depth else 0,
                                 evidence_state='observed_signal'))
    result = out / 'result'
    write_tsv(result / 'candidates.tsv', ['candidate_id', 'locus', 'annotation_locus', 'rna_id',
                                        'description', 'rna_type', 'sources', 'evidence_state'], candidates)
    write_tsv(result / 'evidence.tsv', ['candidate_id', 'group_id', 'sample_id', 'run_id', 'replicate_id',
                                      'condition', 'site', 'count', 'rpm', 'reads_input', 'rpm_input',
                                      'reads_enriched', 'rpm_enriched', 'log2fc', 'p_value', 'fdr', 'evidence_state'], evidence)
    write_tsv(result / 'qc.tsv', ['sample_id', 'run_id', 'input_format', 'stage', 'input_reads',
                                'aligned_once_reads', 'aligned_multiple_reads', 'unaligned_reads',
                                'quality_available', 'note'], qc)
    write_tsv(result / 'signals.tsv', ['sample_id', 'run_id', 'replicate_id', 'group_id',
                                     'condition', 'strand', 'site', 'count', 'rpm', 'count_unit'], signals)
    (result / 'archive-comparison.json').write_text(json.dumps({'applicable': False,
        'reason': 'This analysis uses a multi-species reference bundle.'}, indent=2) + '\n', encoding='utf-8')
