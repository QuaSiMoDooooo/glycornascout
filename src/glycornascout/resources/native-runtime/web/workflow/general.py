#!/usr/bin/env python3
# Purpose: Adapt human input formats and report RT-stop or count evidence
# Created: 2026-10-11
# Creator: Quasimodo
# Last modified: 2026-12-07
"""General human workflow operations reusing the archived mapping/annotation core."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import shlex
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import pysam
import yaml
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from site_statistics import passes_significance, significance_by_site, site_key  # noqa: E402
sys.path.insert(0, str(HERE.parent))
from glycoserver.workflow import ARCHIVE, STAGES, sha256  # noqa: E402
sys.path.insert(0, str(ARCHIVE / 'workflow/scripts'))
import cascade_core as cascade  # noqa: E402
import downstream_core as downstream  # noqa: E402
from human_steps import STAGE_PREFIXES  # noqa: E402

CANDIDATE_COLUMNS = ['candidate_id', 'locus', 'annotation_locus', 'rna_id', 'description', 'rna_type', 'sources', 'evidence_state']
EVIDENCE_COLUMNS = ['sample_id', 'run_id', 'replicate_id', 'count', 'rpm', 'candidate_id', 'group_id', 'condition', 'condition_label', 'replicate_count', 'site', 'reads_input', 'rpm_input',
                    'reads_enriched', 'rpm_enriched', 'log2fc', 'p_value', 'fdr', 'evidence_state', 'note']
QC_COLUMNS = ['sample_id', 'run_id', 'input_format', 'stage', 'input_reads', 'aligned_once_reads',
              'aligned_multiple_reads', 'unaligned_reads', 'quality_available', 'note']
SIGNAL_COLUMNS = ['sample_id', 'run_id', 'replicate_id', 'group_id', 'condition', 'strand', 'site', 'count', 'rpm', 'count_unit']


def write_tsv(path, columns, rows):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def load_config(path):
    return yaml.safe_load(Path(path).read_text())


def sample_by_run(config, run):
    return next(sample for sample in config['design']['samples'] if sample['run_id'] == run)


def run_command(command, input_file=None, output_file=None):
    with (open(input_file, 'rb') if input_file else open('/dev/null', 'rb')) as inp:
        with (open(output_file, 'wb') if output_file else open('/dev/null', 'wb')) as out:
            subprocess.run(command, stdin=inp, stdout=out, check=True)


def prepare(config, run, output):
    fmt = config['design']['input_format']; sample = sample_by_run(config, run)
    source = Path(config['files'][sample['file_key']]); target = Path(output); target.parent.mkdir(parents=True, exist_ok=True)
    if fmt == 'fastq':
        filtered = target.parent / 'quality.fastq'
        command = ('gzip -dc ' if source.suffix == '.gz' else 'cat ') + shlex.quote(str(source))
        command += (' | fastq_quality_filter -Q33 -q' + str(config['preprocess']['quality_phred'])
                    + ' -p' + str(config['preprocess']['quality_percent']) + ' > ' + shlex.quote(str(filtered)))
        subprocess.run(['bash', '-o', 'pipefail', '-c', command], check=True)
        collapsed = target.parent / 'collapsed.fasta'
        run_command(['fastx_collapser', '-Q33', '-i', str(filtered), '-o', str(collapsed)])
        cmd = ('perl ' + shlex.quote(str(ARCHIVE / 'workflow/scripts/fasta_to_fastq.pl')) + ' ' + shlex.quote(str(collapsed))
               + ' | fastx_clipper -n -l' + str(config['preprocess']['first_base']-1+config['preprocess']['minimum_after_trim'])
               + ' -Q33 -a ' + shlex.quote(config['preprocess']['adapter'])
               + ' | fastx_trimmer -f' + str(config['preprocess']['first_base']) + ' -Q33 > ' + shlex.quote(str(target)))
        subprocess.run(['bash', '-o', 'pipefail', '-c', cmd], check=True)
    else:
        opener = gzip.open if source.suffix == '.gz' else open
        records = 0
        with opener(source, 'rt', encoding='ascii') as source_stream, target.open('w') as output_stream:
            while header := source_stream.readline():
                sequence = source_stream.readline().strip().upper()
                if not header.startswith('>') or not sequence or not set(sequence) <= set('ACGTUN'):
                    raise ValueError('Collapsed FASTA must use two-line nucleotide records')
                name = header[1:].strip().split()[0]
                if not __import__('re').fullmatch(r'[A-Za-z0-9_.:-]+_x[1-9][0-9]*', name):
                    raise ValueError('Collapsed FASTA header must end with _x<positive integer count>')
                output_stream.write(f'@{name}\n{sequence.replace("U", "T")}\n+\n{"I" * len(sequence)}\n')
                records += 1
        if not records:
            raise ValueError('Empty collapsed FASTA')


def stage(config, run, stage_name, source, signal_path, unaligned_path, accounting_path, threads):
    generic = config['design'].get('reference_source') in {'catalog', 'custom'}
    if generic:
        index = Path(next(stage['index'] for stage in config['references']['stages'] if stage['name'] == stage_name))
        bowtie = config['software']['bowtie2']
        mask = None
    else:
        root = (ARCHIVE / config['references']['root']).resolve()
        index = root / STAGE_PREFIXES[stage_name]
        bowtie = str((ARCHIVE / config['software']['bowtie2']).resolve())
        mask = cascade.RepeatMaskIndex((ARCHIVE / config['references']['repeatmasker_bed']).resolve()) if stage_name == 'genome' else None
    signal_path = Path(signal_path); signal_path.parent.mkdir(parents=True, exist_ok=True)
    core_stage = 'primary' if generic else stage_name
    stats, signal = cascade.run_stage(core_stage, index, Path(source),
                                     Path(unaligned_path), signal_path.with_suffix('.bowtie.log'), int(threads),
                                     None, mask, bowtie, 'gzip', config['mapping'].get('aligner_args', []),
                                     'collapsed_count' if config['design']['input_format'] == 'collapsed_fasta' else 'molecule',
                                     config['signal']['rtstop_rule'])
    if not stats['conservation_ok']:
        raise RuntimeError(f'Read conservation failed: {run}/{stage_name}')
    cascade.write_json_gz(signal_path, {'accession': run, 'stage': stage_name, 'stats': stats,
                                        'signal': signal, 'input_sha256': sha256(source),
                                        'reference_index': str(index)})
    write_tsv(accounting_path, ['run', 'stage', *stats.keys()], [dict(run=run, stage=stage_name, **stats)])


def bam_signal(config, run, output):
    sample = sample_by_run(config, run)
    path = Path(config['files'][sample['file_key']]); index = Path(config['files'][sample['file_key'] + '_bai'])
    if not index.is_file():
        raise ValueError('Indexed BAM required')
    mask = cascade.RepeatMaskIndex((ARCHIVE / config['references']['repeatmasker_bed']).resolve()) if config['signal']['mask'] == 'masked' else None
    cutoff = config['signal']['mapq']
    with pysam.AlignmentFile(str(path), 'rb', index_filename=str(index)) as bam:
        if bam.header.get('HD', {}).get('SO') != 'coordinate' or not bam.has_index():
            raise ValueError('BAM must be coordinate-sorted and indexed')
        if not any(ref in bam.references for ref in ('chr1', '1')):
            raise ValueError('BAM contigs do not match GRCh38 chromosome naming')
        counters = {'+': Counter(), '-': Counter()}; mapped = 0; skipped = 0
        for read in bam.fetch(until_eof=False):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                skipped += 1; continue
            if read.mapping_quality < cutoff or read.reference_end is None:
                skipped += 1; continue
            strand = '-' if read.is_reverse else '+'
            if config['design']['bam_strandedness'] == 'reverse':
                strand = '+' if strand == '-' else '-'
            pos = cascade.rtstop_position(read.reference_start, read.reference_end, strand,
                                          config['signal']['rtstop_rule'])
            chrom = bam.get_reference_name(read.reference_id)
            if pos >= 0 and (mask is None or not mask.overlaps(chrom, read.reference_start, read.reference_end, strand)):
                counters[strand][f'{cascade.canonical_chrom(bam.get_reference_name(read.reference_id))}:{pos}'] += 1
                mapped += 1
    signal = {'rtstops_unmasked': {str(cutoff): {strand: dict(counts) for strand, counts in counters.items()}},
              'rtstops': {str(cutoff): {strand: dict(counts) for strand, counts in counters.items()}}}
    target = Path(output); target.parent.mkdir(parents=True, exist_ok=True)
    cascade.write_json_gz(target, {'accession': run, 'stage': 'genome', 'signal': signal,
                                   'stats': {'mapped_primary_sam_records': mapped, 'skipped_records': skipped},
                                   'input_sha256': sha256(path), 'reference_index': 'user-bam-GRCh38'})


def load_signal(path):
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def selected_signal(payload, config):
    section = 'rtstops' if config['signal']['mask'] == 'masked' else 'rtstops_unmasked'
    return payload['signal'][section][str(config['signal']['mapq'])]


def pooled_condition(samples, run_signals, group, condition, config):
    relevant = [s for s in samples if s['group_id'] == group and s['condition'] == condition]
    replicates = defaultdict(list)
    for sample in relevant:
        replicates[sample['replicate_id']].append(sample['run_id'])
    total = {'+': Counter(), '-': Counter()}
    if not replicates:
        return total, 0
    per_replicate = []
    for runs in replicates.values():
        counters = {'+': Counter(), '-': Counter()}
        for run in runs:
            payload = selected_signal(run_signals[run], config)
            for strand in ('+', '-'):
                counters[strand].update({key: int(value) for key, value in payload[strand].items()})
        per_replicate.append(counters)
    for strand in ('+', '-'):
        keys = set(per_replicate[0][strand])
        if len(per_replicate) > 1:
            keys.intersection_update(*(set(rep[strand]) for rep in per_replicate[1:]))
        total[strand] = Counter({key: sum(rep[strand][key] for rep in per_replicate) for key in keys})
    return total, len(per_replicate)


def candidate_id(locus, rna_id):
    return 'GR-' + hashlib.sha256(f'human|GRCh38-archive-2025|{locus}|{rna_id}'.encode()).hexdigest()[:16]


def compare_archive(candidates, output, design):
    if design.get('sample_source') != 'GSE136967':
        Path(output).write_text(json.dumps({'applicable': False,
            'note': 'Archive coordinate comparison applies only to the GSE136967 example.'}, indent=2) + '\n')
        return
    frozen = ARCHIVE / 'resources/validation/expected-reproduced-final-569.tsv'
    baseline = {row[0] for row in csv.reader(frozen.open(), delimiter='\t')}
    # The published 15-column object stores RNA annotation intervals, whereas
    # service candidates for mapped reads are individual RT-stop intervals.
    observed = {row['annotation_locus'] for row in candidates if row.get('annotation_locus')}
    report = dict(applicable=True, reference='archived human GSE136967 569-row RNA annotation coordinates',
                  archived_coordinates=len(baseline), observed_coordinates=len(observed),
                  shared_coordinates=len(observed & baseline), only_general=len(observed - baseline),
                  only_archive=len(baseline - observed),
                  note='RNA annotation interval comparison only; it does not compare RT-stop positions. The general pipeline is not required to reproduce 569 rows.')
    Path(output).write_text(json.dumps(report, indent=2) + '\n')


def summarize(config, out):
    if config['design'].get('reference_source') in {'catalog', 'custom'}:
        from generic_site import summarize as summarize_generic
        return summarize_generic(config, out)
    out = Path(out); samples = config['design']['samples']
    stages = tuple(stage['name'] for stage in config.get('references', {}).get('stages', [])) or STAGES
    signal_files = {s['run_id']: out / 'mapping' / s['run_id'] / f'{stages[-1]}.signal.json.gz' for s in samples}
    signals = {run: load_signal(path) for run, path in signal_files.items()}
    groups = sorted({s['group_id'] for s in samples})
    candidates = {}; evidence = []; qc = []; raw_signals = []
    for sample in samples:
        run = sample['run_id']; payload = signals[run]
        for strand, counts in selected_signal(payload, config).items():
            depth = sum(counts.values())
            for site, count in sorted(counts.items()):
                raw_signals.append(dict(**{k: sample[k] for k in ('sample_id','run_id','replicate_id','group_id','condition')},
                    strand=strand, site=site, count=count, rpm=count*1_000_000/depth if depth else '',
                    count_unit='collapsed_sequence_multiplicity' if config['design']['input_format']=='collapsed_fasta'
                    else 'primary_alignment_record' if config['design']['input_format']=='bam' else 'collapsed_sequence_record'))
        if config['design']['input_format'] in {'fastq', 'collapsed_fasta'}:
            for stage_name in stages:
                accounting = out / 'mapping' / run / f'{stage_name}.accounting.tsv'
                with accounting.open() as handle:
                    row = next(csv.DictReader(handle, delimiter='\t'))
                qc.append(dict(sample_id=sample['sample_id'], run_id=run,
                               input_format=config['design']['input_format'], quality_available=str(config['design']['input_format']=='fastq'),
                               note='', **row))
        else:
            qc.append(dict(sample_id=sample['sample_id'], run_id=run, input_format='bam', stage='genome',
                           input_reads='', aligned_once_reads=payload['stats']['mapped_primary_sam_records'],
                           aligned_multiple_reads='', unaligned_reads='', quality_available='False',
                           note=f"skipped={payload['stats']['skipped_records']}; upstream mapping QC unavailable"))
    annotation = (Path(config['references']['annotation_bed']) if 'annotation_bed' in config['references']
                  else (ARCHIVE / config['references']['rnacentral_bed']).resolve())
    for group in groups:
        enriched, enriched_reps = pooled_condition(samples, signals, group, 'enriched', config)
        input_counts, input_reps = pooled_condition(samples, signals, group, 'input', config)
        if not input_reps:
            input_counts, input_reps = pooled_condition(samples, signals, group, 'control', config)
        observed_condition = 'enriched'
        if not enriched_reps:
            enriched, enriched_reps = input_counts, input_reps
            input_counts, input_reps = {'+': Counter(), '-': Counter()}, 0
            observed_condition = 'input'
        mode = config['signal'].get('significance_filter', 'none')
        cutoff = config['signal'].get('significance_cutoff', .05)
        statistics = significance_by_site(input_counts, enriched) if input_reps else {}
        if mode != 'none' and not statistics:
            raise ValueError(f'{group}: no RT-stop sites have positive enriched and input/control strand depths for Fisher testing')
        frames = {}; incomplete_sites = set(); selected_site_strands = defaultdict(set)
        for strand in ('+', '-'):
            if input_reps and sum(input_counts[strand].values()) and sum(enriched[strand].values()):
                frame = downstream.site_frame_from_counters(input_counts[strand], enriched[strand],
                                                           config['signal']['pseudocount'])
            else:
                keys = sorted(enriched[strand]); total = sum(enriched[strand].values())
                rows = []
                for key in keys:
                    chrom, pos = key.rsplit(':', 1); count = enriched[strand][key]
                    incomplete_sites.add((downstream.canonical_for_annotation(chrom), int(pos)))
                    rows.append([downstream.canonical_for_annotation(chrom), int(pos), int(pos)+1, 0, 0.0,
                                 count, round(count * 1_000_000 / total, 2) if total else 0.0,
                                 config['signal']['log2fc_threshold'] + 1.0])
                frame = pd.DataFrame(rows, columns=downstream.SITE_COLUMNS)
            frames[(group, strand)] = frame
        threshold = config['signal']['log2fc_threshold'] if input_reps else -1.0
        for strand in ('+', '-'):
            for site_row in frames[(group, strand)].itertuples(index=False, name=None):
                if float(site_row[7]) > threshold:
                    selected_site_strands[(str(site_row[0]), int(site_row[1]))].add(strand)
        (out / 'work/annotation' / group).mkdir(parents=True, exist_ok=True)
        ann, rt, _ = downstream.annotate_cell(group, frames, annotation, out / 'work/annotation' / group,
                                               threshold)
        annotations_by_version = defaultdict(list)
        for annotation_row in ann.itertuples(index=False, name=None):
            # lncRNA candidates are excluded from the site-level result until
            # their glycosylation evidence has been established.
            if str(annotation_row[9]).casefold() == 'lncrna':
                continue
            annotations_by_version[str(annotation_row[11])].append(annotation_row)
        for row in rt.itertuples(index=False, name=None):
            for annotation_row in annotations_by_version[str(row[9])]:
                annotation_strand = str(annotation_row[5])
                selected_strands = selected_site_strands.get((str(row[0]), int(row[1])), set())
                strands = ({annotation_strand} & selected_strands if annotation_strand in ('+', '-')
                           else selected_strands)
                for strand in sorted(strands):
                    significance = statistics.get((strand, site_key(str(row[0]), int(row[1]))))
                    if not passes_significance(significance, mode, cutoff):
                        continue
                    locus = f'{row[0]}:{row[1]}-{row[2]}({strand})'
                    annotation_locus = f'{annotation_row[0]}:{annotation_row[1]}-{annotation_row[2]}({annotation_strand})'
                    rna_id = str(annotation_row[7]); cid = candidate_id(locus, rna_id)
                    state = 'candidate_without_chemical_validation' if min(input_reps, enriched_reps) >= 2 else 'insufficient_evidence'
                    candidates.setdefault(cid, dict(candidate_id=cid, locus=locus,
                                                    annotation_locus=annotation_locus, rna_id=rna_id,
                                                    description=str(annotation_row[8]), rna_type=str(annotation_row[9]),
                                                    sources=str(annotation_row[10]), evidence_state=state))
                    missing_depth = (str(row[0]), int(row[1])) in incomplete_sites
                    evidence.append(dict(candidate_id=cid, group_id=group, condition='enriched_vs_input' if input_reps else observed_condition + '_only',
                                         replicate_count=enriched_reps, site=locus,
                                         reads_input=row[3], rpm_input=row[4], reads_enriched=row[5],
                                         rpm_enriched=row[6], log2fc=row[7] if input_reps and not missing_depth else '',
                                         p_value=significance[0] if significance else '',
                                         fdr=significance[1] if significance else '',
                                         note='Missing control or zero strand-specific signal depth' if missing_depth else '',
                                         evidence_state='candidate_without_chemical_validation' if min(input_reps,enriched_reps)>=2 and not missing_depth else 'insufficient_evidence'))
                    if missing_depth:
                        candidates[cid]['evidence_state'] = 'insufficient_evidence'
                    for sample in [s for s in samples if s['group_id'] == group]:
                        raw = selected_signal(signals[sample['run_id']], config)
                        key = f"{cascade.canonical_chrom(str(row[0]))}:{row[1]}"
                        count = raw[strand].get(key, 0)
                        depth = sum(raw[strand].values())
                        evidence.append(dict(candidate_id=cid, group_id=group, sample_id=sample['sample_id'],
                                             run_id=sample['run_id'], replicate_id=sample['replicate_id'],
                                             condition=sample['condition'], site=locus,
                                             condition_label=sample.get('condition_label',sample['condition']),
                                             count=count, rpm=round(count*1_000_000/depth, 4) if depth else '',
                                             evidence_state='observed_signal'))
    supported = {row['candidate_id'] for row in evidence if row['evidence_state']=='candidate_without_chemical_validation'}
    for cid, row in candidates.items():
        row['evidence_state'] = 'candidate_without_chemical_validation' if cid in supported else 'insufficient_evidence'
    result = sorted(candidates.values(), key=lambda row: (row['locus'], row['rna_id']))
    write_tsv(out / 'result/candidates.tsv', CANDIDATE_COLUMNS, result)
    write_tsv(out / 'result/evidence.tsv', EVIDENCE_COLUMNS, evidence)
    write_tsv(out / 'result/qc.tsv', QC_COLUMNS, qc)
    write_tsv(out / 'result/signals.tsv', SIGNAL_COLUMNS, raw_signals)
    compare_archive(result, out / 'result/archive-comparison.json', config['design'])


def annotation_lookup(annotation):
    lookup = {}
    with Path(annotation).open() as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if len(row) >= 17:
                locus = f'{row[0]}:{row[1]}-{row[2]}({row[5]})'
                value = dict(locus=locus, rna_id=row[7], description=row[8], rna_type=row[9], sources=row[10])
                lookup.setdefault(row[7], value); lookup.setdefault(row[11], value)
    return lookup


def count_table(config, out):
    out = Path(out); design = config['design']; samples = design['samples']
    matrix = pd.read_csv(config['files']['matrix'], sep='\t', dtype=str, keep_default_na=False)
    if 'feature_id' not in matrix.columns or matrix['feature_id'].duplicated().any() or matrix.empty:
        raise ValueError('count table needs unique, nonempty feature_id rows')
    ids = [s['sample_id'] for s in samples]
    if set(matrix.columns) != {'feature_id', *ids}:
        raise ValueError('count table columns must equal feature_id plus all sample_id values')
    for sample in ids:
        if not matrix[sample].str.fullmatch(r'(0|[1-9][0-9]*)').all():
            raise ValueError(f'count table must contain nonnegative integer counts: {sample}')
        matrix[sample] = matrix[sample].astype('int64')
    totals = {sid: sum(int(x) for x in matrix[sid]) for sid in ids}
    lookup = annotation_lookup((ARCHIVE / config['references']['rnacentral_bed']).resolve())
    candidates = {}; evidence = []; p_families = defaultdict(list)
    for _, row in matrix.iterrows():
        feature = str(row['feature_id']); ann = lookup.get(feature)
        if ann is None:
            match = __import__('re').fullmatch(r'([^:]+):([0-9]+)-([0-9]+)\(([+-])\)', feature)
            if not match or int(match[2]) >= int(match[3]):
                raise ValueError(f'feature_id lacks known RNA annotation or valid genomic coordinate: {feature}')
            ann = dict(locus=feature, rna_id=feature, description='', rna_type='unannotated', sources='')
        cid = candidate_id(ann['locus'], ann['rna_id']); states = []
        for sample in samples:
            value = int(row[sample['sample_id']]); depth = totals[sample['sample_id']]
            evidence.append(dict(candidate_id=cid, sample_id=sample['sample_id'], run_id=sample['run_id'],
                                 replicate_id=sample['replicate_id'], group_id=sample['group_id'], condition=sample['condition'],
                                 condition_label=sample.get('condition_label',sample['condition']),
                                 site=feature, count=value, rpm=value*1_000_000/depth if depth else '',
                                 evidence_state='descriptive_count' if depth else 'insufficient_evidence'))
        for group in sorted({sample['group_id'] for sample in samples}):
            # Sum technical sequencing runs within each biological replicate before analysis.
            rep_counts = defaultdict(int); rep_totals = defaultdict(int); rep_batches = defaultdict(set)
            for sample in [x for x in samples if x['group_id'] == group]:
                condition = 'input' if sample['condition'] in {'input', 'control'} else 'enriched'
                key = (condition, sample['replicate_id'])
                rep_counts[key] += int(row[sample['sample_id']]); rep_totals[key] += totals[sample['sample_id']]
                rep_batches[key].add(sample.get('batch', ''))
            inp = [v*1_000_000/rep_totals[k] for k,v in rep_counts.items() if k[0]=='input' and rep_totals[k]>0]
            enr = [v*1_000_000/rep_totals[k] for k,v in rep_counts.items() if k[0]=='enriched' and rep_totals[k]>0]
            state = 'insufficient_evidence'; effect = ''; p_value = ''; note = 'Missing control/enriched data or zero library size'
            if inp and enr:
                effect = round(math.log2(sum(enr) / len(enr) + 0.001) -
                               math.log2(sum(inp) / len(inp) + 0.001), 4)
                state = 'descriptive_enrichment' if min(len(inp),len(enr))>=2 else 'insufficient_evidence'
                note = 'Descriptive RPM fold change; no inference about glycosylation'
                one_batch = len(set().union(*rep_batches.values())) == 1
                test_enabled = design.get('statistical_test') == 'independent_rank_sum' and design.get('independent_replicates') is True
                if test_enabled and min(len(inp), len(enr))>=3 and one_batch:
                    p_value = float(mannwhitneyu(enr, inp, alternative='greater', method='asymptotic').pvalue)
                    state = 'exploratory_significance'
                    note = 'One-sided Mann–Whitney U on biological-replicate RPM; BH within group across all features'
            ev = dict(candidate_id=cid, group_id=group, condition='enriched_vs_input', replicate_count=min(len(inp),len(enr)),
                      site=feature, reads_input=sum(v for k,v in rep_counts.items() if k[0]=='input'),
                      rpm_input=round(sum(inp)/len(inp),4) if inp else '',
                      reads_enriched=sum(v for k,v in rep_counts.items() if k[0]=='enriched'),
                      rpm_enriched=round(sum(enr)/len(enr),4) if enr else '',
                      log2fc=effect, p_value=p_value, fdr='', evidence_state=state, note=note)
            evidence.append(ev)
            if p_value != '': p_families[group].append(len(evidence)-1)
            states.append(state)
        candidates[cid] = dict(candidate_id=cid, annotation_locus='', **ann,
                               evidence_state='insufficient_evidence' if all(x=='insufficient_evidence' for x in states) else 'descriptive_enrichment')
    for indices in p_families.values():
        adjusted = multipletests([evidence[i]['p_value'] for i in indices], method='fdr_bh')[1]
        for i,value in zip(indices,adjusted): evidence[i]['fdr'] = float(value)
    write_tsv(out / 'result/candidates.tsv', CANDIDATE_COLUMNS, candidates.values())
    write_tsv(out / 'result/evidence.tsv', EVIDENCE_COLUMNS, evidence)
    write_tsv(out / 'result/qc.tsv', QC_COLUMNS,
              [dict(sample_id=s['sample_id'],run_id=s['run_id'],input_format='count_table',stage='matrix',
                    input_reads=totals[s['sample_id']], quality_available='False',
                    note='Raw-read QC and RT-stop positions unavailable; zero depth disables inference' if totals[s['sample_id']]==0
                    else 'Raw-read QC and RT-stop positions unavailable') for s in samples])
    compare_archive(list(candidates.values()), out / 'result/archive-comparison.json', design)


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare','stage','bam-signal','summarize','count-table'])
    parser.add_argument('--config', required=True); parser.add_argument('--run'); parser.add_argument('--stage')
    parser.add_argument('--input'); parser.add_argument('--output'); parser.add_argument('--signal')
    parser.add_argument('--unaligned'); parser.add_argument('--accounting'); parser.add_argument('--threads',type=int,default=8)
    args=parser.parse_args(); config=load_config(args.config)
    if args.action=='prepare': prepare(config,args.run,args.output)
    elif args.action=='stage': stage(config,args.run,args.stage,args.input,args.signal,args.unaligned,args.accounting,args.threads)
    elif args.action=='bam-signal': bam_signal(config,args.run,args.output)
    elif args.action=='summarize': summarize(config,args.output)
    else: count_table(config,args.output)

if __name__=='__main__': main()
