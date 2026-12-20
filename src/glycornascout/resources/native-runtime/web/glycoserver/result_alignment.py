# Purpose: Publish per-library alignment counts from saved workflow reports
# Created: 2026-12-05
# Creator: Quasimodo
# Last modified: 2026-12-19
"""Project native counters without mixing alignment stages or counting units."""
from __future__ import annotations

import csv
import io
import json
import logging
import math
import os
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from .result_groups import public_samples

LOG = logging.getLogger(__name__)
VERSION = 6
READS = 'Reads'
PAIRS = 'Read pairs'
FRAGMENTS = 'Fragments'
RECORDS = 'Sequence records'
WEIGHTED = 'Weighted reads'
UMI_GROUPS = 'UMI groups'
MOLECULES = 'Molecules'
ALIGNMENT_UNITS = 'Alignment units'
ALIGNMENT_RECORDS = 'Alignment records'
EM_GROUPING_BASES = frozenset({'umi', 'read', 'fragment'})
EM_GROUP_UNITS = {'umi': UMI_GROUPS, 'read': READS, 'fragment': FRAGMENTS}
CASCADE = {
    'DV': 'Dengue virus filter', 'ZV': 'Zika virus filter', 'HCV_JFH1': 'Hepatitis C virus filter',
    'repeat': 'Repeat RNA alignment', 'retroviral': 'Retroviral filter',
    'trna': 'tRNA alignment', 'genome': 'Genome alignment',
}
GENOME = 'Genome alignment'
TRANSCRIPT = 'Transcriptome alignment'
PSEUDOALIGNMENT = 'Transcriptome pseudoalignment'
SMALL_RNA = 'Small RNA reference search'
MIRNA = 'miRNA precursor alignment'
ADAPTER = 'Adapter sequence filter'
NCRNA = 'ncRNA alignment'
RNA_ALIGNMENT = 'RNA reference alignment'
FEATURES = 'Assignment to annotated features'
UNIQUE = 'Unique matches'
RPAL_UMIS = 'UMI groups retained for quantification'
VEGF_UMIS = 'Molecules retained after deduplication'

# These keys define the counters and measurements approved for public QC responses.
QC_METRICS = frozenset('''
    input_reads aligned_once_reads aligned_multiple_reads unaligned_reads aligned_reads
    mapped_distinct_read_records mapped_primary_sam_records weighted_mapped_reads mapped_weighted_reads
    overall_alignment_rate_percent unique_alignments perfect_unique_alignments assigned assigned_reads
    input_fragments mapped_fragments unaligned_fragments aligned_multiple_fragments assigned_fragments
    unassigned_reads assigned_queries query_records queries_with_hits tied_best_queries num_processed
    num_mapped percent_mapped n_processed n_pseudoaligned p_pseudoaligned n_unique p_unique
    reads unmapped secondary qc_or_duplicate low_mapq unassigned_after_ncrna usable_groups
    alignment_input_reads deduplicated_molecules hard_bam_mapped_records __alignment_not_unique __ambiguous __no_feature
    __not_aligned __too_low_aQual unique_rtstops_after_mask mapq30_rtstops_after_mask
    mapq42_rtstops_after_mask sequence_count_sum
    raw_input_reads raw_input_fragments preprocessing_filtered_fragments retained_fragments
    sam_alignment_records mapped_sam_records_after_mapq alignment_units_after_mapq
    filtered_mapq_records filtered_strand_records filtered_proper_pair_records
    valid_umi_units missing_umi_units partial_missing_umi_units invalid_umi_format_units
    conflicting_umi_units candidate_alignment_units unique_candidate_units multi_candidate_units
    em_groups em_grouping_basis em_iterations em_convergence_tolerance
    em_last_l1_change em_conservation_error usable_umi_groups ambiguous_groups
    estimated_molecules retained_without_candidate_alignment em_converged umi_groups
'''.split())
DECIMAL_METRICS = frozenset({
    'estimated_molecules', 'em_convergence_tolerance',
    'em_last_l1_change', 'em_conservation_error',
})
BOOLEAN_METRICS = frozenset({'em_converged'})
LEGACY_ID = {'sample', 'sample_id', 'run_id', 'group_id', 'input_format', 'stage'}
PUBLIC_GENERAL_FIELDS = LEGACY_ID | {
    'condition', 'execution_version', 'primary_alignments_only', 'em_grouping_basis',
}
REPORT_LIMIT = 8 * 1024 * 1024


def count(value):
    """Read integer counters, including those serialized as strings."""
    if type(value) is int:
        return value if value >= 0 else None
    if isinstance(value, str) and re.fullmatch(r'[0-9]{1,20}', value):
        return int(value)
    return None


def measurement(value):
    """Read a non-negative integer or finite fractional counter."""
    integer = count(value)
    if integer is not None:
        return integer
    if type(value) in {int, float}:
        try:
            number = float(value)
        except (OverflowError, ValueError):
            return None
    elif isinstance(value, str) and re.fullmatch(
        r'\+?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?',
        value,
    ):
        try:
            number = float(value)
        except (OverflowError, ValueError):
            return None
    else:
        return None
    return number if math.isfinite(number) and number >= 0 else None


def total(*values):
    figures = [count(value) for value in values]
    return sum(figures) if all(value is not None for value in figures) else None


def difference(left, right):
    return left - right if left is not None and right is not None and left >= right else None


def read_report(path):
    try:
        if not path.is_file() or path.stat().st_size > REPORT_LIMIT:
            return {}
        value = json.loads(path.read_text(encoding='utf-8'))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def read_qc(directory):
    path = directory / 'analysis/result/qc.tsv'
    if not path.is_file():
        return None
    with path.open(encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source, delimiter='\t'))


def qc_metrics(raw):
    try:
        value = json.loads(raw or '{}')
    except (TypeError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def _safe_metrics(metrics):
    output = {}
    for key, value in metrics.items():
        if key in DECIMAL_METRICS:
            measured = measurement(value)
            if measured is not None:
                output[key] = float(measured)
        elif key in BOOLEAN_METRICS:
            if value in (True, False, 'true', 'false'):
                output[key] = value is True or value == 'true'
        elif key == 'em_grouping_basis':
            if value in EM_GROUPING_BASES:
                output[key] = value
        elif key in QC_METRICS:
            measured = count(value)
            if measured is not None:
                output[key] = measured
        elif key in {
            'overall_alignment_rate_percent', 'percent_mapped', 'p_pseudoaligned', 'p_unique',
        } and type(value) in {int, float} and math.isfinite(value) and 0 <= value <= 100:
            output[key] = value
    return output


def public_metrics(metrics):
    """Return the numeric QC fields approved for public result responses."""
    return _safe_metrics(metrics)


def public_qc_rows(directory):
    records = read_qc(directory)
    if records is None:
        return None
    output = []
    for row in records:
        result = {key: value for key, value in row.items()
                  if key in PUBLIC_GENERAL_FIELDS and isinstance(value, str)
                  and re.fullmatch(r'[A-Za-z0-9 ._-]{0,150}', value)
                  and not re.fullmatch(r'[A-Fa-f0-9]{16,}', value)}
        if result.get('stage') == 'quantification_complete':
            continue
        result.update(public_metrics(row))
        if 'qc' in row:
            metrics = qc_metrics(row['qc'])
            safe = public_metrics(metrics)
            safe.update({key: public_metrics(metrics[key]) for key in CASCADE
                         if isinstance(metrics.get(key), dict)})
            result['qc'] = json.dumps(safe, allow_nan=False)
        output.append(result)
    return output


def table_tsv(rows, fields):
    output = io.StringIO(newline='')
    writer = csv.DictWriter(output, fieldnames=fields, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def legacy_tsv(rows):
    fields = list(dict.fromkeys(key for row in rows for key in row)) or ['sample', 'stage', 'qc']
    normalized = [
        {
            key: (
                'true' if value is True
                else 'false' if value is False
                else value
            )
            for key, value in row.items()
        }
        for row in rows
    ]
    return table_tsv(normalized, fields)


def stage(label, unit, processed=None, matched=None, *, skipped=False):
    processed, matched = count(processed), count(matched)
    if skipped:
        processed = matched = None
    unmatched = difference(processed, matched)
    if processed is not None and matched is not None and unmatched is None:
        processed = matched = None
    status = ('not_run' if skipped else 'complete' if unmatched is not None else
              'partial' if processed is not None or matched is not None else 'unavailable')
    return dict(stage=label, unit=unit, processed=processed, matched=matched,
                not_matched=unmatched, match_rate=100 * matched / processed if unmatched is not None and processed else None,
                status=status)


def detail(label, unit, value):
    measured = measurement(value)
    return [] if measured is None else [dict(stage=label, unit=unit, count=measured)]


def detail_text(label, unit, value):
    return [dict(stage=label, unit=unit, count=None, value=value)]


def star_counts(path):
    fields = {'Number of input reads', 'Uniquely mapped reads number', 'Number of reads mapped to multiple loci'}
    values = {}
    if path and path.stat().st_size <= REPORT_LIMIT:
        with path.open(encoding='utf-8') as report:
            for line in report:
                key, sep, value = line.partition('|')
                if sep and key.strip() in fields:
                    values[key.strip()] = count(value.strip())
    unique = values.get('Uniquely mapped reads number')
    return values.get('Number of input reads'), total(unique, values.get('Number of reads mapped to multiple loci')), unique


def bowtie_counts(path):
    """Use the final single-end Bowtie2 block in a task's own command log."""
    result = (None, None)
    if not path or path.stat().st_size > REPORT_LIMIT:
        return result
    processed = []
    missed = []
    in_bowtie = False
    with path.open(encoding='utf-8', errors='replace') as report:
        for line in report:
            if line.startswith(('COMMAND ', 'PIPELINE ')):
                in_bowtie = False
                try:
                    command = json.loads(line.split(' ', 1)[1])
                    command = command[0] if line.startswith('PIPELINE ') else command
                    in_bowtie = (Path(command[0]).name == 'bowtie2' and '-U' in command)
                except (ValueError, IndexError, TypeError):
                    pass
                processed, missed = [], []
            if not in_bowtie:
                continue
            if match := re.fullmatch(r'\s*(\d+) reads; of these:\s*', line):
                processed.append(int(match[1]))
            if match := re.fullmatch(r'\s*(\d+) \([\d.]+%\) aligned 0 times\s*', line):
                missed.append(int(match[1]))
            if re.fullmatch(r'\s*[\d.]+% overall alignment rate\s*', line) and len(processed) == len(missed) == 1:
                result = processed[0], difference(processed[0], missed[0])
    return result


def _artifact_paths(directory, sample):
    """Follow the saved sample and its own preprocessing receipt, in that order."""
    saved = directory / 'analysis/native/samples' / sample
    original = saved.resolve()
    prep = read_report(saved / 'preprocess.json')
    task_project = Path(__file__).resolve().parents[3]
    allowed = (directory.resolve(), task_project, task_project.parent / 'GlycoRNA_pipeline')
    files = [Path(name) for name in prep.get('files', []) if isinstance(name, str)]
    files = [path for path in files if path.is_absolute()
             and any(path.resolve().is_relative_to(root) for root in allowed)]
    roots = [saved, original, directory / 'analysis/native/data' / sample, original.parent.parent / 'data' / sample]
    roots.extend(path.parent for path in files)
    # Samples stored as copies can still have a verified source work directory.
    roots.extend(path.parent.parent.parent / 'samples' / sample for path in files if path.parent.name == sample)
    return tuple(dict.fromkeys(roots)), files


def _artifact(roots, relative):
    return next((root / relative for root in roots if (root / relative).is_file()), None)


def _cutadapt(roots):
    for name in ('pass2.json', 'cutadapt.json'):
        path = _artifact(roots, name)
        if path:
            value = read_report(path).get('read_counts') or {}
            return count(value.get('output'))
    return None


def _unique_fastx_weight(path):
    if not path:
        return None
    import pysam
    seen = set()
    result = 0
    with pysam.FastxFile(str(path)) as records:
        for row in records:
            match = re.search(r'_x([1-9][0-9]*)$', row.name)
            if not match or row.name in seen:
                return None
            seen.add(row.name)
            result += int(match[1])
    return result


def _mirna_matches(path):
    if not path:
        return None
    queries = {}
    with path.open(encoding='ascii') as stream:
        for line in stream:
            qname = line.split('\t', 1)[0]
            match = re.search(r'_x([1-9][0-9]*)$', qname)
            if not match:
                return None
            queries[qname] = int(match[1])
    return sum(queries.values())


def _ont_genome(path):
    if not path:
        return None, None
    import pysam
    processed = matched = 0
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.is_secondary or rec.is_supplementary:
                continue
            processed += 1
            matched += not rec.is_unmapped
    return processed, matched


def _cell24_counts(roots, files, annotation, reported_mapped):
    """Restore weighted cascade counts using the original collapsed sequences."""
    import pysam
    remaining_paths = [_artifact(roots, f'cell24.{name}.fa')
                       for name in ('adapter-unmapped', 'ncrna-unmapped', 'unmapped')]
    observed = {}
    if annotation:
        counts = Counter()
        with annotation.open(encoding='utf-8', newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            if {'stage', 'count'} <= set(reader.fieldnames or ()):
                for row in reader:
                    value = count(row['count'])
                    if row['stage'] not in {'ncrna', 'genome'} or value is None:
                        return (), {}
                    counts[row['stage']] += value
                if reported_mapped is None or sum(counts.values()) == reported_mapped:
                    observed = {key: counts[key] for key in ('ncrna', 'genome')}
    if not files or not files[0].is_file() or any(path is None for path in remaining_paths):
        return (), observed
    weights = {}
    with pysam.FastxFile(str(files[0])) as records:
        for row in records:
            match = re.search(r'_x([1-9][0-9]*)$', row.name)
            seq = row.sequence.upper().replace('U', 'T')
            if not match or seq in weights:
                return (), observed
            weights[seq] = int(match[1])
    chain = [sum(weights.values())]
    previous = weights.keys()
    for path in remaining_paths:
        remaining = set()
        with pysam.FastxFile(str(path)) as records:
            for row in records:
                seq = row.sequence.upper().replace('U', 'T')
                if seq not in previous or seq in remaining:
                    return (), observed
                remaining.add(seq)
        chain.append(sum(weights[seq] for seq in remaining))
        previous = remaining
    if any(left < right for left, right in zip(chain, chain[1:])):
        return (), observed
    if reported_mapped is not None and chain[1] - chain[3] != reported_mapped:
        return (), observed
    if observed and (chain[1] - chain[2], chain[2] - chain[3]) != (observed['ncrna'], observed['genome']):
        return (), observed
    return chain, observed


def _paired(sample, quant):
    prep_unit = quant.get('count_unit')
    if prep_unit in {READS, PAIRS}:
        return prep_unit
    return PAIRS if sample.get('paired_end') or sample.get('read2_keys') else READS


def _truthy_flag(value):
    return value is True or (
        isinstance(value, str) and value.strip().casefold() == 'true'
    )


def _saved_umi_source(quant, design=None):
    for container in (quant.get('preprocessing'), quant):
        if not isinstance(container, dict):
            continue
        umi = container.get('umi')
        cutadapt = container.get('cutadapt')
        if not isinstance(umi, dict) and isinstance(cutadapt, dict):
            umi = cutadapt.get('umi')
        if isinstance(umi, dict) and isinstance(umi.get('source'), str):
            return umi['source']
    preprocessing = (design or {}).get('preprocessing')
    if isinstance(preprocessing, dict):
        cutadapt = preprocessing.get('cutadapt')
        if isinstance(cutadapt, dict) and isinstance(cutadapt.get('umi'), dict):
            source = cutadapt['umi'].get('source')
            if isinstance(source, str):
                return source
    return None


def general_em_grouping(quant, metrics=None, design=None):
    """Resolve the neutral EM group count and the basis used to form groups."""
    quant = quant if isinstance(quant, dict) else {}
    metrics = metrics if isinstance(metrics, dict) else {}
    if (_truthy_flag(quant.get('primary_alignments_only'))
            or _truthy_flag(metrics.get('primary_alignments_only'))):
        return None, None
    basis = quant.get('em_grouping_basis') or metrics.get('em_grouping_basis')
    if basis not in EM_GROUPING_BASES:
        basis = None
    source = _saved_umi_source(quant, design)
    layout = quant.get('read_layout') or (design or {}).get('read_layout')
    if basis is None:
        if isinstance(source, str) and source != 'none':
            basis = 'umi'
        elif source == 'none':
            basis = 'fragment' if layout == 'paired_end' else 'read'
    if basis is None:
        em = quant.get('em')
        parameters = em.get('parameters') if isinstance(em, dict) else None
        expected = parameters.get('umi_expected') if isinstance(parameters, dict) else None
        if isinstance(expected, bool):
            basis = 'umi' if expected else (
                'fragment' if layout == 'paired_end' else 'read'
            )
    if basis is None:
        return None, None
    groups = None
    for value in (quant.get('em_groups'), metrics.get('em_groups')):
        if (measured := count(value)) is not None:
            groups = measured
            break
    em = quant.get('em')
    if groups is None and isinstance(em, dict):
        groups = count(em.get('usable_groups'))
    if groups is None and basis == 'umi':
        for value in (quant.get('usable_umi_groups'), metrics.get('usable_umi_groups')):
            if (measured := count(value)) is not None:
                groups = measured
                break
    if groups is None:
        for value in (quant.get('assigned_fragments'), metrics.get('assigned_fragments')):
            if (measured := count(value)) is not None:
                groups = measured
                break
    return groups, basis


def _make_stages(pid, qc, quant, unit, roots, files, heavy, *, design=None, saved_row=None):
    if pid == 'general':
        saved = saved_row or {}
        metrics = dict(saved)
        metrics.update(qc)
        raw = count(quant.get('input_fragments'))
        retained = count(quant.get('alignment_input_fragments'))
        if retained is None:
            retained = count(metrics.get('input_fragments'))
        mapped = total(quant.get('aligned_once_reads'), quant.get('aligned_multiple_reads'))
        if mapped is None:
            mapped = count(quant.get('library_total'))
        if mapped is None:
            mapped = count(metrics.get('mapped_fragments'))
        em_groups, em_basis = general_em_grouping(quant, metrics, design)
        em_unit = EM_GROUP_UNITS.get(em_basis)
        level = quant.get('analysis_level') or (design or {}).get('analysis_level')
        label = RNA_ALIGNMENT if level == 'rna' else GENOME
        rows = []
        preprocessing = quant.get('preprocessing')
        passes = preprocessing.get('passes') if isinstance(preprocessing, dict) else None
        if isinstance(passes, list) and any(
                isinstance(item, dict) and item.get('status') == 'complete'
                for item in passes):
            rows.append(stage('Cutadapt preprocessing', unit, raw, retained))
        rows.append(stage(label, ALIGNMENT_UNITS, retained, mapped))
        details = []
        details += detail('Raw sequencing reads', READS, metrics.get('raw_input_reads'))
        details += detail('Raw sequencing units', unit, raw)
        details += detail('Preprocessing retained', unit, retained)
        details += detail(
            'Preprocessing filtered', unit,
            metrics.get('preprocessing_filtered_fragments'),
        )
        details += detail(
            'SAM alignment records', ALIGNMENT_RECORDS,
            metrics.get('sam_alignment_records'),
        )
        details += detail(
            'Mapped SAM records after MAPQ', ALIGNMENT_RECORDS,
            metrics.get('mapped_sam_records_after_mapq'),
        )
        details += detail(
            'Alignment units after MAPQ', ALIGNMENT_UNITS,
            metrics.get('alignment_units_after_mapq'),
        )
        details += detail(
            'Filtered by MAPQ', ALIGNMENT_RECORDS,
            metrics.get('filtered_mapq_records'),
        )
        details += detail(
            'Filtered by strand', ALIGNMENT_RECORDS,
            metrics.get('filtered_strand_records'),
        )
        details += detail(
            'Filtered by concordant pairing', ALIGNMENT_RECORDS,
            metrics.get('filtered_proper_pair_records'),
        )
        details += detail(
            'Candidate alignment units', ALIGNMENT_UNITS,
            metrics.get('candidate_alignment_units'),
        )
        details += detail(
            'Units with one candidate RNA', ALIGNMENT_UNITS,
            metrics.get('unique_candidate_units'),
        )
        details += detail(
            'Units with multiple candidate RNAs', ALIGNMENT_UNITS,
            metrics.get('multi_candidate_units'),
        )
        if em_unit is not None:
            em = quant.get('em')
            em = em if isinstance(em, dict) else {}
            ambiguous = em.get('ambiguous_groups', metrics.get('ambiguous_groups'))
            details += detail('EM groups', em_unit, em_groups)
            details += detail('Multi-candidate EM groups', em_unit, ambiguous)
            details += detail(
                'EM iterations', 'Iterations',
                em.get('iterations', metrics.get('em_iterations')),
            )
            converged = em.get('converged', metrics.get('em_converged'))
            if converged in (True, False, 'true', 'false'):
                details += detail_text(
                    'EM convergence', 'Status',
                    'Converged'
                    if converged is True or converged == 'true'
                    else 'Not converged',
                )
            em_parameters = em.get('parameters')
            em_parameters = em_parameters if isinstance(em_parameters, dict) else {}
            details += detail(
                'EM convergence tolerance', 'Relative change',
                em_parameters.get(
                    'relative_tolerance',
                    metrics.get('em_convergence_tolerance'),
                ),
            )
            details += detail(
                'Final EM L1 change', 'Counts',
                em.get('last_l1_change', metrics.get('em_last_l1_change')),
            )
            details += detail(
                'EM conservation error', 'Counts',
                em.get('conservation_error', metrics.get('em_conservation_error')),
            )
        if em_basis == 'umi':
            details += detail(
                'Valid UMI units', ALIGNMENT_UNITS, metrics.get('valid_umi_units')
            )
            details += detail(
                'Usable UMI groups', UMI_GROUPS,
                em_groups if em_groups is not None else metrics.get('usable_umi_groups'),
            )
        else:
            details += [
                dict(stage='Valid UMI units', unit=ALIGNMENT_UNITS, count=None,
                     status='not_applicable'),
                dict(stage='Usable UMI groups', unit=UMI_GROUPS, count=None,
                     status='not_applicable'),
            ]
        details += detail('Estimated molecules', MOLECULES, metrics.get('estimated_molecules'))
        details += detail(
            'Retained without candidate alignment', unit,
            metrics.get('retained_without_candidate_alignment'),
        )
        return rows, details
    if pid == 'cell21':
        rows = []
        details = []
        for key, label in CASCADE.items():
            values = qc.get(key)
            if not isinstance(values, dict):
                if key in {'repeat', 'trna'} and isinstance(qc.get('genome'), dict):
                    rows.append(stage(label, RECORDS, skipped=True))
                continue
            processed = count(values.get('input_reads'))
            mapped = total(values.get('aligned_once_reads'), values.get('aligned_multiple_reads'))
            if mapped is None:
                mapped = count(values.get('mapped_distinct_read_records'))
            if count(values.get('unaligned_reads')) != difference(processed, mapped):
                mapped = None
            rows.append(stage(label, RECORDS, processed, mapped))
            details.extend(detail(f'{label}: unique matches', RECORDS, values.get('aligned_once_reads')))
        return rows or [stage(GENOME, RECORDS)], details
    if pid == 'cell24':
        reported = count(qc.get('mapped_weighted_reads'))
        chain, observed = _cell24_counts(roots, files, _artifact(roots, 'sequence-annotations.tsv'), reported) if heavy else ((), {})
        assets = quant.get('assets')
        skip_ncrna = isinstance(assets, dict) and bool(assets) and 'ncrna' not in assets
        if chain:
            return [stage(label, WEIGHTED, left, left - right, skipped=skip_ncrna and label == NCRNA)
                    for label, left, right in zip((ADAPTER, NCRNA, GENOME), chain, chain[1:])], []
        return [stage(ADAPTER, WEIGHTED), stage(NCRNA, WEIGHTED, matched=observed.get('ncrna'), skipped=skip_ncrna),
                stage(GENOME, WEIGHTED, matched=observed.get('genome'))], detail(
                    'Total matches after adapter filtering', WEIGHTED, reported)
    if pid == 'surface':
        processed, mapped, unique = star_counts(_artifact(roots, 'star.Log.final.out'))
        # featureCounts in older paired runs counted read ends unless --countReadPairs was enabled.
        commands = quant.get('commands') or []
        assignment_unit = READS if unit == READS else 'Alignment records'
        if unit == PAIRS and any(isinstance(command, list) and '--countReadPairs' in command for command in commands):
            assignment_unit = PAIRS
        return [stage(GENOME, unit, processed, mapped)], (
            detail(f'{GENOME}: unique matches', unit, unique) + detail(FEATURES, assignment_unit, qc.get('assigned')))
    if pid == 'merr':
        processed = _cutadapt(roots)
        assigned = count(quant.get('count_sum'))
        classified = total(assigned, *(qc.get(key) for key in (
            '__not_aligned', '__no_feature', '__ambiguous', '__too_low_aQual', '__alignment_not_unique')))
        mapped = difference(processed, count(qc.get('__not_aligned'))) if processed == classified else None
        return [stage(GENOME, unit, processed, mapped)], detail(FEATURES, unit, assigned)
    if pid == 'ev':
        processed = difference(count(qc.get('reads')), count(qc.get('secondary')))
        recombined = total(*(qc.get(key) for key in ('unmapped', 'qc_or_duplicate', 'low_mapq', 'assigned', 'unassigned_after_ncrna')))
        mapped = difference(processed, count(qc.get('unmapped'))) if processed == recombined else None
        return [stage(GENOME, READS, processed, mapped)], detail(FEATURES, READS, qc.get('assigned'))
    if pid == 'ont':
        genome = _ont_genome(_artifact(roots, 'genome.bam')) if heavy else (None, None)
        skipped = (qc.get('reference_status') == 'no_selected_sequences'
                   or qc == {'num_processed': 0, 'num_mapped': 0})
        rows = [stage(TRANSCRIPT, READS, qc.get('num_processed'), qc.get('num_mapped'), skipped=skipped)]
        if genome[0] is not None:
            rows.append(stage(GENOME, READS, *genome))
        return rows, []
    if pid in {'amour', 'scoops'}:
        unit = READS if pid == 'amour' else unit
        row = stage(PSEUDOALIGNMENT, unit, qc.get('n_processed'), qc.get('n_pseudoaligned'),
                    skipped=qc.get('reference_status') == 'no_selected_sequences')
        return [row], detail(f'{PSEUDOALIGNMENT}: unique matches', unit, qc.get('n_unique'))
    if pid in {'spcgrna', 'tnorna'}:
        mirna_status = qc.get('mirna_status')
        input_reads = count(qc.get('alignment_input_reads'))
        mirna_input = mirna_matched = None
        if heavy:
            mirna_input = _unique_fastx_weight(_artifact(roots, 'mirdeep/reads.fa'))
            mirna_matched = _mirna_matches(_artifact(roots, 'mirdeep/expression_analyses/expression_analyses_template/reads.fa_mapped.bwt'))
            if input_reads is None:
                input_reads = mirna_input
        blast = stage(SMALL_RNA, WEIGHTED, input_reads, qc.get('assigned_reads'),
                      skipped=qc.get('blast_status') == 'skipped_no_selected_reference')
        mirna = stage(MIRNA, WEIGHTED, mirna_input if mirna_input is not None else input_reads, mirna_matched,
                      skipped=bool(mirna_status and mirna_status != 'quantifier_completed'))
        return [blast, mirna], []
    if pid in {'rpal', 'vegf'}:
        processed, matched = bowtie_counts(_artifact(roots, 'commands.log')) if heavy else (None, None)
        trimmed = _cutadapt(roots)
        if processed is None:
            processed = trimmed
        elif trimmed is not None and trimmed != processed:
            processed, matched = trimmed, None
        label, kind, key = ((RPAL_UMIS, UMI_GROUPS, 'usable_groups') if pid == 'rpal'
                            else (VEGF_UMIS, MOLECULES, 'deduplicated_molecules'))
        return [stage(TRANSCRIPT, READS, processed, matched,
                      skipped=qc.get('reference_status') == 'no_selected_sequences')], detail(label, kind, qc.get(key))
    return [], []


def _legacy_stages(saved, design):
    if design.get('input_format') == 'count_table' or any(row.get('stage') == 'matrix' for row in saved):
        return [], []
    by_stage = defaultdict(list)
    for row in saved:
        branch = row.get('stage') or row.get('branch')
        if branch in CASCADE:
            by_stage[branch].append(row)
    rows = []
    for branch, label in CASCADE.items():
        records = by_stage.get(branch)
        if not records:
            continue
        bam = design.get('input_format') == 'bam' or any(row.get('input_format') == 'bam' for row in records)
        processed = total(*(row.get('input_reads') for row in records))
        mapped = total(*(row.get('aligned_once_reads') for row in records)) if bam else total(*(
            total(row.get('aligned_once_reads'), row.get('aligned_multiple_reads')) for row in records))
        if not bam and total(*(row.get('unaligned_reads') for row in records)) != difference(processed, mapped):
            mapped = None
        rows.append(stage(label, 'Alignment records' if bam else RECORDS, processed, mapped))
    return rows, []


def _label(value):
    if not isinstance(value, str) or not value.strip() or len(value) > 150:
        return ''
    value = value.strip()
    if any(ord(char) < 32 for char in value) or re.fullmatch(r'[A-Fa-f0-9]{16,}', value):
        return ''
    return value


def collect(directory, design, saved=None, *, heavy=False):
    """Collect counters in the saved design order; never combine independent samples."""
    directory = Path(directory)
    pid = design.get('pipeline_id')
    if saved is None:
        saved = read_qc(directory) or []
    by_sample = defaultdict(list)
    for row in saved:
        key = row.get('sample') or row.get('sample_id') or row.get('run_id')
        if key:
            by_sample[key].append(row)
    samples = public_samples(design) or [dict(sample_id=key, group_id=rows[0].get('group_id'))
                                         for key, rows in by_sample.items()]
    rows = []
    for sample in samples:
        sample_id = sample.get('sample_id') or sample.get('sample') or sample.get('run_id')
        if not isinstance(sample_id, str) or not re.fullmatch(r'[A-Za-z0-9._-]+', sample_id) or sample_id in {'.', '..'}:
            continue
        saved_rows = by_sample.get(sample_id) or by_sample.get(sample.get('run_id'), [])
        em_groups = em_grouping_basis = None
        if pid:
            quant = read_report(directory / 'analysis/native/samples' / sample_id / 'quantification.json')
            saved_metrics = qc_metrics(saved_rows[0].get('qc')) if saved_rows else {}
            source_metrics = quant.get('qc')
            qc = saved_metrics or (source_metrics if isinstance(source_metrics, dict) else {})
            roots, files = _artifact_paths(directory, sample_id)
            prep = read_report(roots[0] / 'preprocess.json')
            prep_files = prep.get('files')
            if isinstance(prep_files, list) and len(prep_files) in (1, 2):
                unit = PAIRS if len(prep_files) == 2 else READS
            else:
                unit = _paired(sample, quant)
            saved_row = saved_rows[0] if saved_rows else {}
            try:
                stages, details = _make_stages(pid, qc, quant, unit, roots, files, heavy,
                                               design=design, saved_row=saved_row)
            except (OSError, ValueError, KeyError, TypeError):
                LOG.warning('Unable to reconstruct detailed alignment counters for %s (%s)', sample_id, pid)
                stages, details = _make_stages(pid, qc, quant, unit, (), [], False,
                                               design=design, saved_row=saved_row)
            if pid == 'general':
                em_groups, em_grouping_basis = general_em_grouping(
                    quant, qc, design
                )
        else:
            stages, details = _legacy_stages(saved_rows, design)
        rows.append(dict(sample_id=_label(sample_id) or f'Sample {len(rows) + 1}', group_id=_label(sample.get('group_id') or sample.get('group')),
                         condition=_label(sample.get('condition')), em_groups=em_groups,
                         em_grouping_basis=em_grouping_basis, stages=stages, details=details))
    return dict(total=len(rows), rows=rows) if rows else None


def _signature(directory):
    path = directory / 'analysis/result/qc.tsv'
    if not path.is_file():
        return None
    info = path.stat()
    return [VERSION, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns]


def _cache_path(directory):
    if directory.parent.name in {'jobs', 'demo-generations'}:
        return directory.parent.parent / 'alignment-cache' / directory.parent.name / (directory.name + '.json')
    return None


def save(directory, design, *, frozen=False):
    """Publish one atomic summary; use an external cache for immutable generations."""
    directory = Path(directory)
    path = _cache_path(directory) if frozen else directory / 'analysis/result/alignment-summary.json'
    signature = _signature(directory)
    if path is None or signature is None:
        return None
    data = collect(directory, design, heavy=True)
    if signature != _signature(directory):
        raise ValueError('Alignment input changed during summarization')
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, encoding='utf-8', delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(dict(signature=signature, alignment=data), handle, allow_nan=False)
            handle.flush()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)
    return data


def payload(directory, design, saved=None):
    directory = Path(directory)
    signature = _signature(directory)
    for path in (directory / 'analysis/result/alignment-summary.json', _cache_path(directory)):
        if path and signature:
            document = read_report(path)
            if document.get('signature') == signature:
                return document.get('alignment')
    return collect(directory, design, saved, heavy=False)


ALIGNMENT_FIELDS = ('sample_id', 'group_id', 'condition', 'em_groups', 'em_grouping_basis',
                    'stage', 'unit', 'processed', 'matched', 'not_matched', 'match_rate',
                    'status', 'count', 'value')


def alignment_tsv(alignment):
    records = []
    for sample in alignment['rows']:
        identities = {key: sample.get(key) for key in (
            'sample_id', 'group_id', 'condition', 'em_groups', 'em_grouping_basis',
        )}
        records.extend(dict(identities, **row) for row in sample['stages'])
        records.extend(
            {**identities, **row, 'status': row.get('status', 'counting_detail')}
            for row in sample['details']
        )
        if not sample['stages'] and not sample['details']:
            records.append(dict(identities, status='unavailable'))
    return table_tsv(records, ALIGNMENT_FIELDS)


def bind_input_counters(directory, design):
    """Record the complete search denominator while native code has the weights."""
    if design.get('pipeline_id') not in {'spcgrna', 'tnorna'} or (
            design.get('sample_source') == 'literature-validation' and design.get('example_mode') == 'quick-demo'):
        return
    import yaml
    from .workflow import sha256

    directory = Path(directory)
    snapshot = directory / 'native-template'
    runtime = snapshot / 'main/src/workflow-runtime.py'
    config_path = directory / 'config.yaml'
    receipt_path = directory / 'task-binding.json'
    if runtime.is_symlink() or not runtime.resolve().is_relative_to(directory.resolve()):
        raise ValueError('Alignment accounting requires a task-local workflow')
    text = runtime.read_text(encoding='utf-8')
    start = text.index('    def quantify_analchem(')
    stop = text.index('\n    def ', start + 1)
    section = text[start:stop]
    anchor = '        return counts,qc'
    if section.count(anchor) != 1:
        raise ValueError('The small RNA search counter has no unique output binding')
    config = yaml.safe_load(config_path.read_text(encoding='utf-8'))
    receipt = read_report(receipt_path)
    provenance = config['web_provenance']
    runtime.write_text(text[:start] + section.replace(anchor,
        "        qc['alignment_input_reads']=sum(weights.values())\n" + anchor) + text[stop:], encoding='utf-8')
    relative = str(runtime.relative_to(snapshot))
    checksum = sha256(runtime)
    provenance['task_payload_sha256'][relative] = checksum
    provenance['task_changes'][relative] = dict(before=provenance['original_payload_sha256'].get(relative), after=checksum)
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding='utf-8')
    receipt.update(config_sha256=sha256(config_path), task_changes=provenance['task_changes'])
    receipt_path.write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
