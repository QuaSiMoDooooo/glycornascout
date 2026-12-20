"""Count native quantification assigned to final RNA identities without duplicating evidence."""
from __future__ import annotations

from collections import defaultdict
import csv
from decimal import Decimal, InvalidOperation
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import tempfile
import os

from .result_groups import JOINT_SCOPE, evidence_groups, public_samples
from .result_index import projected_rows, saved_summary
from .sample_schema import SMALL_RNA_WORKFLOWS

VERSION = 'native-candidate-counts-v6'
METRICS = {
    'cell21': ('rt_stop_reads', 'RT-stop reads by RNA category'),
    'cell24': ('weighted_reads', 'Weighted reads by RNA category'),
    'rpal': ('weighted_reads', 'Weighted reads by RNA category'),
    'ont': ('estimated_reads', 'Estimated reads by RNA category'),
    'scoops': ('estimated_fragments', 'Estimated fragments by RNA category'),
    'amour': ('estimated_reads', 'Estimated reads by RNA category'),
    'general': ('estimated_molecules', 'Estimated molecules by RNA category'),
    **{pid: ('assigned_counts', 'Assigned counts by RNA category')
       for pid in ('surface', 'merr', 'spcgrna', 'tnorna', 'ev', 'vegf')},
}


def _rows(path):
    with Path(path).open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f'Invalid quantification table header: {Path(path).name}')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'Malformed quantification row: {Path(path).name}:{reader.line_num}')
            yield row


def _count(value):
    try:
        result = Decimal(value)
    except (InvalidOperation, TypeError, ValueError):
        raise ValueError('Quantification counts must be finite nonnegative numbers') from None
    if not result.is_finite() or result < 0:
        raise ValueError('Quantification counts must be finite nonnegative numbers')
    return result


def _number(value):
    result = int(value) if value == value.to_integral_value() else float(value)
    if isinstance(result, float) and not math.isfinite(result):
        raise ValueError('Quantification counts exceed the supported numeric range')
    return result


def _slices(counts):
    return [dict(name=name, value=_number(value)) for name, value in
            sorted(counts.items(), key=lambda item: (-item[1], item[0])) if value > 0]


def _allocate(totals, categories, count):
    """One native feature contributes its weight once, even with many annotations."""
    if not categories or not count:
        return
    categories = sorted(categories)
    share = count / len(categories)
    for category in categories[:-1]:
        totals[category] += share
    totals[categories[-1]] += count - share * (len(categories) - 1)


def _paths(directory, design, native=None):
    directory = Path(directory)
    native = Path(native or directory/'analysis/native')
    pid = design['pipeline_id']
    samples = design.get('samples', [])
    names = [sample['sample_id'] for sample in samples]
    if not names or len(names) != len(set(names)):
        raise ValueError('Quantification requires distinct selected sample IDs')
    paths = [directory/'analysis/result/candidates.tsv']
    if pid == 'cell21':
        paths.append(native/'cohort'/design['species']/'enriched-source-sites.tsv')
    if pid == 'ev':
        paths.append(native/'cohort'/(design['species']+'.gene-counts.tsv'))
    else:
        paths.extend(native/'samples'/name/'counts.tsv' for name in names)
    for path in paths:
        if not path.is_file():
            raise ValueError(f'Saved quantification is missing: {path.name}')
    return native, paths


def _distribution_samples(design):
    if design.get('pipeline_id') in {*SMALL_RNA_WORKFLOWS, 'scoops'}:
        return public_samples(design)
    return design.get('samples', [])


def _signature(paths, design):
    dependencies = list(paths)
    samples = _distribution_samples(design)
    if design.get('pipeline_id') != 'cell21' and len({sample.get('group_id') for sample in samples}) > 1:
        evidence = Path(paths[0]).parent/'evidence.tsv'
        if evidence.is_file():
            dependencies.append(evidence)
    reference = {key: design.get(key) for key in
                 ('reference_snapshot', 'reference_revision', 'reference_variant', 'reference_schema')}
    return dict(version=VERSION,
                design=hashlib.sha256(json.dumps(design, sort_keys=True).encode()).hexdigest(),
                reference=reference,
                files=[dict(path=str(p.absolute()), size=p.stat().st_size, mtime_ns=p.stat().st_mtime_ns)
                       for p in dependencies])


def _compatible_signature(saved, current, design, expected_unit=None):
    if not isinstance(saved, dict) or saved.get('version') not in {
            VERSION, 'native-candidate-counts-v5', 'native-candidate-counts-v4'}:
        return False
    if saved['version'] == VERSION:
        if (design.get('pipeline_id') == 'general' and expected_unit and
                saved.get('aligned_read_unit') != expected_unit):
            return False
        return saved == current
    if saved['version'] == 'native-candidate-counts-v5':
        if design.get('pipeline_id') == 'general':
            return False
        legacy = dict(current, version='native-candidate-counts-v5')
        return saved == legacy
    legacy = {key: value for key, value in current.items() if key != 'reference'}
    legacy['version'] = 'native-candidate-counts-v4'
    return ('reference' not in saved
            and not any(design.get(key) for key in
                        ('reference_revision', 'reference_variant', 'reference_schema'))
            and saved == legacy)


def _general_primary_alignments_only(directory, design):
    if design.get('pipeline_id') != 'general':
        return False
    flags = []
    for sample in design.get('samples', []):
        sample_id = sample.get('sample_id')
        if not sample_id:
            continue
        report = Path(directory) / 'analysis/native/samples' / sample_id / 'quantification.json'
        try:
            value = json.loads(report.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            continue
        flags.append(value.get('primary_alignments_only') is True)
    return bool(flags) and all(flags)


def _general_em_metadata(directory, design):
    from .result_alignment import general_em_grouping

    metadata = {}
    for sample in _distribution_samples(design):
        sample_id = sample.get('sample_id')
        if not sample_id:
            continue
        path = (Path(directory) / 'analysis/native/samples' / sample_id /
                'quantification.json')
        try:
            report = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            report = {}
        metadata[sample_id] = general_em_grouping(report, design=design)
    return metadata


def build_distribution(directory, design, native=None):
    """Build an auditable candidate-associated abundance summary from saved native counts.

    Cell21 joins source-site IDs to the original branch/strand/reference position,
    scoped by cohort; genomic projections and RNA annotations do not multiply reads.
    EV uses its native, count-conserving feature-to-gene matrix. All other workflows
    use per-sample counts with their native RNA identity (exact sequence for Cell24).
    """
    pid = design['pipeline_id']
    unit, title = METRICS[pid]
    if _general_primary_alignments_only(directory, design):
        unit, title = 'assigned_counts', 'Assigned counts by RNA category'
    native, paths = _paths(directory, design, native)
    general_em = _general_em_metadata(directory, design) if pid == 'general' else {}
    signature = _signature(paths, design)
    analysis_samples = _distribution_samples(design)
    category_ids = defaultdict(set)
    feature_types = defaultdict(set)
    general_support = defaultdict(set)
    site_types = defaultdict(set)
    site_rnas = defaultdict(set)
    design_groups = tuple(dict.fromkeys(
        str(sample.get('group_id') or 'Unassigned')
        for sample in analysis_samples
    ))
    single_group = design_groups[0] if len(design_groups) == 1 else None
    evidence_path = directory/'analysis/result/evidence.tsv'
    supported_groups = defaultdict(set)
    if pid != 'cell21' and evidence_path.is_file():
        grouping = evidence_groups(design)
        for row in projected_rows(evidence_path, ('candidate_id', 'group_id', 'scope', 'comparison',
                                                   'native_result', 'sample_id', 'run_id',
                                                   'condition', 'count')):
            for evidence in grouping.project_many(row):
                if evidence.get('scope') == JOINT_SCOPE:
                    supported_groups[row['candidate_id']].update(design_groups)
                elif evidence['group_id'] in design_groups:
                    supported_groups[row['candidate_id']].add(evidence['group_id'])
    general_level = design.get('analysis_level') if pid == 'general' else None

    def general_join_key(row, candidate_id):
        if row.get('feature_key'):
            return row['feature_key']
        if general_level == 'site':
            prefix = f"{row.get('group_id') or single_group or ''}:"
            if prefix != ':' and candidate_id.startswith(prefix):
                return candidate_id[len(prefix):]
            return candidate_id
        return row.get('rna_id') or candidate_id

    for row in _rows(paths[0]):
        identity = row.get('rna_id') or row.get('candidate_id')
        kind = (row.get('rna_type') or 'Unclassified RNA').strip() or 'Unclassified RNA'
        if not identity:
            raise ValueError('A final candidate is missing its RNA identity')
        if pid == 'general':
            explicit_group = row.get('group_id') or single_group
            groups = {explicit_group} if explicit_group else supported_groups.get(row.get('candidate_id'))
            if not groups:
                raise ValueError('A multi-group candidate is missing its Group')
            feature = general_join_key(row, row.get('candidate_id') or '')
            if not feature:
                raise ValueError('A general candidate is missing its quantified feature key')
            if general_level == 'site':
                support_identity = (row.get('rna_id') or '').strip() or feature
            else:
                support_identity = feature
            for group in groups:
                chart_identity = (f'{group}:{support_identity}'
                                  if len(design_groups) > 1 else support_identity)
                category_ids[kind].add(chart_identity)
                feature_types[(group, feature)].add(kind)
                general_support[(group, feature)].add(chart_identity)
            continue
        category_ids[kind].add(identity)
        if pid == 'cell21':
            if not row.get('source_site_id'):
                raise ValueError('Cell21 candidates are missing native source-site IDs')
            site_types[row['source_site_id']].add(kind)
            site_rnas[row['source_site_id']].add(identity)
        else:
            key = row.get('sequence') if pid == 'cell24' else identity
            if not key:
                raise ValueError('A Cell24 candidate is missing its exact sequence')
            explicit_group = row.get('group_id') or single_group
            groups = {explicit_group} if explicit_group else supported_groups.get(row.get('candidate_id'))
            if not groups:
                raise ValueError('A multi-group candidate is missing its Group')
            for group in groups:
                feature_types[(group, key)].add(kind)
    cohort_types = defaultdict(lambda: defaultdict(set))
    source_counts = {}
    source_rnas = defaultdict(set)
    observed_source_counts = defaultdict(Decimal)
    if pid == 'cell21':
        found = set()
        for row in _rows(paths[1]):
            if row['site_id'] in site_types:
                key = f"{row['branch']}|{row['strand']}|{row['reference_id']}:{row['reference_position']}"
                cohort_types[row['cohort']][key].update(site_types[row['site_id']])
                source_rnas[(row['cohort'], key)].update(site_rnas[row['site_id']])
                for condition, column in (('Input', 'reads_input'), ('Enriched', 'reads_enriched')):
                    source_key = (row['cohort'], condition, key)
                    if source_key in source_counts:
                        raise ValueError('Duplicate native Cell21 source site within a cohort')
                    source_counts[source_key] = _count(row[column])
                found.add(row['site_id'])
        if found != set(site_types):
            raise ValueError('Cell21 candidate source sites are absent from the native site table')
    pooled = defaultdict(Decimal)
    per_sample = []
    matched = set()
    sample_support = {}

    def accumulate(sample, records, selected):
        counts = defaultdict(Decimal)
        support = set()
        group = sample.get('group_id') or 'Unassigned'
        selected_total = Decimal(0)
        native_total = Decimal(0)
        seen = set()
        for feature, raw in records:
            value = _count(raw)
            native_total += value
            if feature not in selected:
                continue
            if feature in seen:
                raise ValueError(f'Duplicate quantified feature in sample {sample["sample_id"]}')
            seen.add(feature)
            matched.add((str(sample.get('group_id') or 'Unassigned'), feature))
            selected_total += value
            if value > 0:
                if pid == 'cell21':
                    support.update(source_rnas[(group, feature)])
                elif pid == 'general':
                    support.update(general_support.get((group, feature), ()))
                else:
                    support.add(feature)
            if pid == 'cell21':
                observed_source_counts[(sample['group_id'], sample['condition'], feature)] += value
            _allocate(counts, selected[feature], value)
        for name, value in counts.items():
            pooled[name] += value
        record = dict(sample_id=sample['sample_id'], group_id=sample.get('group_id'),
                      condition=sample.get('condition'), native_total=_number(native_total),
                      selected_total=_number(selected_total), categories=_slices(counts))
        if pid == 'general':
            em_groups, em_basis = general_em.get(sample['sample_id'], (None, None))
            record.update(em_groups=em_groups, em_grouping_basis=em_basis)
        per_sample.append(record)
        sample_support[sample['sample_id']] = sorted(support)

    if pid == 'ev':
        # This matrix already applies exactly the native feature/author mapping;
        # no prepared reference or external annotation lookup is needed here.
        matrix = list(_rows(paths[-1]))
        for sample in analysis_samples:
            name = sample['sample_id']
            if matrix and name not in matrix[0]:
                raise ValueError(f'EV native count matrix is missing sample {name}')
            group = str(sample.get('group_id') or 'Unassigned')
            selected = {
                feature: kinds
                for (feature_group, feature), kinds in feature_types.items()
                if feature_group == group
            }
            accumulate(sample, ((r['feature_id'], r[name]) for r in matrix), selected)
        required = set(feature_types)
    else:
        for sample in analysis_samples:
            if pid == 'cell21':
                # Native Cell21 retains only sites observed in every replicate
                # of a condition. A rejected Input site can still have a few
                # raw reads in one replicate; those are not native evidence.
                selected = {key: kinds for key, kinds in cohort_types[sample['group_id']].items()
                            if source_counts[(sample['group_id'], sample['condition'], key)] > 0}
            else:
                group = str(sample.get('group_id') or 'Unassigned')
                selected = {
                    feature: kinds
                    for (feature_group, feature), kinds in feature_types.items()
                    if feature_group == group
                }
            path = native/'samples'/sample['sample_id']/'counts.tsv'
            accumulate(sample, ((r['feature_id'], r['count']) for r in _rows(path)), selected)
        required = ({(group, feature) for group, features in cohort_types.items() for feature in features}
                    if pid == 'cell21' else set(feature_types))
    if required - matched:
        raise ValueError('Final candidate identities do not match saved quantification features')
    if pid == 'cell21' and any(observed_source_counts[key] != value for key, value in source_counts.items()):
        raise ValueError('Cell21 sample counts disagree with native replicate-filtered source-site counts')
    selected_total = sum((Decimal(str(s['selected_total'])) for s in per_sample), Decimal(0))
    categories = _slices(pooled)
    status = 'available' if categories else 'empty'
    help_text = ('Counts at final annotated candidate RT-stop source sites, pooled within each cohort. '
                 'The native replicate intersection is retained. Each source site is counted once per sample; '
                 'distinct RNA types share its weight equally.'
                 if pid == 'cell21' else
                 'Native quantification counts assigned to final RNA candidates, pooled across the selected samples. '
                 'Repeated contrasts do not duplicate counts; fractional quantification weights are retained.')
    if pid == 'general':
        grouping_bases = sorted({
            entry.get('em_grouping_basis') for entry in per_sample
            if entry.get('em_grouping_basis')
        })
        if unit == 'assigned_counts':
            help_text = ('Assigned primary alignment counts for final RNA candidates, pooled '
                         'across the selected samples. Each candidate feature contributes once per sample.')
        else:
            grouping = ''
            if len(grouping_bases) == 1:
                grouping = {
                    'umi': ' EM groups are defined by UMI and aligned sequence.',
                    'read': ' Without UMI capture, each independent single-end read is one EM group.',
                    'fragment': ' Without UMI capture, each concordant paired-end fragment is one EM group.',
                }[grouping_bases[0]]
            help_text = ('EM-estimated fractional molecule counts assigned to final RNA candidates, pooled '
                         'across the selected samples. Each quantified feature contributes once per sample; '
                         'fractional alignment assignments are retained in the category summary.'
                         + grouping)
    if pid in {'spcgrna', 'tnorna'}:
        help_text += ' Class-specific assignments retain the original workflow counting rules.'
    source_sha256 = {}
    source_paths = list(paths)
    if pid != 'cell21' and len(design_groups) > 1 and evidence_path.is_file():
        source_paths.append(evidence_path)
    for path in source_paths:
        key = ('result/'+path.name if path.parent == paths[0].parent
               else 'native/'+str(path.relative_to(native)))
        with path.open('rb') as handle:
            source_sha256[key] = hashlib.file_digest(handle, 'sha256').hexdigest()
    if _signature(paths, design) != signature:
        raise ValueError('Quantification inputs changed while building the RNA distribution')
    return dict(schema_version=1, version=VERSION, final_rna_categories=[dict(name=k, value=len(v)) for k, v in
                sorted(category_ids.items(), key=lambda item: (-len(item[1]), item[0]))],
                aligned_read_categories=categories, aligned_read_status=status, aligned_read_unit=unit,
                aligned_read_title=title, aligned_read_scope='final_candidates', aligned_read_help=help_text,
                aligned_read_message='' if categories else 'No quantified counts are assigned to final candidates.',
                selected_total=_number(selected_total), samples=per_sample, sample_support=sample_support,
                source_sha256=source_sha256, input_signature=signature)


def save_distribution(directory, design, native=None):
    """Publish only a complete summary, never a partially written chart artifact."""
    result = build_distribution(directory, design, native)
    destination = Path(directory)/'analysis/result/rna-distribution.json'
    fd, temporary = tempfile.mkstemp(prefix='.rna-distribution-', dir=destination.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as handle:
            json.dump(result, handle, indent=2)
            handle.write('\n')
        Path(temporary).replace(destination)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return result


@lru_cache(maxsize=64)
def _cached(directory, design_json, signature_json):
    directory = Path(directory)
    cache = directory / 'analysis/result/rna-distribution-cache.json'
    return saved_summary(cache, json.loads(signature_json),
                         lambda: build_distribution(directory, json.loads(design_json)))


def load_distribution(directory, design):
    """Serve current saved summaries or derive older jobs from their own artifacts."""
    _, paths = _paths(directory, design)
    signature = _signature(paths, design)
    saved = Path(directory)/'analysis/result/rna-distribution.json'
    if saved.is_file():
        try:
            value = json.loads(saved.read_text())
        except (ValueError, OSError):
            value = {}
        compatible = value.get('input_signature') if isinstance(value, dict) else None
        expected_unit = METRICS[design['pipeline_id']][0]
        if (design['pipeline_id'] == 'general' and
                _general_primary_alignments_only(directory, design)):
            expected_unit = 'assigned_counts'
        if _compatible_signature(compatible, signature, design, expected_unit):
            return value
    return _cached(str(Path(directory).absolute()), json.dumps(design, sort_keys=True),
                   json.dumps(signature, sort_keys=True))
