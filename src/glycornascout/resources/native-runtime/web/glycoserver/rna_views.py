"""Group completed result rows by RNA and map RT-stop intervals to RNA bases."""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


INTERVAL = re.compile(r'^(.+):(\d+)-(\d+)\(([+-])\)$')


def interval_parts(value):
    match = INTERVAL.fullmatch(value or '')
    if not match:
        return None
    chrom, start, end, strand = match.groups()
    start, end = int(start), int(end)
    return (chrom, start, end, strand) if start < end else None


def relative_base(site, interval):
    """Return a 1-based RNA base for a single-base 0-based BED RT-stop."""
    location, stop = interval_parts(interval), interval_parts(site)
    if not location or not stop:
        return None
    chrom, start, end, strand = location
    site_chrom, site_start, site_end, site_strand = stop
    if chrom != site_chrom or strand != site_strand or site_end != site_start + 1 or not start <= site_start < end:
        return None
    return site_start - start + 1 if strand == '+' else end - site_end + 1


def read_rows(path):
    with Path(path).open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def rna_name(row):
    description = (row.get('description') or '').strip()
    if description and not description.startswith('RNA-level candidate'):
        return description
    return 'Not annotated'


def rna_summaries(candidate_rows, evidence_rows, group_names, *, site_route, rna_route=False, public_groups=False):
    by_rna = {}
    candidate_rna = {}
    if rna_route:
        candidate_rows = tuple(candidate_rows)
    for row in candidate_rows:
        rna_id = row.get('rna_id') or row.get('candidate_id') or ''
        if not rna_id:
            continue
        item = by_rna.get(rna_id)
        if item is None:
            item = dict(rna_id=rna_id, rna_type=row.get('rna_type') or 'Unclassified RNA',
                        rna_name=rna_name(row), genomic_intervals=set(), site_counts=Counter(),
                        sequence_length=None)
            by_rna[rna_id] = item
        if site_route:
            candidate_rna[row.get('candidate_id')] = rna_id
        interval = row.get('annotation_locus') or ''
        if site_route and interval:
            item['genomic_intervals'].add(interval)
    if rna_route and (public_groups or evidence_rows):
        from .result_groups import JOINT_LABEL, JOINT_SCOPE
        contexts = defaultdict(set)
        for row in evidence_rows:
            group = JOINT_LABEL if row.get('scope') == JOINT_SCOPE else row.get('group_id')
            if group in group_names:
                contexts[row.get('candidate_id')].add(group)
        grouped_candidates = defaultdict(set)
        for row in candidate_rows:
            candidate_id = row.get('candidate_id') or row.get('rna_id')
            rna_id = row.get('rna_id') or candidate_id
            support = contexts[candidate_id]
            if support:
                for group in support:
                    grouped_candidates[group].add(rna_id)
            elif row.get('group_id') in group_names:
                grouped_candidates[row['group_id']].add(rna_id)
            elif public_groups and len(group_names) == 1 and not contexts[candidate_id]:
                grouped_candidates[group_names[0]].add(rna_id)
        for group, identities in grouped_candidates.items():
            for rna_id in identities:
                by_rna[rna_id]['site_counts'][group] += 1
    elif site_route:
        distinct_sites = defaultdict(set)
        for row in evidence_rows:
            if row.get('sample_id'):
                continue
            rna_id = candidate_rna.get(row.get('candidate_id'))
            if rna_id and row.get('site'):
                distinct_sites[(rna_id, row.get('group_id') or 'Unassigned')].add(row['site'])
        for (rna_id, group), sites in distinct_sites.items():
            by_rna[rna_id]['site_counts'][group] = len(sites)
    elif rna_route:
        for row in candidate_rows:
            group = row.get('group_id') or 'Unassigned'
            category = (
                group if (public_groups or len(group_names) > 1) and group in group_names
                else 'Native result rows' if row.get('native_method')
                else 'Supporting mapped sites'
            )
            by_rna[row['rna_id']]['site_counts'][category] += int(
                row.get('native_contrast_count') or row.get('supporting_site_rows') or 0
            )
    result = []
    native = any('Native result rows' in item['site_counts'] for item in by_rna.values())
    categories = (
        group_names if site_route
        else group_names if rna_route and (public_groups or len(group_names) > 1)
        else ['Native result rows' if native else 'Supporting mapped sites'] if rna_route
        else []
    )
    for item in by_rna.values():
        intervals = sorted(item['genomic_intervals'])
        lengths = {parts[2] - parts[1] for value in intervals if (parts := interval_parts(value))}
        item['genomic_intervals'] = intervals
        item['sequence_lengths'] = sorted(lengths)
        item['sequence_length'] = next(iter(lengths)) if len(lengths) == 1 else None
        item['site_counts'] = {group: item['site_counts'].get(group, 0) for group in categories}
        result.append(item)
    result.sort(key=lambda item: (item['rna_type'].casefold(), item['rna_id'].casefold()))
    return result


def fasta_lengths(path, wanted):
    lengths = {}
    current = None
    with Path(path).open(encoding='ascii') as handle:
        for line in handle:
            if line.startswith('>'):
                current = line[1:].split()[0]
                if current in wanted:
                    lengths[current] = 0
            elif current in lengths:
                lengths[current] += len(line.strip())
    return lengths
