#!/usr/bin/env python3
# Purpose: Prepare the complete human Cell21 repeat-filter library from pinned Dfam consensus records
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Retain the native filter stage while recording every source-family decision."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import tempfile

MAIN = Path(__file__).resolve().parents[2]
POLICY = MAIN/'config/cell21-repeat-filter-policy.json'
ID = re.compile(r'^ID\s+(DF\d{9}); SV (\d+);.*; (\d+) BP\.$')
FIELDS = ['reference_id', 'family_name', 'family_name_basis', 'repeat_type', 'repeat_subtype', 'taxa',
          'matched_ancestral_clades', 'included', 'reason', 'sequence_length',
          'sequence_sha256', 'location_kind', 'location_reason']


def sha256(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def records(path, release):
    """Read EMBL incrementally; verify complete records before selecting families."""
    current = None
    release_seen = False
    seen = set()
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        for raw in stream:
            line = raw.rstrip('\r\n')
            if current is None and line.startswith('CC   Release: '):
                if line.split(': ', 1)[1] != 'Dfam_'+release:
                    raise ValueError('Dfam EMBL release differs from its pinned policy')
                release_seen = True
            elif line.startswith('ID '):
                if current is not None or not release_seen:
                    raise ValueError('Dfam record is incomplete or lacks its release header')
                match = ID.fullmatch(line)
                if match is None or int(match[2]) < 1:
                    raise ValueError('Expected a curated Dfam accession and positive version')
                identity = match[1]+'.'+match[2]
                if match[1] in seen:
                    raise ValueError('Duplicate Dfam family accession: '+match[1])
                seen.add(match[1])
                current = dict(reference_id=identity, declared_length=int(match[3]),
                               family_name='', taxonomy={}, attributes={}, parts=[],
                               in_sequence=False, taxon=None, sq_length=None)
            elif current is not None:
                if line.startswith('NM '):
                    if current['family_name']:
                        raise ValueError('Duplicate Dfam family name field')
                    current['family_name'] = line[5:].strip()
                elif line.startswith('OS '):
                    taxon = line[5:].strip()
                    if not taxon or taxon in current['taxonomy']:
                        raise ValueError('Duplicate or empty Dfam family clade')
                    current['taxon'] = taxon
                    current['taxonomy'][taxon] = []
                elif line.startswith('OC '):
                    if current['taxon'] is None:
                        raise ValueError('Dfam lineage lacks its species/clade field')
                    current['taxonomy'][current['taxon']].extend(
                        value.strip().rstrip('.') for value in line[5:].split(';') if value.strip())
                elif line.startswith('CC '):
                    match = re.fullmatch(r'CC[ \t]+(Type|SubType):[ \t]*(.*)', line)
                    if match:
                        if match[1] in current['attributes']:
                            raise ValueError('Duplicate Dfam classification field')
                        current['attributes'][match[1]] = match[2]
                elif line.startswith('SQ '):
                    match = re.match(r'SQ\s+Sequence (\d+) BP;', line)
                    if match is None or current['in_sequence']:
                        raise ValueError('Invalid Dfam sequence declaration')
                    current['sq_length'] = int(match[1])
                    current['in_sequence'] = True
                elif line == '//':
                    sequence = ''.join(current['parts']).upper()
                    if (not current['in_sequence'] or not sequence
                            or len(sequence) != current['declared_length']
                            or len(sequence) != current['sq_length']
                            or re.search('[^ACGTNRYKMSWBDHV]', sequence)):
                        raise ValueError('Dfam sequence content or length is invalid: '+current['reference_id'])
                    if not current['taxonomy'] or not current['attributes'].get('Type'):
                        raise ValueError('Dfam family lacks clade or classification: '+current['reference_id'])
                    yield dict(reference_id=current['reference_id'],
                               family_name=current['family_name'] or current['reference_id'],
                               family_name_basis='source_family_name' if current['family_name'] else 'source_accession_version',
                               repeat_type=current['attributes']['Type'],
                               repeat_subtype=current['attributes'].get('SubType', ''),
                               taxonomy=current['taxonomy'], sequence=sequence)
                    current = None
                elif current['in_sequence']:
                    if not re.fullmatch(r'[ \t]*[A-Za-z \t]+[ \t]+\d+', line):
                        raise ValueError('Malformed Dfam EMBL sequence row')
                    current['parts'].append(re.sub(r'[\s\d]', '', line))
    if current is not None or not release_seen or not seen:
        raise ValueError('Truncated or empty Dfam EMBL source')


def target_lineage(path, policy):
    target = policy['scientific_name']
    found = set()
    for record in records(path, policy['release']):
        if target in record['taxonomy']:
            found.add(tuple(record['taxonomy'][target]))
    if len(found) != 1 or not next(iter(found), ()):
        raise ValueError('Dfam source lacks one consistent target-species lineage')
    return {target, *next(iter(found))}


def decide(record, policy, lineage):
    clades = sorted(set(record['taxonomy']) & lineage)
    if not clades:
        return False, 'outside_target_species_and_ancestral_clades', clades
    kind = record['repeat_type']
    if kind in policy['excluded_host_rna_types']:
        return False, 'host_RNA_family_retained_in_native_RNA_branches', clades
    if kind not in policy['included_repeat_types']:
        raise ValueError('Unreviewed target-clade Dfam repeat type: '+kind)
    if not set(record['sequence']) & set('ACGT'):
        raise ValueError('Dfam selected family is an ambiguous placeholder')
    return True, '', clades


def verify(root, policy):
    root = Path(root)
    report = json.loads((root/'complete.json').read_text())
    if (report.get('status') != 'complete_pinned_repeat_consensus_not_fastq_accepted'
            or report.get('policy') != policy
            or report.get('source_sha256') != policy['source']['sha256']):
        raise ValueError('Cell21 repeat filter identity differs from its pinned policy')
    for name, info in report['artifacts'].items():
        path = root/name
        if not path.resolve().is_relative_to(root.resolve()) or sha256(path) != info['sha256']:
            raise ValueError('Cell21 repeat-filter artifact changed: '+name)
    if set(report['artifacts']) != {'retroviral.fa', 'family-metadata.tsv', 'source-decisions.tsv'}:
        raise ValueError('Cell21 repeat filter lacks its complete provenance artifacts')
    return report


def prepare(stage, policy):
    stage = Path(stage)
    source = stage/'data/sources'/policy['source']['path']
    if not source.absolute().is_relative_to((stage/'data/sources').absolute()):
        raise ValueError('Dfam source path leaves the frozen source directory')
    if sha256(source) != policy['source']['sha256']:
        raise ValueError('Pinned Dfam source SHA-256 differs')
    checksum=hashlib.md5()
    with source.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            checksum.update(chunk)
        if checksum.hexdigest() != policy['source']['md5']:
            raise ValueError('Dfam source differs from the official MD5')
    lineage = target_lineage(source, policy)
    if not re.fullmatch('[a-z0-9][a-z0-9-]*', policy['revision']):
        raise ValueError('Use a safe repeat-filter revision')
    root = stage/'result/common/cell21-repeat-filter'/policy['revision']/policy['species']
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if root.exists():
            return root, verify(root, policy)
        temporary = Path(tempfile.mkdtemp(prefix=policy['species']+'-', dir=root.parent))
        counts, reasons, classes = Counter(), Counter(), Counter()
        selected = []
        with (temporary/'source-decisions.tsv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for record in records(source, policy['release']):
                included, reason, clades = decide(record, policy, lineage)
                sequence = record.pop('sequence')
                row = {key: record[key] for key in ['reference_id', 'family_name', 'family_name_basis',
                                                   'repeat_type', 'repeat_subtype']}
                row.update(taxa=json.dumps(sorted(record['taxonomy'])),
                           matched_ancestral_clades=json.dumps(clades), included=str(included), reason=reason,
                           sequence_length=len(sequence), sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                           location_kind='sequence_reference', location_reason=policy['coordinate_policy'])
                writer.writerow(row)
                counts['source_families'] += 1
                if included:
                    selected.append((row, sequence))
                    counts['selected_families'] += 1
                    counts['selected_bases'] += len(sequence)
                    classes[(record['repeat_type'], record['repeat_subtype'])] += 1
                else:
                    reasons[reason] += 1
        if not selected:
            raise ValueError('Cell21 repeat filter has no complete source families')
        with (temporary/'retroviral.fa').open('w', encoding='ascii') as fasta, \
                (temporary/'family-metadata.tsv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for row, sequence in sorted(selected, key=lambda item: item[0]['reference_id']):
                fasta.write('>'+row['reference_id']+' '+row['family_name']+'\n')
                for start in range(0, len(sequence), 80):
                    fasta.write(sequence[start:start+80]+'\n')
                writer.writerow(row)
        report = dict(status='complete_pinned_repeat_consensus_not_fastq_accepted', policy=policy,
                      source_sha256=policy['source']['sha256'], lineage=sorted(lineage),
                      counts=dict(counts), excluded_reasons=dict(reasons),
                      classes=[dict(repeat_type=kind, repeat_subtype=subtype, families=count)
                               for (kind, subtype), count in sorted(classes.items())],
                      completed_at=datetime.now(timezone.utc).isoformat(),
                      artifacts={name:dict(sha256=sha256(temporary/name), bytes=(temporary/name).stat().st_size)
                                 for name in ['retroviral.fa', 'family-metadata.tsv', 'source-decisions.tsv']})
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
        temporary.rename(root)
        return root, verify(root, policy)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--policy', type=Path, default=POLICY)
    args = parser.parse_args()
    folder, report = prepare(Path(__file__).resolve().parents[1], json.loads(args.policy.read_text()))
    print(json.dumps(dict(path=str(folder), counts=report['counts'], status=report['status'])), flush=True)
