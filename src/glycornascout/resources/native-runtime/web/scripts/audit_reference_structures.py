#!/usr/bin/env python3
# Purpose: Verify preset RNA structure indexes, provenance, and artifacts
# Created: 2026-10-16
# Creator: Quasimodo
# Last modified: 2026-10-17
"""Audit all bundled structure catalogues against source references and MongoDB."""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from glycoserver.references import ASSEMBLIES, archive_downloads, bundle
from glycoserver.reference_structures import (CIRCRNA_REASON, SITE_LNCRNA_REASON,
                                              existing_structures, merge_exact_structures,
                                              reference_records, rfam_seed_catalog,
                                              unsupported_bases_reason, unsupported_length_reason)
from glycoserver.store import JobStore
from glycoserver.structures import (MAX_R2DT_LENGTH, MAX_RNAFOLD_LENGTH, R2DT_MATCH_VERSION,
                                    read_structure, sequence_digest)


class ErrorSamples(list):
    """Count all audit errors while retaining only a bounded set of examples."""

    def __init__(self):
        super().__init__()
        self.total = 0

    def append(self, message: str) -> None:
        self.total += 1
        if len(self) < 20:
            super().append(message)


def expected_count(species: str, route: str, source: str) -> int:
    if route == 'rna':
        path = archive_downloads(route, species)['rna.fa'] if source == 'archive' else bundle(route, species) / 'rna.fa'
        with path.open(encoding='ascii') as stream:
            return sum(line.startswith('>') for line in stream)
    path = archive_downloads(route, species)['annotation.tsv'] if source == 'archive' else bundle(route, species) / 'annotation.tsv'
    with path.open(encoding='utf-8') as stream:
        return max(sum(1 for _ in stream) - 1, 0)


def inspect_index(path: Path, species: str, route: str, source: str, runtime: Path,
                  structures, deep: bool, verify_references: bool = False,
                  known_structures: dict[str, tuple[str, str, str]] | None = None,
                  ambiguous_rfam: frozenset[str] | set[str] | None = None) -> dict:
    counts = Counter()
    keys = set()
    overlong_eligible = set()
    fold_length_eligible = {}
    unavailable_index_reasons = {}
    errors = ErrorSamples()
    references = iter(reference_records(species, route, source)) if verify_references else None
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        required = {'species', 'route', 'reference_source', 'rna_id', 'rna_type', 'interval',
                    'sequence_sha256', 'structure_status', 'structure_reason'}
        if not required.issubset(reader.fieldnames or []):
            return {'error': 'Index columns are incomplete.'}
        for line_number, row in enumerate(reader, 2):
            counts['rows'] += 1
            digest = row['sequence_sha256']
            if references is not None:
                reference = next(references, None)
                if reference is None:
                    errors.append(f'line {line_number}: index has no matching source reference')
                else:
                    rna_id, rna_type, interval, sequence = reference
                    if (row['rna_id'], row['rna_type'], row['interval'], digest) != (
                            rna_id, rna_type, interval, sequence_digest(sequence)):
                        errors.append(f'line {line_number}: RNA identity, interval or sequence hash differs from source')
            if (row['species'], row['route'], row['reference_source']) != (species, route, source):
                errors.append(f'line {line_number}: reference identity does not match index name')
            if len(digest) != 64 or any(char not in '0123456789abcdef' for char in digest):
                errors.append(f'line {line_number}: invalid sequence SHA-256')
                continue
            status = row['structure_status']
            if (references is not None and reference is not None
                    and len(sequence) > MAX_R2DT_LENGTH
                    and digest not in (known_structures or {}) and status == 'eligible'):
                overlong_eligible.add(digest)
            if (references is not None and reference is not None and status == 'eligible'
                    and MAX_RNAFOLD_LENGTH < len(sequence) <= MAX_R2DT_LENGTH):
                fold_length_eligible[digest] = len(sequence)
            if (row['rna_type'].casefold() == 'circrna'
                    or route == 'site' and row['rna_type'].casefold() == 'lncrna') and status != 'not_applicable':
                errors.append(f'line {line_number}: excluded RNA type must have not_applicable status')
            if status == 'not_applicable':
                if row['rna_type'].casefold() == 'circrna':
                    if row['structure_reason'] != CIRCRNA_REASON:
                        errors.append(f'line {line_number}: circular RNA reason is incorrect')
                    keys.add('circRNA:' + digest)
                elif route == 'site' and row['rna_type'].casefold() == 'lncrna':
                    if row['structure_reason'] != SITE_LNCRNA_REASON:
                        errors.append(f'line {line_number}: site-level lncRNA reason is incorrect')
                    keys.add('site-lncRNA:' + digest)
                else:
                    errors.append(f'line {line_number}: RNA type is not eligible for not_applicable status')
            elif status == 'unavailable':
                if not row['structure_reason']:
                    errors.append(f'line {line_number}: unavailable RNA reason is missing')
                previous_reason = unavailable_index_reasons.setdefault(digest, row['structure_reason'])
                if previous_reason != row['structure_reason']:
                    errors.append(f'line {line_number}: unavailable RNA reason differs for the same sequence')
                if references is not None and reference is not None:
                    expected_reason = (unsupported_bases_reason(sequence)
                                       or unsupported_length_reason(sequence))
                    if row['structure_reason'] != expected_reason:
                        errors.append(f'line {line_number}: unavailable RNA reason differs from source sequence')
                keys.add(digest)
            elif status == 'eligible':
                keys.add(digest)
            else:
                errors.append(f'line {line_number}: unknown structure status {status!r}')
            counts[status] += 1
    if references is not None and next(references, None) is not None:
        errors.append('Source reference has entries beyond the end of the index')
    records = {}
    ordered = sorted(keys)
    for offset in range(0, len(ordered), 1000):
        records.update((record['_id'], record) for record in structures.find(
            {'_id': {'$in': ordered[offset:offset + 1000]}},
            {'status': 1, 'method': 1, 'source': 1, 'source_accession': 1, 'error': 1,
             'sequence_length': 1,
             'template': 1,
             'fallback_reason': 1, 'r2dt_screen_version': 1,
             'template_pairing_verified': 1, 'layout_source': 1,
             'sequence_sha256': 1, 'structure_reason': 1, 'rna_type': 1}))
    for key in ordered:
        record = records.get(key)
        if not record:
            errors.append(f'{key}: MongoDB structure record is missing')
            continue
        status = record.get('status')
        counts['record_' + str(status)] += 1
        if key in overlong_eligible and status != 'completed':
            errors.append(f'{key}: overlong reference remains eligible without a completed structure')
        expected = known_structures.get(key) if known_structures is not None else None
        if key.startswith('circRNA:'):
            if (status != 'not_applicable' or record.get('structure_reason') != CIRCRNA_REASON
                    or str(record.get('rna_type', '')).casefold() != 'circrna'
                    or record.get('sequence_sha256') != key.removeprefix('circRNA:')):
                errors.append(f'{key}: circular RNA modeling status is inconsistent')
        elif key.startswith('site-lncRNA:'):
            if (status != 'not_applicable' or record.get('structure_reason') != SITE_LNCRNA_REASON
                    or str(record.get('rna_type', '')).casefold() != 'lncrna'
                    or record.get('sequence_sha256') != key.removeprefix('site-lncRNA:')):
                errors.append(f'{key}: site-level lncRNA modeling status is inconsistent')
        elif status == 'completed':
            if record.get('method') not in {'curated_structure', 'r2dt_template', 'rnafold_mfe'} or not record.get('source'):
                errors.append(f'{key}: completed structure lacks source or method')
                continue
            if record['source'] == 'Rfam' and key in (ambiguous_rfam or ()):
                errors.append(f'{key}: ambiguous Rfam seed structure was used')
                continue
            if expected and record['method'] != 'curated_structure':
                errors.append(f'{key}: exact known structure was bypassed')
                continue
            if expected and expected[1] == 'RNAcentral' and record['source'] != 'RNAcentral':
                errors.append(f'{key}: RNAcentral exact structure was bypassed')
                continue
            if (expected and record['source'] == expected[1]
                    and record.get('source_accession') != expected[2]):
                errors.append(f'{key}: exact structure accession differs from current source')
                continue
            if (record['method'] == 'rnafold_mfe'
                    and (not record.get('fallback_reason')
                         or record.get('r2dt_screen_version') != R2DT_MATCH_VERSION)):
                errors.append(f'{key}: RNAfold fallback lacks current R2DT screening provenance')
                continue
            folder = runtime / 'structures/preset' / key
            if not (folder / 'structure.json').is_file() or not (folder / 'layout.json').is_file():
                errors.append(f'{key}: completed structure artifact is missing')
            elif deep:
                try:
                    sequence = json.loads((folder / 'layout.json').read_text(encoding='utf-8'))['sequence']
                    artifact = read_structure(folder, sequence, require_r2dt_screen=True)
                    if not artifact or artifact['sequence_sha256'] != key:
                        errors.append(f'{key}: structure artifact failed sequence or layout validation')
                    elif (artifact['method'], artifact['source']) != (record['method'], record['source']):
                        errors.append(f'{key}: MongoDB provenance differs from artifact')
                    elif (artifact.get('template'), artifact.get('source_accession')) != (
                            record.get('template'), record.get('source_accession')):
                        errors.append(f'{key}: MongoDB template or accession differs from artifact')
                    elif artifact.get('template_pairing_verified') and (
                            record.get('template_pairing_verified') is not True
                            or record.get('layout_source') != artifact.get('layout_source')):
                        errors.append(f'{key}: R2DT pairing or layout provenance differs from artifact')
                    elif (expected and record['source'] == expected[1]
                          and (artifact['dot_bracket'], artifact.get('source_accession'))
                          != (expected[0], expected[2])):
                        errors.append(f'{key}: exact structure pairing differs from current source')
                except (OSError, ValueError, KeyError, TypeError) as error:
                    errors.append(f'{key}: structure artifact could not be read: {error}')
        elif status == 'failed':
            if expected:
                errors.append(f'{key}: exact known structure was bypassed by {status} status')
            elif not (record.get('error') or record.get('structure_reason')):
                errors.append(f'{key}: modeling failure reason is missing')
            else:
                errors.append(f'{key}: eligible RNA has an unresolved modeling failure: '
                              f'{record.get("error") or record.get("structure_reason")}')
        elif status == 'unavailable':
            if expected:
                errors.append(f'{key}: exact known structure was bypassed by {status} status')
            elif not (record.get('error') or record.get('structure_reason')):
                errors.append(f'{key}: modeling failure reason is missing')
            elif key in unavailable_index_reasons:
                if (record.get('structure_reason') != unavailable_index_reasons[key]
                        or record.get('sequence_sha256') != key):
                    errors.append(f'{key}: unavailable reason or sequence hash differs from index')
            elif key in fold_length_eligible:
                reason = ('RNAfold could not model this reference sequence: RNAfold prediction '
                          f'is limited to {MAX_RNAFOLD_LENGTH:,} nt per RNA')
                if (record.get('method') != 'rnafold_mfe'
                        or record.get('source') != 'ViennaRNA'
                        or record.get('sequence_sha256') != key
                        or record.get('sequence_length') != fold_length_eligible[key]
                        or record.get('error') != reason
                        or record.get('structure_reason') != reason
                        or record.get('fallback_reason') != 'No valid R2DT template model matched this sequence'
                        or record.get('r2dt_screen_version') != R2DT_MATCH_VERSION):
                    errors.append(f'{key}: RNAfold length limit lacks matching source and R2DT provenance')
            else:
                errors.append(f'{key}: eligible RNA is unavailable without a supported reason')
        else:
            errors.append(f'{key}: unexpected MongoDB status {status!r}')
    expected = expected_count(species, route, source)
    if counts['rows'] != expected:
        errors.append(f'index has {counts["rows"]} rows; reference has {expected}')
    return {'rows': counts['rows'], 'expected_rows': expected, 'unique_records': len(keys),
            'statuses': dict(counts), 'error_count': errors.total, 'errors': list(errors)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime', type=Path, default=Path(__file__).resolve().parents[1] / 'runtime')
    parser.add_argument('--deep', action='store_true', help='Revalidate every dot-bracket and JSON layout')
    parser.add_argument('--existing-tsv', type=Path,
                        help='Same validated RNAcentral/Rfam structure TSV used for reference build')
    parser.add_argument('--verify-reference-sequences', action='store_true',
                        help='Re-extract every reference RNA and compare IDs, intervals and sequence hashes')
    parser.add_argument('--index', help='Audit one complete index by filename; default audits all indexes')
    args = parser.parse_args()
    available = {f'{species}-{route}-{source}.tsv'
                 for species in ASSEMBLIES for route in ('rna', 'site')
                 for source in (('catalog', 'archive') if (species, route) in
                                {('human', 'site'), ('mouse', 'rna')} else ('catalog',))}
    if args.index is not None and args.index not in available:
        parser.error(f'Unknown reference index: {args.index}')
    store = JobStore(os.environ.get('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                     os.environ.get('GLYCO_MONGO_DB', 'glycorna_webserver'))
    store.ping()
    rfam_known, ambiguous_rfam = rfam_seed_catalog()
    known_structures = merge_exact_structures(rfam_known, ambiguous_rfam,
                                              existing_structures(args.existing_tsv))
    incomplete = 0
    for species in ASSEMBLIES:
        for route in ('rna', 'site'):
            sources = ('catalog', 'archive') if (species, route) in {('human', 'site'), ('mouse', 'rna')} else ('catalog',)
            for source in sources:
                name = f'{species}-{route}-{source}.tsv'
                if args.index is not None and name != args.index:
                    continue
                path = args.runtime / 'structures/index' / name
                if not path.is_file():
                    print(json.dumps({'index': name, 'status': 'missing'}, sort_keys=True), flush=True)
                    incomplete += 1
                    continue
                result = inspect_index(path, species, route, source, args.runtime,
                                       store.structures, args.deep,
                                       verify_references=args.verify_reference_sequences,
                                       known_structures=known_structures,
                                       ambiguous_rfam=ambiguous_rfam)
                print(json.dumps({'index': name, **result}, sort_keys=True), flush=True)
                incomplete += bool(result.get('error') or result.get('error_count'))
    return 1 if incomplete else 0


if __name__ == '__main__':
    raise SystemExit(main())
