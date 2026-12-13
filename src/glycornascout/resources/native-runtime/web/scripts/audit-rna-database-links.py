#!/usr/bin/env python3
# Purpose: Audit RNA link routing across every reference in the selected registry
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
"""Scan complete reference annotations, independent of demo candidates or reads."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.database_links import mirbase_records, resolve_links


def records(path, role):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as stream:
        if role == 'gtf':
            for line in stream:
                fields = line.rstrip('\n').split('\t')
                if len(fields) == 9 and fields[2] == 'gene':
                    attrs = dict(re.findall(r'(\w+) "([^"]*)"', fields[8]))
                    yield attrs['gene_id'], attrs.get('gene_name', ''), attrs
        else:
            reader = csv.DictReader(stream, delimiter=',' if str(path).endswith('.csv') else '\t')
            for row in reader:
                identity = next((row.get(k) for k in ('primary_rna_id', 'transcript_id',
                    'canonical_reference_id', 'reference_id', 'canonical_id') if row.get(k)), None)
                if identity is None:
                    raise ValueError('Reference table lacks a public identity column: ' + str(path))
                name = next((row.get(k) for k in ('canonical_rna_name', 'rna_name',
                    'gene_name', 'display_name', 'RNAname') if row.get(k)), '')
                yield identity, name, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--startup-selection', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    selection = json.loads(args.startup_selection.read_text())
    registry = json.loads((Path(selection['registry_directory']) / 'registry.json').read_text())
    root = Path(selection['unified_root'])
    csv.field_size_limit(64 * 1024 * 1024)
    primary = {'cell21': 'reference_catalog', 'cell24': 'ncrna_metadata',
               'surface': 'gtf', 'merr': 'gtf', 'ont': 'tx2gene',
               'amour': 'rna_coordinates', 'scoops': 'rna_coordinates', 'rpal': 'rna_metadata',
               'ev': 'feature_map', 'vegf': 'transcripts_metadata',
               'spcgrna': 'blast_metadata', 'tnorna': 'blast_metadata'}
    lookup = mirbase_records()
    assert lookup, 'Build the checksummed miRBase link dictionary first'
    cache = {}
    profiles = []
    for workflow in registry['workflows']:
        pid = workflow['pipeline_id']
        for species, reference in workflow['references'].items():
            files = {f['role']: f for f in reference['files']}
            role = primary[pid]
            source = root / reference['source_bundle'] / 'reference' / files[role]['path']
            key = (files[role]['sha256'], role, species)
            if key not in cache:
                counts, providers, unresolved = Counter(), Counter(), []
                seen = set()
                entries = records(source, role)
                if pid in {'spcgrna', 'tnorna'}:
                    from itertools import chain
                    mature = root / reference['source_bundle'] / 'reference' / files['mature']['path']
                    def mature_records():
                        with mature.open() as stream:
                            for line in stream:
                                if line.startswith('>'):
                                    parts = line[1:].split()
                                    row = dict(reference_id=parts[0], accession=parts[1] if len(parts)>1 else '')
                                    yield parts[0], parts[0], row
                    entries = chain(entries, mature_records())
                for ident, name, row in entries:
                    if ident in seen:
                        continue
                    seen.add(ident)
                    result = resolve_links(dict(rna_id=ident, rna_name=name), species, [row], lookup)
                    counts['records'] += 1
                    for field, link in [('id', result['rna_ids'][0]), ('name', result['rna_name'])]:
                        state = 'linked' if link['url'] else 'unresolved'
                        counts[field + '_' + state] += 1
                        if link['url']:
                            providers[link['database']] += 1
                    if result['rna_ids'][0]['url'] is None and len(unresolved) < 8:
                        unresolved.append(dict(id=ident, name=name))
                cache[key] = dict(counts=dict(counts), providers=dict(providers), unresolved_examples=unresolved)
            profiles.append(dict(pipeline_id=pid, species=species, source=str(source),
                                 source_sha256=files[role]['sha256'], **cache[key]))
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(dict(scope='complete_selected_reference_annotations',
                profiles=profiles, profile_count=len(profiles)), indent=2) + '\n')
            print(pid, species, cache[key]['counts'], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(dict(scope='complete_selected_reference_annotations',
        profiles=profiles, profile_count=len(profiles)), indent=2) + '\n')
    assert len(profiles) == 84, 'Expected all twelve workflows and seven species'


if __name__ == '__main__':
    main()
