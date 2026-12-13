#!/usr/bin/env python3
# Purpose: Build a sequence-verified miRBase accession dictionary for display links
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
"""Read frozen miRBase sources; keep generated identifier metadata outside Git."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirbase-directory', type=Path, required=True)
    parser.add_argument('--release', required=True)
    parser.add_argument('--project', type=Path, default=Path(__file__).resolve().parents[3])
    args = parser.parse_args()
    records, inputs = {}, {}
    for role in ('mature', 'hairpin'):
        path = args.mirbase_directory / (role + '.fa')
        inputs[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        name = accession = None
        sequence = []
        def save():
            if name and name.split('-')[0] in {'hsa', 'mmu', 'rno', 'dre', 'dme', 'ath'}:
                digest = hashlib.sha256(''.join(sequence).upper().replace('U', 'T').encode()).hexdigest()
                records.setdefault(name, []).append(dict(accession=accession, role=role, sequence_sha256=digest))
        with path.open() as stream:
            for line in stream:
                if line.startswith('>'):
                    save()
                    name, accession = line[1:].split()[:2]
                    sequence = []
                else:
                    sequence.append(line.strip())
            save()
    artifact = Path('resource/rna-database-links') / ('mirbase-' + args.release + '.json')
    output = args.project / artifact
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(dict(release=args.release, records=records), sort_keys=True, separators=(',', ':')) + '\n')
    manifest = dict(schema_version=1, provider='miRBase', release=args.release,
                    artifact=str(artifact), sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                    names=len(records), records=sum(map(len, records.values())), source_sha256=inputs,
                    source_urls=['https://www.mirbase.org/download/mature.fa',
                                 'https://www.mirbase.org/download/hairpin.fa'])
    (args.project / 'main/webserver/workflow/rna-database-links.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({key: manifest[key] for key in ('release', 'names', 'records', 'artifact')}))


if __name__ == '__main__':
    main()
