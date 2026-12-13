#!/usr/bin/env python3
# Purpose: Validate distributed concise examples without running FASTQ analysis
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-27
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import tempfile
import traceback

SERVER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SERVER))
from glycoserver import create_app
from glycoserver.compact_references import export, expand, read_rows, sha, PIDS
from glycoserver.reference_downloads import resolve_native
from glycoserver.reference_integrity import _mapping, fasta_index


def fingerprint(row):
    return json.dumps(row, sort_keys=True, ensure_ascii=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    parser.add_argument('--species', default='example')
    parser.add_argument('--versions', nargs='+', default=['unified', 'paper'])
    parser.add_argument('--pipelines', nargs='+', choices=sorted(PIDS), default=sorted(PIDS))
    args = parser.parse_args()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    results = []
    with create_app().app_context():
        for version in args.versions:
            for pid in args.pipelines:
                species = args.species
                if species == 'example':
                    if version == 'unified':
                        from glycoserver.reference_downloads import selected_entry
                        species = selected_entry().entry(pid)['example']['species']
                    else:
                        from glycoserver import literature
                        species = literature.template(pid, include_downloads=False)['species']
                receipt = dict(version=version, pipeline_id=pid, species=species)
                try:
                    _, manifest, files, _ = resolve_native(version, pid, species)
                    sources = {r['role']: path for r, path in files}
                    with tempfile.TemporaryDirectory(prefix='concise-example-audit-') as folder:
                        root = Path(folder)
                        public, paths = export(manifest, sources, SERVER/'runtime/concise-references', include_optional=True)
                        if public['contract_version'] == 4:
                            native, expanded = expand(public, paths, root/'expanded')
                        else:
                            native, expanded = public, paths
                        assert set(expanded) == set(sources), (set(expanded), set(sources))
                        tables = []
                        for row, original in files:
                            role = row['role']
                            if row['format'] not in {'TSV', 'CSV', 'BED'}:
                                if original != expanded[role]:
                                    assert fasta_index(original) == fasta_index(expanded[role]) if row['format'] == 'FASTA' else sha(original) == sha(expanded[role]), role
                                continue
                            if row['format'] == 'BED':
                                assert sha(original) == sha(expanded[role]), role
                            elif role in {'tx2gene', 'tx2type'} and pid in {'amour', 'scoops'}:
                                assert _mapping(original) == _mapping(expanded[role]), role
                            else:
                                before, after = read_rows(original), read_rows(expanded[role])
                                fields = list(before[0]) if before else []
                                # Occurrence counts can be regenerated from the
                                # exact geometry; source-only catalogs retain aliases.
                                a = Counter(fingerprint({k: str(r.get(k, '')) for k in fields}) for r in before)
                                b = Counter(fingerprint({k: str(r.get(k, '')) for k in fields}) for r in after)
                                assert a == b, (role, len(before), len(after), list((a-b).elements())[:1], list((b-a).elements())[:1])
                                tables.append(dict(role=role, records=len(before), native_columns=len(fields),
                                    public_columns=len(next((r.get('columns', []) for r in public['files'] if r['role'] == role), []))))
                        receipt.update(status='passed', native_files=len(files),
                            public_required_files=sum(r.get('required', True) for r in public['files']), tables=tables)
                except Exception as error:
                    receipt.update(status='failed', error=str(error))
                    traceback.print_exc()
                results.append(receipt)
                output.write_text(json.dumps(dict(scope='internal_lossless_source_conversion_no_fastq_no_index_build',
                    results=results), ensure_ascii=False, indent=2)+'\n')
                print(version, pid, receipt['status'], receipt.get('error', ''), flush=True)
    return int(any(r['status'] != 'passed' for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
