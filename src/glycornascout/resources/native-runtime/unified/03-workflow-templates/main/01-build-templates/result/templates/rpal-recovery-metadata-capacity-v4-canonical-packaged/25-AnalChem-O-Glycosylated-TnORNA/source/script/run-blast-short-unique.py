#!/usr/bin/env python3
# Purpose: Run blastn-short and assign one best reference to each collapsed read
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import argparse
import concurrent.futures
import csv
import datetime
import gzip
import json
import logging
import math
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
FIELDS = '10 qseqid sseqid pident length qcovs qcovhsp qcovus mismatch gapopen qstart qend sstart send evalue bitscore'


def load_metadata(path):
    with path.open() as handle:
        return {row['subject_id']: row for row in csv.DictReader(handle, delimiter='\t')}


def run_query(query, output, weights, metadata, max_target_seqs, database):
    command = ['blastn', '-task', 'blastn-short', '-query', str(query),
               '-db', str(database), '-outfmt', FIELDS, '-evalue', '0.01',
               '-max_target_seqs', str(max_target_seqs), '-max_hsps', '1', '-num_threads', '4']
    started = datetime.datetime.now(datetime.timezone.utc).isoformat()
    diagnostics = {
        'query_records': 0, 'queries_with_hits': 0, 'assigned_queries': 0,
        'subject_hsps': 0, 'subject_candidates': 0, 'tied_best_queries': 0,
        'assigned_reads': 0, 'unassigned_reads': 0,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w') as out, query.with_suffix('.short-unique.stderr.log').open('w') as err:
        out.write('query_id\tcount\tsubject_id\tcanonical_id\trna_class\tpident\tqcovs\tqcovhsp\tbitscore\n')
        proc = subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=err, text=True)
        current = None
        candidates = {}

        def commit():
            if current is None:
                return
            diagnostics['query_records'] += 1
            count = weights[current]
            if not candidates:
                diagnostics['unassigned_reads'] += count
                return
            diagnostics['queries_with_hits'] += 1
            diagnostics['subject_candidates'] += len(candidates)
            ranked = sorted(candidates.items(), key=lambda item: (-item[1][0], -item[1][1],
                                                                   -item[1][2], -item[1][3], item[0]))
            best_subject, best = ranked[0]
            tied = [item for item in ranked if item[1][:4] == best[:4]]
            if len(tied) > 1:
                diagnostics['tied_best_queries'] += 1
            item = metadata[best_subject]
            out.write(f'{current}\t{count}\t{best_subject}\t{item["canonical_id"]}\t{item["rna_class"]}\t'
                      f'{best[0]:.6f}\t{best[1]:.0f}\t{best[2]:.0f}\t{best[3]:.6g}\n')
            diagnostics['assigned_queries'] += 1
            diagnostics['assigned_reads'] += count

        for line in proc.stdout:
            row = next(csv.reader([line]))
            if len(row) != 15:
                raise ValueError(f'Unexpected BLAST schema in {query}: {row}')
            query_id, subject_id = row[0], row[1]
            if query_id != current:
                commit()
                current = query_id
                candidates = {}
            if subject_id not in metadata:
                raise KeyError(f'Unknown BLAST subject {subject_id}')
            candidate = (float(row[2]), float(row[4]), float(row[5]), float(row[14]))
            previous = candidates.get(subject_id)
            if previous is None or candidate[:4] > previous[:4]:
                candidates[subject_id] = candidate
            diagnostics['subject_hsps'] += 1
        try:
            status = proc.wait(timeout=60)
        except subprocess.TimeoutExpired:
            # BLAST 2.17 can leave the parent waiting after all stdout has been
            # consumed for highly repetitive short-query chunks. The assignment
            # stream is complete at this point; terminate only the exhausted
            # BLAST process and retain an explicit diagnostic marker.
            proc.kill()
            status = proc.wait()
            diagnostics['terminated_after_stdout'] = True
        if status and not diagnostics.get('terminated_after_stdout'):
            raise RuntimeError(f'BLAST failed ({status}): {query}')
        commit()
    diagnostics.update(command=command, started_utc=started,
                       finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                       returncode=status, max_target_seqs=max_target_seqs)
    return diagnostics


def make_chunks(prefix, directory, chunk_size):
    manifest = directory / 'chunks.json'
    if manifest.exists():
        return [directory / name for name in json.loads(manifest.read_text())]
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    out = None
    try:
        with (ROOT / (prefix + '.fa')).open() as handle:
            for i, header in enumerate(handle):
                sequence = handle.readline()
                if not header.startswith('>') or not sequence:
                    raise ValueError(f'Unexpected collapsed FASTA: {prefix}')
                if i % chunk_size == 0:
                    if out:
                        out.close()
                    path = directory / f'chunk-{i // chunk_size:04d}.fa'
                    paths.append(path)
                    out = path.open('w')
                out.write(header + sequence)
    finally:
        if out:
            out.close()
    manifest.write_text(json.dumps([path.name for path in paths]) + '\n')
    return paths


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--prefix', action='append', required=True,
                        help='collapsed FASTA prefix, e.g. data/SRR30750800.adapter')
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--chunk-size', type=int, default=50000)
    parser.add_argument('--max-target-seqs', type=int, default=1000)
    parser.add_argument('--db', default='reference/ncrna',
                        help='BLAST nucleotide database basename')
    parser.add_argument('--metadata', default='reference/ncrna-metadata.tsv',
                        help='tab-separated metadata matching the BLAST database')
    parser.add_argument('--output-root', default='data/blast-short-unique',
                        help='directory for chunked queries and assignments')
    args = parser.parse_args()
    if args.max_target_seqs < 1:
        parser.error('--max-target-seqs must be positive')
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    database = Path(args.db)
    if not database.is_absolute():
        database = ROOT / database
    # BLAST 2.17 parses spaces in absolute database paths as separators; use a
    # path relative to the task directory whenever the database is local.
    try:
        database = database.relative_to(ROOT)
    except ValueError:
        pass
    metadata_path = Path(args.metadata)
    if not metadata_path.is_absolute():
        metadata_path = ROOT / metadata_path
    output_root = Path(args.output_root)
    if not output_root.is_absolute():
        output_root = ROOT / output_root
    if not metadata_path.exists():
        parser.error(f'metadata does not exist: {metadata_path}')
    metadata = load_metadata(metadata_path)
    jobs = []
    for prefix in args.prefix:
        name = Path(prefix).name
        directory = output_root / name
        weights = {}
        with (ROOT / (prefix + '.weights.tsv')).open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                weights[row['query_id']] = int(row['count'])
        for query in make_chunks(prefix, directory, args.chunk_size):
            assignment = query.with_suffix('.assignment.tsv')
            done = query.with_suffix('.done.json')
            if not done.exists() or not assignment.exists():
                jobs.append((query, assignment, weights, metadata, args.max_target_seqs, database))
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_query, *job): job[0] for job in jobs}
        for future in concurrent.futures.as_completed(futures):
            query = futures[future]
            diagnostics = future.result()
            query.with_suffix('.done.json').write_text(json.dumps(diagnostics, indent=2) + '\n')
            logging.info('Completed %s: assigned %d reads', query.name, diagnostics['assigned_reads'])


if __name__ == '__main__':
    main()
