#!/usr/bin/env python3
# Purpose: Run GEO BLASTN parameters on abundance-collapsed full-library queries
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import argparse
import concurrent.futures
import datetime
import gzip
import json
import logging
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
FIELDS = '10 qseqid sseqid pident length qcovs qcovhsp qcovus mismatch gapopen qstart qend sstart send evalue bitscore'


def execute(query):
    output = query.with_suffix('.csv.gz')
    done = query.with_suffix('.done.json')
    if done.exists() and output.exists():
        return
    # BLAST interprets spaces in -db as separators even within a single argv item.
    cmd = ['blastn', '-query', str(query), '-db', 'reference/ncrna',
           '-outfmt', FIELDS, '-evalue', '0.01', '-num_threads', '4']
    start = datetime.datetime.now(datetime.timezone.utc).isoformat()
    with query.with_suffix('.stderr.log').open('w') as err, gzip.open(output, 'wb', compresslevel=3) as out:
        proc = subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=err)
        with proc.stdout:
            shutil.copyfileobj(proc.stdout, out)
        status = proc.wait()
    if status:
        raise RuntimeError(f'BLAST failed ({status}): {query}')
    done.write_text(json.dumps(dict(command=cmd, started_utc=start,
                                   finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                                   returncode=status), indent=2) + '\n')
    logging.info('Completed %s', query.name)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--prefix', action='append', required=True)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--chunk-size', type=int, default=50000)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    jobs = []
    for prefix in args.prefix:
        directory = ROOT / 'data/blast' / Path(prefix).name
        directory.mkdir(parents=True, exist_ok=True)
        manifest = directory / 'chunks.json'
        if manifest.exists():
            jobs.extend(directory / name for name in json.loads(manifest.read_text()))
            continue
        paths = []
        out = None
        try:
            with (ROOT / (prefix + '.fa')).open() as inp:
                for i, header in enumerate(inp):
                    sequence = inp.readline()
                    if not header.startswith('>') or not sequence:
                        raise ValueError(f'Unexpected collapsed FASTA: {prefix}')
                    if i % args.chunk_size == 0:
                        if out:
                            out.close()
                        path = directory / f'chunk-{i // args.chunk_size:04d}.fa'
                        paths.append(path)
                        out = path.open('w')
                    out.write(header + sequence)
        finally:
            if out:
                out.close()
        manifest.write_text(json.dumps([p.name for p in paths]) + '\n')
        jobs.extend(paths)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(execute, jobs):
            pass


if __name__ == '__main__':
    main()
