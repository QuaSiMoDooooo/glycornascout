"""Validate nucleotide FASTA and run bounded BLAST+ subject searches."""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess

BLAST_TASKS = ('blastn-short', 'blastn')
MAX_BODY = 3 * 1024 * 1024
LIMITS = {'query': (1, 20000, 20000), 'target': (100, 100000, 2000000)}
FIELDS = 'qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq nident gaps'.split()


def save_json(path: Path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False), encoding='utf-8')
    temporary.replace(path)


def parse_fasta(text, role):
    if not isinstance(text, str) or not text.strip():
        raise ValueError(f'Enter the {role} sequence in FASTA format.')
    maximum, per_sequence, total_limit = LIMITS[role]
    records = []
    ids = set()
    for line_number, raw in enumerate(text.lstrip('\ufeff').splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith('>'):
            header = line[1:].strip()
            if not header or len(header) > 300 or any(ord(c) < 32 for c in header):
                raise ValueError(f'{role.capitalize()} FASTA line {line_number}: provide a header of 1–300 characters.')
            ident = header.split()[0]
            if ident in ids:
                raise ValueError(f'{role.capitalize()} FASTA contains a duplicate ID: {ident}.')
            ids.add(ident)
            records.append(dict(id=ident, description=header, sequence=''))
            if len(records) > maximum:
                raise ValueError(f'{role.capitalize()} FASTA accepts at most {maximum} sequence(s).')
        else:
            if not records:
                raise ValueError(f'{role.capitalize()} FASTA must begin with a >header line.')
            seq = re.sub(r'\s', '', line).upper()
            if not re.fullmatch('[ACGTURYSWKMBDHVN]+', seq):
                raise ValueError(f'{role.capitalize()} FASTA line {line_number}: use nucleotide IUPAC letters A/C/G/T/U/R/Y/S/W/K/M/B/D/H/V/N.')
            records[-1]['sequence'] += seq.replace('U', 'T')
            if len(records[-1]['sequence']) > per_sequence:
                raise ValueError(f'{role.capitalize()} sequences must not exceed {per_sequence:,} nt each.')
    if not records or any(len(row['sequence']) < 7 for row in records):
        raise ValueError(f'Each {role} FASTA record must contain at least 7 nt.')
    if sum(len(row['sequence']) for row in records) > total_limit:
        raise ValueError(f'{role.capitalize()} FASTA must not exceed {total_limit:,} nt in total.')
    return records


def validate_request(value):
    if not isinstance(value, dict):
        raise ValueError('Submit query and target FASTA text.')
    query = parse_fasta(value.get('query'), 'query')
    targets = parse_fasta(value.get('target'), 'target')
    task = value.get('task', 'blastn-short')
    if task not in BLAST_TASKS:
        raise ValueError('Select Short sequences or Standard nucleotide search.')
    try:
        evalue = float(value.get('evalue', 10))
    except (TypeError, ValueError):
        raise ValueError('E-value must be between 1e-20 and 100.') from None
    if not 1e-20 <= evalue <= 100:
        raise ValueError('E-value must be between 1e-20 and 100.')
    return query, targets, dict(task=task, evalue=evalue)


def run_analysis(directory, binary):
    directory = Path(directory)
    payload = json.loads((directory / 'request.json').read_text())
    queries, targets, settings = validate_request(payload)
    # Internal stable IDs prevent BLAST header interpretation from altering user IDs.
    for filename, records, prefix in [('query.fasta', queries, 'q'), ('target.fasta', targets, 't')]:
        (directory / filename).write_text(''.join(f'>{prefix}{i}\n{r["sequence"]}\n' for i, r in enumerate(records)))
    command = [str(binary), '-query', 'query.fasta', '-subject', 'target.fasta',
               '-task', settings['task'], '-evalue', str(settings['evalue']), '-strand', 'both',
               '-dust', 'no', '-soft_masking', 'false', '-max_target_seqs', '100', '-max_hsps', '10',
               '-outfmt', '6 ' + ' '.join(FIELDS), '-out', 'alignments.raw.tsv']
    version = subprocess.run([str(binary), '-version'], capture_output=True, text=True, timeout=120, check=True).stdout.splitlines()[0]
    with (directory / 'blast.log').open('w') as log:
        subprocess.run(command, cwd=directory, stdout=log, stderr=log, check=True, timeout=120)
    path = directory / 'alignments.raw.tsv'
    if path.stat().st_size > 25 * 1024 * 1024:
        raise ValueError('The alignment output exceeded 25 MiB. Use a shorter query or fewer targets.')
    hsps = []
    with path.open() as handle:
        for index, values in enumerate(csv.reader(handle, delimiter='\t')):
            row = dict(zip(FIELDS, values))
            q = queries[int(row['qseqid'][1:])]; t = targets[int(row['sseqid'][1:])]
            hsp = {k: int(row[k]) for k in ['length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'qlen', 'slen', 'nident', 'gaps']}
            hsp.update(id=f'hsp-{index+1}', query_id=q['id'], target_id=t['id'],
                       target_index=int(row['sseqid'][1:]), identity=float(row['pident']),
                       evalue=float(row['evalue']), bitscore=float(row['bitscore']),
                       qseq=row['qseq'], sseq=row['sseq'], strand='+' if hsp['sstart'] <= hsp['send'] else '-',
                       query_coverage=100 * (abs(hsp['qend'] - hsp['qstart']) + 1) / hsp['qlen'])
            hsps.append(hsp)
    hsps.sort(key=lambda h: (-h['bitscore'], h['evalue'], h['target_index'], h['qstart']))
    result = dict(schema_version=1, tool=version, settings={**settings, 'strand':'both', 'dust':False, 'max_hsps_per_target':10},
                  query=queries[0], targets=targets, hsps=hsps,
                  summary=dict(targets=len(targets), matched_targets=len({h['target_index'] for h in hsps}),
                               hsps=len(hsps), best_identity=hsps[0]['identity'] if hsps else None),
                  coordinate_system='1-based inclusive', completed_at=datetime.now(timezone.utc).isoformat())
    save_json(directory / 'result.json', result)
    with (directory / 'hits.tsv').open('w') as handle:
        columns=['query_id','target_id','identity','length','mismatch','gaps','qstart','qend','sstart','send','strand','evalue','bitscore','query_coverage','qseq','sseq']
        writer=csv.DictWriter(handle, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader(); writer.writerows(hsps)
    save_json(directory / 'provenance.json', dict(tool=version, command=command,
              input_sha256={name:hashlib.sha256(payload[name].encode()).hexdigest() for name in ['query','target']}))
    return result
