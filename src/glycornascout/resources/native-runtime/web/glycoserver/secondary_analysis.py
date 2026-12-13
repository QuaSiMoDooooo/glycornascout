"""Validate RNA inputs, predict folds, align forests and measure structural distances."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import resource
import subprocess
import sys

from .structures import _atomic_json as save_json
from .structures import base_pairs, predict_rnafold_isolated, validate_structure

MAX_BODY = 64 * 1024
MAX_LENGTH = 500
DISTANCES = {
    'f': ('Full tree edit distance', 'Expanded nucleotide and base-pair tree'),
    'h': ('HIT tree edit distance', 'Homeomorphically irreducible tree'),
    'c': ('Coarse tree edit distance', 'Coarse-grained Shapiro tree'),
    'w': ('Weighted coarse tree distance', 'Weighted coarse-grained Shapiro tree'),
    'F': ('Full string edit distance', 'String encoding of the full tree'),
    'H': ('HIT string edit distance', 'String encoding of the HIT tree'),
    'C': ('Coarse string edit distance', 'String encoding of the coarse tree'),
    'W': ('Weighted coarse string distance', 'String encoding of the weighted coarse tree'),
}


def parse_fasta(text, role):
    if not isinstance(text, str) or not text.strip():
        raise ValueError(f'Enter one {role} sequence in FASTA format.')
    rows = [line.strip() for line in text.lstrip('\ufeff').splitlines() if line.strip()]
    if not rows[0].startswith('>') or sum(row.startswith('>') for row in rows) != 1:
        raise ValueError(f'{role.capitalize()} FASTA must contain exactly one >header and sequence.')
    header = rows[0][1:].strip()
    if not header or len(header) > 300 or any(ord(c) < 32 for c in header):
        raise ValueError(f'{role.capitalize()} FASTA needs a header of 1–300 characters.')
    sequence = re.sub(r'\s', '', ''.join(rows[1:])).upper().replace('T', 'U')
    if not re.fullmatch('[ACGUN]+', sequence):
        raise ValueError(f'{role.capitalize()} sequence accepts A, C, G, U, T and N; remove gaps and other symbols.')
    if not 7 <= len(sequence) <= MAX_LENGTH:
        raise ValueError(f'{role.capitalize()} sequence must contain 7–{MAX_LENGTH} nt.')
    return dict(id=header.split()[0], description=header, sequence=sequence)


def validate_request(value):
    if not isinstance(value, dict):
        raise ValueError('Submit query and target FASTA text.')
    return parse_fasta(value.get('query'), 'query'), parse_fasta(value.get('target'), 'target')


def checked_structure(sequence, dot):
    if not isinstance(dot, str) or not re.fullmatch(r'[.()]+', dot):
        raise ValueError('RNAforester requires a nested structure in dot-parenthesis notation.')
    validate_structure(sequence, dot)


def _bounded():
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (90, 90))


def run_command(command, text, directory, name, commands):
    commands.append(command)
    try:
        result = subprocess.run(command, input=text, text=True, capture_output=True,
                                cwd=directory, timeout=120, preexec_fn=_bounded)
    except subprocess.TimeoutExpired as error:
        raise ValueError('Structure comparison exceeded 120 seconds. Try shorter sequences.') from error
    (directory / f'{name}.stdout.txt').write_text(result.stdout)
    (directory / f'{name}.stderr.txt').write_text(result.stderr)
    if result.returncode:
        raise ValueError(f'{Path(command[0]).name} could not complete this comparison. Try shorter sequences.')
    return re.sub(r'\x1b\[[0-9;]*m', '', result.stdout)


def parse_forester(text, query, target, qdot, tdot):
    score = re.search(r'global optimal score:\s*(-?[\d.]+)', text)
    pattern = r'(?:^|\n)query\s*\n([acgunACGUN-]+)\s*\n([.()\-]+)\s*\ntarget\s*\n([acgunACGUN-]+)\s*\n([.()\-]+)'
    match = re.search(pattern, text)
    if not score or not match:
        raise ValueError('RNAforester did not return a complete global alignment.')
    qa, qs, ta, ts = match.groups()
    qa, ta = qa.upper(), ta.upper()
    if (len({len(qa), len(qs), len(ta), len(ts)}) != 1 or
            qa.replace('-', '') != query or ta.replace('-', '') != target or
            qs.replace('-', '') != qdot or ts.replace('-', '') != tdot or
            any((a == '-') != (b == '-') for a, b in zip(qa, qs)) or
            any((a == '-') != (b == '-') for a, b in zip(ta, ts))):
        raise ValueError('RNAforester alignment does not preserve the input sequences and structures.')
    columns, qpos, tpos = [], 0, 0
    for index, (a, b, c, d) in enumerate(zip(qa, ta, qs, ts), 1):
        qpos += a != '-'
        tpos += b != '-'
        columns.append(dict(column=index, query_position=qpos if a != '-' else None,
                            target_position=tpos if b != '-' else None,
                            query_base=a, target_base=b, query_structure=c, target_structure=d))
    maps = [{row[f'{role}_position']: row['column'] for row in columns if row[f'{role}_position']}
            for role in ('query', 'target')]
    pairs = [{(mapping[a + 1], mapping[b + 1]) for a, b in base_pairs(dot)}
             for mapping, dot in zip(maps, (qdot, tdot))]
    shared = pairs[0] & pairs[1]
    pair_rows = [dict(left=a, right=b, status='conserved' if (a, b) in shared else role,
                      role=role) for role, items in zip(('query', 'target'), pairs) for a, b in sorted(items)]
    paired_columns = sum(bool(row['query_position'] and row['target_position']) for row in columns)
    identities = sum(row['query_base'] == row['target_base'] and row['query_base'] != '-' for row in columns)
    return dict(score=float(score.group(1)), query_sequence=qa, target_sequence=ta,
                query_structure=qs, target_structure=ts, columns=columns, pairs=pair_rows,
                summary=dict(columns=len(columns), aligned_nucleotides=paired_columns,
                             identical_nucleotides=identities,
                             identity_percent=100 * identities / paired_columns if paired_columns else 0,
                             gap_columns=len(columns) - paired_columns, conserved_pairs=len(shared),
                             query_only_pairs=len(pairs[0] - shared), target_only_pairs=len(pairs[1] - shared)))


def run_analysis(directory, update=lambda **kwargs: None):
    directory = Path(directory)
    payload = json.loads((directory / 'request.json').read_text())
    query, target = validate_request(payload)
    records = []
    for role, record in [('query', query), ('target', target)]:
        update(stage=f'Predicting {role} secondary structure')
        (directory / f'{role}.fasta').write_text(f'>{record["description"]}\n{record["sequence"]}\n')
        if role == 'target' and (directory / 'target-source.json').is_file():
            structure = json.loads((directory / 'target-source.json').read_text())
            if structure.get('sequence') != record['sequence']:
                raise ValueError('The saved target structure does not match the target sequence.')
            origin = 'RNA detail'
        else:
            structure = predict_rnafold_isolated(record['sequence'], directory / role, timeout=120)
            origin = 'RNAfold prediction'
        checked_structure(record['sequence'], structure['dot_bracket'])
        import RNA
        energy = float(RNA.fold_compound(record['sequence']).eval_structure(structure['dot_bracket']))
        pair_count = len(base_pairs(structure['dot_bracket']))
        records.append({**record, 'structure': structure['dot_bracket'],
                        'coordinates': structure['coordinates'], 'origin': origin,
                        'method': structure['method'], 'source': structure['source'],
                        'template': structure.get('template'),
                        'energy_kcal_mol': round(energy, 2), 'mfe_kcal_mol': structure.get('mfe_kcal_mol'),
                        'pair_count': pair_count, 'paired_percent': 200 * pair_count / len(record['sequence'])})
        (directory / f'{role}.dbn').write_text(f'>{record["description"]}\n{record["sequence"]}\n{structure["dot_bracket"]}\n')
    q, t = records
    commands = []
    bindir = Path(sys.executable).parent
    text = f'>query\n{q["sequence"]}\n{q["structure"]}\n>target\n{t["sequence"]}\n{t["structure"]}\n&\n'
    (directory / 'rnaforester.input.txt').write_text(text)
    update(stage='Aligning structures with RNAforester')
    output = run_command([str(bindir / 'RNAforester'), '--fasta', '--noscale'], text,
                         directory, 'rnaforester', commands)
    alignment = parse_forester(output, q['sequence'], t['sequence'], q['structure'], t['structure'])
    update(stage='Calculating RNAdistance statistics')
    distances = run_command([str(bindir / 'RNAdistance'), '-D', 'fhcwFHCW'],
                            q['structure'] + '\n' + t['structure'] + '\n@\n', directory, 'rnadistance', commands)
    numbers = dict((code, float(number)) for code, number in re.findall(r'([fhcwFHCW]):\s*([\d.]+)', distances))
    if numbers.keys() != DISTANCES.keys():
        raise ValueError('RNAdistance did not return every requested distance statistic.')
    metrics = [dict(code=code, label=label, description=desc, value=numbers[code])
               for code, (label, desc) in DISTANCES.items()]
    # Pair distance is measured after RNAforester correspondence, so insertions
    # do not compare unrelated raw nucleotide indices.
    pair_difference = alignment['summary']['query_only_pairs'] + alignment['summary']['target_only_pairs']
    versions = {}
    for name in ('RNAfold', 'RNAforester', 'RNAdistance'):
        result = subprocess.run([str(bindir / name), '--version'], capture_output=True, text=True, timeout=10)
        versions[name] = result.stdout.splitlines()[0]
    result = dict(schema_version=1, query=q, target=t, alignment=alignment, distances=metrics,
                  pair_distance_aligned=pair_difference,
                  settings=dict(temperature_c=37, alignment='global', scoring=dict(pair_match=10,
                      pair_indel=-5, base_match=1, base_mismatch=0, base_indel=-10)),
                  completed_at=datetime.now(timezone.utc).isoformat())
    save_json(directory / 'result.json', result)
    save_json(directory / 'provenance.json', dict(versions=versions, commands=commands,
        sha256={role: hashlib.sha256(record['sequence'].encode()).hexdigest()
                for role, record in zip(('query', 'target'), records)},
        target_source=payload.get('target_source'), settings=result['settings']))
    (directory / 'alignment.fasta').write_text(f'>query\n{alignment["query_sequence"]}\n{alignment["query_structure"]}\n>target\n{alignment["target_sequence"]}\n{alignment["target_structure"]}\n')
    (directory / 'distances.tsv').write_text('metric\tvalue\n' + ''.join(f'{row["label"]}\t{row["value"]}\n' for row in metrics) + f'Aligned pair symmetric difference\t{pair_difference}\n')
    return result
