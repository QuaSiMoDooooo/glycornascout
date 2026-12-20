"""Prepare site windows or complete RNA records and run MEME Suite enrichment."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

from scipy.stats import fisher_exact

METHODS = ('ame', 'fimo', 'streme')
SEED = 20261120
MAX_BYTES = 20 * 1024 * 1024
MAX_SITES = 50000
MAX_RNA_RECORDS = 20000
INPUT_FILES = {
    'site': {'sequences': 'sequences.fasta', 'sites': 'sites.tsv'},
    'rna': {'positive': 'positive.fasta', 'control': 'control.fasta', 'annotations': 'annotations.tsv'},
}
RNA_ANNOTATIONS = ('rna_id', 'rna_name', 'rna_type')
PARAMETERS = dict(window_nt=51, coordinate_basis='1-based position in the supplied 5-prime to 3-prime FASTA',
                  dedup_identity=0.90, dedup_parameters='-c 0.90 -n 8 -G 1 -g 1 -d 0 -M 1024 -T 2',
                  seed=SEED, ame_method='fisher', ame_scoring='totalhits',
                  known_motif_alphabet='DNA equivalent (U to T)', known_motif_strands='both',
                  ame_position_evidence='FIMO on positive windows at hit P <= 0.0001',
                  fimo_hit_p=0.0001, fimo_enrichment_test='one-sided Fisher; motif-bearing sequences',
                  fimo_correction='Bonferroni and Benjamini-Hochberg across all tested motifs',
                  ame_significance='E-value < 0.05 (partition- and motif-adjusted)',
                  streme_alphabet='RNA', streme_minw=4, streme_maxw=12,
                  streme_significance='held-out test E-value < 0.05')


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path: Path, value) -> None:
    """Replace one state atomically; never expose a half-written response."""
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, allow_nan=False) + '\n', encoding='utf-8')
    os.replace(temporary, path)


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader((line for line in stream if line.strip() and not line.startswith('#')), delimiter='\t'))


def write_tsv(path: Path, rows: list[dict], columns: list[str] | None = None) -> None:
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns or list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def parse_fasta(text: str) -> dict[str, str]:
    records: dict[str, str] = {}
    ident = None
    pieces = []

    def finish():
        if ident is None:
            return
        sequence = ''.join(pieces).upper().replace('U', 'T')
        if not sequence or re.search('[^ACGTN]', sequence):
            raise ValueError(f'FASTA record {ident}: use A, C, G, U/T and N with a nonempty sequence.')
        records[ident] = sequence

    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            finish()
            ident = line[1:].split()[0] if line[1:].split() else ''
            if not re.fullmatch(r'[A-Za-z0-9_.:|+()=-]{1,240}', ident) or ident in records:
                raise ValueError('FASTA IDs must be unique, nonempty and contain letters, digits or ._:|+()=-.')
            pieces = []
        elif ident is None:
            raise ValueError('FASTA must start with a >sequence_id header.')
        else:
            pieces.append(line)
    finish()
    if not records:
        raise ValueError('Upload at least one FASTA record.')
    return records


def prepare_windows(fasta_text: str, sites_text: str, *, max_sites: int = MAX_SITES) -> tuple[list[dict], dict]:
    sequences = parse_fasta(fasta_text)
    reader = csv.DictReader(io.StringIO(sites_text.lstrip('\ufeff')), delimiter='\t')
    required = {'site_id', 'sequence_id', 'position', 'label'}
    if not reader.fieldnames or not required.issubset(reader.fieldnames) or len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise ValueError('Sites TSV needs unique column names including site_id, sequence_id, position and label.')
    records, seen_ids, seen_positions = [], set(), set()
    for number, row in enumerate(reader, 2):
        if None in row or any(row.get(key) is None for key in required):
            raise ValueError(f'Sites row {number}: the number of fields does not match the TSV header.')
        if len(records) >= max_sites:
            raise ValueError(f'Upload at most {max_sites:,} site rows per analysis.')
        site, sid = row.get('site_id', ''), row.get('sequence_id', '')
        label = row.get('label', '')
        if (not re.fullmatch(r'[A-Za-z0-9_.:|+()=-]{1,240}', site) or site in seen_ids):
            raise ValueError(f'Sites row {number}: site_id must be a unique identifier.')
        if sid not in sequences:
            raise ValueError(f'Sites row {number}: sequence_id {sid} was not found in FASTA.')
        if label not in {'positive', 'control'}:
            raise ValueError(f'Sites row {number}: label must be positive or control.')
        try:
            if re.fullmatch(r'[0-9]+', row.get('position') or '') is None:
                raise ValueError
            position = int(row['position'])
        except ValueError:
            raise ValueError(f'Sites row {number}: position must be a 1-based integer.') from None
        sequence = sequences[sid]
        if not 1 <= position <= len(sequence):
            raise ValueError(f'Sites row {number}: position is outside the FASTA sequence.')
        key = (sid, position)
        if key in seen_positions:
            raise ValueError(f'Sites row {number}: duplicate sequence_id/position; assign each site to one group.')
        seen_ids.add(site)
        seen_positions.add(key)
        center = position - 1
        left, right = max(0, 25 - center), max(0, center + 26 - len(sequence))
        window = 'N' * left + sequence[max(0, center - 25):center + 26] + 'N' * right
        if sum(base != 'N' for base in window) < 26:
            raise ValueError(f'Sites row {number}: a 51-nt window must contain at least 26 specified bases.')
        metadata = {key: row[key] for key in ('rna_id', 'rna_type', 'assembly', 'chrom', 'start0', 'end0', 'strand', 'source_site_id',
                    'rna_name', 'rna_start0', 'rna_end0', 'rna_position')
                    if key in row}
        # Annotation belongs to the uploaded site, independently of the motif library species.
        for start_key, end_key in (('start0', 'end0'), ('rna_start0', 'rna_end0')):
            start, end = metadata.get(start_key), metadata.get(end_key)
            if start or end:
                if not (start and end and start.isascii() and end.isascii() and start.isdecimal()
                        and end.isdecimal() and int(start) < int(end) and metadata.get('chrom')
                        and metadata.get('assembly')):
                    raise ValueError(f'Sites row {number}: {start_key}/{end_key} need an increasing '
                                     '0-based interval, chrom and assembly.')
        if metadata.get('strand') not in (None, '', '.', '+', '-'):
            raise ValueError(f'Sites row {number}: strand must be +, - or .')
        if metadata.get('rna_position') and not re.fullmatch(r'[1-9][0-9]*', metadata['rna_position']):
            raise ValueError(f'Sites row {number}: rna_position must be a 1-based integer.')
        records.append(dict(**metadata, record_id=f'{label}_{len(records):07d}', site_id=site,
                            sequence_id=sid, position=position, label=label, sequence=window,
                            left_padding=left, right_padding=right))
    counts = {label: sum(row['label'] == label for row in records) for label in ('positive', 'control')}
    if min(counts.values()) < 5:
        raise ValueError('Provide at least five positive sites and five control sites.')
    return records, dict(input_sequences=len(sequences), input_sites=len(records), **counts,
                         padded_windows=sum(bool(row['left_padding'] or row['right_padding']) for row in records),
                         ambiguous_windows=sum('N' in row['sequence'] for row in records))


def checked_mode(value: str) -> str:
    if value not in INPUT_FILES:
        raise ValueError('Select Site-level or RNA-level analysis.')
    return value


def prepare_rnas(texts: dict[str, str]) -> tuple[list[dict], dict]:
    """Group complete, oriented FASTA sequences and attach optional RNA annotations."""
    groups = {label: parse_fasta(texts[f'{label}.fasta']) for label in ('positive', 'control')}
    if sum(map(len, groups.values())) > MAX_RNA_RECORDS:
        raise ValueError(f'Upload at most {MAX_RNA_RECORDS:,} RNA records per analysis.')
    if set(groups['positive'].values()) & set(groups['control'].values()):
        raise ValueError('Assign identical RNA sequences to one group.')
    annotations = {}
    if 'annotations.tsv' in texts:
        reader = csv.DictReader(io.StringIO(texts['annotations.tsv']), delimiter='\t')
        required = {'label', 'sequence_id'}
        if (not reader.fieldnames or not required.issubset(reader.fieldnames)
                or len(set(reader.fieldnames)) != len(reader.fieldnames)
                or set(reader.fieldnames) - required - set(RNA_ANNOTATIONS)):
            raise ValueError('RNA annotations need label and sequence_id. Optional columns are rna_id, rna_name and rna_type.')
        for number, row in enumerate(reader, 2):
            label, ident = row.get('label'), row.get('sequence_id')
            if None in row or any(value is None for value in row.values()) or ident not in groups.get(label, {}):
                raise ValueError(f'RNA annotations row {number}: use a sequence ID from the matching group FASTA.')
            if (label, ident) in annotations:
                raise ValueError(f'RNA annotations row {number}: annotate each sequence once per group.')
            annotations[label, ident] = {key: row.get(key, '') for key in RNA_ANNOTATIONS}
    records = []
    summary = {}
    for label, group in groups.items():
        seen = set()
        summary[label] = len(group)
        for ident, sequence in group.items():
            if sum(base != 'N' for base in sequence) < 4:
                raise ValueError(f'{label.capitalize()} RNA {ident}: provide at least four specified bases.')
            if sequence in seen:
                continue
            seen.add(sequence)
            metadata = {**dict.fromkeys(RNA_ANNOTATIONS, ''), **annotations.get((label, ident), {})}
            metadata['rna_id'] = metadata['rna_id'] or ident
            records.append(dict(record_id=f'{label}_{len(records):07d}', sequence_id=ident,
                                label=label, sequence=sequence, **metadata))
        if len(seen) < 5:
            raise ValueError(f'Provide at least five distinct {label} RNA sequences.')
        summary[f'{label}_analyzed'] = len(seen)
    summary['input_sequences'] = sum(map(len, groups.values()))
    return records, summary


def prepare_inputs(mode: str, texts: dict[str, str], *, max_sites: int = MAX_SITES) -> tuple[list[dict], dict]:
    if mode == 'rna':
        return prepare_rnas(texts)
    return prepare_windows(texts['sequences.fasta'], texts['sites.tsv'], max_sites=max_sites)


def fasta_write(path: Path, records: list[tuple[str, str]]) -> None:
    path.write_text(''.join(f'>{ident}\n{sequence}\n' for ident, sequence in records), encoding='utf-8')


def finite(value) -> float | None:
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (ValueError, TypeError):
        return None


def bh_adjust(values: list[float]) -> list[float]:
    adjusted, running = [1.0] * len(values), 1.0
    for rank, index in reversed(list(enumerate(sorted(range(len(values)), key=values.__getitem__), 1))):
        running = min(running, values[index] * len(values) / rank)
        adjusted[index] = running
    return adjusted


def parse_ame(path: Path, motifs: dict) -> list[dict]:
    result = []
    for row in read_tsv(path):
        ident = row['motif_ID']
        result.append(dict(motif_id=ident, rbp=motifs.get(ident, {}).get('rbp', ''),
                           consensus=row['consensus'].replace('T', 'U'), p_value=finite(row['p-value']),
                           adjusted_p=finite(row['adj_p-value']), e_value=finite(row['E-value']),
                           positive_hits=int(row['TP']), control_hits=int(row['FP']),
                           positive_fraction=float(row['%TP']) / 100, control_fraction=float(row['%FP']) / 100,
                           significant=float(row['E-value']) < 0.05))
    return result


def parse_streme(path: Path, *, site_level: bool = True) -> list[dict]:
    root = ET.parse(path).getroot()
    result = []
    for motif in root.findall('./motifs/motif'):
        a = motif.attrib
        matrix = [[float(pos.get(base, pos.get('T', '0') if base == 'U' else '0')) for base in 'ACGU']
                  for pos in motif.findall('pos')]
        e_value = finite(a.get('test_evalue'))
        result.append(dict(motif_id=a['id'], consensus=''.join('ACGU'[max(range(4), key=row.__getitem__)] for row in matrix),
                           width=int(a['width']), e_value=e_value, p_value=finite(a.get('test_pvalue')),
                           train_p=finite(a.get('train_pvalue')), positive_hits=int(a['train_pos_count']),
                           control_hits=int(a['train_neg_count']), test_positive_hits=int(a['test_pos_count']),
                           test_control_hits=int(a['test_neg_count']), matrix=matrix,
                           significant=e_value is not None and e_value < 0.05))
        if site_level:
            result[-1]['positions'] = [int(value) for value in a.get('site_distr', '').split()]
    return result


def streme_positive_sites(path: Path, motif_id: str, positives: dict[str, str],
                          sequence_map: dict[str, str] | None = None):
    """Yield reported STREME matches associated with positive representatives."""
    rows = read_tsv(path)
    if rows and not {'motif_ID', 'seq_ID'}.issubset(rows[0]):
        raise ValueError('The STREME sites TSV is missing motif_ID or seq_ID columns.')
    sequence_map = sequence_map or {}
    for row in rows:
        if row['motif_ID'] != motif_id:
            continue
        streme_id = row['seq_ID'].split()[0]
        sequence_id = sequence_map.get(streme_id, sequence_map.get(streme_id.split('|', 1)[0], streme_id))
        if sequence_id in positives:
            yield sequence_id, row


def streme_positive_context(path: Path, motif_id: str, positives: dict[str, str],
                            sequence_map: dict[str, str] | None = None) -> list[str]:
    matched_ids = {ident for ident, _ in streme_positive_sites(path, motif_id, positives, sequence_map)}
    return [positives[ident] for ident in sorted(matched_ids)]


def sequence_context_profile(sequences: list[str]) -> list[dict]:
    """Summarize per-position base frequencies across matched positive windows."""
    profile = []
    for index in range(51):
        counts = {base: 0 for base in 'ACGT'}
        for sequence in sequences:
            base = sequence[index].upper()
            if base in counts:
                counts[base] += 1
        denominator = sum(counts.values())
        profile.append(dict(offset=index - 25, denominator=denominator,
                            **{base.replace('T', 'U'): counts[base] / denominator if denominator else 0
                               for base in counts}))
    return profile


def summarize_fimo(positive: Path, control: Path, motifs: dict, npos: int, ncontrol: int,
                   id_map: dict[str, dict], *, site_level: bool = True) -> tuple[list[dict], list[dict], int]:
    counts = {label: {} for label in ('positive', 'control')}
    positions: dict[str, dict[int, int]] = {}
    preview, total = [], 0
    for label, path in [('positive', positive), ('control', control)]:
        with path.open(encoding='utf-8') as stream:
            rows = csv.DictReader((line for line in stream if line.strip() and not line.startswith('#')), delimiter='\t')
            for row in rows:
                ident, sequence_id = row['motif_id'], row['sequence_name']
                counts[label].setdefault(ident, set()).add(sequence_id)
                total += 1
                start, stop = int(row['start']), int(row['stop'])
                if site_level and label == 'positive':
                    bucket = math.floor((start + stop) / 2 - 26)
                    hist = positions.setdefault(ident, {})
                    hist[bucket] = hist.get(bucket, 0) + 1
                if len(preview) < 1000:
                    mapped = id_map.get(f'{label}:{sequence_id}', {})
                    hit = dict(motif_id=ident, rbp=motifs.get(ident, {}).get('rbp', ''),
                               group=label, sequence_id=sequence_id, start=start, stop=stop, strand=row['strand'],
                               p_value=finite(row['p-value']), match=row['matched_sequence'].replace('T', 'U'))
                    if site_level:
                        hit.update(site_id=mapped.get('site_id', ''), offset=(start + stop) / 2 - 26)
                    else:
                        hit['sequence_id'] = mapped.get('sequence_id', sequence_id)
                    preview.append(hit)
    result = []
    for ident, meta in motifs.items():
        p, n = len(counts['positive'].get(ident, set())), len(counts['control'].get(ident, set()))
        p_value = float(fisher_exact([[p, npos - p], [n, ncontrol - n]], alternative='greater').pvalue)
        result.append(dict(motif_id=ident, rbp=meta['rbp'], positive_hits=p, control_hits=n,
                           positive_fraction=p / npos, control_fraction=n / ncontrol,
                           fold_enrichment=(p / npos) / (n / ncontrol) if n else None,
                           p_value=p_value, bonferroni_p=min(1.0, p_value * len(motifs))))
        if site_level:
            result[-1]['positions'] = sorted(positions.get(ident, {}).items())
    qvalues = bh_adjust([row['p_value'] for row in result])
    for row, q in zip(result, qvalues):
        row.update(q_value=q, significant=row['bonferroni_p'] < 0.05)
    return sorted(result, key=lambda row: row['p_value']), preview, total


def base_profile(positive: list[str], control: list[str]) -> list[dict]:
    return [dict(offset=index - 25,
                 **{f'{label}_{base}': sum(seq[index] == base for seq in seqs) / len(seqs)
                    for label, seqs in [('positive', positive), ('control', control)] for base in 'ACGT'})
            for index in range(51)]


def executable(name: str) -> str:
    path = shutil.which(name)
    if not path:
        raise ValueError(f'{name} is unavailable in the webserver environment.')
    return path


def command_run(args: list[str], directory: Path, commands: list, stdout: Path | None = None) -> None:
    commands.append(args)
    log = directory / f'command-{len(commands):02d}.log'
    with log.open('w', encoding='utf-8') as err:
        if stdout:
            with stdout.open('w', encoding='utf-8') as output:
                subprocess.run(args, check=True, stdout=output, stderr=err, timeout=3600)
        else:
            subprocess.run(args, check=True, stdout=err, stderr=err, timeout=3600)


def run_analysis(directory: Path, resource: Path, update, *, max_sites: int = MAX_SITES) -> dict:
    config = json.loads((directory / 'request.json').read_text())
    mode = checked_mode(config.get('mode', 'site'))
    site_level = mode == 'site'
    inputs = {name: (directory / name).read_text(encoding='utf-8')
              for name in INPUT_FILES[mode].values() if (directory / name).is_file()}
    records, summary = prepare_inputs(mode, inputs, max_sites=max_sites)
    commands, id_map, groups = [], {}, {}
    if site_level:
        write_tsv(directory / 'windows.tsv', records)
    for label in ('positive', 'control'):
        update(stage=f"Preparing {label} {'windows' if site_level else 'RNA sequences'}")
        rows = [row for row in records if row['label'] == label]
        source, target = directory / f'{label}.fasta', directory / f'{label}.dedup.fasta'
        fasta_records = [(row['record_id'], row['sequence']) for row in rows]
        if site_level:
            fasta_write(source, fasta_records)
            command_run([executable('cd-hit-est'), '-i', str(source), '-o', str(target),
                         '-c', '0.90', '-n', '8', '-G', '1', '-g', '1', '-d', '0', '-M', '1024', '-T', '2'],
                        directory, commands)
        else:
            fasta_write(target, fasta_records)
        groups[label] = parse_fasta(target.read_text())
        if site_level and len(groups[label]) < 5:
            raise ValueError(f'At least five distinct {label} windows must remain after 90% identity clustering.')
        summary[f'{label}_analyzed'] = len(groups[label])
        for row in rows:
            if row['record_id'] in groups[label]:
                id_map[f"{label}:{row['record_id']}"] = row
    write_tsv(directory / 'positive-representatives.tsv',
              [row for key, row in id_map.items() if key.startswith('positive:')])
    library = resource / 'libraries' / config['species']
    known = any(method in config['methods'] for method in ('ame', 'fimo'))
    motifs = json.loads(library.with_suffix('.json').read_text()) if known else {}
    parameters = dict(PARAMETERS)
    if not site_level:
        for key in ('window_nt', 'dedup_identity', 'dedup_parameters', 'ame_position_evidence'):
            parameters.pop(key)
        parameters.update(coordinate_basis='1-based inclusive position within the submitted RNA sequence',
                          deduplication='Exact sequences within each group', streme_control_trimming=False)
    result = dict(schema_version=1, cached=False, mode=mode, methods=config['methods'], species=config['species'],
                  library=dict(name='CISBP-RNA', release='2.00', motif_count=len(motifs),
                               evidence='Direct (D) and inferred (I) RBP associations') if known else None,
                  parameters=parameters, summary=summary, ame=[], fimo=[], streme=[], hits=[], hit_total=0)
    if site_level:
        result['base_profile'] = base_profile(list(groups['positive'].values()), list(groups['control'].values()))
    if 'ame' in config['methods']:
        update(stage='Running AME')
        command_run([executable('ame'), '--text', '--control', str(directory / 'control.dedup.fasta'),
                     '--method', 'fisher', '--scoring', 'totalhits', '--seed', str(SEED),
                     str(directory / 'positive.dedup.fasta'), str(library.with_suffix('.meme'))], directory, commands,
                    directory / 'ame.tsv')
        result['ame'] = parse_ame(directory / 'ame.tsv', motifs)
    if 'fimo' in config['methods'] or (site_level and result['ame']):
        scan_groups = ('positive', 'control') if 'fimo' in config['methods'] else ('positive',)
        for label in scan_groups:
            update(stage=f'Running FIMO on {label} sequences')
            command_run([executable('fimo'), '--oc', str(directory / f'fimo-{label}'),
                         '--thresh', '0.0001', '--max-stored-scores', '10000000',
                         str(library.with_suffix('.meme')), str(directory / f'{label}.dedup.fasta')], directory, commands)
            log = (directory / f'command-{len(commands):02d}.log').read_text()
            if 'Warning: Reached max stored scores' in log or 'maximum stored scores' in log.lower():
                raise ValueError('FIMO reached its score-storage limit. Use fewer input sites.')
    if 'fimo' in config['methods']:
        result['fimo'], result['hits'], result['hit_total'] = summarize_fimo(
            directory / 'fimo-positive/fimo.tsv', directory / 'fimo-control/fimo.tsv', motifs,
            len(groups['positive']), len(groups['control']), id_map, site_level=site_level)
    if 'streme' in config['methods']:
        update(stage='Running STREME')
        command_run([executable('streme'), '--p', str(directory / 'positive.dedup.fasta'),
                     '--n', str(directory / 'control.dedup.fasta'), '--rna', '--minw', '4', '--maxw', '12',
                     '--seed', str(SEED), '--oc', str(directory / 'streme'),
                     *([] if site_level else ['--notrim'])], directory, commands)
        result['streme'] = parse_streme(directory / 'streme/streme.xml', site_level=site_level)
    result['motifs'] = {key: value for key, value in motifs.items() if any(
        row['motif_id'] == key for method in ('ame', 'fimo') for row in result[method])}
    result['provenance'] = dict(commands=commands, input_sha256={name: digest(directory / name)
                                 for name in inputs},
                                 library_sha256=digest(library.with_suffix('.meme')) if known else None,
                                 software={name: subprocess.check_output([executable(name), '--version'], text=True).strip()
                                           for name in dict.fromkeys([*config['methods'], *(['fimo'] if site_level and result['ame'] else [])])})
    save_json(directory / 'result.json', result)
    for method in config['methods']:
        rows = [{key: value for key, value in row.items() if key not in {'matrix', 'positions'}} for row in result[method]]
        write_tsv(directory / f'{method}-summary.tsv', rows, list(rows[0]) if rows else ['motif_id'])
    return result
