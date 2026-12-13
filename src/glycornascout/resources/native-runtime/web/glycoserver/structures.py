# Purpose: Store provenance-rich RNA structures and run local prediction tools
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-11-09
"""RNA structure records shared by reference bundles and single-job predictions."""
from __future__ import annotations

import hashlib
import fcntl
import json
import math
import os
import re
import signal
import subprocess
import sys
import tempfile
import uuid
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path


STRUCTURE_VERSION = 1
R2DT_MATCH_VERSION = 5
MAX_R2DT_LENGTH = 16000
MAX_RNAFOLD_LENGTH = 10000
SERVER_BOOT = uuid.uuid4().hex
R2DT_IMAGE = Path(__file__).resolve().parents[3] / 'bin/r2dt-latest.sif'
R2DT_RUNNER = Path(__file__).resolve().parents[1] / 'scripts/r2dt_local.sh'
RNAFOLD_WORKER = Path(__file__).resolve().parents[1] / 'scripts/fold-single-rna.py'
R2DT_RFAM_FAMILY = Path(__file__).resolve().parents[3] / 'bin/r2dt-rootfs/rna/r2dt/data/rfam/family.txt'
DOT_BRACKET = re.compile(r'^[.()\[\]{}<>A-Za-z]+$')


def sequence_digest(sequence: str) -> str:
    return hashlib.sha256(sequence.upper().replace('T', 'U').encode('ascii')).hexdigest()


def validate_structure(sequence: str, structure: str) -> None:
    if len(sequence) != len(structure) or not DOT_BRACKET.fullmatch(structure):
        raise ValueError('Structure does not match the RNA sequence length or dot-bracket alphabet')
    for opening, closing in (('(', ')'), ('[', ']'), ('{', '}'), ('<', '>'),
                             *((letter, letter.lower()) for letter in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ')):
        depth = 0
        for symbol in structure:
            if symbol == opening:
                depth += 1
            elif symbol == closing:
                depth -= 1
                if depth < 0:
                    raise ValueError('Structure has an unmatched closing base pair')
        if depth:
            raise ValueError('Structure has an unmatched opening base pair')


def structure_directory(runtime: Path, job_id: str, sequence: str, *, preset: bool,
                        method: str | None = None) -> Path:
    digest = sequence_digest(sequence)
    base = Path(runtime) / ('structures/preset' if preset else f'jobs/{job_id}/structures') / digest
    return base if preset else base / (method or 'unselected')


def read_structure(directory: Path, sequence: str, *,
                   require_r2dt_screen: bool = False) -> dict | None:
    path = directory / 'structure.json'
    if not path.is_file():
        return None
    try:
        record = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return None
    if (not isinstance(record, dict) or record.get('schema_version') != STRUCTURE_VERSION
            or record.get('sequence_sha256') != sequence_digest(sequence)
            or record.get('status') != 'completed'
            or (record.get('method') == 'r2dt_template'
                and record.get('template_artifacts_matched') is not True
                and record.get('template_pairing_verified') is not True)
            or (record.get('method') == 'rnafold_mfe' and record.get('fallback_reason')
                and record.get('r2dt_screen_version') != R2DT_MATCH_VERSION)
            or (require_r2dt_screen and record.get('method') == 'rnafold_mfe'
                and (not record.get('fallback_reason')
                     or record.get('r2dt_screen_version') != R2DT_MATCH_VERSION))
            or not (directory / 'layout.json').is_file()
            or not (directory / 'layout.json').stat().st_size):
        return None
    try:
        validate_structure(sequence, record['dot_bracket'])
        if record.get('method') in {'r2dt_template', 'curated_structure'} and not base_pairs(record['dot_bracket']):
            return None
        coordinates = record['coordinates']
        if len(coordinates) != len(sequence) or any(
            len(point) != 2 or not all(isinstance(value, (int, float)) and math.isfinite(value)
                                       for value in point) for point in coordinates
        ):
            return None
        layout = json.loads((directory / 'layout.json').read_text(encoding='utf-8'))
        if (layout['sequence'] != sequence.upper().replace('T', 'U')
                or layout['dot_bracket'] != record['dot_bracket']
                or layout['base_pairs'] != [[left + 1, right + 1]
                                            for left, right in base_pairs(record['dot_bracket'])]
                or layout['nucleotides'] != [
                    dict(position=index + 1, base=base, x=point[0], y=point[1])
                    for index, (base, point) in enumerate(zip(sequence.upper().replace('T', 'U'),
                                                              coordinates))]):
            return None
    except (KeyError, TypeError, ValueError, OSError):
        return None
    return record


def read_status(directory: Path) -> dict:
    path = directory / 'status.json'
    if not path.is_file():
        return {'status': 'not_requested'}
    try:
        value = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {'status': 'failed', 'error': 'Structure status could not be read; retry the prediction.'}
    if value.get('status') in {'queued', 'running'} and value.get('server_boot') != SERVER_BOOT:
        return {'status': 'failed', 'error': 'Structure generation was interrupted; retry the prediction.'}
    return value


def _atomic_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        json.dump(value, stream, indent=2, ensure_ascii=False)
        stream.write('\n')
    os.replace(temporary, path)


def write_status(directory: Path, status: str, *, error: str | None = None) -> None:
    _atomic_json(directory / 'status.json', dict(status=status, error=error,
                                                server_boot=SERVER_BOOT,
                                                updated_at=datetime.now(timezone.utc).isoformat()))


def base_pairs(structure: str) -> list[tuple[int, int]]:
    """Return zero-based pairs, including R2DT pseudoknot bracket classes."""
    opening = '([{<ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    closing = ')]}>abcdefghijklmnopqrstuvwxyz'
    stacks = {symbol: [] for symbol in opening}
    pairs = []
    for position, symbol in enumerate(structure):
        if symbol in stacks:
            stacks[symbol].append(position)
        elif symbol in closing:
            mate = opening[closing.index(symbol)]
            pairs.append((stacks[mate].pop(), position))
    return pairs


def _write_layout(directory: Path, sequence: str, dot_bracket: str,
                  coordinates: list[list[float]]) -> None:
    """Persist the nucleotide coordinates used by the dynamic viewer."""
    if len(coordinates) != len(sequence):
        raise ValueError('RNA layout coordinates do not match sequence length')
    pairs = base_pairs(dot_bracket)
    _atomic_json(directory / 'layout.json', {
        'sequence': sequence, 'dot_bracket': dot_bracket,
        'nucleotides': [dict(position=index + 1, base=base, x=point[0], y=point[1])
                        for index, (base, point) in enumerate(zip(sequence, coordinates))],
        'base_pairs': [[left + 1, right + 1] for left, right in pairs],
    })


def save_structure(directory: Path, sequence: str, *, method: str, source: str,
                   dot_bracket: str, coordinates: list[list[float]] | None = None,
                   template: str | None = None, mfe_kcal_mol: float | None = None,
                   tool_version: str | None = None,
                   source_accession: str | None = None,
                   fallback_reason: str | None = None,
                   template_artifacts_matched: bool = False,
                   template_pairing_verified: bool = False,
                   layout_source: str | None = None,
                   r2dt_screen_version: int | None = None) -> dict:
    normalized = sequence.upper().replace('T', 'U')
    validate_structure(normalized, dot_bracket)
    if method in {'r2dt_template', 'curated_structure'} and not base_pairs(dot_bracket):
        raise ValueError('Template and curated RNA structures require at least one base pair')
    directory.mkdir(parents=True, exist_ok=True)
    if coordinates is None:
        raise ValueError('Structure requires nucleotide coordinates')
    if any(len(point) != 2 or not all(math.isfinite(value) for value in point)
           for point in coordinates):
        raise ValueError('RNA layout contains invalid nucleotide coordinates')
    with (directory / '.structure.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        existing = read_structure(directory, normalized)
        def priority(record_method: str | None, record_source: str | None) -> int:
            if record_method == 'curated_structure':
                return {'RNAcentral': 3, 'Rfam': 2}.get(record_source, 0)
            return 1 if record_method == 'r2dt_template' else 0

        if existing and priority(existing.get('method'), existing.get('source')) > priority(method, source):
            return existing
        (directory / 'structure.svg').unlink(missing_ok=True)
        _write_layout(directory, normalized, dot_bracket, coordinates)
        record = dict(schema_version=STRUCTURE_VERSION, status='completed',
                      sequence_sha256=sequence_digest(normalized), sequence_length=len(normalized),
                      dot_bracket=dot_bracket, method=method, source=source,
                      source_accession=source_accession,
                      template_artifacts_matched=template_artifacts_matched,
                      template_pairing_verified=template_pairing_verified,
                      layout_source=layout_source,
                      fallback_reason=fallback_reason,
                      r2dt_screen_version=r2dt_screen_version,
                      template=template, mfe_kcal_mol=mfe_kcal_mol,
                      tool_version=tool_version, coordinates=coordinates,
                      has_json=(directory / 'layout.json').is_file(),
                      created_at=datetime.now(timezone.utc).isoformat())
        _atomic_json(directory / 'structure.json', record)
        return record


def invalidate_rfam_structure(directory: Path, sequence: str) -> bool:
    """Remove a cached Rfam projection whose seed pairing is now ambiguous."""
    path = directory / 'structure.json'
    if not path.is_file():
        return False
    with (directory / '.structure.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            record = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            return False
        if (not isinstance(record, dict) or record.get('source') != 'Rfam'
                or record.get('sequence_sha256') != sequence_digest(sequence)):
            return False
        path.unlink()
        (directory / 'layout.json').unlink(missing_ok=True)
        return True


def predict_rnafold(sequence: str, directory: Path, *, fallback_reason: str | None = None) -> dict:
    """Save ViennaRNA MFE pairing, with a finite origin for an unpaired monomer."""
    try:
        import RNA
    except ImportError as error:
        raise RuntimeError('RNAfold is unavailable in the glycorna environment') from error
    normalized = sequence.upper().replace('T', 'U')
    if not normalized or not re.fullmatch('[ACGUN]+', normalized):
        raise ValueError('RNA sequence must contain only A, C, G, U or N')
    if len(normalized) > MAX_RNAFOLD_LENGTH:
        raise ValueError(f'RNAfold prediction is limited to {MAX_RNAFOLD_LENGTH:,} nt per RNA')
    structure, mfe = RNA.fold(normalized)
    layout_source = None
    if len(normalized) == 1 and structure == '.':
        # ViennaRNA's monomer drawing coordinates are undefined; pairing and MFE
        # still come from the real fold. One unpaired nucleotide needs one point.
        coordinates = [[0.0, 0.0]]
        layout_source = 'single_nucleotide_origin'
    else:
        coords = RNA.get_xy_coordinates(structure)
        coordinates = [[round(coords.get(index).X, 3), round(coords.get(index).Y, 3)]
                       for index in range(len(normalized))]
    return save_structure(directory, normalized, method='rnafold_mfe', source='ViennaRNA',
                          dot_bracket=structure, coordinates=coordinates,
                          mfe_kcal_mol=round(float(mfe), 4), tool_version=RNA.__version__,
                          fallback_reason=fallback_reason,
                          layout_source=layout_source,
                          r2dt_screen_version=R2DT_MATCH_VERSION if fallback_reason else None)


def predict_rnafold_isolated(sequence: str, directory: Path, *, timeout: int = 1800) -> dict:
    """Bound one user-requested fold in a separate process from the Web server."""
    normalized = sequence.upper().replace('T', 'U')
    if not normalized or not re.fullmatch('[ACGUN]+', normalized):
        raise ValueError('RNA sequence must contain only A, C, G, U or N')
    if len(normalized) > MAX_RNAFOLD_LENGTH:
        raise ValueError(f'RNAfold prediction is limited to {MAX_RNAFOLD_LENGTH:,} nt per RNA')
    try:
        completed = subprocess.run([sys.executable, str(RNAFOLD_WORKER), str(directory)],
                                   input=normalized, text=True, capture_output=True,
                                   timeout=timeout, check=False)
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f'RNAfold exceeded the {timeout}-second limit for this RNA') from error
    except OSError as error:
        raise RuntimeError(f'RNAfold could not start: {error}') from error
    if completed.returncode:
        lines = (completed.stderr or completed.stdout).strip().splitlines()
        detail = lines[-1] if lines else f'exit code {completed.returncode}'
        raise RuntimeError(f'RNAfold failed: {detail}')
    record = read_structure(directory, normalized)
    if record is None or record.get('method') != 'rnafold_mfe':
        raise RuntimeError('RNAfold did not produce a valid structure for this RNA')
    return record


@lru_cache(maxsize=1)
def _rfam_family_accessions() -> dict[str, tuple[str, ...]]:
    """Map R2DT's Rfam family labels to file accessions in its bundled release."""
    if not R2DT_RFAM_FAMILY.is_file():
        raise RuntimeError(f'R2DT Rfam family table is missing: {R2DT_RFAM_FAMILY}')
    names: dict[str, list[str]] = {}
    with R2DT_RFAM_FAMILY.open(encoding='utf-8') as stream:
        for line in stream:
            columns = line.rstrip('\n').split('\t', 2)
            if len(columns) >= 2 and re.fullmatch(r'RF\d{5}', columns[0]):
                names.setdefault(columns[1], []).append(columns[0])
    return {name: tuple(accessions) for name, accessions in names.items()}


def _r2dt_artifact(results: Path, identifier: str, template_name: str,
                   template_source: str) -> tuple[str, str, str, list[list[float]]] | None:
    """Validate one template's FASTA and JSON before considering sequence coverage."""
    if template_name != Path(template_name).name or template_name in {'.', '..'}:
        raise RuntimeError('R2DT returned an invalid template identifier')
    candidates = [template_name]
    if template_source == 'Rfam':
        candidates.extend(_rfam_family_accessions().get(template_name, ()))
    pairs = [(accession,
              results / 'fasta' / f'{identifier}-{accession}.fasta',
              results / 'json' / f'{identifier}-{accession}.enriched.json')
             for accession in dict.fromkeys(candidates)]
    available = [(accession, fasta, layout) for accession, fasta, layout in pairs
                 if fasta.is_file() and layout.is_file()]
    if len(available) != 1:
        return None
    accession, fasta, layout = available[0]
    if not all(path.stat().st_size for path in (fasta, layout)):
        return None
    lines = [line.strip() for line in fasta.read_text(encoding='utf-8').splitlines() if line.strip()]
    if (len(lines) != 3 or not re.fullmatch(rf'>{re.escape(identifier)}(?:/\d+-\d+)?', lines[0])
            or not re.fullmatch('[ACGUNX]+', lines[1].upper().replace('T', 'U'))):
        return None
    modeled_sequence = lines[1].upper().replace('T', 'U')
    try:
        molecule = json.loads(layout.read_text(encoding='utf-8'))['rnaComplexes'][0]['rnaMolecules'][0]
        residues = [item for item in molecule['sequence']
                    if isinstance(item.get('residueName'), str)
                    and len(item['residueName']) == 1
                    and item['residueName'].upper() in 'ACGUTNX']
        points = {int(item['residueIndex']): (item['residueName'].upper().replace('T', 'U'),
                                             [round(float(item['x']), 3), round(float(item['y']), 3)])
                  for item in residues}
        if (len(points) != len(residues)
                or set(points) != set(range(1, len(modeled_sequence) + 1))
                or ''.join(points[index][0] for index in range(1, len(modeled_sequence) + 1))
                != modeled_sequence):
            return None
        coordinates = [points[index][1] for index in range(1, len(modeled_sequence) + 1)]
        if not all(math.isfinite(value) for point in coordinates for value in point):
            return None
        validate_structure(modeled_sequence, lines[2])
        model_pairs = molecule['basePairs']
        if model_pairs is None and not base_pairs(lines[2]):
            model_pairs = []
        if not isinstance(model_pairs, list):
            return None
        canonical = [(int(pair['residueIndex1']), int(pair['residueIndex2']))
                     for pair in model_pairs if pair['basePairType'] == 'canonical']
        canonical = [(min(left, right), max(left, right)) for left, right in canonical]
        if (len(set(canonical)) != len(canonical)
                or any(left < 1 or right > len(modeled_sequence) or left == right
                       for left, right in canonical)
                or set(canonical) != {(left + 1, right + 1) for left, right in base_pairs(lines[2])}):
            return None
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    return accession, modeled_sequence, lines[2], coordinates


def _r2dt_pairing_without_layout(results: Path, identifier: str, template_name: str,
                                 template_source: str, run_log: str = '') -> tuple[str, str, str] | None:
    """Recover verified Rfam pairing when Traveler did not provide a usable layout."""
    if template_source != 'Rfam' or template_name != Path(template_name).name:
        return None
    candidates = tuple(dict.fromkeys(_rfam_family_accessions().get(template_name, ())))
    if not candidates:
        return None
    if any((results / 'json' / f'{identifier}-{accession}.enriched.json').exists()
           for accession in candidates):
        return None
    final = [(accession, results / 'fasta' / f'{identifier}-{accession}.fasta')
             for accession in candidates]
    available = [(accession, path) for accession, path in final if path.is_file()]
    if available:
        if len(available) != 1 or not available[0][1].stat().st_size:
            return None
        accession, fasta = available[0]
    else:
        raw = [(accession, results.parent / 'rfam' / f'{identifier}-{accession}.fasta')
               for accession in candidates]
        available = [(accession, path) for accession, path in raw if path.is_file() and path.stat().st_size]
        if len(available) != 1:
            return None
        accession, fasta = available[0]
        log = fasta.with_suffix('.log')
        if not log.is_file():
            return None
        layout_log = log.read_text(encoding='utf-8', errors='replace')
        crash_marker = (rf'(?m)^Traveler crashed for[ \t\r\n]+{re.escape(identifier)}'
                        rf'[ \t]+{re.escape(accession)}\s*$')
        traveler_crashed = (re.search(crash_marker, run_log) is not None
                            and 'BEG: Computing RNA layout for:' in layout_log)
        if 'Drawing structure failed' not in layout_log and not traveler_crashed:
            return None
    lines = [line.strip() for line in fasta.read_text(encoding='utf-8').splitlines() if line.strip()]
    if (len(lines) != 3 or not re.fullmatch(rf'>{re.escape(identifier)}(?:/\d+-\d+)?', lines[0])
            or not re.fullmatch('[ACGUNX]+', lines[1].upper().replace('T', 'U'))):
        return None
    modeled = lines[1].upper().replace('T', 'U')
    try:
        validate_structure(modeled, lines[2])
    except ValueError:
        return None
    return accession, modeled, lines[2]


def _template_pairing_after_layout_error(results: Path, identifier: str,
                                        template_name: str, template_source: str,
                                        run_log: str) -> tuple[str, str, str] | None:
    """Retain verified full-length template pairing after JSON enrichment fails."""
    if (template_source not in {'RiboVision', 'RNAse P Database'}
            or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}', template_name)
            or 'Traceback (most recent call last)' not in run_log
            or 'enrich_json.py' not in run_log):
        return None
    fasta = results / 'fasta' / f'{identifier}-{template_name}.fasta'
    layout = results / 'json' / f'{identifier}-{template_name}.colored.json'
    enriched = results / 'json' / f'{identifier}-{template_name}.enriched.json'
    if (not fasta.is_file() or not layout.is_file() or enriched.exists()
            or not fasta.stat().st_size or not layout.stat().st_size):
        return None
    lines = [line.strip() for line in fasta.read_text(encoding='utf-8').splitlines() if line.strip()]
    if (len(lines) != 3 or not re.fullmatch(rf'>{re.escape(identifier)}(?:/\d+-\d+)?', lines[0])
            or not re.fullmatch('[ACGUN]+', lines[1].upper().replace('T', 'U'))):
        return None
    modeled = lines[1].upper().replace('T', 'U')
    try:
        validate_structure(modeled, lines[2])
    except ValueError:
        return None
    return (template_name, modeled, lines[2]) if base_pairs(lines[2]) else None


def _ribovision_incomplete_final_target(results: Path, identifier: str, sequence: str,
                                        template_name: str, template_source: str,
                                        run_log: str) -> bool:
    """Treat a verified partial RiboVision output as no full-length template."""
    if (template_source != 'RiboVision'
            or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}', template_name)
            or 'Traceback (most recent call last)' not in run_log
            or 'enrich_json.py' not in run_log):
        return False
    fasta = results / 'fasta' / f'{identifier}-{template_name}.fasta'
    colored = results / 'json' / f'{identifier}-{template_name}.colored.json'
    enriched = results / 'json' / f'{identifier}-{template_name}.enriched.json'
    if (not fasta.is_file() or not colored.is_file() or enriched.exists()
            or not fasta.stat().st_size or not colored.stat().st_size):
        return False
    lines = [line.strip() for line in fasta.read_text(encoding='utf-8').splitlines() if line.strip()]
    if (len(lines) != 3 or not re.fullmatch(rf'>{re.escape(identifier)}(?:/\d+-\d+)?', lines[0])
            or not re.fullmatch('[ACGUNX]+', lines[1].upper().replace('T', 'U'))):
        return False
    modeled = lines[1].upper().replace('T', 'U')
    try:
        validate_structure(modeled, lines[2])
    except ValueError:
        return False
    return len(modeled) <= len(sequence) and (len(modeled) < len(sequence) or 'X' in modeled)


def _r2dt_incomplete_raw_target(results: Path, identifier: str, sequence: str,
                                template_name: str, template_source: str,
                                run_log: str) -> bool:
    """Recognize a partial target left by a failed template layout."""
    if template_name != Path(template_name).name or template_name in {'.', '..'}:
        return False
    if template_source == 'Rfam':
        accessions = ((template_name,) if re.fullmatch(r'RF\d{5}', template_name)
                      else _rfam_family_accessions().get(template_name, ()))
        folders = ('rfam', *accessions)
    elif template_source == 'RiboVision' and re.fullmatch(r'[A-Za-z0-9_-]{1,100}', template_name):
        accessions = (template_name,)
        folders = ('ribovision-ssu', 'ribovision-lsu')
    elif template_source == 'CRW' and re.fullmatch(r'[A-Za-z0-9._-]{1,100}', template_name):
        accessions = (template_name,)
        folders = ('crw',)
    else:
        return False
    if not accessions:
        return False
    if any((results / part / f'{identifier}-{accession}.{suffix}').exists()
           for accession in accessions
           for part, suffix in (('fasta', 'fasta'), ('json', 'enriched.json'))):
        return False
    raw = [results.parent / folder / f'{identifier}-{accession}.fasta'
           for accession in accessions for folder in folders]
    available = [path for path in raw if path.is_file()]
    if len(available) != 1:
        return False
    fasta = available[0]
    log = fasta.with_suffix('.log')
    if not log.is_file():
        return False
    lines = [line.strip() for line in fasta.read_text(encoding='utf-8').splitlines() if line.strip()]
    if (len(lines) != 3
            or not re.fullmatch(rf'>{re.escape(identifier)}(?:/\d+-\d+)?', lines[0])
            or not re.fullmatch('[ACGUNX]+', lines[1].upper().replace('T', 'U'))
            or not DOT_BRACKET.fullmatch(lines[2])):
        return False
    modeled = lines[1].upper().replace('T', 'U')
    if len(modeled) > len(sequence) or (len(modeled) == len(sequence) and 'X' not in modeled):
        return False
    accession = fasta.stem.removeprefix(f'{identifier}-')
    crash_marker = rf'(?m)^Traveler crashed for {re.escape(identifier)} {re.escape(accession)}\s*$'
    failure_log = log.read_text(encoding='utf-8', errors='replace')
    return (re.search(crash_marker, run_log) is not None
            or 'Number of brackets != Number of labels' in failure_log
            or 'Drawing structure failed' in failure_log)


def _r2dt_failed_alignment(results: Path, identifier: str, sequence: str,
                           template_name: str, template_source: str,
                           run_log: str) -> bool:
    """Recognize a reported template whose full-length alignment failed."""
    if template_source == 'Rfam' and re.fullmatch(r'[A-Za-z0-9_-]{1,100}', template_name):
        if re.fullmatch(r'RF\d{5}', template_name):
            accession, folder = template_name, template_name
        else:
            accessions = tuple(dict.fromkeys(_rfam_family_accessions().get(template_name, ())))
            if len(accessions) != 1:
                return False
            accession, folder = accessions[0], 'rfam'
        raw_folder = 'rfam'
    elif template_source == 'CRW' and re.fullmatch(r'[A-Za-z0-9._-]{1,100}', template_name):
        accession, folder, raw_folder = template_name, 'crw', 'crw'
    else:
        accession = None
    if accession is not None:
        if any((results / part / f'{identifier}-{name}.{suffix}').exists()
               for name in {template_name, accession}
               for part, suffix in (('fasta', 'fasta'), ('json', 'colored.json'),
                                    ('json', 'enriched.json'))):
            return False
        if any((results.parent / raw_folder / f'{identifier}-{name}.fasta').exists()
               for name in {template_name, accession}):
            return False
        alignment = results.parent / folder / f'{identifier}_fasta.txt'
        stockholm_name = 'sto.txt' if template_source == 'CRW' else 'sto_unfiltered.txt'
        stockholm = results.parent / folder / f'{identifier}_{stockholm_name}'
        if not alignment.is_file() or not stockholm.is_file():
            return False
        try:
            if stockholm.stat().st_size:
                return False
            lines = [line.strip() for line in alignment.read_text(encoding='ascii').splitlines()
                     if line.strip()]
        except (OSError, UnicodeError):
            return False
        if lines != [f'>{identifier}', sequence]:
            return False
        marker = (rf'(?m)^Failed cmalign of\s+{re.escape(identifier)} '
                  rf'to\s+{re.escape(accession)}\s*$')
        return re.search(marker, run_log) is not None
    if template_source != 'RiboVision' or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}', template_name):
        return False
    if any((results / part / f'{identifier}-{template_name}.{suffix}').exists()
           for part, suffix in (('fasta', 'fasta'), ('json', 'enriched.json'))):
        return False
    if any((results.parent / folder / f'{identifier}-{template_name}.fasta').exists()
           for folder in ('ribovision-ssu', 'ribovision-lsu')):
        return False
    copied_input = [results.parent / folder / f'{identifier}_fasta.txt'
                    for folder in ('ribovision-ssu', 'ribovision-lsu')]
    copies = [path for path in copied_input if path.is_file()]
    if len(copies) != 1:
        return False
    try:
        lines = [line.strip() for line in copies[0].read_text(encoding='ascii').splitlines()
                 if line.strip()]
    except (OSError, UnicodeError):
        return False
    if lines != [f'>{identifier}', sequence]:
        return False
    marker = (rf'(?m)^Failed cmalign of\s+{re.escape(identifier)} '
              rf'to {re.escape(template_name)}\s*$')
    return re.search(marker, run_log) is not None


def _gtrnadb_missing_model(results: Path, identifier: str, sequence: str,
                           template_name: str, template_source: str,
                           run_log: str) -> bool:
    """Recognize a tRNA classification without a matching R2DT covariance model."""
    template = re.fullmatch(r'([ABEM])_([A-Za-z0-9]+)', template_name)
    if template_source != 'GtRNAdb' or template is None:
        return False
    if any((results / part / f'{identifier}-{template_name}.{suffix}').exists()
           for part, suffix in (('fasta', 'fasta'), ('json', 'colored.json'),
                                ('json', 'enriched.json'))):
        return False
    if (results.parent / 'gtrnadb' / f'{identifier}-{template_name}.fasta').exists():
        return False
    copied_input = results.parent / 'gtrnadb' / f'{identifier}_fasta.txt'
    if not copied_input.is_file():
        return False
    try:
        lines = [line.strip() for line in copied_input.read_text(encoding='ascii').splitlines()
                 if line.strip()]
    except (OSError, UnicodeError):
        return False
    if (len(lines) < 2 or lines[0] != f'>{identifier}/1-{len(sequence)}'
            or ''.join(lines[1:]).upper().replace('T', 'U') != sequence):
        return False
    domain, isotype = template.groups()
    start = re.search(rf'Visualising\s+{re.escape(identifier)}\s+with\s+'
                      rf'{domain}\s+{re.escape(isotype)}\b', run_log)
    if start is None:
        return False
    segment = run_log[start.end():]
    next_template = re.search(r'(?m)^Visualising\s+', segment)
    if next_template:
        segment = segment[:next_template.start()]
    return (f'Error: CM {isotype} not found in SSI index' in segment
            and f'Covariance model not found for {domain} {isotype}' in segment)


def _r2dt_record(results: Path, identifier: str, sequence: str, directory: Path,
                 template_name: str, template_source: str, run_log: str = '') -> dict | None:
    artifact = _r2dt_artifact(results, identifier, template_name, template_source)
    if artifact is not None:
        if artifact[1] != sequence or not base_pairs(artifact[2]):
            return None
        accession, _, dot_bracket, coordinates = artifact
        return save_structure(directory, sequence, method='r2dt_template', source='R2DT',
                              dot_bracket=dot_bracket, template=f'{template_source}: {template_name}',
                              source_accession=accession, coordinates=coordinates,
                              tool_version='2.3', template_artifacts_matched=True)
    pairing = (_r2dt_pairing_without_layout(results, identifier, template_name,
                                           template_source, run_log)
               or _template_pairing_after_layout_error(results, identifier, template_name,
                                                       template_source, run_log))
    if pairing is None or pairing[1] != sequence or not base_pairs(pairing[2]):
        return None
    import RNA
    accession, _, dot_bracket = pairing
    points = RNA.get_xy_coordinates(dot_bracket)
    coordinates = [[round(points.get(index).X, 3), round(points.get(index).Y, 3)]
                   for index in range(len(sequence))]
    return save_structure(directory, sequence, method='r2dt_template', source='R2DT',
                          dot_bracket=dot_bracket, template=f'{template_source}: {template_name}',
                          source_accession=accession, coordinates=coordinates,
                          tool_version='2.3', template_pairing_verified=True,
                          layout_source=f'ViennaRNA {RNA.__version__}')


def predict_r2dt_batch(sequences: dict[str, str], directories: dict[str, Path], *,
                       runner: Path = R2DT_RUNNER, timeout: int = 1800) -> dict[str, dict]:
    """Model a bounded FASTA batch; unmatched sequences are returned to the caller."""
    if not R2DT_IMAGE.is_file() or not runner.is_file():
        raise RuntimeError('R2DT runtime is unavailable on this server')
    if not sequences:
        return {}
    if set(sequences) != set(directories):
        raise ValueError('R2DT sequences and output directories must have matching identifiers')
    for identifier, sequence in sequences.items():
        if not re.fullmatch(r'[A-Za-z0-9_]{1,80}', identifier):
            raise ValueError(f'Invalid R2DT sequence identifier: {identifier}')
        if not sequence or not re.fullmatch('[ACGUN]+', sequence):
            raise ValueError(f'Invalid RNA sequence for R2DT: {identifier}')
        if len(sequence) > MAX_R2DT_LENGTH:
            raise ValueError(f'R2DT template modeling is limited to {MAX_R2DT_LENGTH:,} nt per RNA: '
                             f'{identifier} has {len(sequence):,} nt')
    with tempfile.TemporaryDirectory(prefix='glycorna-r2dt-') as tmp:
        work = Path(tmp)
        with (work / 'input.fasta').open('w', encoding='ascii') as stream:
            for identifier, sequence in sequences.items():
                stream.write(f'>{identifier}\n{sequence}\n')
        command = [str(runner), str(work.resolve())]
        try:
            process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                       text=True, start_new_session=True)
        except OSError as error:
            raise RuntimeError(f'R2DT could not start: {error}') from error
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired as error:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.communicate()
            raise RuntimeError(f'R2DT exceeded the {timeout}-second batch limit') from error
        if process.returncode:
            raise RuntimeError(f'R2DT failed: {(stderr or stdout)[-1000:]}')
        results = work / 'output/results'
        metadata = results / 'tsv/metadata.tsv'
        if not metadata.is_file():
            return {}
        records = {}
        matched = set()
        incomplete = set()
        run_log = stdout + '\n' + stderr
        for line in metadata.read_text(encoding='utf-8').splitlines():
            columns = line.split('\t')
            if len(columns) < 3 or columns[0] not in sequences:
                raise RuntimeError('R2DT returned malformed or unexpected template metadata')
            identifier, template_name, template_source = columns[:3]
            matched.add(identifier)
            if identifier in records:
                continue
            record = _r2dt_record(results, identifier, sequences[identifier],
                                  directories[identifier], template_name, template_source, run_log)
            if record is not None:
                records[identifier] = record
            else:
                artifact = _r2dt_artifact(results, identifier, template_name, template_source)
                if artifact is None:
                    artifact = _r2dt_pairing_without_layout(results, identifier,
                                                             template_name, template_source, run_log)
                if (artifact is not None and len(artifact[1]) <= len(sequences[identifier])
                        and (len(artifact[1]) < len(sequences[identifier])
                             or 'X' in artifact[1] or not base_pairs(artifact[2]))):
                    incomplete.add(identifier)
                elif _ribovision_incomplete_final_target(
                        results, identifier, sequences[identifier],
                        template_name, template_source, run_log):
                    incomplete.add(identifier)
                elif _r2dt_incomplete_raw_target(results, identifier, sequences[identifier],
                                                 template_name, template_source, run_log):
                    incomplete.add(identifier)
                elif _r2dt_failed_alignment(results, identifier, sequences[identifier], template_name,
                                            template_source, run_log):
                    incomplete.add(identifier)
                elif _gtrnadb_missing_model(results, identifier, sequences[identifier],
                                            template_name, template_source, run_log):
                    incomplete.add(identifier)
        invalid = matched - records.keys() - incomplete
        if invalid:
            raise RuntimeError('R2DT reported a template but produced no valid matching '
                               f'FASTA and JSON structure for: {", ".join(sorted(invalid))}')
        return records


def predict_r2dt(sequence: str, directory: Path, *, runner: Path = R2DT_RUNNER,
                 timeout: int = 1800) -> dict:
    """Run R2DT for one user-selected RNA; report when no template is found."""
    normalized = sequence.upper().replace('T', 'U')
    records = predict_r2dt_batch({'rna': normalized}, {'rna': directory},
                                 runner=runner, timeout=timeout)
    if not records:
        raise RuntimeError('R2DT found no suitable template for this RNA; select RNAfold to predict it.')
    return records['rna']
