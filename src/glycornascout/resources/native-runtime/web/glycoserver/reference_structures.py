# Purpose: Build traceable RNA structures for the seven bundled reference species
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Streaming reference structure generation and exact curated structure matching."""
from __future__ import annotations

import csv
import re
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import pysam

from .references import archive_downloads, bundle
from .structures import (MAX_R2DT_LENGTH, MAX_RNAFOLD_LENGTH, R2DT_MATCH_VERSION, base_pairs,
                         invalidate_rfam_structure,
                         predict_r2dt_batch, predict_rnafold,
                         read_structure, save_structure, sequence_digest,
                         structure_directory, validate_structure, write_status)


R2DT_RFAM_SEED = Path(__file__).resolve().parents[3] / 'bin/r2dt-rootfs/rna/r2dt/data/rfam/cms/Rfam.seed'
REFERENCE_COLUMNS = ('species', 'route', 'reference_source', 'rna_id', 'rna_type', 'interval',
                     'sequence_sha256', 'structure_status', 'structure_reason')
CIRCRNA_REASON = 'Circular RNA topology is not modeled by the current structure methods.'
SITE_LNCRNA_REASON = 'lncRNA is excluded from site-level candidates, so no structure is precomputed for this route.'
IUPAC_RNA = re.compile(r'[ACGUNRYSWKMBDHV]+')
MODEL_RNA = re.compile(r'[ACGUN]+')


def _normal(sequence: str) -> str:
    value = sequence.upper().replace('T', 'U')
    if not value or not IUPAC_RNA.fullmatch(value):
        raise ValueError('Reference RNA contains an empty or invalid sequence')
    return value


def unsupported_bases_reason(sequence: str) -> str | None:
    """Explain why an IUPAC reference cannot enter R2DT or RNAfold."""
    symbols = ''.join(sorted(set(sequence.upper().replace('T', 'U')) - set('ACGUN')))
    return (f'Reference RNA contains ambiguous IUPAC bases ({symbols}); resolve these bases '
            'before structure modeling.') if symbols else None


def unsupported_length_reason(sequence: str) -> str | None:
    """Explain why a full-length reference cannot enter either prediction method."""
    if len(sequence) <= MAX_R2DT_LENGTH:
        return None
    return (f'Reference RNA length {len(sequence):,} nt exceeds the {MAX_R2DT_LENGTH:,} nt '
            f'full-length R2DT limit; RNAfold supports at most {MAX_RNAFOLD_LENGTH:,} nt.')


def fasta_records(path: Path) -> Iterator[tuple[str, str]]:
    identifier = None
    chunks = []
    with path.open(encoding='ascii') as stream:
        for line in stream:
            if line.startswith('>'):
                if identifier is not None:
                    yield identifier, _normal(''.join(chunks))
                identifier, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if identifier is not None:
        yield identifier, _normal(''.join(chunks))


def reference_records(species: str, route: str, reference_source: str) -> Iterator[tuple[str, str, str, str]]:
    """Yield identifier, RNA type, source interval and sequence."""
    if route == 'rna':
        fasta = (archive_downloads('rna', species)['rna.fa'] if reference_source == 'archive'
                 else bundle('rna', species) / 'rna.fa')
        for identifier, sequence in fasta_records(fasta):
            rna_type = identifier.split('__', 1)[0] if '__' in identifier else 'Unclassified RNA'
            yield identifier, rna_type, 'RNA reference', sequence
        return
    if route != 'site':
        raise ValueError(f'Unknown reference route: {route}')
    if reference_source == 'archive':
        info = archive_downloads('site', species)
        annotation, genome = info['annotation.tsv'], info['genome.fa']
    else:
        folder = bundle('site', species)
        import json
        manifest = json.loads((folder / 'manifest.json').read_text(encoding='utf-8'))
        annotation, genome = folder / 'annotation.tsv', Path(manifest['genome_fasta'])
    with pysam.FastaFile(str(genome)) as fasta, annotation.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            chrom = row['chrom']
            reference = next((candidate for candidate in (chrom, chrom.removeprefix('chr'),
                              'MT' if chrom in {'M', 'chrM', 'chrMT'} else chrom)
                              if candidate in fasta.references), None)
            if reference is None:
                raise ValueError(f'{species}: annotation chromosome {chrom} is missing from genome FASTA')
            start, end, strand = int(row['start']), int(row['end']), row['strand']
            sequence = fasta.fetch(reference, start, end).upper()
            if strand == '-':
                sequence = sequence.translate(str.maketrans('ACGTUNRYSWKMBDHV',
                                                            'TGCAANYRSWMKVHDB'))[::-1]
            yield row['rna_id'], row['rna_type'], f'{chrom}:{start}-{end}({strand})', _normal(sequence)


def _project_seed(aligned: str, consensus: str) -> tuple[str, str] | None:
    """Project a Rfam seed's annotated pairs onto an exact ungapped member."""
    import RNA
    aligned = aligned.upper().replace('T', 'U')
    if len(aligned) != len(consensus):
        return None
    sequence = ''.join(base for base in aligned if base not in '-.')
    if not sequence or not re.fullmatch('[ACGUN]+', sequence):
        return None
    dot = RNA.db_from_WUSS(consensus)
    if len(dot) != len(aligned):
        return None
    retained = {index for index, base in enumerate(aligned) if base not in '-.'}
    projected = ['.' if index not in retained else symbol for index, symbol in enumerate(dot)]
    for left, right in base_pairs(dot):
        if left not in retained or right not in retained:
            projected[left] = projected[right] = '.'
    structure = ''.join(projected[index] for index in sorted(retained))
    try:
        validate_structure(sequence, structure)
    except ValueError:
        return None
    if not base_pairs(structure):
        return None
    return sequence, structure


def rfam_seed_catalog(path: Path = R2DT_RFAM_SEED) -> tuple[dict[str, tuple[str, str, str]], frozenset[str]]:
    """Index unambiguous exact seed structures and flag conflicting sequences."""
    if not path.is_file():
        raise FileNotFoundError(f'Rfam seed structure file is missing: {path}')
    structures = {}
    ambiguous = set()
    accession = None
    aligned: dict[str, list[str]] = {}
    consensus: list[str] = []
    with path.open(encoding='latin-1') as stream:
        for line in stream:
            if line.startswith('#=GF AC '):
                accession = line.split()[2]
            elif line.startswith('#=GC SS_cons '):
                consensus.append(line.split()[2])
            elif line.startswith('//'):
                if accession and consensus:
                    merged = ''.join(consensus)
                    for segments in aligned.values():
                        projected = _project_seed(''.join(segments), merged)
                        if projected:
                            sequence, structure = projected
                            digest = sequence_digest(sequence)
                            record = (structure, 'Rfam', accession)
                            if digest in ambiguous:
                                continue
                            previous = structures.get(digest)
                            if previous is not None and previous != record:
                                ambiguous.add(digest)
                                structures.pop(digest)
                            else:
                                structures[digest] = record
                accession, aligned, consensus = None, {}, []
            elif line and not line.startswith('#'):
                pieces = line.split()
                if len(pieces) >= 2:
                    aligned.setdefault(pieces[0], []).append(pieces[1])
    return structures, frozenset(ambiguous)


def rfam_seed_structures(path: Path = R2DT_RFAM_SEED) -> dict[str, tuple[str, str, str]]:
    """Return only exact Rfam seed structures with one pairing and accession."""
    return rfam_seed_catalog(path)[0]


def existing_structures(path: Path | None) -> dict[str, tuple[str, str, str]]:
    """Load exact structures, preferring RNAcentral over Rfam for one sequence."""
    if path is None:
        return {}
    records = {}
    first_lines = {}
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        required = {'sequence', 'dot_bracket', 'source', 'accession'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: expected columns: {", ".join(sorted(required))}')
        for number, row in enumerate(reader, 2):
            try:
                sequence = _normal((row['sequence'] or '').strip())
                dot = (row['dot_bracket'] or '').strip()
                validate_structure(sequence, dot)
                if not base_pairs(dot):
                    raise ValueError('existing structure has no base pairs')
            except ValueError as error:
                raise ValueError(f'{path}:{number}: {error}') from error
            source = (row['source'] or '').strip()
            if source not in {'RNAcentral', 'Rfam'}:
                raise ValueError(f'{path}:{number}: source must be RNAcentral or Rfam')
            accession = (row['accession'] or '').strip()
            if not accession:
                raise ValueError(f'{path}:{number}: accession is required')
            digest = sequence_digest(sequence)
            record = (dot, source, accession)
            previous = records.get(digest)
            if previous is not None:
                if previous[1] != source:
                    if source == 'Rfam':
                        continue
                elif previous != record:
                    raise ValueError(f'{path}:{number}: structure or provenance conflicts with line '
                                     f'{first_lines[digest]} for the same RNA sequence')
                else:
                    continue
            records[digest] = record
            first_lines[digest] = number
    return records


def merge_exact_structures(rfam: dict[str, tuple[str, str, str]],
                           ambiguous_rfam: frozenset[str] | set[str],
                           imported: dict[str, tuple[str, str, str]]) -> dict[str, tuple[str, str, str]]:
    """Prefer exact RNAcentral annotations and reject conflicting Rfam imports."""
    known = rfam.copy()
    for digest, record in imported.items():
        if record[1] == 'Rfam' and (digest in ambiguous_rfam or
                                   (digest in rfam and rfam[digest] != record)):
            raise ValueError(f'Imported Rfam structure conflicts with bundled Rfam seed: {digest}')
        known[digest] = record
    return known


def _coordinates(structure: str) -> list[list[float]]:
    """Use ViennaRNA layout for curated pairing without inventing coordinates."""
    import RNA
    try:
        points = RNA.get_xy_coordinates(structure)
        return [[round(points.get(index).X, 3), round(points.get(index).Y, 3)]
                for index in range(len(structure))]
    except Exception as error:
        raise ValueError(f'ViennaRNA could not lay out the curated RNA structure: {error}') from error


def _fold_reference(item: tuple[str, str, Path]) -> tuple[str, dict | None, str | None]:
    """Run one fallback prediction in a process isolated from other ViennaRNA calls."""
    digest, sequence, directory = item
    try:
        result = predict_rnafold(sequence, directory,
                                 fallback_reason='No valid R2DT template model matched this sequence')
        return digest, result, None
    except Exception as error:
        return digest, None, str(error)


def build_reference_structures(species: str, route: str, reference_source: str,
                               runtime: Path, store,
                               known: dict[str, tuple[str, str, str]], *,
                               batch_size: int = 64, limit: int | None = None,
                               r2dt_workers: int = 1, fold_workers: int = 1,
                               ambiguous_rfam: frozenset[str] | set[str] | None = None,
                               source_records: Iterator[tuple[str, str, str, str]] | None = None,
                               index_name: str | None = None) -> dict:
    """Build resumable structures and an accession-to-sequence index for one bundle."""
    if batch_size < 1 or batch_size > 256:
        raise ValueError('R2DT batch size must be between 1 and 256')
    if r2dt_workers < 1 or r2dt_workers > 16:
        raise ValueError('R2DT workers must be between 1 and 16')
    if fold_workers < 1 or fold_workers > 16:
        raise ValueError('RNAfold workers must be between 1 and 16')
    if index_name is not None and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*', index_name):
        raise ValueError('Structure index name must be a safe filename')
    runtime = Path(runtime)
    index_dir = runtime / 'structures/index'
    index_dir.mkdir(parents=True, exist_ok=True)
    stem = index_name if index_name is not None else f'{species}-{route}-{reference_source}'
    final = index_dir / f'{stem}{".partial" if limit else ""}.tsv'
    temporary = final.with_suffix('.tsv.tmp')
    counts = dict(references=0, unique=0, cached=0, existing=0, r2dt=0, rnafold=0,
                  failed=0, circ_rna_unmodeled=0, site_lncrna_unmodeled=0,
                  ambiguous_unmodeled=0, length_unmodeled=0)
    seen = set()
    circular_seen = set()
    site_lncrna_seen = set()
    batch: dict[str, str] = {}

    def record(digest: str, result: dict) -> None:
        if store is not None:
            store.record_structure(digest, result)

    def flush() -> None:
        if not batch:
            return
        unresolved = {}
        for digest, sequence in batch.items():
            directory = structure_directory(runtime, '', sequence, preset=True)
            if digest in known:
                dot, source, accession = known[digest]
                result = save_structure(directory, sequence, method='curated_structure',
                                        source=source, source_accession=accession,
                                        dot_bracket=dot, coordinates=_coordinates(dot),
                                        tool_version='Rfam.seed bundled with R2DT 2.3' if source == 'Rfam' else None)
                record(digest, result)
                counts['existing'] += 1
            else:
                unresolved[digest] = sequence
        if unresolved:
            directories = {digest: structure_directory(runtime, '', seq, preset=True)
                           for digest, seq in unresolved.items()}
            def model_batch(items: dict[str, str]) -> tuple[dict, dict]:
                modeled = {}
                r2dt_failures = {}

                def run(part: dict[str, str]) -> None:
                    if len(part) > 1 and sum(map(len, part.values())) > 16000:
                        midpoint = len(part) // 2
                        halves = list(part.items())
                        run(dict(halves[:midpoint]))
                        run(dict(halves[midpoint:]))
                        return
                    try:
                        modeled.update(predict_r2dt_batch(
                            part, {digest: directories[digest] for digest in part}))
                    except RuntimeError as error:
                        if 'runtime is unavailable' in str(error):
                            raise
                        if len(part) == 1:
                            r2dt_failures[next(iter(part))] = str(error)
                            return
                        midpoint = len(part) // 2
                        halves = list(part.items())
                        run(dict(halves[:midpoint]))
                        run(dict(halves[midpoint:]))

                run(items)
                return modeled, r2dt_failures

            groups = [dict(list(unresolved.items())[offset::r2dt_workers])
                      for offset in range(r2dt_workers)]
            groups = [group for group in groups if group]
            if len(groups) == 1:
                outcomes = [model_batch(groups[0])]
            else:
                with ThreadPoolExecutor(max_workers=len(groups), thread_name_prefix='r2dt') as pool:
                    outcomes = list(pool.map(model_batch, groups))
            modeled = {}
            r2dt_failures = {}
            for structures, failures in outcomes:
                modeled.update(structures)
                r2dt_failures.update(failures)
            for digest, result in modeled.items():
                record(digest, result)
                counts['r2dt' if result['method'] == 'r2dt_template' else 'cached'] += 1
            fold_pending = []
            for digest, sequence in unresolved.items():
                if digest in modeled:
                    continue
                directory = directories[digest]
                if digest in r2dt_failures:
                    message = f'R2DT could not model this reference sequence: {r2dt_failures[digest]}'
                    write_status(directory, 'failed', error=message)
                    record(digest, dict(status='failed', error=message, method='r2dt_template',
                                        source='R2DT', sequence_sha256=digest,
                                        sequence_length=len(sequence)))
                    counts['failed'] += 1
                    continue
                fold_pending.append((digest, sequence, directory))
            if fold_workers == 1 or len(fold_pending) <= 1:
                fold_results = map(_fold_reference, fold_pending)
                pool = None
            else:
                pool = ProcessPoolExecutor(max_workers=min(fold_workers, len(fold_pending)),
                                           mp_context=get_context('spawn'))
                fold_results = pool.map(_fold_reference, fold_pending)
            try:
                for digest, result, failure in fold_results:
                    if result is not None:
                        record(digest, result)
                        counts['rnafold' if result['method'] == 'rnafold_mfe' else 'cached'] += 1
                        continue
                    sequence = unresolved[digest]
                    directory = directories[digest]
                    message = f'RNAfold could not model this reference sequence: {failure}'
                    length_limited = (len(sequence) > MAX_RNAFOLD_LENGTH and failure ==
                                      f'RNAfold prediction is limited to {MAX_RNAFOLD_LENGTH:,} nt per RNA')
                    status = 'unavailable' if length_limited else 'failed'
                    write_status(directory, status, error=message)
                    record(digest, dict(status=status, error=message,
                                        structure_reason=message if length_limited else None,
                                        method='rnafold_mfe',
                                        source='ViennaRNA', sequence_sha256=digest,
                                        sequence_length=len(sequence),
                                        fallback_reason='No valid R2DT template model matched this sequence',
                                        r2dt_screen_version=R2DT_MATCH_VERSION))
                    counts['length_unmodeled' if length_limited else 'failed'] += 1
            finally:
                if pool is not None:
                    pool.shutdown(wait=True, cancel_futures=True)
        batch.clear()

    try:
        with temporary.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=REFERENCE_COLUMNS, delimiter='\t')
            writer.writeheader()
            records = (source_records if source_records is not None
                       else reference_records(species, route, reference_source))
            for identifier, rna_type, interval, sequence in records:
                digest = sequence_digest(sequence)
                circular = rna_type.casefold() == 'circrna'
                site_lncrna = route == 'site' and rna_type.casefold() == 'lncrna'
                cached_overlong = None
                if (not (circular or site_lncrna) and digest not in known
                        and len(sequence) > MAX_R2DT_LENGTH):
                    directory = structure_directory(runtime, '', sequence, preset=True)
                    cached_overlong = read_structure(directory, sequence, require_r2dt_screen=True)
                    if (cached_overlong and cached_overlong.get('source') == 'Rfam'
                            and digest in (ambiguous_rfam or ())):
                        invalidate_rfam_structure(directory, sequence)
                        cached_overlong = None
                ambiguous_reason = (unsupported_bases_reason(sequence)
                                    if not (circular or site_lncrna) and digest not in known else None)
                length_reason = (unsupported_length_reason(sequence)
                                 if not (circular or site_lncrna) and digest not in known
                                 and cached_overlong is None else None)
                unavailable_reason = ambiguous_reason or length_reason
                writer.writerow(dict(species=species, route=route, reference_source=reference_source,
                                     rna_id=identifier, rna_type=rna_type, interval=interval,
                                     sequence_sha256=digest,
                                     structure_status=('not_applicable' if circular or site_lncrna else
                                                       'unavailable' if unavailable_reason else 'eligible'),
                                     structure_reason=(CIRCRNA_REASON if circular else SITE_LNCRNA_REASON
                                                       if site_lncrna else unavailable_reason or '')))
                counts['references'] += 1
                if circular:
                    counts['circ_rna_unmodeled'] += 1
                    if digest not in circular_seen:
                        circular_seen.add(digest)
                        record(f'circRNA:{digest}', dict(status='not_applicable',
                               error=CIRCRNA_REASON, structure_reason=CIRCRNA_REASON,
                               rna_type=rna_type, sequence_sha256=digest,
                               sequence_length=len(sequence)))
                    continue
                if site_lncrna:
                    counts['site_lncrna_unmodeled'] += 1
                    if digest not in site_lncrna_seen:
                        site_lncrna_seen.add(digest)
                        record(f'site-lncRNA:{digest}', dict(status='not_applicable',
                               error=SITE_LNCRNA_REASON, structure_reason=SITE_LNCRNA_REASON,
                               rna_type=rna_type, sequence_sha256=digest,
                               sequence_length=len(sequence)))
                    continue
                if unavailable_reason:
                    counts['ambiguous_unmodeled' if ambiguous_reason else 'length_unmodeled'] += 1
                    if digest not in seen:
                        seen.add(digest)
                        record(digest, dict(status='unavailable', error=unavailable_reason,
                                            structure_reason=unavailable_reason,
                                            sequence_sha256=digest, sequence_length=len(sequence)))
                    continue
                if digest not in seen:
                    seen.add(digest)
                    counts['unique'] += 1
                    directory = structure_directory(runtime, '', sequence, preset=True)
                    cached = cached_overlong or read_structure(directory, sequence,
                                                              require_r2dt_screen=True)
                    if (cached and cached.get('source') == 'Rfam'
                            and digest in (ambiguous_rfam or ())):
                        invalidate_rfam_structure(directory, sequence)
                        cached = None
                    curated = known.get(digest)
                    keep_rnacentral = (cached is not None and
                                       cached.get('method') == 'curated_structure' and
                                       cached.get('source') == 'RNAcentral' and
                                       (curated is None or curated[1] == 'Rfam'))
                    if curated and not keep_rnacentral and (cached is None or
                            (cached.get('source'), cached.get('source_accession'),
                             cached.get('dot_bracket')) != (curated[1], curated[2], curated[0])):
                        batch[digest] = sequence
                    elif cached:
                        record(digest, cached)
                        counts['cached'] += 1
                    else:
                        batch[digest] = sequence
                    if len(batch) >= batch_size:
                        flush()
                if limit is not None and counts['references'] >= limit:
                    break
            flush()
        temporary.replace(final)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return counts
