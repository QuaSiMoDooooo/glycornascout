# Purpose: Reuse parsed task result tables without duplicating result files
# Created: 2026-11-22
# Creator: Quasimodo
# Last modified: 2026-11-22
"""Process-local indexes for completed result tables.

The result files remain the source of truth.  A size/mtime signature is part of
the cache key, so a worker refresh or a result replacement automatically builds
an index for the new contents.  Keeping this cache in memory avoids creating a
second, large on-disk copy of candidates/evidence tables.
"""
from __future__ import annotations

import csv
import fcntl
import io
import json
import os
import tempfile
from array import array
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from threading import Lock


LARGE_RESULT_BYTES = 32 * 1024 * 1024


def _signature(path: Path) -> tuple[str, int, int, int, int]:
    stat = path.stat()
    return str(path.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ino, stat.st_ctime_ns


def _read(path: Path) -> tuple[dict[str, str], ...]:
    with path.open(encoding='utf-8', newline='') as handle:
        return tuple(csv.DictReader(handle, delimiter='\t'))


_INDEX_LOCKS = tuple(Lock() for _ in range(16))


@lru_cache(maxsize=2)
def _build_evidence(evidence_signature):
    evidence = _read(Path(evidence_signature[0]))
    positions = defaultdict(list)
    for position, row in enumerate(evidence):
        positions[row.get('candidate_id', '')].append(position)
    return {
        'evidence': evidence,
        'evidence_by_candidate': {key: tuple(value) for key, value in positions.items()},
    }


@lru_cache(maxsize=8)
def _build_candidates(candidate_signature):
    candidates = _read(Path(candidate_signature[0]))
    by_candidate = defaultdict(list)
    by_rna = defaultdict(list)
    for row in candidates:
        by_candidate[row.get('candidate_id', '')].append(row)
        by_rna[row.get('rna_id', '')].append(row)
    return {
        'candidates': candidates,
        'evidence': (),
        'by_candidate': {key: tuple(value) for key, value in by_candidate.items()},
        'by_rna': {key: tuple(value) for key, value in by_rna.items()},
        'evidence_by_candidate': {},
    }


def projected_rows(path, fields):
    """Stream selected columns without materializing unused fields or raw result tables."""
    with Path(path).open(encoding='utf-8', newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        columns = {name: index for index, name in enumerate(next(reader, ()))}
        fields = [(name, columns[name]) for name in fields if name in columns]
        for row in reader:
            if row:
                yield {name: row[index] for name, index in fields if index < len(row)}


def _count_demo_rows(signature, include_sites):
    identities, sites = set(), set()
    for row in projected_rows(signature[0], ('rna_id', 'candidate_id', 'locus') if include_sites
                              else ('rna_id', 'candidate_id')):
        if identity := row.get('rna_id') or row.get('candidate_id'):
            identities.add(identity)
        if include_sites and row.get('locus'):
            sites.add(row['locus'])
    return len(identities), len(sites) if include_sites else None


def saved_summary(path, key, build):
    """Cache a small derived summary; read-only result directories still work."""
    path = Path(path)
    key = json.loads(json.dumps(key))
    missing = object()

    def read():
        try:
            saved = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            return missing
        if isinstance(saved, dict) and saved.get('schema') == 1 and saved.get('key') == key:
            return saved.get('data', missing)
        return missing

    data = read()
    if data is not missing:
        return data
    try:
        lock = path.with_suffix('.lock').open('a')
    except OSError:
        return build()
    with lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        data = read()
        if data is not missing:
            return data
        data = build()
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                             delete=False) as stream:
                temporary = Path(stream.name)
                json.dump(dict(schema=1, key=key, data=data), stream, ensure_ascii=False,
                          separators=(',', ':'))
            os.replace(temporary, path)
        except OSError:
            # Optional cache writes must not prevent the result from being displayed.
            pass
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
        return data


@lru_cache(maxsize=32)
def _demo_counts(signature, include_sites):
    if signature[1] < LARGE_RESULT_BYTES:
        return _count_demo_rows(signature, include_sites)
    cache = Path(signature[0]).with_name('demo-candidate-counts-cache.json')
    return saved_summary(cache, (signature, include_sites), lambda: _count_demo_rows(signature, include_sites))


def demo_counts(path, include_sites):
    signature = _signature(Path(path))
    with _INDEX_LOCKS[hash(signature[0]) % len(_INDEX_LOCKS)]:
        return _demo_counts(signature, include_sites)


def load_evidence(evidence_path):
    signature = _signature(Path(evidence_path))
    with _INDEX_LOCKS[hash(signature[0]) % len(_INDEX_LOCKS)]:
        return _build_evidence(signature)


def load_candidates(candidate_path):
    """Load small candidate tables without reading the evidence table."""
    signature = _signature(Path(candidate_path))
    with _INDEX_LOCKS[hash(signature[0]) % len(_INDEX_LOCKS)]:
        return _build_candidates(signature)


@dataclass
class _TableOffsets:
    columns: list[str]
    starts: array
    ends: array
    by_field: dict[str, dict[str, array]]


@lru_cache(maxsize=4)
def _table_offsets(signature, fields):
    """Index record offsets, including quoted TSV fields with newlines."""
    starts, ends = array('Q'), array('Q')
    by_field = {name: defaultdict(lambda: array('Q')) for name in fields}
    with Path(signature[0]).open('rb') as stream:
        reader = csv.reader((line.decode('utf-8') for line in stream), delimiter='\t')
        columns = next(reader, [])
        positions = {name: columns.index(name) for name in fields if name in columns}
        start = stream.tell()
        for row in reader:
            end = stream.tell()
            if row:
                for name, column in positions.items():
                    if column < len(row):
                        by_field[name][row[column]].append(len(starts))
                starts.append(start)
                ends.append(end)
            start = end
    if _signature(Path(signature[0])) != signature:
        raise ValueError('Result table changed during indexing')
    return _TableOffsets(columns, starts, ends, by_field)


def _large_index(signature, fields):
    with _INDEX_LOCKS[hash(signature[0]) % len(_INDEX_LOCKS)]:
        return _table_offsets(signature, fields)


def _read_positions(signature, index, positions):
    path = Path(signature[0])
    with path.open('rb') as stream:
        for position in positions:
            start, end = index.starts[position], index.ends[position]
            stream.seek(start)
            lines = io.StringIO(stream.read(end - start).decode('utf-8'), newline='')
            yield next(csv.DictReader(lines, fieldnames=index.columns, delimiter='\t'))
    if _signature(path) != signature:
        raise ValueError('Result table changed during lookup')


def candidate_page(path, offset, limit, query):
    signature = _signature(path)
    if signature[1] < LARGE_RESULT_BYTES:
        rows = load_candidates(path)['candidates']
        if query:
            rows = [row for row in rows if query in ' '.join(str(v) for v in row.values()).casefold()]
        return rows[offset:offset + limit], len(rows)
    if not query:
        index = _large_index(signature, ('candidate_id', 'rna_id'))
        positions = range(offset, min(offset + limit, len(index.starts)))
        return tuple(_read_positions(signature, index, positions)), len(index.starts)
    selected, total = [], 0
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if query in ' '.join(str(v) for v in row.values()).casefold():
                if offset <= total < offset + limit:
                    selected.append(row)
                total += 1
    return selected, total


def candidate_rows(path, *, rna_id=None, candidate_id=None):
    """Return the requested candidate records in their original order."""
    signature = _signature(path)
    field, value = ('rna_id', rna_id) if rna_id is not None else ('candidate_id', candidate_id)
    if signature[1] < LARGE_RESULT_BYTES:
        key = 'by_rna' if rna_id is not None else 'by_candidate'
        return load_candidates(path)[key].get(value, ())
    index = _large_index(signature, ('candidate_id', 'rna_id'))
    return tuple(_read_positions(signature, index, index.by_field[field].get(value, ())))


def evidence_rows(path, candidate_ids):
    """Return the original evidence rows for the requested candidate IDs."""
    if not candidate_ids:
        return ()
    signature = _signature(path)
    if signature[1] < LARGE_RESULT_BYTES:
        index = load_evidence(path)
        positions = sorted(pos for cid in candidate_ids for pos in index['evidence_by_candidate'].get(cid, ()))
        return tuple(index['evidence'][pos] for pos in positions)
    index = _large_index(signature, ('candidate_id',))
    positions = sorted(pos for cid in candidate_ids for pos in index.by_field['candidate_id'].get(cid, ()))
    return tuple(_read_positions(signature, index, positions))


@lru_cache(maxsize=2)
def _rna_sites_index(signature):
    path = Path(signature[0])
    by_rna = defaultdict(list)
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row.get('branch') == 'ncRNA':
                by_rna[row.get('RNAname', '')].append(row)
    return {key: tuple(rows) for key, rows in by_rna.items()}


def rna_site_rows(path, rna_id):
    """Return ncRNA site rows for one RNA from a bounded, stat-invalidated cache."""
    return _rna_sites_index(_signature(Path(path))).get(rna_id, ())


def clear_cache():
    """Clear parsed result indexes after a process-level maintenance action."""
    _build_evidence.cache_clear()
    _build_candidates.cache_clear()
    _rna_sites_index.cache_clear()
    _table_offsets.cache_clear()
