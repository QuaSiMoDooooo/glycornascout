# Purpose: Look up exact sequences in the published shared RNA structure catalog
# Created: 2026-12-06
# Creator: Quasimodo
# Last modified: 2026-12-06
"""Read the audited structure scope without creating or updating models."""
from contextlib import closing
from functools import lru_cache
import json
from pathlib import Path
import re
import sqlite3

from flask import current_app

from .structures import read_structure, sequence_digest, structure_directory
from .workflow import sha256


def _identity(path):
    stat = path.stat()
    return path, stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@lru_cache(maxsize=4)
def _manifest(signature):
    return json.loads(signature[0].read_text(encoding='utf-8'))


@lru_cache(maxsize=4)
def _verified(signature, expected):
    return sha256(signature[0]) == expected and _identity(signature[0]) == signature


@lru_cache(maxsize=4)
def _excluded_types(signature):
    policy = _manifest(signature)
    return {_type(value) for key in ('excluded_existing_topology', 'excluded_transcript_or_nonfunctional')
            for value in policy[key]} | {'mrna', 'codingrna'}


def _type(value):
    return re.sub(r'[\s_-]+', '', value.casefold())


def lookup(sequence, rna_type):
    """Return a validated model and its layout path for an in-scope completed sequence."""
    if not sequence:
        return None, None
    try:
        types = Path(current_app.config['STRUCTURE_DISPLAY_POLICY'])
        if _type(rna_type) in _excluded_types(_identity(types)):
            return None, None
        manifest = _manifest(_identity(Path(current_app.config['STRUCTURE_UNAVAILABLE_MANIFEST'])))
        digest = sequence_digest(sequence)
        index = Path(manifest['source_queue']).resolve(strict=True)
        if not _verified(_identity(index), manifest['source_queue_sha256']):
            return None, None
        with closing(sqlite3.connect(f'{index.as_uri()}?mode=ro&immutable=1', uri=True)) as db:
            item = db.execute("SELECT length FROM items WHERE digest=? AND status='completed'",
                              (digest,)).fetchone()
        if not item or item[0] != len(sequence):
            return None, None
        directory = structure_directory(current_app.config['RUNTIME'], '', sequence, preset=True)
        return read_structure(directory, sequence, require_r2dt_screen=True), directory / 'layout.json'
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error):
        current_app.logger.warning('The published RNA structure catalog could not be read', exc_info=True)
        return None, None
