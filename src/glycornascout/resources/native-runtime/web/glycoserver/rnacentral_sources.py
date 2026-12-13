"""Combine official RNAcentral response pages without changing RNA records."""
from __future__ import annotations

from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import tempfile
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit
import zlib

from .source_compiler import source_contract as contract

NAME = 'RNAcentral.json.gz'
DESCRIPTION = ('RNAcentral annotations for RNA classification, source and QC checks, '
               'representative selection and rPAL family assignment. '
               'All response pages for the selected species are merged without changing RNA records.')
FIELDS = ('description,rna_type,so_rna_type_name,length,expert_db,qc_warning,'
          'qc_warning_found,md5,gene,product,rfam_id,n_xrefs,organelle,active')


def metadata_sources(files):
    return [(item, path) for item, path in files
            if item.get('role') in {'rnacentral_metadata', 'rnacentral-metadata-pages'}
            and path.suffix == '.json']


def source_url(species):
    original = next(row['source_url'] for row in contract.requirements('rpal', species)
                    if row['source_id'] == 'rnacentral-metadata-pages')
    parts = urlsplit(original)
    query = dict(parse_qsl(parts.query))
    query['fields'] = FIELDS
    return urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(query), ''))


def signature(sources):
    return tuple((str(path), item['sha256'], path.stat().st_size, path.stat().st_mtime_ns)
                 for item, path in sources)


def json_chunks(sources):
    """Read one page at a time, retaining each field value and record order."""
    total = None
    seen = set()
    count = 0
    for path, checksum, _, _ in sources:
        data = Path(path).read_bytes()
        if hashlib.sha256(data).hexdigest() != checksum:
            raise ValueError('Original RNAcentral response changed: '+Path(path).name)
        page = json.loads(data)
        if not isinstance(page, dict) or not isinstance(page.get('entries'), list):
            raise ValueError('RNAcentral source is not a response page: '+Path(path).name)
        found = page.get('hitCount')
        if isinstance(found, bool) or not isinstance(found, int) or found < 1:
            raise ValueError('RNAcentral response has an invalid hitCount: '+Path(path).name)
        if total is None:
            total = found
            yield ('{"hitCount":'+str(total)+',"entries":[').encode('utf-8')
        elif found != total:
            raise ValueError('RNAcentral metadata membership changed during pagination')
        encoded = []
        for record in page['entries']:
            identity = record.get('id') if isinstance(record, dict) else None
            if not isinstance(identity, str) or identity in seen:
                raise ValueError('RNAcentral response contains a missing or duplicate RNA ID')
            seen.add(identity)
            encoded.append(json.dumps(record, ensure_ascii=False, separators=(',', ':')))
        if encoded:
            yield ((',' if count else '')+','.join(encoded)).encode('utf-8')
            count += len(encoded)
    if total is None or count != total:
        raise ValueError('RNAcentral metadata pagination is incomplete')
    yield b']}\n'


class _Counter(io.RawIOBase):
    def __init__(self):
        super().__init__()
        self.count = 0

    def writable(self):
        return True

    def write(self, data):
        self.count += len(data)
        return len(data)


def write_combined(sources, output):
    """Write deterministic standard gzip containing a single JSON document."""
    with gzip.GzipFile(filename='', mode='wb', fileobj=output, mtime=0, compresslevel=6) as zipped:
        for chunk in json_chunks(sources):
            zipped.write(chunk)


@lru_cache(maxsize=32)
def compressed_size(sources):
    # Cache a byte count only; merged database contents never persist here.
    counter = _Counter()
    write_combined(sources, counter)
    return counter.count


def open_combined(sources, directory):
    """Create a seekable, unlinked request-local download for HTTP Range support."""
    Path(directory).mkdir(parents=True, exist_ok=True)
    output = tempfile.TemporaryFile(prefix='rnacentral-', dir=directory)
    try:
        write_combined(sources, output)
        size = output.tell()
        output.seek(0)
        return output, size
    except Exception:
        output.close()
        raise


def expand(path, directory):
    """Restore one response document for the existing offline metadata parser."""
    target = Path(directory)/'RNAcentral.json'
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        with gzip.open(path, 'rb') as source, target.open('xb') as output:
            shutil.copyfileobj(source, output, 1024*1024)
    except (OSError, EOFError, zlib.error) as error:
        target.unlink(missing_ok=True)
        raise ValueError('Cannot decompress RNAcentral.json.gz: '+str(error)) from error
    return [target]
