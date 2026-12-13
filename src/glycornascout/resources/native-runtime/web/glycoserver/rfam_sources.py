"""Lossless Rfam family gzip transport and public family descriptions."""
from __future__ import annotations

from bisect import bisect_right
from contextlib import nullcontext
import io
from pathlib import Path
import re
import struct
import zlib

from .source_compiler import source_contract as contract

DIRECTORY_URL = 'https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/fasta_files/'
NAME = 'Rfam.fa.gz'
DESCRIPTION = ('Complete Rfam family sequences for snoRNA and tRNA reference construction. '
               'The server selects records for the chosen species and preserves family assignments.')


def family_details(pid, species):
    identities = contract.input_groups(pid, species).get('rfam', [])
    descriptions = contract.config('rfam-family-descriptions.json')['families']
    result = []
    for identifier in identities:
        if identifier.startswith('rfam-RF'):
            accession = identifier.removeprefix('rfam-')
            item = descriptions[accession]
            types = [part.strip() for part in item['source_type'].split(';') if part.strip()]
            subtype = next((part for part in types if part in {'CD-box', 'HACA-box'}), None)
            label = item['rna_type'] + (' (' + subtype + ')' if subtype else '')
            result.append(dict(accession=accession, filename=accession+'.fa.gz',
                               name=item['name'], rna_type=label))
    return result


def family_sources(files):
    return [(item, path) for item, path in files if re.fullmatch(r'rfam-RF[0-9]{5}', item.get('role', ''))]


class ConcatenatedReader(io.RawIOBase):
    """Seek over existing gzip files without materializing another database copy."""
    def __init__(self, paths):
        super().__init__()
        self.paths = [Path(path) for path in paths]
        self.offsets = [0]
        for path in self.paths:
            self.offsets.append(self.offsets[-1] + path.stat().st_size)
        self.position = 0
        self.handle = None
        self.index = None

    @property
    def size(self):
        return self.offsets[-1]

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            target = offset
        elif whence == io.SEEK_CUR:
            target = self.position+offset
        elif whence == io.SEEK_END:
            target = self.size+offset
        else:
            raise ValueError('Invalid concatenated-file seek mode')
        if target < 0:
            raise ValueError('Invalid concatenated-file seek')
        self.position = target
        return target

    def read(self, size=-1):
        if self.closed:
            raise ValueError('Read from closed Rfam download')
        remaining = max(0, self.size-self.position) if size < 0 else min(size, max(0, self.size-self.position))
        chunks = []
        while remaining:
            index = bisect_right(self.offsets, self.position)-1
            if self.index != index:
                if self.handle is not None:
                    self.handle.close()
                self.handle = self.paths[index].open('rb')
                self.index = index
            self.handle.seek(self.position-self.offsets[index])
            data = self.handle.read(min(remaining, self.offsets[index+1]-self.position))
            if not data:
                raise OSError('An original Rfam file changed during download')
            chunks.append(data)
            self.position += len(data)
            remaining -= len(data)
        return b''.join(chunks)

    def close(self):
        if self.handle is not None:
            self.handle.close()
        super().close()


def _member_name(source):
    start = source.tell()
    header = source.read(10)
    if len(header) != 10 or header[:3] != b'\x1f\x8b\x08' or header[3] & 0xe0:
        raise ValueError('Rfam.fa.gz contains an invalid gzip member header')
    flags = header[3]
    if flags & 4:
        length = source.read(2)
        if len(length) != 2:
            raise ValueError('Rfam.fa.gz contains a truncated gzip extra field')
        size = struct.unpack('<H', length)[0]
        if len(source.read(size)) != size:
            raise ValueError('Rfam.fa.gz contains a truncated gzip extra field')
    filename = b''
    for flag in (8, 16):
        if flags & flag:
            value = bytearray()
            while True:
                char = source.read(1)
                if not char or len(value) > 65536:
                    raise ValueError('Rfam.fa.gz contains a truncated or oversized gzip header')
                if char == b'\0':
                    break
                value.extend(char)
            if flag == 8:
                filename = bytes(value)
    source.seek(start)
    try:
        name = filename.decode('ascii')
    except UnicodeDecodeError as error:
        raise ValueError('Rfam.fa.gz contains a nonstandard family filename') from error
    if not re.fullmatch(r'RF[0-9]{5}\.fa', name):
        raise ValueError('Create Rfam.fa.gz by concatenating the listed official .fa.gz files without decompressing them; each gzip member must retain its RFxxxxx.fa filename')
    return name+'.gz'


def split_families(path, directory, expected):
    """Restore exact compressed bytes, validating gzip CRC and family membership.

    The gzip member filename carries the family identity; FASTA headers alone do
    not. Output goes only into the worker's disposable source directory.
    """
    expected = list(expected)
    wanted = set(expected)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    found = {}
    with (nullcontext(path) if hasattr(path, 'read') else Path(path).open('rb')) as source:
        while True:
            start = source.tell()
            if not source.read(1):
                break
            source.seek(start)
            name = _member_name(source)
            if name not in wanted:
                raise ValueError('Unexpected Rfam family in Rfam.fa.gz: '+name)
            if name in found:
                raise ValueError('Duplicate Rfam family in Rfam.fa.gz: '+name)
            target = directory/name
            decoder = zlib.decompressobj(31)
            try:
                with target.open('xb') as out:
                    pending = b''
                    while not decoder.eof:
                        chunk = pending or source.read(256*1024)
                        if not chunk:
                            raise ValueError('Truncated Rfam gzip family: '+name)
                        decoder.decompress(chunk, 1024*1024)
                        trailing = decoder.unused_data if decoder.eof else decoder.unconsumed_tail
                        consumed = len(chunk)-len(trailing)
                        out.write(chunk[:consumed])
                        pending = trailing
                    if pending:
                        source.seek(-len(pending), io.SEEK_CUR)
            except zlib.error as error:
                raise ValueError('Invalid Rfam gzip data or CRC in '+name+': '+str(error)) from error
            found[name] = target
    missing = wanted-set(found)
    if missing:
        raise ValueError('Missing Rfam families in Rfam.fa.gz: '+', '.join(sorted(missing)))
    return [found[name] for name in expected]
