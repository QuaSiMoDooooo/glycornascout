"""Seekable upload-ready ZIPs over immutable original source files."""
from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import stat
import struct
import tempfile
import zipfile
import zlib

from . import rfam_sources, rnacentral_sources, source_zip


@dataclass(frozen=True)
class Member:
    name: str
    sources: tuple
    size: int
    generated: bool = False


def members(pid, species, originals):
    """Use exactly the current Analyze ZIP contract, including combined sources."""
    result = []
    for row in source_zip.requirements(pid, species):
        identifier = row['source_id']
        if identifier == 'rfam-family-fastas':
            files = rfam_sources.family_sources(originals)
        elif identifier == 'rnacentral-metadata-pages':
            files = rnacentral_sources.metadata_sources(originals)
        else:
            files = [(item, path) for item, path in originals if item['role'] == identifier]
        if not files or (identifier not in {'rfam-family-fastas', 'rnacentral-metadata-pages'} and len(files) != 1):
            raise ValueError('Missing or ambiguous reference source: '+row['name'])
        signatures = tuple((str(path), item.get('sha256'), path.stat().st_size,
                            path.stat().st_mtime_ns) for item, path in files)
        generated = identifier == 'rnacentral-metadata-pages'
        size = (rnacentral_sources.compressed_size(signatures) if generated
                else sum(item[2] for item in signatures))
        if len(row['names']) != 1:
            raise ValueError('Reference ZIP requires one filename per source: '+row['name'])
        result.append(Member(row['names'][0], signatures, size, generated))
    if len({m.name.casefold() for m in result}) != len(result):
        raise ValueError('Reference ZIP contains conflicting filenames')
    return result


def filename(pid, species):
    from .workflow_identity import demo_job_id
    return f'{demo_job_id(pid)}-{species}-reference.zip'


def _central(info):
    """PKWARE central record; ZIP64 follows the standard-library size threshold."""
    size64 = info.file_size > zipfile.ZIP64_LIMIT
    offset64 = info.header_offset > zipfile.ZIP64_LIMIT
    values = ([info.file_size, info.compress_size] if size64 else [])
    if offset64:
        values.append(info.header_offset)
    extra = struct.pack('<HH'+'Q'*len(values), 1, 8*len(values), *values) if values else b''
    name = info.filename.encode('ascii')
    version = 45 if values else 20
    return struct.pack('<4s6H3I5H2I', b'PK\x01\x02', (3 << 8)|version, version,
        0, 0, 0, 33, info.CRC,
        0xffffffff if size64 else info.compress_size,
        0xffffffff if size64 else info.file_size,
        len(name), len(extra), 0, 0, 0, info.external_attr,
        0xffffffff if offset64 else info.header_offset)+name+extra


def _footer(count, size, offset):
    output = b''
    if count >= 65535 or max(size, offset) > zipfile.ZIP64_LIMIT:
        output += struct.pack('<4sQ2H2I4Q', b'PK\x06\x06', 44, 45, 45, 0, 0,
                              count, count, size, offset)
        output += struct.pack('<4sIQI', b'PK\x06\x07', 0, offset+size, 1)
    output += struct.pack('<4s4H2IH', b'PK\x05\x06', 0, 0, min(count, 65535),
                          min(count, 65535), min(size, 0xffffffff), min(offset, 0xffffffff), 0)
    return output


def layout(selected, checksums=None):
    """Return small headers and member slots; payload bytes remain at source paths."""
    offset = 0
    parts = []
    central = []
    for index, member in enumerate(selected):
        info = zipfile.ZipInfo(member.name, date_time=(1980, 1, 1, 0, 0, 0))
        info.create_system = 3
        info.external_attr = (stat.S_IFREG | 0o644) << 16
        info.CRC = checksums[index] if checksums is not None else 0
        info.file_size = info.compress_size = member.size
        info.header_offset = offset
        header = info.FileHeader(zip64=member.size > zipfile.ZIP64_LIMIT)
        parts.extend([header, member])
        offset += len(header)+member.size
        central.append(_central(info))
    directory = b''.join(central)
    ending = directory+_footer(len(selected), len(directory), offset)
    parts.append(ending)
    return parts, offset+len(ending)


def describe(pid, species, originals):
    selected = members(pid, species, originals)
    return dict(url=f'/api/downloads/unified/{pid}/{species}/reference.zip',
                name=filename(pid, species), bytes=layout(selected)[1], resumable=True)


@lru_cache(maxsize=512)
def source_digest(signatures, directory):
    """Cache CRC/SHA numbers, never source bytes; verify frozen sources on first scan."""
    key = hashlib.sha256(json.dumps(signatures, separators=(',', ':')).encode()).hexdigest()
    directory = Path(directory)
    cache = directory/(key+'.json')
    if cache.is_file():
        saved = json.loads(cache.read_text())
        if saved.get('signature') == [list(value) for value in signatures]:
            return saved['crc32'], saved['sha256']
    crc = 0
    digest = hashlib.sha256()
    for path, expected, size, modified in signatures:
        path = Path(path)
        before = path.stat()
        if (before.st_size, before.st_mtime_ns) != (size, modified):
            raise ValueError('Reference source changed: '+path.name)
        source_digest = hashlib.sha256()
        with path.open('rb') as source:
            while chunk := source.read(1024*1024):
                crc = zlib.crc32(chunk, crc)
                digest.update(chunk)
                source_digest.update(chunk)
        after = path.stat()
        if (after.st_size, after.st_mtime_ns, after.st_ino) != (size, modified, before.st_ino):
            raise ValueError('Reference source changed: '+path.name)
        if expected and source_digest.hexdigest() != expected:
            raise ValueError('Reference source checksum mismatch: '+path.name)
    result = crc, digest.hexdigest()
    directory.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile('w', dir=directory, delete=False) as out:
            temporary = Path(out.name)
            json.dump(dict(signature=signatures, crc32=crc, sha256=result[1]), out)
        temporary.replace(cache)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return result


class ArchiveReader(io.RawIOBase):
    """Seek across ZIP headers, existing source files and small generated annotations."""
    def __init__(self, selected, cache_directory):
        super().__init__()
        self.handle = None
        self.index = None
        payloads = []
        checksums = []
        for member in selected:
            if member.generated:
                buffer = io.BytesIO()
                rnacentral_sources.write_combined(member.sources, buffer)
                data = buffer.getvalue()
                if len(data) != member.size:
                    raise ValueError('RNAcentral compressed size changed')
                checksums.append(zlib.crc32(data))
                payloads.append([data])
            else:
                checksums.append(source_digest(member.sources, str(cache_directory))[0])
                payloads.append(list(member.sources))
        parts, self.size = layout(selected, checksums)
        self.parts = []
        payload_index = 0
        for part in parts:
            if isinstance(part, Member):
                self.parts.extend(payloads[payload_index])
                payload_index += 1
            else:
                self.parts.append(part)
        self.offsets = [0]
        for part in self.parts:
            self.offsets.append(self.offsets[-1]+(len(part) if isinstance(part, bytes) else part[2]))
        assert self.offsets[-1] == self.size
        self.position = 0
        self.handle = None
        self.index = None

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        target = offset if whence == io.SEEK_SET else self.position+offset if whence == io.SEEK_CUR else self.size+offset if whence == io.SEEK_END else -1
        if self.closed or target < 0:
            raise ValueError('Invalid reference ZIP seek')
        self.position = target
        return target

    def read(self, size=-1):
        if self.closed:
            raise ValueError('Read from closed reference ZIP')
        remaining = max(0, self.size-self.position)
        if size >= 0:
            remaining = min(size, remaining)
        result = []
        while remaining:
            index = bisect_right(self.offsets, self.position)-1
            part = self.parts[index]
            offset = self.position-self.offsets[index]
            length = min(remaining, self.offsets[index+1]-self.position)
            if isinstance(part, bytes):
                chunk = part[offset:offset+length]
            else:
                if self.index != index:
                    if self.handle is not None:
                        self.handle.close()
                    path, _, total, modified = part
                    actual = Path(path).stat()
                    if (actual.st_size, actual.st_mtime_ns) != (total, modified):
                        raise ValueError('Reference source changed during download: '+Path(path).name)
                    self.handle = Path(path).open('rb')
                    self.index = index
                self.handle.seek(offset)
                chunk = self.handle.read(length)
                if len(chunk) != length:
                    raise OSError('Truncated reference source during download')
            result.append(chunk)
            self.position += len(chunk)
            remaining -= len(chunk)
        return b''.join(result)

    def close(self):
        if self.handle is not None:
            self.handle.close()
        super().close()
