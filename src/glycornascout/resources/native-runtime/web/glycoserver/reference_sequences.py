# Purpose: Read actual RNA sequences from a task's declared unified reference sources
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-22
"""Keep transcript, exact-sequence, gene and site units explicit for structure input."""
from __future__ import annotations

from collections import defaultdict
from contextlib import nullcontext
from functools import lru_cache
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
from threading import Lock
import sys
import tempfile

import pysam
import yaml

SNAPSHOT = 'unified-2026-11-07-v1'
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
_GENE_ID = re.compile(rb'(?:^|;\s*)gene_id "([^"]+)"')
_SHA_LOCKS = tuple(Lock() for _ in range(16))


def _stat_version(path):
    version = Path(path).stat()
    return version.st_dev, version.st_ino, version.st_size, version.st_mtime_ns, version.st_ctime_ns


def normal(sequence):
    sequence = ''.join(sequence.split()).upper().replace('U', 'T')
    if not sequence or re.search('[^ACGTRYSWKMBDHVN]', sequence):
        raise ValueError('Selected RNA reference has an empty or invalid sequence')
    return sequence


def text(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def table(path):
    csv.field_size_limit(64*1024*1024)
    with text(path) as stream:
        yield from csv.DictReader(stream, delimiter='\t')


@lru_cache(maxsize=128)
def _sha(path, version):
    with Path(path).open('rb') as stream:
        value = hashlib.file_digest(stream, 'sha256').hexdigest()
    if _stat_version(path) != version:
        raise ValueError('Selected RNA sequence source changed during verification')
    return value


def sha(path):
    path = Path(path).resolve()
    with _SHA_LOCKS[hash(path) % len(_SHA_LOCKS)]:
        return _sha(str(path), _stat_version(path))


def _fasta_index(path, cache, source_sha):
    """Build a task-local FAI once so repeated detail requests are random access."""
    path = Path(path)
    if cache is None or path.name.endswith('.gz'):
        return None
    directory = Path(cache) / 'fasta-index' / source_sha
    directory.mkdir(parents=True, exist_ok=True)
    index = directory / 'source.fai'
    with (directory / 'index.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not index.is_file():
            temporary = None
            try:
                with tempfile.NamedTemporaryFile(dir=directory, suffix='.fai', delete=False) as stream:
                    temporary = Path(stream.name)
                samtools = shutil.which('samtools') or str(Path(sys.executable).with_name('samtools'))
                subprocess.run([samtools, 'faidx', '--fai-idx', str(temporary), str(path)],
                               check=True, capture_output=True, text=True)
                os.replace(temporary, index)
            finally:
                if temporary is not None:
                    temporary.unlink(missing_ok=True)
    return index


def fasta(path, wanted, *, cache=None, source_sha=''):
    """Resolve requested FASTA identities with a reusable task-local index."""
    wanted = set(wanted)
    index = _fasta_index(path, cache, source_sha) if source_sha else None
    if index is not None:
        with pysam.FastaFile(str(path), filepath_index=str(index)) as stream:
            found = {}
            for identity in wanted:
                try:
                    found[identity] = normal(stream.fetch(identity))
                except KeyError:
                    continue
        missing = wanted - set(found)
        if missing:
            raise ValueError('Selected RNA FASTA omits an exact reference identity: '+sorted(missing)[0])
        return found
    found = {}
    identity, chunks = None, []
    def emit():
        if identity in wanted:
            if identity in found:
                raise ValueError('Duplicate selected RNA FASTA identity: '+identity)
            found[identity] = normal(''.join(chunks))
    with text(path) as stream:
        for line in stream:
            if line.startswith('>'):
                emit()
                fields = line[1:].split()
                if not fields:
                    raise ValueError('Selected RNA FASTA has an empty identity')
                identity, chunks = fields[0], []
            elif identity in wanted:
                chunks.append(line.strip())
        emit()
    missing = wanted-set(found)
    if missing:
        raise ValueError('Selected RNA FASTA omits an exact reference identity: '+sorted(missing)[0])
    return found


def context(sequence, reference_id, basis, *, chrom='', strand='', exons=(), roles=()):
    sequence = normal(sequence)
    return dict(sequence=sequence, reference_id=reference_id, sequence_basis=basis,
                source='Selected reference '+basis+': '+reference_id,
                sequence_sha256=hashlib.sha256(sequence.encode('ascii')).hexdigest(),
                chrom=chrom, strand=strand, exons=list(exons), source_roles=list(roles))


def checked(context, length, checksum):
    if len(context['sequence']) != int(length) or context['sequence_sha256'] != checksum:
        raise ValueError('Selected RNA sequence differs from its source annotation length/SHA')
    return context


def genome_sequence(path, chrom, strand, exons, index=None, reader=None):
    """Extract supplied exon intervals only; never search or rename chromosomes."""
    exons = sorted(set(tuple(map(int, block)) for block in exons))
    if (strand not in {'+', '-'} or not exons or any(a < 0 or b <= a for a,b in exons)
            or any(a[1] > b[0] for a,b in zip(exons, exons[1:]))):
        raise ValueError('Selected RNA reference has invalid exon geometry')
    # FastaFile may otherwise create an index beside an immutable source file.
    index = Path(index or str(path)+'.fai')
    if not index.is_file():
        raise ValueError('Selected genome lacks its local FASTA index for sequence extraction')
    with (nullcontext(reader) if reader is not None else pysam.FastaFile(str(path), filepath_index=str(index))) as genome:
        if chrom not in genome.references or exons[-1][1] > genome.get_reference_length(chrom):
            raise ValueError('Selected RNA exon leaves its declared genome')
        sequence = ''.join(genome.fetch(chrom, a, b) for a,b in exons)
    sequence = normal(sequence)
    return sequence.translate(COMPLEMENT)[::-1] if strand == '-' else sequence


def _gene_offsets(path, expected, version):
    """Build compact byte ranges and verify the selected GTF in a single pass."""
    ranges = defaultdict(list)
    digest = hashlib.sha256()
    previous_gene = None
    start = end = position = 0
    with Path(path).open('rb') as stream:
        for line in stream:
            digest.update(line)
            position += len(line)
            if line.startswith(b'#') or not line.strip():
                continue
            values = line.split(b'\t', 8)
            if len(values) != 9:
                raise ValueError('Selected gene reference requires a nine-column GTF')
            if values[2] not in (b'transcript', b'exon'):
                continue
            match = _GENE_ID.search(values[8])
            if not match:
                continue
            gene = match[1].decode('utf-8')
            if gene != previous_gene:
                if previous_gene is not None:
                    ranges[previous_gene].append((start, end))
                previous_gene, start = gene, position - len(line)
            end = position
    if previous_gene is not None:
        ranges[previous_gene].append((start, end))
    if digest.hexdigest() != expected or _stat_version(path) != version:
        raise ValueError('Selected RNA sequence source checksum mismatch: gene annotation')
    return ranges


@lru_cache(maxsize=4)
def _cached_gene_offsets(path, expected, version, index_path):
    """Reuse verified GTF offsets across requests and service restarts."""
    index_path = Path(index_path)
    index_path.parent.mkdir(parents=True, exist_ok=True)
    with index_path.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            saved = json.loads(index_path.read_text())
        except (OSError, ValueError):
            saved = {}
        if (isinstance(saved, dict) and saved.get('version') == list(version)
                and isinstance(saved.get('genes'), dict)):
            return saved['genes']
        ranges = _gene_offsets(path, expected, version)
        with tempfile.NamedTemporaryFile(mode='w', dir=index_path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            try:
                json.dump(dict(version=version, genes=ranges), stream, separators=(',', ':'))
                stream.flush()
                os.replace(temporary, index_path)
            finally:
                temporary.unlink(missing_ok=True)
        return ranges


def _gene_contexts(source, wanted, role, gene_lines=None):
    """Choose a real source transcript, never a gene span or synthetic exon union."""
    transcripts = {}
    lines = gene_lines(role, wanted) if gene_lines else text(source(role))
    with (nullcontext(lines) if gene_lines else lines) as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            values = line.rstrip('\r\n').split('\t')
            if len(values) != 9:
                raise ValueError('Selected gene reference requires a nine-column GTF')
            attrs = re.findall(r'(\S+)\s+"([^"]*)"', values[8])
            fields = dict(attrs)
            gene, transcript = fields.get('gene_id'), fields.get('transcript_id')
            if gene not in wanted or not transcript or values[2] not in {'transcript', 'exon'}:
                continue
            row = transcripts.setdefault(transcript, dict(gene=gene, chrom=values[0], strand=values[6], exons=set(), canonical=False))
            if (row['gene'],row['chrom'],row['strand']) != (gene,values[0],values[6]):
                raise ValueError('Selected transcript has conflicting source exons')
            row['canonical'] |= any(key == 'tag' and value == 'Ensembl_canonical' for key,value in attrs)
            if values[2] == 'exon':
                row['exons'].add((int(values[3])-1,int(values[4])))
    by_gene = defaultdict(list)
    for tid,row in transcripts.items():
        if row['exons']:
            by_gene[row['gene']].append((tid,row))
    result = {}
    genome,index = source('genome'),source('genome_fai')
    with pysam.FastaFile(str(genome),filepath_index=str(index)) as reader:
        for gene in wanted:
            if not by_gene[gene]:
                raise ValueError('Selected gene has no directly annotated transcript exons: '+gene)
            tid,row = min(by_gene[gene], key=lambda item:(not item[1]['canonical'],
                -sum(b-a for a,b in item[1]['exons']),item[0]))
            exons = sorted(row['exons'])
            sequence = genome_sequence(genome,row['chrom'],row['strand'],exons,index,reader)
            basis = 'representative transcript for gene '+gene+' (Ensembl canonical, then longest, then exact ID)'
            result[gene] = context(sequence,tid,basis,chrom=row['chrom'],strand=row['strand'],exons=exons,roles=('genome',role))
    return result


def sequences(pid, source, candidates, roles=(), cache=None, gene_lines=None):
    """Resolve a batch using an explicit role loader; no settings or legacy fallback."""
    candidates = list(candidates)
    if not candidates:
        return []
    identities = {row['rna_id'] for row in candidates}
    if pid == 'cell24':
        return [context(row['sequence'],row['rna_id'],'native exact candidate sequence') for row in candidates]
    if pid in {'amour','scoops','ont','rpal','vegf'}:
        path = source('transcripts')
        records = fasta(path, identities, cache=cache, source_sha=source('transcripts_sha') if cache is not None else '')
        return [context(records[row['rna_id']],row['rna_id'],'full RNA sequence',roles=('transcripts',)) for row in candidates]
    if pid in {'spcgrna','tnorna'}:
        mapping = defaultdict(list)
        for row in table(source('blast_metadata')):
            mapping[row['rna_class']+'|'+row['canonical_id']].append(row)
        mature = {name.split('|',1)[1] for name in identities if name.startswith('miRNA|')}
        mature_path = source('mature') if mature else None
        mature_sequences = (fasta(mature_path, mature, cache=cache,
                                  source_sha=source('mature_sha') if cache is not None else '') if mature else {})
        subjects = {row['subject_id'] for name in identities if not name.startswith('miRNA|') for row in mapping[name]}
        blast_path = source('blast_fasta') if subjects else None
        blast = (fasta(blast_path, subjects, cache=cache,
                       source_sha=source('blast_fasta_sha') if cache is not None else '') if subjects else {})
        result = {}
        for identity in identities:
            if identity.startswith('miRNA|'):
                result[identity] = context(mature_sequences[identity.split('|',1)[1]],identity.split('|',1)[1],
                                           'full mature miRNA sequence',roles=('mature',))
                continue
            records = mapping[identity]
            if not records:
                raise ValueError('Selected BLAST metadata omits its native class/identity: '+identity)
            values = [checked(context(blast[row['subject_id']],row['canonical_id'],'full class-specific RNA sequence',
                roles=('blast_fasta','blast_metadata')),row['length'],row['sequence_sha256']) for row in records]
            if len({row['sequence_sha256'] for row in values}) != 1:
                raise ValueError('Selected native RNA identity has conflicting source sequences')
            result[identity] = values[0]
        return [result[row['rna_id']] for row in candidates]
    if pid in {'surface','merr'}:
        result = _gene_contexts(source,identities,'gtf',gene_lines)
        return [result[row['rna_id']] for row in candidates]
    if pid == 'cell21':
        rows = defaultdict(list)
        for row in table(source('metadata')):
            if row['primary_rna_id'] in identities:
                rows[row['primary_rna_id'],row['annotation_coordinate']].append(row)
        selected = []
        for candidate in candidates:
            matches = rows[candidate['rna_id'],candidate['annotation_locus']]
            if len(matches) != 1:
                raise ValueError('Selected site RNA requires one exact annotation identity and occurrence')
            selected.append(matches[0])
        path = source('rna_fasta')
        records = fasta(path, {'RNA_'+row['sequence_sha256'] for row in selected}, cache=cache,
                        source_sha=source('rna_fasta_sha') if cache is not None else '')
        result = []
        for row in selected:
            offsets = [int(v) for v in row['block_starts'].rstrip(',').split(',')]
            sizes = [int(v) for v in row['block_sizes'].rstrip(',').split(',')]
            if len(offsets) != len(sizes) or not sizes:
                raise ValueError('Selected site RNA has invalid exon blocks')
            exons = [(int(row['start'])+a,int(row['start'])+a+b) for a,b in zip(offsets,sizes)]
            item = checked(context(records['RNA_'+row['sequence_sha256']],row['primary_rna_id'],
                'full spliced RNA sequence',chrom=row['chrom'],strand=row['strand'],exons=exons,
                roles=('metadata','rna_fasta')),row['sequence_length'],row['sequence_sha256'])
            if sum(b-a for a,b in exons) != len(item['sequence']):
                raise ValueError('Selected site RNA exon lengths differ from its full sequence')
            result.append(item)
        return result
    if pid == 'ev':
        genes = {name[5:] for name in identities if name.startswith('gene:')}
        result = {'gene:'+key:value for key,value in _gene_contexts(source,genes,'gene_annotation',gene_lines).items()} if genes else {}
        mapping = {}
        for row in table(source('feature_map')):
            key = ('miRNA:'+row['display_name'] if row['feature_class'] == 'miRNA' else
                   'rnacentral:'+row['feature_class']+'|'+row['display_name'])
            if key in identities:
                mapping[row['feature_id']] = (key,row)
        if 'rna_fasta' in roles:
            path = source('rna_fasta')
            records = fasta(path, mapping, cache=cache, source_sha=source('rna_fasta_sha') if cache is not None else '')
            for identity,(key,row) in mapping.items():
                result[key] = checked(context(records[identity],row['reference_id'],'full source RNA sequence',
                    roles=('rna_fasta','feature_map')),row['sequence_length'],row['reference_sha256'])
            if identities-set(result):raise ValueError('Selected EV source lacks a candidate sequence')
            return [result[row['rna_id']] for row in candidates]
        with text(source('features')) as stream:
            features = list(csv.reader(stream,delimiter='\t'))
        for values in features:
            if len(values) != 8:
                raise ValueError('Selected EV sequence source requires native BED8')
            if values[3] not in mapping:
                continue
            key,row = mapping[values[3]]
            exons = [(int(values[1]),int(values[2]))]
            sequence = genome_sequence(source('genome'),values[0],values[6],exons,source('genome_fai'))
            item = checked(context(sequence,row['reference_id'],'full directly annotated RNA sequence',
                chrom=values[0],strand=values[6],exons=exons,roles=('genome','features','feature_map')),
                row['sequence_length'],row['reference_sha256'])
            if key in result and result[key]['sequence_sha256'] != item['sequence_sha256']:
                raise ValueError('Selected EV RNA occurrences encode different full sequences')
            result[key] = item
        if identities-set(result):
            raise ValueError('Selected EV source lacks a candidate sequence')
        return [result[row['rna_id']] for row in candidates]
    raise ValueError('Unknown unified RNA sequence workflow: '+pid)


def relative_position(item, locus):
    """Return one-based spliced RNA position for a one-base genomic site."""
    match = re.fullmatch(r'(.+):(\d+)-(\d+)\(([+-])\)',locus or '')
    if not match or match[1] != item['chrom'] or match[4] != item['strand'] or int(match[3])-int(match[2]) != 1:
        return None
    position = int(match[2])
    offset = 0
    exons = sorted(item['exons'],reverse=item['strand']=='-')
    for start,end in exons:
        if start <= position < end:
            return offset+(position-start+1 if item['strand']=='+' else end-position)
        offset += end-start
    return None


class SelectedReference:
    """Bind a source loader to an explicit task configuration and source manifest."""
    def __init__(self, root, manifest, *, local=False, cache=None):
        self.root, self.manifest, self.local = Path(root), manifest, local
        self.cache = Path(cache) if cache is not None else None
        self.files = {}
        for row in manifest['files']:
            path = row['path']
            if (not isinstance(path,str) or '\\' in path or PurePosixPath(path).is_absolute()
                    or any(p in {'','.','..'} for p in path.split('/')) or row['role'] in self.files
                    or not re.fullmatch('[0-9a-f]{64}',row.get('sha256',''))):
                raise ValueError('Invalid unified sequence source manifest')
            role = 'genome' if row['role']=='genome_fasta' else row['role']
            if role in self.files:
                raise ValueError('Duplicate unified sequence source role')
            self.files[role] = row

    def _declared_path(self, role):
        if role not in self.files:
            raise ValueError('Selected reference lacks required RNA sequence source role: '+role)
        path = self.root / self.files[role]['path']
        if self.local and not path.resolve().is_relative_to(self.root.resolve()):
            raise ValueError('Uploaded RNA sequence source leaves its selected bundle')
        return path

    def gene_lines(self, role, wanted):
        path = self._declared_path(role)
        if self.cache is None or path.suffix == '.gz':
            with text(self.source(role)) as stream:
                yield from stream
            return
        expected = self.files[role]['sha256']
        path = path.resolve()
        index = self.cache / 'gene-offsets' / (expected + '.json')
        version = _stat_version(path)
        with _SHA_LOCKS[hash(path) % len(_SHA_LOCKS)]:
            ranges = _cached_gene_offsets(str(path), expected, version, str(index))
        with path.open('rb') as stream:
            for start, end in sorted(span for gene in wanted for span in ranges.get(gene, ())):
                stream.seek(start)
                while stream.tell() < end:
                    line = stream.readline()
                    if not line:
                        raise ValueError('Selected gene reference changed during lookup')
                    yield line.decode('utf-8')
        if _stat_version(path) != version:
            raise ValueError('Selected gene reference changed during lookup')

    def source(self, role):
        if role.endswith('_sha'):
            base_role = role[:-4]
            if base_role not in self.files:
                raise ValueError('Selected RNA sequence source role is missing: '+base_role)
            return self.files[base_role]['sha256']
        if role == 'genome_fai':
            genome = self.source('genome')
            if self.cache is None:
                return Path(str(genome)+'.fai')
            directory = self.cache/sha(genome)
            directory.mkdir(parents=True,exist_ok=True)
            index = directory/'genome.fai'
            with (directory/'index.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                if not index.is_file():
                    temporary = None
                    try:
                        with tempfile.NamedTemporaryFile(dir=directory,suffix='.fai',delete=False) as stream:
                            temporary = Path(stream.name)
                        samtools = shutil.which('samtools') or str(Path(sys.executable).with_name('samtools'))
                        subprocess.run([samtools, 'faidx', '--fai-idx', str(temporary), str(genome)],
                                       check=True,capture_output=True,text=True)
                        os.replace(temporary,index)
                    finally:
                        if temporary is not None:temporary.unlink(missing_ok=True)
            return index
        path = self._declared_path(role)
        row = self.files[role]
        if sha(path) != row['sha256']:
            raise ValueError('Selected RNA sequence source checksum mismatch: '+role)
        if role == 'genome' and str(path).endswith('.gz'):
            if self.cache is None:
                raise ValueError('Compressed genome extraction requires a task-local cache')
            directory = self.cache/row['sha256'];directory.mkdir(parents=True,exist_ok=True)
            target,note = directory/'genome.fa',directory/'genome-source.json'
            with (directory/'source.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                if not note.is_file():
                    temporary = None
                    try:
                        with tempfile.NamedTemporaryFile(dir=directory,delete=False) as stream:
                            temporary = Path(stream.name)
                            with gzip.open(path,'rb') as compressed:shutil.copyfileobj(compressed,stream,8*1024*1024)
                        checksum = sha(temporary)
                        os.replace(temporary,target)
                        note.write_text(json.dumps(dict(source_sha256=row['sha256'],sequence_file_sha256=checksum))+'\n')
                    finally:
                        if temporary is not None:temporary.unlink(missing_ok=True)
                expected = json.loads(note.read_text())
                if expected['source_sha256'] != row['sha256'] or sha(target) != expected['sequence_file_sha256']:
                    raise ValueError('Task-local decompressed genome cache differs from its selected source')
            return target
        return path

    def lookup(self, candidates):
        return sequences(self.manifest['pipeline_id'], self.source, candidates, self.files, self.cache, self.gene_lines)


def selected_reference(directory, design):
    """Historical references return None; a declared unified reference never falls back."""
    directory = Path(directory)
    config_path = directory/'config.yaml'
    if not config_path.is_file():
        if design.get('reference_snapshot') == SNAPSHOT:
            raise ValueError('Unified RNA sequence task lacks its saved configuration')
        return None
    config = yaml.safe_load(config_path.read_text())
    root = Path(config['references'][design['species']])
    local = design.get('reference_source') == 'custom' or design.get('example_mode') == 'de-novo'
    upload = directory/('custom-reference' if design.get('reference_source')=='custom' else 'example-reference')
    path = upload/'web-reference.json' if local else root/'reference-sources.json'
    if not path.is_file():
        assets = root/'web-assets.json'
        declared = json.loads(assets.read_text()).get('reference_snapshot') if assets.is_file() else None
        if config.get('reference_snapshot') == SNAPSHOT or declared == SNAPSHOT:
            raise ValueError('Selected unified reference lacks its source manifest')
        return None
    from glycoserver.workflow_identity import normalize_reference_manifest

    manifest = normalize_reference_manifest(json.loads(path.read_text()))
    if manifest.get('reference_snapshot') != SNAPSHOT:
        return None
    if (manifest.get('pipeline_id'),manifest.get('species')) != (design['pipeline_id'],design['species']):
        raise ValueError('Selected RNA sequence source identity differs from its task')
    if local and (not root.resolve().is_relative_to(upload.resolve()) or
                  root.resolve() != (upload/manifest['reference_root']).resolve()):
        raise ValueError('Uploaded RNA sequence reference leaves its task or differs from its manifest')
    return SelectedReference(root,manifest,local=local,cache=directory/'analysis/sequence-sources')
