"""Prepare complete-library direct RNAcentral BED annotations, offline.

The selected library's own provenance identifies the release and upstream
manifest. No candidate lists or sequence-to-genome searches are involved.
Uploaded workers consume the resulting TSV only.
"""
from collections import defaultdict
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import re
import tempfile

from .reference_integrity import fasta_index, table, text_file, interval


def _verify(path, digest):
    with path.open('rb') as handle:
        if hashlib.file_digest(handle, 'sha256').hexdigest() != digest:
            raise ValueError('RNAcentral source checksum mismatch: '+str(path))


def direct_rows(selected, original, bed, assembly, source, allow_taxonomy_alias=False):
    """Join exact RNAcentral identities to their same-release direct BED12 loci."""
    from .result_annotations import _fasta
    verified = set()
    for header, length, digest in _fasta(original, selected):
        identity = header.split()[0]
        if (length, digest) != selected[identity][:2]:
            raise ValueError('Selected RNAcentral reference sequence differs from its original release: '+identity)
        verified.add(identity)
    missing = set(selected) - verified
    if missing:
        raise ValueError('Selected RNAcentral IDs absent from original release: '+', '.join(sorted(missing)[:5]))
    loci = defaultdict(list)
    rejected = defaultdict(set)
    same_urs = defaultdict(list)
    if allow_taxonomy_alias:
        for identity in selected:
            if re.fullmatch(r'URS[0-9A-F]+_\d+', identity):
                same_urs[identity.split('_')[0]].append(identity)
    with text_file(bed) as handle:
        for values in csv.reader(handle, delimiter='\t'):
            if not values or values[0].startswith(('track ', '#')):
                continue
            if len(values) < 12:
                raise ValueError('RNAcentral genomic annotation requires BED12')
            chrom, first, last, source_identity, _, strand = values[:6]
            identities = [source_identity] if source_identity in selected else same_urs.get(source_identity.split('_')[0], [])
            if not identities:
                continue
            interval(chrom, first, last, strand)
            blocks = [int(v) for v in values[10].rstrip(',').split(',')]
            offsets = [int(v) for v in values[11].rstrip(',').split(',')]
            if (len(blocks) != int(values[9]) or len(offsets) != len(blocks) or
                    any(b <= 0 or a < 0 or a+b > int(last)-int(first) for a, b in zip(offsets, blocks))):
                raise ValueError('Invalid RNAcentral exon blocks: '+source_identity)
            for identity in identities:
                if sum(blocks) != selected[identity][0]:
                    rejected[identity].add('Direct RNAcentral genomic annotation has a spliced length different from this full reference RNA.')
                    continue
                loci[identity].append(dict(chrom=chrom, start_0=int(first), end_exclusive=int(last), strand=strand,
                                           source_identity=source_identity))
    for identity, (length, digest, _) in selected.items():
        common = dict(reference_id=identity, reference_role='transcripts', reference_sha256=digest, source=source)
        if loci[identity]:
            for locus in loci[identity]:
                locus = locus.copy(); source_identity = locus.pop('source_identity')
                provenance = dict(common, source=source+' / BED ID '+source_identity)
                yield dict(provenance, **locus, assembly=assembly, location_kind='genomic', reason='',
                           location_scope='Direct RNAcentral full-transcript genomic span', mapping_method='rnacentral_direct_bed12')
        else:
            reason = '; '.join(sorted(rejected[identity])) or 'RNAcentral 28.0 supplies no genomic BED feature for this exact RNA/taxonomy ID in this assembly.'
            yield dict(common, chrom=identity, start_0=0, end_exclusive=length, strand='+',
                       assembly='RNAcentral 28.0', location_kind='rna_reference', reason=reason,
                       location_scope='Full RNA reference sequence', mapping_method='unresolved')


def coordinate_sidecar(root, species, sources):
    from .workflow import PIPELINE, ROOT
    from .reference_coordinates import FIELDS
    provenance = root/'main/config/source-manifest.json'
    if not provenance.is_file():
        return None
    spec = json.loads(provenance.read_text())
    if spec.get('release') != '28.0' or not spec.get('upstream_manifest'):
        raise ValueError('Unsupported RNAcentral reference annotation release')
    manifest = PIPELINE/spec['upstream_manifest']
    _verify(manifest, spec['upstream_manifest_sha256'])
    entries = {r['role']: r for r in table(manifest) if r['species'] == species and r['role'] in {'bed', 'fasta'}}
    if set(entries) != {'bed', 'fasta'}:
        raise ValueError('RNAcentral provenance must declare same-release FASTA and genomic BED')
    original, bed = (Path(entries[role]['local_path']) for role in ('fasta', 'bed'))
    paths = [provenance, manifest, sources['transcripts'], original, bed]
    signature = dict(version=2, files=[(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths])
    dest = ROOT/'runtime/reference-annotations/rpal'/species/'rna-coordinates.tsv'
    stamp = dest.with_suffix('.source.json')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if dest.is_file() and stamp.is_file() and json.loads(stamp.read_text()) == json.loads(json.dumps(signature)):
            return dest
        for role, path in (('fasta', original), ('bed', bed)):
            _verify(path, entries[role]['sha256'])
        assembly = bed.name.split('.')[-3]  # Upstream <species>.<assembly>.bed.gz contract.
        with tempfile.NamedTemporaryFile('w', dir=dest.parent, delete=False) as handle:
            temporary = Path(handle.name)
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
            writer.writeheader()
            writer.writerows(direct_rows(fasta_index(sources['transcripts']), original, bed, assembly,
                                        'RNAcentral 28.0 / '+entries['bed']['url'],
                                        allow_taxonomy_alias=spec.get('taxonomy_scope') == 'species and descendants; yeast includes strain-specific IDs'))
        temporary.replace(dest)
        dest.with_suffix('.inputs.json').write_text(json.dumps(dict(signature, sources=entries))+'\n')
        stamp.write_text(json.dumps(signature)+'\n')
    return dest
