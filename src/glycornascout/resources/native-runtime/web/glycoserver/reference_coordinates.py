"""Build version-matched RNA-coordinate sidecars for source-reference bundles."""
from __future__ import annotations

import csv
import fcntl
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import re
import tempfile

FIELDS = ('reference_id', 'reference_role', 'chrom', 'start_0', 'end_exclusive', 'strand',
          'assembly', 'location_scope', 'location_kind', 'source', 'reference_sha256', 'reason', 'mapping_method')
VERSION = 7


def _text(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def _targets(path):
    """Exact FASTA identities, retaining compound IDs as aliases of their accession."""
    result = {}
    with _text(path) as handle:
        for line in handle:
            if line.startswith('>'):
                identity = line[1:].split()[0]
                result.setdefault(identity.split('|')[0], set()).add(identity)
    return result


def gtf_coordinates(path, targets, assembly):
    """Match versioned RNA records to the same release's transcript features."""
    with _text(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            values = line.rstrip('\n').split('\t')
            if len(values) != 9:
                raise ValueError('Invalid RNA-coordinate source GTF row')
            chrom, source, feature, start, end, _, strand, _, attributes = values
            if feature != 'transcript':
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', attributes))
            identity = attrs.get('transcript_id', '')
            version = attrs.get('transcript_version', '')
            versioned = identity if not version or re.search(r'\.\d+$', identity) else identity+'.'+version
            for ident in targets.get(versioned, set()) | targets.get(identity, set()):
                yield dict(reference_id=ident, chrom=chrom, start_0=int(start)-1,
                           end_exclusive=int(end), strand=strand, assembly=assembly,
                           location_scope='Annotated transcript genomic span', location_kind='genomic', source=path.name)


def source_paths(root):
    """Use this prepared package's annotation, never a neighboring assembly."""
    gtfs = sorted([*root.glob('annotation/*.gtf'), *root.glob('annotation/*.gtf.gz'),
                   *root.glob('reference/*.gtf'), *root.glob('reference/*.gtf.gz')])
    if len(gtfs) > 1:
        raise ValueError('Ambiguous RNA-coordinate annotation: '+str(root))
    return gtfs


def _assembly(root):
    for path in (root/'manifest.json', root/'reference/provenance.json'):
        if path.is_file():
            value = json.loads(path.read_text()).get('assembly', '')
            if isinstance(value, str) and value:
                return value
    # Ensembl source annotation tables record the exact assembly explicitly.
    table = root/'reference/species-ncrna-annotation.tsv'
    if table.is_file():
        with _text(table) as handle:
            rows = csv.DictReader(handle, delimiter='\t')
            assemblies = {row['assembly'] for row in rows if row.get('assembly')}
        if len(assemblies) == 1:
            return assemblies.pop()
    raise ValueError('RNA-coordinate annotation lacks a source assembly: '+str(root))


def _supplement(pid, species, sources):
    """Prepared-only pinned sources; uploaded jobs consume the distributed TSV instead."""
    from .workflow import ROOT as SERVER
    specs = json.loads(Path(__file__).with_name('annotation-supplements.json').read_text())
    spec = specs.get(pid+':'+species)
    if not spec:
        return None
    if sources['transcripts'].name != spec['transcripts_basename']:
        raise ValueError('Annotation supplement does not match the transcript release')
    path = SERVER/spec['path']
    if not path.is_file():
        raise ValueError('Missing pinned annotation supplement; run scripts/fetch-annotation-supplements.py')
    _verify_supplement(str(path), spec['sha256'], path.stat().st_size, path.stat().st_mtime_ns)
    return path, spec['assembly']


@lru_cache(maxsize=32)
def _verify_supplement(path, expected, size, mtime):
    with open(path, 'rb') as handle:
        if hashlib.file_digest(handle, 'sha256').hexdigest() != expected:
            raise ValueError('Annotation supplement checksum mismatch')


def coordinate_sidecar(pid, species, root, sources):
    """Publish coordinates with every new bundle; old uploads remain valid.

    A source GTF is optional only when the prepared package has never supplied
    that version. Such records are explicitly handled as reference coordinates
    by the result annotation layer; no alternative release is substituted.
    """
    from .workflow import ROOT as SERVER
    root = Path(root)
    gtfs = source_paths(root)
    supplement = None if gtfs else _supplement(pid, species, sources)
    if supplement:
        gtfs = [supplement[0]]
    role = 'transcripts' if pid in {'amour', 'scoops'} else 'blast_fasta'
    sequence_file = sources[role]
    metadata = sources.get('blast_metadata')
    paths = [sequence_file, *gtfs] + ([metadata] if metadata else [])
    if metadata:
        from .rfam_coordinates import catalog_source_paths
        paths += catalog_source_paths(SERVER, require_catalog=species == 'human')
    mirna_spec = None
    precursor = None
    if pid in {'spcgrna', 'tnorna'} and 'mature' in sources and 'hairpin' in sources:
        from .mirbase_coordinates import supplement_spec, verified_source_paths
        mirna_spec = supplement_spec(species)
        if mirna_spec:
            paths += list(verified_source_paths(mirna_spec, SERVER).values())
            paths += [sources['mature'], sources['hairpin']]
            precursors = sorted(root.glob('reference/*.ncrna.fa.gz'))
            if len(precursors) > 1:
                raise ValueError('Ambiguous miRNA precursor source FASTA')
            precursor = precursors[0] if precursors else None
            if precursor:
                paths.append(precursor)
    assembly_files = [p for p in (root/'manifest.json', root/'reference/provenance.json',
                                 root/'reference/species-ncrna-annotation.tsv') if p.is_file()]
    paths += assembly_files
    signature = dict(version=VERSION, files=[(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths])
    destination = SERVER/'runtime/reference-annotations'/pid/species/'rna-coordinates.tsv'
    destination.parent.mkdir(parents=True, exist_ok=True)
    stamp = destination.with_suffix('.source.json')
    with destination.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if destination.is_file() and stamp.is_file() and json.loads(stamp.read_text()) == json.loads(json.dumps(signature)):
            return destination
        from .reference_integrity import fasta_index
        sequences = fasta_index(sequence_file)
        targets = _targets(sequence_file)
        identities = sequences.copy()
        if metadata:
            with _text(metadata) as handle:
                target_rows = list(csv.DictReader(handle, delimiter='\t'))
            # BLAST database uses opaque subject IDs; connect through its exact
            # canonical source accession, keeping the sidecar keyed by source ID.
            targets = {row['canonical_id']: {row['canonical_id']} for row in target_rows}
            identities = {}
            for row in target_rows:
                seq = sequences[row['subject_id']]
                if row['canonical_id'] in identities and identities[row['canonical_id']][:2] != seq[:2]:
                    raise ValueError('Conflicting canonical reference sequences: '+row['canonical_id'])
                identities[row['canonical_id']] = seq
        else:
            target_rows = []
        rows = []
        if gtfs:
            rows.extend(gtf_coordinates(gtfs[0], targets, supplement[1] if supplement else _assembly(root)))
        if metadata:
            from contextlib import nullcontext
            from .rfam_coordinates import source_coordinate, SourceCatalog
            catalog_paths = catalog_source_paths(SERVER, require_catalog=species == 'human')
            catalog_file = next((p for p in catalog_paths if p.suffix == '.sqlite'), None)
            with SourceCatalog(catalog_file) if catalog_file else nullcontext(None) as catalog:
                for row in target_rows:
                    location = source_coordinate(row['canonical_id'], catalog=catalog,
                                                 require_catalog=species == 'human')
                    if location:
                        rows.append(location)
        if mirna_spec:
            from .mirbase_coordinates import mirbase_rows
            rows.extend(mirbase_rows(sources['mature'], sources['hairpin'], mirna_spec,
                                     precursor_fasta=precursor, server_root=SERVER, include_hairpins=True))
        identities = {(role, identity): seq for identity, seq in identities.items()}
        if metadata:
            for extra in ('mature', 'hairpin'):
                if extra in sources:
                    identities.update({(extra, identity): seq for identity, seq in fasta_index(sources[extra]).items()})
        for row in rows:
            row.setdefault('reference_role', role)
        covered = {(row['reference_role'], row['reference_id']) for row in rows}
        for (sequence_role, identity), (length, digest, _) in identities.items():
            if (sequence_role, identity) not in covered:
                reason = ('No transcript feature for this exact ID/version occurs in the selected GTF.'
                          if gtfs else 'This reference release supplies no direct genomic annotation for this exact ID.')
                rows.append(dict(reference_id=identity, reference_role=sequence_role, chrom=identity, start_0=0, end_exclusive=length,
                                 strand='+', assembly='RNA reference', location_scope='Full RNA reference sequence',
                                 location_kind='rna_reference', source=sequence_file.name, reason=reason,
                                 mapping_method='unresolved'))
        for row in rows:
            row['reference_sha256'] = identities[(row['reference_role'], row['reference_id'])][1]
        # Overlapping records and genuine multiple loci survive; exact duplicates do not.
        rows = sorted({tuple(str(row.get(k, '')) for k in FIELDS) for row in rows})
        with tempfile.NamedTemporaryFile('w', dir=destination.parent, delete=False) as handle:
            temporary = Path(handle.name)
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(FIELDS)
            writer.writerows(rows)
        temporary.replace(destination)
        hashes = {}
        for path in paths:
            with path.open('rb') as source:
                hashes[str(path)] = hashlib.file_digest(source, 'sha256').hexdigest()
        provenance = dict(signature, source_sha256=hashes)
        # Keep the reusable stat signature separate from downloadable provenance.
        destination.with_suffix('.inputs.json').write_text(json.dumps(provenance)+'\n')
        stamp.write_text(json.dumps(signature)+'\n')
    return destination
