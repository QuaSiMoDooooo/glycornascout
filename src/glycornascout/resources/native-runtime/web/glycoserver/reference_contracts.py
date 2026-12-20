"""Source-reference contracts shared by downloads, uploads and native builders."""
from __future__ import annotations

from functools import lru_cache
import fcntl
import json
import os
from pathlib import Path
import subprocess
import tempfile

FASTA = ('.fa', '.fa.gz', '.fasta', '.fasta.gz', '.fna', '.fna.gz')
PAPERLIKE_REVISION = 'paperlike-unified-sources-v3'
PAPERLIKE_SCHEMA = 'cell21-paperlike-repeat-trna-v1'


def reference_method_contract(pid, species, root):
    """Read the reference-declared RT-stop method contract for cache identity."""
    if pid != 'cell21' or species != 'human':
        return None
    policy_path = Path(root)/'reference-policy.json'
    if not policy_path.is_file():
        return None
    policy = json.loads(policy_path.read_text(encoding='utf-8'))
    statistics = policy.get('statistics') or {}
    trna = policy.get('trna') or {}
    contract = {
        'repeat': statistics.get('repeat_filter'),
        'trna': trna.get('alignment_filter'),
        'genome': statistics.get('genome_filter'),
        'trna_cca_policy': trna.get('cca_policy'),
        'trna_deduplication': trna.get('deduplication'),
    }
    return {key: value for key, value in contract.items() if value is not None} or None


def _resolve_reference_schema(pid, species, reference_revision, requested_schema):
    if (reference_revision == PAPERLIKE_REVISION
            or requested_schema == PAPERLIKE_SCHEMA):
        if pid != 'cell21' or species != 'human':
            raise ValueError('The selected Cell21 reference schema is human-specific')
        if (reference_revision is not None
                and reference_revision != PAPERLIKE_REVISION):
            raise ValueError('The selected Cell21 reference revision conflicts with its schema')
        if (requested_schema is not None
                and requested_schema != PAPERLIKE_SCHEMA):
            raise ValueError('The selected Cell21 reference schema conflicts with its revision')
        return PAPERLIKE_SCHEMA
    return requested_schema


def reference_schema(pid, species, reference_revision=None, reference_schema=None):
    return _resolve_reference_schema(pid, species, reference_revision, reference_schema)


def optional_roles(pid, reference_snapshot=None, reference_revision=None,
                   reference_schema=None):
    """Annotation-only additions preserve existing source-only upload contracts."""
    if pid == 'cell21' and reference_snapshot == 'unified-2026-11-07-v1':
        if reference_revision == PAPERLIKE_REVISION or reference_schema == PAPERLIKE_SCHEMA:
            return set()
        return {'reference_catalog', 'projection_repeat', 'projection_trna', 'projection_loci'}
    if pid == 'ev' and reference_snapshot == 'unified-2026-11-07-v1':
        return {'rna_fasta'}
    return ({'reference_catalog'} if pid == 'cell21' else {'ncrna_metadata', 'gtf'} if pid == 'cell24' else
            {'rna_coordinates'} if pid in {'amour', 'scoops', 'spcgrna', 'tnorna', 'rpal'} else set())


def cell21_catalog(root, species):
    """Distribute every RNAcentral reference sequence's native projection eligibility."""
    import csv
    from collections import defaultdict
    from .reference_integrity import table
    from .workflow import ROOT as SERVER
    origin = root.parent/'human-official' if species == 'human' else root
    folder = origin/'main/02-build/result'
    records = folder/'reference-sequences.tsv'
    loci = folder/'reference-loci.genome-compatible.tsv'
    raw_loci = folder/'reference-loci.tsv'
    paths = [records, loci, raw_loci]
    destination = SERVER/'runtime/reference-annotations/cell21'/species/'reference-catalog.tsv'
    signature = [(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths]
    stamp = destination.with_suffix('.source.json')
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if destination.is_file() and stamp.is_file() and json.loads(stamp.read_text()) == [list(x) for x in signature]:
            return destination
        eligible = {r['reference_id'] for r in table(loci) if r.get('projection_eligible') == 'True'}
        reasons = defaultdict(set)
        for row in table(raw_loci):
            if row['reference_id'] not in eligible:
                reasons[row['reference_id']].add(row.get('projection_reason') or
                                                'Direct source locus is not compatible with the selected genome.')
        with tempfile.NamedTemporaryFile('w', dir=destination.parent, delete=False) as handle:
            temporary = Path(handle.name)
            rows = list(table(records))
            fields = [*rows[0], 'projection_eligible', 'reason']
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
            writer.writeheader()
            for row in rows:
                ok = row['reference_id'] in eligible
                reason = '' if ok else '; '.join(sorted(reasons[row['reference_id']])) or (
                    'The selected RNAcentral source annotation provides no length-compatible genomic locus for this sequence.')
                writer.writerow(dict(row, projection_eligible=str(ok), reason=reason))
        temporary.replace(destination)
        stamp.write_text(json.dumps(signature)+'\n')
    return destination


def cell24_metadata(root, species, fasta):
    """Distribute the exact coordinate sidecar with its own assembly and interval scope."""
    import csv
    from .workflow import ROOT as SERVER
    original = root/'config/ncrna-reference-records.tsv'
    summary = root/'config/reference-summary.json'
    destination = SERVER/'runtime/reference-annotations/cell24'/species/'ncrna-metadata.tsv'
    stamp = destination.with_suffix('.source.json')
    signature = [(str(p),p.stat().st_size,p.stat().st_mtime_ns) for p in (original, summary, fasta)]
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if destination.is_file() and stamp.is_file() and json.loads(stamp.read_text()) == [list(x) for x in signature]:
            return destination
        metadata = json.loads(summary.read_text())
        assembly = 'GRCm39' if species == 'mouse' else metadata.get('assembly','')
        if not assembly:
            raise ValueError('Cell24 annotation requires its source assembly')
        from .reference_integrity import fasta_index
        sequences = fasta_index(fasta)
        with original.open() as source, tempfile.NamedTemporaryFile('w',dir=destination.parent,delete=False) as out:
            temporary = Path(out.name)
            reader = csv.DictReader(source,delimiter='\t')
            writer = csv.DictWriter(out,fieldnames=[*reader.fieldnames,'assembly','location_kind','location_scope','reference_sha256'],delimiter='\t')
            writer.writeheader()
            for row in reader:
                accession = row['chrom'].startswith(('NR_','XR_'))
                writer.writerow(dict(row,assembly='RefSeq' if accession else assembly,
                                     reference_sha256=sequences[row['reference_id']][1],
                                     location_kind='rna_reference' if accession else 'genomic',
                                     location_scope='Full RefSeq RNA record' if accession else 'Reference RNA span including 50 nt flanks'))
        temporary.replace(destination)
        stamp.write_text(json.dumps(signature)+'\n')
    return destination


def required_roles(pid, species, reference_snapshot=None, reference_revision=None,
                   reference_schema=None):
    selected_schema = _resolve_reference_schema(
        pid, species, reference_revision, reference_schema)
    if pid == 'cell21' and selected_schema == PAPERLIKE_SCHEMA:
        from .reference_cell21 import PAPERLIKE_REQUIRED
        return PAPERLIKE_REQUIRED | {role+'_fasta' for role in ('DV', 'ZV', 'HCV_JFH1', 'retroviral')} | {'retroviral_metadata'}
    if pid == 'cell21' and reference_snapshot == 'unified-2026-11-07-v1':
        from .unified_cell21_uploads import roles
        return roles(species)
    roles = {
        'surface': {'genome', 'gtf', 'adapter'},
        'merr': {'genome', 'gtf'},
        'amour': {'transcripts', 'tx2gene', 'tx2type'},
        'scoops': {'transcripts', 'tx2gene', 'tx2type'},
        'spcgrna': {'blast_fasta', 'blast_metadata', 'mature', 'hairpin'},
        'tnorna': {'blast_fasta', 'blast_metadata', 'mature', 'hairpin'},
        'cell24': {'adapters_fasta', 'ncrna_fasta', 'genome'},
        'ont': {'transcripts', 'genome', 'tx2gene'},
        'rpal': {'transcripts', 'transcript_family'},
        'vegf': {'transcripts', 'transcripts_metadata'},
        'ev': {'genome', 'features', 'feature_map'},
        'cell21': {'repeat_fasta', 'trna_fasta', 'genome', 'annotation', 'metadata', 'compatible_annotation'},
    }[pid].copy()
    unified = reference_snapshot == 'unified-2026-11-07-v1'
    if pid == 'ev':
        if unified and reference_revision == 'source-sequences-v3':
            roles.add('rna_fasta')
        if unified and species == 'human':
            roles.update({'feature_gene_map', 'gene_annotation'})
        elif not unified:
            roles.add('feature_author_map' if species == 'human' else 'assembly_report')
    if pid == 'rpal' and unified:
        roles.update({'rna_metadata', 'rna_coordinates', 'rna_catalog'})
    elif pid == 'rpal' and species != 'human':
        roles.add('transcript_details')
    if pid == 'vegf' and unified:
        roles.update({'rna_coordinates', 'rna_catalog'})
    if pid == 'cell24' and unified:
        roles.update({'ncrna_metadata', 'gtf'})
    if pid == 'cell21':
        if species == 'human':
            roles.update({'DV_fasta', 'ZV_fasta', 'HCV_JFH1_fasta', 'retroviral_fasta',
                          'projection_repeat', 'projection_trna', 'projection_loci'})
        else:
            roles.add('reference_loci')
    return roles


def one(paths, role):
    paths = sorted({Path(p) for p in paths if Path(p).is_file()})
    if len(paths) != 1:
        raise ValueError(f'{role}: expected one source file, found {paths}')
    return paths[0]


def indexed_fasta(pid, species, role, prefix):
    """Publish sequences encoded by an existing index when its source is absent.

    This is prepared-download materialization only. Upload execution never calls
    this function or reads a prepared index. The source snapshot is immutable.
    """
    from .workflow import ROOT as SERVER
    cache = SERVER/'runtime/reference-sources'/pid/species
    cache.mkdir(parents=True, exist_ok=True)
    destination = cache/(role+'.fa')
    signature = [(p.name, p.stat().st_size, p.stat().st_mtime_ns)
                 for p in sorted(Path(prefix).parent.glob(Path(prefix).name+'.*.bt2*'))]
    if not signature:
        raise ValueError('Missing prepared Bowtie2 index: '+str(prefix))
    with (cache/(role+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        stamp = destination.with_suffix('.source.json')
        if destination.is_file() and stamp.is_file() and json.loads(stamp.read_text()) == [list(x) for x in signature]:
            return destination
        from .literature import settings
        binary = Path(settings(pid)['environment_prefix'])/'bin/bowtie2-inspect'
        fd, temporary = tempfile.mkstemp(dir=cache, suffix='.part')
        try:
            with os.fdopen(fd, 'wb') as output:
                subprocess.run([str(binary), str(prefix)], stdout=output, check=True)
            if not Path(temporary).stat().st_size:
                raise ValueError('Empty index sequence export: '+str(prefix))
            Path(temporary).replace(destination)
            stamp.write_text(json.dumps(signature)+'\n')
        finally:
            Path(temporary).unlink(missing_ok=True)
    return destination


@lru_cache(maxsize=85)
def prepared_sources(pid, species):
    from .literature import settings
    from .literature_results import assets
    from .workflow import PIPELINE
    root = Path(settings(pid)['references'][species])
    native = assets(pid, species)
    result = {}
    if pid == 'surface':
        result = dict(genome=one(root.glob('genome/*.fa'), 'genome'), gtf=Path(native['gtf']),
                      adapter=PIPELINE/'rawdata/newdata-csRNA/20 GB Surface-seq/GSE150237/reference/surface_seq_3prime_adapter.fa')
    elif pid == 'merr':
        result = dict(genome=one(root.glob('genome/*.fa'), 'genome'), gtf=Path(native['gtf']))
    elif pid in {'amour', 'scoops'}:
        result = dict(transcripts=one(root.glob('transcripts/*.fa.gz'), 'transcripts'),
                      tx2gene=Path(native['tx2gene']), tx2type=Path(native['tx2type']))
    elif pid in {'spcgrna', 'tnorna'}:
        result = {key:Path(native[key]) for key in ('blast_metadata', 'mature', 'hairpin')}
        result['blast_fasta'] = Path(native['blast']+'.fa')
    elif pid == 'cell24':
        ncrna = indexed_fasta(pid, species, 'ncrna_fasta', native['ncrna'])
        result = dict(adapters_fasta=root/'reference/adapters.fa',
                      ncrna_fasta=ncrna,
                      genome=root/('reference/mm10.fa' if species == 'mouse' else 'reference/genome.fa'),
                      ncrna_metadata=cell24_metadata(root,species,ncrna))
    elif pid == 'ont':
        result = dict(transcripts=Path(native['transcripts']), genome=root/'reference/genome.fa', tx2gene=Path(native['tx2gene']))
    elif pid in {'rpal', 'vegf'}:
        folder = Path(native['bowtie2']).parent
        if pid == 'rpal':
            result = dict(transcripts=Path(native['bowtie2']+'.fa'), transcript_family=Path(native['transcript_family']))
            if species != 'human': result['transcript_details'] = folder/'transcripts.tsv'
        else:
            result = dict(transcripts=one(folder.glob('*.fa'), 'transcripts'), transcripts_metadata=Path(native['transcripts_metadata']))
    elif pid == 'ev':
        result = {key:Path(native[key]) for key in ('features', 'feature_map')}
        if species == 'human':
            result['genome'] = indexed_fasta(pid, species, 'genome', native['bowtie2'])
            result['feature_author_map'] = Path(native['feature_author_map'])
        else:
            # Include the matching assembly in this workflow's downloadable contract.
            result['genome'] = Path(native['genome_fai'][:-4])
            result['assembly_report'] = Path(native['assembly_report'])
    elif pid == 'cell21':
        folder = root/'main/02-build/data'
        result = dict(repeat_fasta=folder/'repeat.fa', trna_fasta=folder/'trna.fa',
                      genome=indexed_fasta(pid, species, 'genome', native['genome']) if species == 'human' else folder/'genome.fa',
                      annotation=Path(native['annotation']), metadata=Path(native['metadata']),
                      compatible_annotation=folder/'annotation.genome-compatible.bed')
        manifest_path = root/'web-assets.json'
        manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
        variant = native.get('reference_variant') or manifest.get('reference_variant')
        reference_revision = native.get('reference_revision') or manifest.get('reference_revision') or variant
        selected_schema = reference_schema(
            pid, species, reference_revision, manifest.get('reference_schema'))
        if selected_schema == PAPERLIKE_SCHEMA:
            reference_revision = PAPERLIKE_REVISION
            if manifest.get('species') != species or manifest.get('pipeline_id') != pid:
                raise ValueError('Selected Cell21 reference manifest has an incompatible identity')
            result = {role: Path(native['genome_fasta' if role == 'genome' else role])
                      for role in required_roles(pid, species, native.get('reference_snapshot'),
                                                 reference_revision, reference_schema=selected_schema)}
            reference_snapshot = manifest.get('reference_snapshot')
            method_contract = reference_method_contract(pid, species, root)
            audit_reference(pid, species, result, SERVER/'runtime/reference-annotations'/pid/species/'library-integrity.json',
                            reference_snapshot=reference_snapshot,
                            reference_revision=reference_revision,
                            reference_schema=selected_schema,
                            method_contract=method_contract)
            return result
        bundle = json.loads((root/'main/config/bundle.json').read_text())
        if species == 'human':
            for role in ('DV', 'ZV', 'HCV_JFH1', 'retroviral'):
                result[role+'_fasta'] = indexed_fasta(pid, species, role, native[role])
            projection = root.parent/'human-official'
            other = json.loads((projection/'main/config/bundle.json').read_text())
            for role in ('repeat', 'trna'):
                layer = next(x for x in other['cascade'] if x['name'] == role)
                result['projection_'+role] = projection/layer['fasta']
            result['projection_loci'] = projection/other['reference_loci']
        else:
            result['reference_loci'] = root/bundle['reference_loci']
        result['reference_catalog'] = cell21_catalog(root, species)
    if pid in {'amour', 'scoops', 'spcgrna', 'tnorna'}:
        from .reference_coordinates import coordinate_sidecar
        result['rna_coordinates'] = coordinate_sidecar(pid, species, root, result)
    if pid == 'rpal':
        from .rnacentral_coordinates import coordinate_sidecar
        annotation = coordinate_sidecar(root, species, result)
        if annotation:
            result['rna_coordinates'] = annotation
    reference_snapshot = native.get('reference_snapshot')
    reference_revision = native.get('reference_revision') or (
        json.loads((Path(settings(pid)['references'][species])/'web-assets.json').read_text()).get('reference_variant')
        if (Path(settings(pid)['references'][species])/'web-assets.json').is_file() else None)
    selected_schema = reference_schema(pid, species, reference_revision, native.get('reference_schema'))
    if not required_roles(pid, species, reference_snapshot, reference_revision,
                          reference_schema=selected_schema) <= set(result) <= required_roles(
            pid, species, reference_snapshot, reference_revision,
            reference_schema=selected_schema) | optional_roles(pid, reference_snapshot, reference_revision, selected_schema):
        raise ValueError(f'Incomplete source-reference contract: {pid}/{species}')
    for role,path in result.items():
        if not path.is_file(): raise ValueError(f'Missing prepared {pid}/{species}/{role}: {path}')
        if not path.stat().st_size and not (pid in {'spcgrna','tnorna'} and role in {'mature','hairpin'} and species=='yeast'):
            raise ValueError(f'Empty prepared reference: {role}')
    from .reference_integrity import audit_reference
    from .workflow import ROOT as SERVER
    method_contract = reference_method_contract(pid, species, Path(settings(pid)['references'][species]))
    audit_reference(pid, species, result, SERVER/'runtime/reference-annotations'/pid/species/'library-integrity.json',
                    reference_snapshot=reference_snapshot, reference_revision=reference_revision,
                    reference_schema=selected_schema, method_contract=method_contract)
    return result


def source_manifest(pid, species):
    from .literature import settings
    from .literature_results import assets
    from .reference_integrity import audit_reference, summary
    from .workflow import ROOT as SERVER
    sources = prepared_sources(pid, species)
    native = dict(assets(pid, species))
    web_assets = Path(settings(pid)['references'][species])/'web-assets.json'
    if web_assets.is_file():
        manifest_assets = json.loads(web_assets.read_text())
        native['reference_snapshot'] = manifest_assets.get('reference_snapshot')
        native['reference_revision'] = manifest_assets.get('reference_revision') or manifest_assets.get('reference_variant')
        native['reference_variant'] = manifest_assets.get('reference_variant') or manifest_assets.get('reference_revision')
        native['reference_schema'] = manifest_assets.get('reference_schema')
        bundle_path = Path(settings(pid)['references'][species])/'main/config/bundle.json'
        if bundle_path.is_file():
            native['assembly'] = json.loads(bundle_path.read_text()).get('assembly') or native.get('assembly')
    reference_snapshot = native.get('reference_snapshot')
    reference_revision = native.get('reference_revision')
    native['reference_schema'] = reference_schema(
        pid, species, reference_revision, native.get('reference_schema'))
    method_contract = reference_method_contract(pid, species, Path(settings(pid)['references'][species]))
    audit = audit_reference(pid, species, sources, SERVER/'runtime/reference-annotations'/pid/species/'library-integrity.json',
                            reference_snapshot=reference_snapshot, reference_revision=reference_revision,
                            reference_schema=native['reference_schema'],
                            method_contract=method_contract)
    files=[]
    for role,path in sources.items():
        suffix = ''.join(path.suffixes)
        if path.name.endswith(FASTA): suffix = '.fa.gz' if path.name.endswith('.gz') else '.fa'
        elif role == 'assembly_report': suffix = '.txt'
        elif suffix.endswith('.gtf'): suffix = '.gtf'
        elif role == 'transcript_family': suffix = '.csv'
        elif role in {'annotation','compatible_annotation','features'}: suffix = '.bed'
        elif role in {'repeat_segments','trna_sequences'}: suffix = '.tsv'
        else: suffix = '.tsv.gz' if path.name.endswith('.gz') else '.tsv'
        files.append(dict(path=role+suffix, role=role, required=True,
                          format='FASTA' if path.name.endswith(FASTA) else 'GTF' if role=='gtf' else 'BED' if suffix=='.bed' else 'CSV' if suffix=='.csv' else 'TSV'))
    return dict(contract_version=3,
                pipeline_id=pid,species=species,reference_root='reference',
                reference_snapshot=reference_snapshot, reference_revision=reference_revision,
                reference_variant=reference_revision,
                reference_schema=native.get('reference_schema'),
                annotation_integrity=summary(audit),
                assembly=native.get('assembly') or 'Literature bundle · '+Path(settings(pid)['references'][species]).name,
                files=files,index_policy='Built in the job from uploaded source files')
