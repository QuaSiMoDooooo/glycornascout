#!/usr/bin/env python3
# Purpose: Compile uploaded upstream sources into native unified reference files offline
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import tempfile
import urllib.request
import sys
import zipfile

from source_contract import ROOT, config, groups, source_path, species_spec, specifications, bind_uploaded_sources, input_groups, ORIGINAL_SCHEMA, MINIMAL_SCHEMA
sys.path.insert(0, str(ROOT.parent.parent))


def module(name):
    location = ROOT/'01-build-reference/script'/(name+'.py')
    spec = importlib.util.spec_from_file_location('offline_'+name.replace('-', '_'), location)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _method_cache_root(configured=None):
    if configured:
        return Path(configured).expanduser().resolve()
    configured = os.environ.get('GLYCORNASCOUT_METHOD_SOURCE_CACHE')
    if configured:
        return Path(configured).expanduser().resolve()
    configured = os.environ.get('GLYCORNASCOUT_HOME')
    if configured:
        return Path(configured).expanduser() / 'runtime/method-reference-sources'
    xdg = os.environ.get('XDG_CACHE_HOME')
    if xdg:
        return Path(xdg).expanduser() / 'glycornascout/runtime/method-reference-sources'
    return Path.home() / '.cache/glycornascout/runtime/method-reference-sources'


def _method_source_file(entry, installed, *, allow_network=True, method_cache_root=None):
    declared = entry['sha256']
    cache_root = _method_cache_root(method_cache_root)
    candidates = (installed / entry['path'], cache_root / entry['path'])
    for path in candidates:
        if path.is_file():
            if sha(path) != declared:
                raise ValueError('Fixed method source differs from its pinned checksum: ' + entry['id'])
            return path.resolve(strict=True)
    path = candidates[1]
    if not allow_network:
        raise ValueError(
            'Fixed method source is unavailable for offline compilation: '
            + entry['id']
            + '; run an online `glycornascout reference --workflow "GlycoRNA RT-stop mapping" '
            + '--species human --out <dir> --download` step to populate the persistent '
            + 'fixed method source cache'
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.part')
    try:
        with urllib.request.urlopen(entry['source_url'], timeout=120) as source, temporary.open('wb') as target:
            shutil.copyfileobj(source, target, 8 * 1024 * 1024)
        if sha(temporary) != declared:
            raise ValueError('Downloaded fixed method source differs from its pinned checksum: ' + entry['id'])
        temporary.replace(path)
    except (OSError, ValueError) as error:
        temporary.unlink(missing_ok=True)
        raise ValueError('Fixed method source is unavailable: ' + entry['id']) from error
    return path.resolve(strict=True)


def save(path, value):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(value, indent=2)+'\n')


def unpack(path, destination, expected=None):
    """Extract only regular source members, within a bounded nested archive."""
    import stat
    from pathlib import PurePosixPath
    with zipfile.ZipFile(path) as archive:
        members = archive.infolist()
        if len(members) > 10000 or sum(x.file_size for x in members) > 300*1024**3:
            raise ValueError('Database source archive exceeds the source limits')
        names = set()
        for item in members:
            name = item.filename
            relative = PurePosixPath(name)
            mode = item.external_attr >> 16
            if (not name or relative.is_absolute() or '\\' in name or
                    any(x in {'', '.', '..'} for x in name.rstrip('/').split('/')) or
                    ':' in name or item.flag_bits & 1 or
                    stat.S_IFMT(mode) not in (0, stat.S_IFDIR, stat.S_IFREG) or
                    name.casefold() in names):
                raise ValueError('Unsafe or duplicate database source archive member')
            names.add(name.casefold())
        actual = {x.filename for x in members if not x.is_dir()}
        if expected is not None and actual != set(expected):
            raise ValueError('Database archive must contain exactly its original source files')
        destination = Path(destination)
        for item in members:
            target = destination/item.filename
            if item.is_dir():
                target.mkdir(parents=True,exist_ok=True)
                continue
            target.parent.mkdir(parents=True,exist_ok=True)
            temporary = target.with_name(target.name+'.extracting')
            with archive.open(item) as inp,temporary.open('wb') as out:
                shutil.copyfileobj(inp,out,8*1024*1024)
            temporary.replace(target)
    return actual



def stage_method_sources(manifest, stage, *, allow_network=True, method_cache_root=None):
    """Install explicit fixed method filters, independent of uploaded RNA sources."""
    if (manifest.get('source_schema') != MINIMAL_SCHEMA
            or manifest['pipeline_id'] != 'cell21' or manifest['species'] != 'human'):
        return
    installed = ROOT.parents[1]/'runtime/method-reference-sources'
    for entry in config('method-reference-sources.json')['sources']:
        source = _method_source_file(
            entry,
            installed,
            allow_network=allow_network,
            method_cache_root=method_cache_root,
        )
        target = stage/'data/sources'/source_path(entry['id'])
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            target.symlink_to(source)
        elif target.resolve() != source:
            raise ValueError('Fixed method source staging changed: '+entry['id'])


def stage_inputs(manifest, paths, stage, *, allow_network=True, method_cache_root=None):
    spec = species_spec(manifest['species'])
    sources = specifications()
    receipts = stage/'result/source-receipts'
    data = stage/'data/sources'
    data.mkdir(parents=True, exist_ok=True)
    stage_method_sources(
        manifest,
        stage,
        allow_network=allow_network,
        method_cache_root=method_cache_root,
    )
    selected = input_groups(manifest['pipeline_id'], spec['species'], manifest.get('source_schema', ORIGINAL_SCHEMA))
    if not manifest.get('direct_sources'):
        selected = groups(manifest['pipeline_id'], spec['species'])
    for group, identifiers in selected.items():
        if group == 'rnacentral_metadata':
            target = data/'rpal/ebi-2026-11-07-v1'/spec['species']
            if manifest.get('direct_sources'):
                target.mkdir(parents=True, exist_ok=True)
                names = set()
                for index, source in enumerate(paths['source__rnacentral-metadata-pages']):
                    name = 'page-'+str(index).zfill(6)+'.json'
                    (target/name).symlink_to(Path(source).resolve(strict=True))
                    names.add(name)
            else:
                names = unpack(paths[group], target)
            metadata = module('fetch-rpal-metadata')
            total = None
            seen = set()
            artifacts = {}
            for name in sorted(names):
                if Path(name).name != name or not name.endswith('.json'):
                    raise ValueError('Metadata archive requires original JSON response pages')
                page = metadata.validate_page(json.loads((target/name).read_text()), total)
                total = int(page['hitCount'])
                for entry in page['entries']:
                    identity = entry['id']
                    if identity in seen or identity.rsplit('_', 1)[1] != str(spec['taxid']):
                        raise ValueError('Duplicate RNA metadata or metadata from another species')
                    seen.add(identity)
                artifacts[name] = dict(sha256=sha(target/name))
            if not total or len(seen) != total:
                raise ValueError('RNAcentral metadata pagination is incomplete')
            save(target/'complete.json', dict(identity=dict(species=spec['species'],taxid=spec['taxid']),
                 records=total,artifacts=artifacts))
            continue
        expected = [source_path(identifier) for identifier in identifiers]
        if manifest.get('direct_sources'):
            for identifier in identifiers:
                target = data/source_path(identifier)
                target.parent.mkdir(parents=True, exist_ok=True)
                source = Path(paths['source__'+identifier]).resolve(strict=True)
                if not target.exists():
                    target.symlink_to(source)
                elif target.resolve() != source:
                    raise ValueError('Source staging path already belongs to another file: '+identifier)
        else:
            unpack(paths[group], data, expected)
        for identifier in identifiers:
            if identifier == 'dfam-human-consensus':
                continue
            path = data/source_path(identifier)
            save(receipts/(identifier+'.json'), dict(spec=sources[identifier],path=str(path),sha256=sha(path)))
    return spec, sources


def prepare_genome(spec, sources, stage):
    """Surface/MERR need no transcript FASTA; preserve the same GFF supplement."""
    builder = module('prepare-ensembl')
    root = stage/'result/common/genome-only'/spec['species']
    root.mkdir(parents=True, exist_ok=True)
    roles = ['genome','gtf'] + (['gff3'] if spec['species']=='fruit-fly' else [])
    paths = {role: builder.validated_source('ensembl-'+spec['species']+'-'+role,stage,sources)[0]
             for role in roles}
    for role, name in [('genome','genome.fa'),('gtf','annotation.gtf')]:
        with gzip.open(paths[role], 'rb') as inp,(root/name).open('wb') as out:
            shutil.copyfileobj(inp, out, 8*1024*1024)
    if 'gff3' in paths:
        gtf = builder.transcripts(paths['gtf'])
        annotation = builder.merge_annotations(gtf, builder.read_gff(paths['gff3']))
        with (root/'annotation.gtf').open('a') as out:
            for line in builder.supplementary_gtf({k:v for k,v in annotation.items() if k not in gtf}):
                out.write(line)
    return root


def compile_sources(manifest, paths, work, *, allow_network=True, method_cache_root=None):
    pid, name = manifest['pipeline_id'], manifest['species']
    revision = manifest.get('reference_revision')
    schema = manifest.get('reference_schema')
    if pid == 'cell21' and (revision or schema):
        if (revision != 'paperlike-unified-sources-v3' or name != 'human'
                or schema != 'cell21-paperlike-repeat-trna-v1'):
            raise ValueError('The selected Cell21 reference schema is human-specific or incompatible')
    if manifest.get('direct_sources'):
        paths = bind_uploaded_sources(pid, name, paths, manifest.get('source_schema', ORIGINAL_SCHEMA))
    work = Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    stage = work/'01-build-reference'
    if not (work/'config').exists():
        (work/'config').symlink_to(ROOT/'config', target_is_directory=True)
    spec, sources = stage_inputs(
        manifest,
        paths,
        stage,
        allow_network=allow_network,
        method_cache_root=method_cache_root,
    )
    minimal = manifest.get('source_schema') == MINIMAL_SCHEMA
    if minimal:
        declared = {i for ids in input_groups(pid, name).values() for i in ids}
        sources = {i: s for i, s in sources.items() if i in declared}
    builder = module('build-ensembl-workflow-references')
    if pid in {'surface','merr'}:
        ensembl = prepare_genome(spec, sources, stage)
        result = dict(genome=ensembl/'genome.fa',gtf=ensembl/'annotation.gtf')
        if pid == 'surface':
            result['adapter'] = paths['source__adapter'] if manifest.get('direct_sources') else paths['adapter']
        return result
    builder.ensembl.prepare(spec, stage, sources,
        annotation_only=minimal and pid not in {'amour', 'scoops', 'ont'})
    ensembl = stage/'result/common/ensembl/complete-v2'/name
    if pid in {'amour','scoops','ont'}:
        result = {r:ensembl/(r+'.fa' if r=='transcripts' else r+'.tsv')
                  for r in ['transcripts','tx2gene','tx2type','rna_coordinates']}
        if pid == 'ont':
            output = work/'ont-transcript-to-gene.tsv'
            module('export-upload-bundle').ont_table(output,
                [dict(role='rna_coordinates',absolute_path=str(result['rna_coordinates']))],
                ensembl,json.loads((ensembl/'complete.json').read_text()))
            result = dict(genome=ensembl/'genome.fa',transcripts=result['transcripts'],tx2gene=output)
        return result
    central = module('prepare-rnacentral')
    taxids = {spec['taxid'], *spec.get('annotation_taxids', [])}
    base = stage/'result/common/rnacentral/direct-v3'/name
    if 'rnacentral-'+name+'-sequences' in sources:
        providers, report = central.prepare_experts(stage,sources,taxids)
        central.prepare_species(spec,stage,sources,providers,report,ensembl)
        if not minimal or pid not in {'spcgrna', 'tnorna'}:
            module('join-direct-source-annotations').prepare(spec,stage,sources)
    if not minimal or pid != 'cell24':
        module('prepare-mirbase').prepare(spec,stage,sources,ensembl,base)
    mirbase = stage/'result/common/mirbase/direct-v1'/name
    centralroot = stage/'result/common/rnacentral/direct-joined-v2'/name
    if pid == 'cell21':
        paperlike = manifest.get('reference_revision') == 'paperlike-unified-sources-v3'
        policy = config('cell21-human-reference-policy.json' if paperlike else 'cell21-reference-policy.json')
        if paperlike:
            library, report = module('prepare-cell21-paperlike').prepare(spec, stage, policy)
        else:
            library, report = module('prepare-cell21-sources').prepare(spec,stage,policy)
        result = {role:library/file for role,file in dict(repeat_fasta='repeat.fa',trna_fasta='trna.fa',
            annotation='annotation.bed',compatible_annotation='annotation.bed',metadata='annotation-metadata.tsv',
            reference_loci='reference-loci.tsv',reference_catalog='rna-catalog.tsv',rna_fasta='rna.fa').items()}
        if paperlike:
            result.update(repeat_segments=library/'repeat-segments.tsv',
                          trna_sequences=library/'trna-sequences.tsv')
        result['genome'] = ensembl/'genome.fa'
        if name == 'human':
            repeat, _ = module('prepare-cell21-repeat-filter').prepare(stage,config('cell21-repeat-filter-policy.json'))
            result.update(retroviral_fasta=repeat/'retroviral.fa',retroviral_metadata=repeat/'family-metadata.tsv')
            for role in ['DV','ZV','HCV_JFH1']:
                result[role+'_fasta'] = stage/'data/sources'/source_path('cell21-human-filter-'+role)
        return result
    if pid == 'cell24':
        library, _ = module('build-cell24-workflow-references').source_library(spec,stage,sources)
        return dict(ncrna_fasta=library/'ncrna.fa',ncrna_metadata=library/'ncrna-metadata.tsv',
                    adapters_fasta=library/'adapters.fa',genome=ensembl/'genome.fa',gtf=ensembl/'annotation.gtf')
    if pid == 'rpal':
        library, _ = module('build-rpal-supported-references').source_library(spec,stage,config('rpal-reference-policy.json'))
        return dict(transcripts=library/'ncrna.fa',transcript_family=library/'transcript2family.csv',
                    rna_metadata=library/'transcripts.tsv',rna_coordinates=library/'rna_coordinates.tsv',rna_catalog=library/'rna_catalog.tsv')
    if pid == 'vegf':
        module('prepare-vegf-metadata').prepare(stage,[spec],sources)
        model = module('build-vegf-workflow-references')
        library, _ = model.source_library(spec,stage,config('vegf-reference-policy.json'),
                                         reference_revision=model.ALIASED_REVISION,source_specs=sources)
        return dict(transcripts=library/'ncrna.fa',transcripts_metadata=library/'transcripts.tsv',
                    rna_coordinates=library/'rna_coordinates.tsv',rna_catalog=library/'rna_catalog.tsv')
    if pid == 'ev':
        library, _ = module('build-ev-workflow-references').source_library(spec,stage,sources)
        result = dict(genome=ensembl/'genome.fa',features=library/'features.bed',feature_map=library/'feature-map.tsv')
        if name == 'human':
            genes, _ = module('prepare-ev-gene-aggregation').prepare(stage)
            result.update(feature_gene_map=genes/'feature-gene-aggregation.tsv',gene_annotation=genes/'annotation.gtf')
        model = module('augment-ev-sequence-sources')
        mapping = list(model.table(result['feature_map']))
        sequences = model.source_sequences(mapping,{'RNAcentral':centralroot/'rna.fa','miRBase':mirbase/'mature.fa'})
        result['rna_fasta'] = work/'rna_fasta.fa'
        with result['rna_fasta'].open('w') as out:
            for identity, sequence in sorted(sequences.items()):
                out.write('>'+identity+'\n'+sequence+'\n')
        return result
    if pid in {'spcgrna','tnorna'}:
        # Parse original source dumps; these are internal compiler databases only.
        import rfam_subset
        rfam_subset.prepare(stage,sources,spec,module)
        model = module('build-analchem-workflow-references')
        common = model.shared_sources(stage)
        records = model.model.ensembl_records(ensembl,spec)
        records.extend(model.model.rfam_records(common['library'],common['origins'],spec))
        output = work/'analchem-sources'
        model.model.write_library(output,records,mirbase)
        return {role:(mirbase/file if role in {'mature','hairpin'} else output/file)
                for role,file in model.FILES.items()}
    raise ValueError('Unsupported workflow')


def main():
    request = json.loads(Path(sys.argv[1]).read_text())
    paths = {role:([Path(p) for p in path] if isinstance(path,list) else Path(path)) for role,path in request['paths'].items()}
    allow_network = request.get('allow_network', True)
    if not isinstance(allow_network, bool):
        raise ValueError('Reference compilation request has an invalid allow_network value')
    method_cache_root = request.get('method_cache_root')
    if method_cache_root is not None and not isinstance(method_cache_root, str):
        raise ValueError('Reference compilation request has an invalid method_cache_root value')
    result = compile_sources(
        request['manifest'],
        paths,
        Path(request['work']),
        allow_network=allow_network,
        method_cache_root=method_cache_root,
    )
    save(request['output'], {role:str(path) for role,path in result.items()})


if __name__ == '__main__':
    main()
