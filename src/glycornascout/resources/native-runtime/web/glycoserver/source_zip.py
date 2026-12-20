# Purpose: Accept a single ZIP of simply named original reference sources
# Created: 2026-11-30
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations

import fcntl
import json
from pathlib import Path, PurePosixPath
import shutil
import stat
import tempfile
import zipfile

from .source_compiler import source_contract as contract
from .compact_references import encoded, sha

SCHEMA = 'original-source-zip-v3'
PAGED_SCHEMA = 'original-source-zip-v2'
LEGACY_SCHEMA = 'original-source-zip-v1'
SCHEMAS = {SCHEMA, PAGED_SCHEMA, LEGACY_SCHEMA}
ROLE = 'reference_bundle'
MAX_ENTRIES = 10000
MAX_EXPANDED = 300 * 1024**3


def selected(design):
    return (isinstance(design, dict) and design.get('reference_source') == 'custom'
            and design.get('reference_input_schema') in SCHEMAS)


def filename(identifier, species):
    """Public role names do not encode the example's species or database release."""
    prefix = 'ensembl-'+species+'-'
    if identifier.startswith(prefix):
        return {'genome':'genome.fa.gz', 'gtf':'annotation.gtf.gz',
                'gff3':'annotation.gff3.gz', 'cdna':'cdna.fa.gz',
                'ncrna':'ncrna.fa.gz'}[identifier.removeprefix(prefix)]
    if identifier == 'rnacentral-'+species+'-sequences':return 'rna.fa.gz'
    if identifier == 'rnacentral-'+species+'-bed':return 'rna.bed.gz'
    if identifier == 'rnacentral-'+species+'-gff3':return 'rna.gff3.gz'
    if identifier == 'ncbi-'+species+'-assembly-report':return 'assembly_report.txt'
    if identifier == 'mirbase-mature-fa':return 'mature.fa'
    if identifier == 'mirbase-hairpin-fa':return 'hairpin.fa'
    if identifier == 'mirbase-'+species+'-gff':return 'mirbase.gff3'
    if identifier == 'adapter':return 'adapter.fa'
    if identifier == 'ncbi-cell24-precursor-records':
        original = Path(contract.source_path(identifier)).name
        return 'precursor'+''.join(Path(original).suffixes)
    if identifier == 'ncbi-gene-'+species+'-info':return 'gene_info.gz'
    if identifier.startswith('rfam-database_files-'):
        return 'rfam/'+Path(contract.source_path(identifier)).name
    return Path(contract.source_path(identifier)).name


def requirements(pid, species, schema=SCHEMA):
    if pid not in contract.PIDS or species not in {s['species'] for s in contract.config('species.json') if s['core']}:
        raise ValueError('Select a supported workflow and species for the reference ZIP')
    rows=[]
    for item in contract.requirements(pid, species):
        row=dict(item)
        row['description'] = row['description'].split('. Selected species:')[0].split('. Official all-species source;')[0]
        identifier=row['source_id']
        if identifier == 'rfam-family-fastas':
            families=[i for i in contract.input_groups(pid,species)['rfam'] if i.startswith('rfam-RF')]
            if schema == LEGACY_SCHEMA:
                row.update(name='rfam/*.fa.gz', names=['rfam/'+filename(i,species) for i in families],
                           description='Complete Rfam family sequences: '+', '.join(filename(i,species) for i in families)+'.')
            else:
                from . import rfam_sources
                row.update(name=rfam_sources.NAME,names=[rfam_sources.NAME],multiple=False,
                           description=rfam_sources.DESCRIPTION,source_url=rfam_sources.DIRECTORY_URL,
                           families=rfam_sources.family_details(pid,species))
        elif identifier == 'rnacentral-metadata-pages':
            if schema == SCHEMA:
                from . import rnacentral_sources
                row.update(name=rnacentral_sources.NAME,names=[rnacentral_sources.NAME],format='JSON.gz',
                           multiple=False,accept='.json.gz',description=rnacentral_sources.DESCRIPTION,
                           source_url=rnacentral_sources.source_url(species))
            else:
                row.update(name='rna_metadata/page-*.json',names=[],
                           description='All original RNAcentral metadata response pages for native rPAL family assignment. Name them page-000001.json, page-000002.json, and so on.')
        else:
            row.update(name=filename(identifier,species),names=[filename(identifier,species)])
        row['description'] = row['description'].rstrip('. ') + '.'
        rows.append(row)
    return rows


def inspect(path, design):
    """Check archive names and container safety; biological contents are deferred."""
    pid,species=design['pipeline_id'],design['species']
    schema=design.get('reference_input_schema',SCHEMA)
    if schema not in SCHEMAS:raise ValueError('Unsupported reference ZIP schema')
    rows=requirements(pid,species,schema)
    expected={PurePosixPath(name).name:(row['role'], name) for row in rows for name in row['names']}
    pages=schema != SCHEMA and any(row['source_id']=='rnacentral-metadata-pages' for row in rows)
    found={};page_files=[];seen=set()
    try:
        with zipfile.ZipFile(path) as archive:
            entries=archive.infolist()
            if len(entries)>MAX_ENTRIES or sum(i.file_size for i in entries)>MAX_EXPANDED:
                raise ValueError('Reference ZIP exceeds the supported file count or expanded size')
            for entry in entries:
                name=entry.filename
                parts=name.rstrip('/').split('/')
                mode=entry.external_attr >> 16
                if (not name or PurePosixPath(name).is_absolute() or '\\' in name or ':' in name
                        or any(p in {'','.','..'} for p in parts) or any(ord(c)<32 for c in name)
                        or entry.flag_bits & 1 or stat.S_IFMT(mode) not in (0,stat.S_IFDIR,stat.S_IFREG)):
                    raise ValueError('Reference ZIP contains an unsafe or encrypted entry: '+name)
                if name.casefold() in seen:raise ValueError('Reference ZIP contains duplicate paths: '+name)
                seen.add(name.casefold())
                if entry.is_dir():continue
                basename=parts[-1]
                if basename in expected:
                    if basename in found:raise ValueError('Reference ZIP contains duplicate required filename: '+basename)
                    found[basename]=name
                elif pages and basename.startswith('page-') and basename.endswith('.json'):
                    if any(PurePosixPath(n).name==basename for n in page_files):
                        raise ValueError('Reference ZIP contains duplicate metadata page: '+basename)
                    page_files.append(name)
            missing=[name for basename,(_,name) in expected.items() if basename not in found]
            if pages and not page_files:missing.append('rna_metadata/page-*.json')
            if missing:
                raise ValueError('Missing required files: '+', '.join(sorted(missing))+'. Add these files and upload the ZIP again.')
    except zipfile.BadZipFile as error:
        raise ValueError('The uploaded file is not a readable ZIP. Upload a new reference ZIP.') from error
    members={}
    for basename,(role,public_name) in expected.items():
        members.setdefault(role,[]).append(dict(member=found[basename],name=public_name))
    if pages:members['source__rnacentral-metadata-pages']=[dict(member=n,name='rna_metadata/'+PurePosixPath(n).name) for n in sorted(page_files)]
    return dict(input_schema=schema,pipeline_id=pid,species=species,
                assembly=contract.species_spec(species)['assembly'],members=members,
                validation='filenames_checked')


def normalize(path, directory, design):
    """Compile in the worker and always remove extracted temporary sources."""
    from . import raw_references
    from .raw_references import reference_method
    path=Path(path);directory=Path(directory)
    work=directory/'raw-reference-conversion';work.mkdir(exist_ok=True)
    receipt,output=work/'complete.json',work/'native-reference.zip'
    digest=sha(path)
    with (work/'conversion.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        expected_method = reference_method(design)
        if receipt.is_file():
            saved=json.loads(receipt.read_text())
            if saved['input_sha256']!=digest or sha(output)!=saved['output_sha256']:
                raise ValueError('Uploaded reference ZIP changed after compilation')
            saved_manifest = saved.get('manifest') or {}
            if any(saved_manifest.get(key) != value for key, value in expected_method.items()):
                raise ValueError('Uploaded reference method changed after compilation')
            return str(output)
        profile=inspect(path,design)
        temporary_output=output.with_suffix('.part')
        try:
            with tempfile.TemporaryDirectory(prefix='sources-',dir=work) as temporary:
                folder=Path(temporary);paths={}
                with zipfile.ZipFile(path) as archive:
                    for role,members in profile['members'].items():
                        targets=[]
                        for item in members:
                            target=folder/'sources'/item['name'];target.parent.mkdir(parents=True,exist_ok=True)
                            with archive.open(item['member']) as inp,target.open('wb') as out:
                                shutil.copyfileobj(inp,out,8*1024*1024)
                            targets.append(target)
                        paths[role]=targets if role in {'source__rfam-family-fastas','source__rnacentral-metadata-pages'} else targets[0]
                if profile['input_schema'] != LEGACY_SCHEMA and 'source__rfam-family-fastas' in paths:
                    from . import rfam_sources
                    expected=[row['filename'] for row in rfam_sources.family_details(design['pipeline_id'],design['species'])]
                    paths['source__rfam-family-fastas']=rfam_sources.split_families(
                        paths['source__rfam-family-fastas'][0],folder/'rfam-families',expected)
                if profile['input_schema'] == SCHEMA and 'source__rnacentral-metadata-pages' in paths:
                    from . import rnacentral_sources
                    paths['source__rnacentral-metadata-pages']=rnacentral_sources.expand(
                        paths['source__rnacentral-metadata-pages'][0],folder/'rnacentral-metadata')
                manifest=dict(pipeline_id=design['pipeline_id'],species=design['species'],assembly=profile['assembly'],
                              direct_sources=True,source_schema=contract.MINIMAL_SCHEMA,files=[])
                manifest.update(expected_method)
                try:
                    native,files=raw_references.expand(manifest,paths,folder/'compiled')
                finally:
                    log=folder/'compiled/compile.log'
                    if log.is_file():shutil.copyfile(log,work/'compile.log')
                with zipfile.ZipFile(temporary_output,'w',compression=zipfile.ZIP_STORED,allowZip64=True) as archive:
                    archive.writestr('web-reference.json',encoded(native))
                    for row in native['files']:archive.write(files[row['role']],native['reference_root']+'/'+row['path'])
                temporary_output.replace(output)
            receipt.write_bytes(encoded(dict(input_path=str(path.resolve()),input_schema=profile['input_schema'],
                input_sha256=digest,output_sha256=sha(output),manifest=native)))
            return str(output)
        finally:
            temporary_output.unlink(missing_ok=True)
