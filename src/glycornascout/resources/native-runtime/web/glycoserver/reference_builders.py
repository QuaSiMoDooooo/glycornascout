"""Build native reference assets exclusively from a staged upload's source files."""
from __future__ import annotations

import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import time


def inspect_fasta(path, role):
    """Validate source records in bounded chunks, including chromosome-scale files."""
    headers = re.compile(rb'^>[^\r\n]*', re.MULTILINE)
    allowed = b'ACGTUNRYKMSWBDHVacgtunrykmswbdhv\r\n \t'
    identifiers = set()
    length = 0
    pending = b''
    seen_header = False
    continuation = False
    with Path(path).open('rb') as handle:
        while block := handle.read(8 * 1024 * 1024):
            data = pending + block
            pending = b''
            split = data.rfind(b'\n')
            tail = data[split + 1:]
            # Only incomplete headers need buffering. An unwrapped chromosome
            # sequence may be gigabytes long and must remain chunked too.
            if tail.startswith(b'>') and (split >= 0 or not continuation):
                pending = tail
                if len(pending) > 1024 * 1024:
                    raise ValueError('FASTA identifier line exceeds 1 MiB: ' + role)
                data = data[:split + 1] if split >= 0 else b''
            if not data:
                continue
            if continuation:
                data = b' ' + data
            if not seen_header and data.strip() and not data.lstrip(b'\r\n \t').startswith(b'>'):
                raise ValueError('Sequence before FASTA identifier: ' + role)
            if b'>' in data:
                for match in headers.finditer(data):
                    fields = match.group()[1:].split()
                    if not fields or fields[0] in identifiers:
                        raise ValueError('Duplicate or empty FASTA identifier: ' + role)
                    identifiers.add(fields[0])
                    seen_header = True
                sequences = headers.sub(b'', data)
            else:
                sequences = data
            if sequences.translate(None, allowed):
                raise ValueError('Invalid reference FASTA: ' + role)
            length += len(sequences.translate(None, b'\r\n \t'))
            continuation = not data.endswith(b'\n')
        if pending:
            if pending.startswith(b'>'):
                fields = pending[1:].split()
                if not fields or fields[0] in identifiers:
                    raise ValueError('Duplicate or empty FASTA identifier: ' + role)
                identifiers.add(fields[0])
            elif pending.strip():
                if not seen_header or pending.translate(None, allowed):
                    raise ValueError('Invalid reference FASTA: ' + role)
                length += len(pending.strip())
    return len(identifiers), length


def build_reference(reference, manifest, config, threads=4):
    """Return job-local native assets; never resolve prepared reference paths."""
    from .workflow import sha256
    from .reference_contracts import (PAPERLIKE_REVISION, PAPERLIKE_SCHEMA,
        optional_roles, reference_method_contract,
        reference_schema as normalize_reference_schema, required_roles)
    reference=Path(reference).resolve()
    pid=manifest['pipeline_id']; species=manifest['species']
    selected_schema = normalize_reference_schema(
        pid, species, manifest.get('reference_revision'), manifest.get('reference_schema'))
    selected_revision = manifest.get('reference_revision')
    if selected_schema == PAPERLIKE_SCHEMA:
        selected_revision = PAPERLIKE_REVISION
    manifest = dict(manifest)
    if selected_revision is not None:
        manifest['reference_revision'] = selected_revision
    if selected_schema is not None:
        manifest['reference_schema'] = selected_schema
    sources={item['role']:reference/item['path'] for item in manifest['files']}
    expected_roles=required_roles(pid,species,manifest.get('reference_snapshot'),
                                  selected_revision, reference_schema=selected_schema)
    if not expected_roles <= set(sources) <= expected_roles | optional_roles(
            pid,manifest.get('reference_snapshot'),selected_revision,selected_schema):
        raise ValueError('Uploaded reference roles do not match the workflow')
    for role,path in sources.items():
        if not path.resolve().is_relative_to(reference) or not path.is_file():
            raise ValueError('Reference source is missing or leaves the upload: '+role)
    for item in manifest['files']:
        if item.get('sha256') and sha256(sources[item['role']]) != item['sha256']:
            raise ValueError('Uploaded reference source checksum mismatch: '+item['role'])
    if pid == 'cell21' and manifest.get('reference_snapshot') == 'unified-2026-11-07-v1':
        from .unified_cell21_uploads import build_reference as build_cell21
        # Bind the builder beside the template's explicit native aligner. The
        # delegated builder checks its 2.4.4 version and all companion binaries.
        tools = dict(config.get('tools', {}))
        if not tools.get('cell21_bowtie2_build') and tools.get('cell21_bowtie2'):
            aligner = Path(tools['cell21_bowtie2'])
            if not aligner.is_absolute() or aligner.name != 'bowtie2' or not aligner.is_file():
                raise ValueError('Configure an absolute native Cell21 Bowtie2 executable')
            tools['cell21_bowtie2_build'] = str(aligner.with_name('bowtie2-build'))
        return build_cell21(reference, manifest, dict(config, tools=tools), threads=threads)
    built=reference/'built'
    built.mkdir(exist_ok=True)
    from .reference_integrity import audit_reference, summary
    annotation_audit = audit_reference(pid, species, sources, built/'library-integrity.json',
                                       reference_snapshot=manifest.get('reference_snapshot'),
                                       reference_revision=selected_revision,
                                       reference_schema=selected_schema,
                                       method_contract=reference_method_contract(pid, species, reference))
    for role, expected in manifest.get('annotation_integrity', {}).get('annotation_sha256', {}).items():
        if annotation_audit['annotation_sha256'].get(role) != expected:
            raise ValueError('Uploaded reference differs from its annotation manifest checksum: '+role)
    assets={}; commands=[]
    environment=dict(os.environ)
    environment['PATH']=str(Path(config['environment_prefix'])/'bin')+os.pathsep+environment.get('PATH','')
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):environment[name]='1'
    t=str(threads)
    def run(args):
        args=list(map(str,args));commands.append(args)
        with (built/'commands.log').open('a',buffering=1) as log:
            log.write(json.dumps(dict(start=time.time(),command=args))+'\n')
            subprocess.run(args,check=True,env=environment,cwd=built,stdout=log,stderr=log)
    def source(role):
        path=sources[role]
        if path.name.endswith('.gz'):
            out=built/(role+('.fa' if next(x for x in manifest['files'] if x['role']==role)['format']=='FASTA' else '.tsv'))
            with gzip.open(path,'rb') as inp,out.open('wb') as dest:shutil.copyfileobj(inp,dest,8*1024*1024)
            return out
        return path
    def fasta(role):
        path=source(role); count,length=inspect_fasta(path,role)
        if not count or not length:
            if not (pid in {'spcgrna','tnorna'} and species=='yeast' and role in {'mature','hairpin'}):
                raise ValueError('Empty reference FASTA: '+role)
        return path,length
    def bt(role,key):
        path,_=fasta(role);prefix=built/key
        run(['bowtie2-build','--threads',t,path,prefix]); assets[key]=prefix
        return path
    if pid=='surface':
        genome,length=fasta('genome');index=built/'star';index.mkdir(exist_ok=True)
        # Native reference settings: human v29 overhang 74, mouse vM24 99,
        # multispecies 100; small yeast genome uses a reduced suffix-array prefix.
        overhang=74 if species=='human' else 99 if species=='mouse' else 100
        nbase=min(14,max(1,int(math.log2(length)/2-1)))
        run(['STAR','--runMode','genomeGenerate','--runThreadN',t,'--genomeDir',index,
             '--genomeFastaFiles',genome,'--sjdbGTFfile',source('gtf'),'--sjdbOverhang',str(overhang),
             '--genomeSAindexNbases',str(nbase)])
        assets.update(star=index,gtf=source('gtf'),adapter=source('adapter'),genome_fasta=genome)
    elif pid=='merr':
        genome,_=fasta('genome');prefix=built/'genome'
        run(['hisat2-build','-p',t,genome,prefix]);assets.update(hisat2=prefix,gtf=source('gtf'),genome_fasta=genome)
    elif pid in {'amour','scoops'}:
        transcripts,_=fasta('transcripts');index=built/'transcripts.idx'
        run([config['tools']['kallisto'],'index','-k','31','-i',index,transcripts])
        assets.update(kallisto=index,transcripts=transcripts,tx2gene=sources['tx2gene'],tx2type=sources['tx2type'])
    elif pid in {'spcgrna','tnorna'}:
        transcripts,_=fasta('blast_fasta');prefix=built/'targets'
        run(['makeblastdb','-in',transcripts,'-dbtype','nucl','-out',prefix])
        assets.update(blast=prefix,blast_metadata=source('blast_metadata'),mature=fasta('mature')[0],hairpin=fasta('hairpin')[0])
    elif pid=='cell24':
        adapters,_=fasta('adapters_fasta');prefix=built/'adapters'
        run(['bowtie-build',adapters,prefix]);assets['adapters']=prefix
        assets['adapters_fasta']=adapters
        assets['ncrna_fasta']=bt('ncrna_fasta','ncrna');assets['genome_fasta']=bt('genome','genome')
        for role in ('ncrna_metadata', 'gtf'):
            if role in sources:assets[role]=source(role)
        run(['samtools','faidx',assets['genome_fasta']])
    elif pid=='ont':
        for role,preset in [('transcripts',['-x','map-ont']),('genome',['-x','splice','-k14'])]:
            seq,_=fasta(role);index=built/(role+'.mmi')
            run(['minimap2',*preset,'-t',t,'-d',index,seq]);assets[role[:-1]+'_index' if role=='transcripts' else 'genome_index']=index
            assets['transcripts' if role=='transcripts' else 'genome_fasta']=seq
        assets['tx2gene']=source('tx2gene')
    elif pid in {'rpal','vegf'}:
        transcripts=bt('transcripts','bowtie2')
        if pid=='rpal':
            # The native site module obtains FASTA as <Bowtie2 prefix>.fa.
            link=built/'bowtie2.fa'
            if link.is_symlink() and link.resolve()==transcripts.resolve():pass
            elif link.exists() or link.is_symlink():raise ValueError('Unexpected reference FASTA at '+str(link))
            else:link.symlink_to(transcripts)
            run(['samtools','faidx',link]);assets['transcripts']=link
            assets['transcript_family']=sources['transcript_family']
            details_role = 'rna_metadata' if 'rna_metadata' in sources else 'transcript_details'
            if details_role in sources:
                # long_rrna_annotation reads this adjacent metadata file.
                assets['transcript_family']=built/'transcript-family.csv'
                shutil.copyfile(source('transcript_family'),assets['transcript_family'])
                shutil.copyfile(source(details_role),built/'transcripts.tsv')
                assets['rna_metadata']=built/'transcripts.tsv'
        else:assets.update(transcripts=transcripts,transcripts_metadata=source('transcripts_metadata'))
    elif pid=='ev':
        genome=bt('genome','bowtie2');run(['samtools','faidx',genome])
        assets.update(genome_fasta=genome,features=source('features'),feature_map=source('feature_map'))
        if manifest.get('reference_snapshot') == 'unified-2026-11-07-v1':
            assets['genome_fai']=Path(str(genome)+'.fai')
            for role in ('feature_gene_map', 'gene_annotation', 'rna_fasta'):
                if role in sources:assets[role]=source(role)
        elif species=='human':assets['feature_author_map']=source('feature_author_map')
        else:assets.update(genome_fai=Path(str(genome)+'.fai'),assembly_report=source('assembly_report'))
    elif pid=='cell21':
        for role in ['repeat','trna','genome']+(['DV','ZV','HCV_JFH1','retroviral'] if species=='human' else []):
            genome=bt(role+'_fasta' if role!='genome' else role,role)
        # All projection inputs are supplied by this same upload, including the
        # original-human to RNAcentral sequence correspondence lookup.
        def bundle(folder,projection=False):
            folder.mkdir(parents=True,exist_ok=True)
            layers=[]
            for role in ('repeat','trna'):
                path=source('projection_'+role if projection else role+'_fasta')
                layers.append(dict(name=role,fasta=os.path.relpath(path,folder),bowtie2_index='unused'))
            data=dict(cascade=layers,reference_loci=None if species=='human' and not projection else
                      os.path.relpath(source('projection_loci' if projection else 'reference_loci'),folder),
                      annotation_bed12=os.path.relpath(source('annotation'),folder),
                      annotation_metadata=os.path.relpath(source('metadata'),folder),
                      annotation_genome_compatible_bed12=os.path.relpath(source('compatible_annotation'),folder))
            dest=folder/'main/config/bundle.json';dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_text(json.dumps(data,indent=2)+'\n')
        bundle(reference)
        if species=='human':bundle(reference/'projection',True)
        genome=fasta('genome')[0];run(['samtools','faidx',genome])
        assets.update(annotation=source('annotation'),metadata=source('metadata'),genome_fasta=genome)
    for role in ('rna_coordinates', 'rna_catalog'):
        if role in sources:
            assets[role] = source(role)
    for role,value in assets.items():
        if not Path(value).resolve().is_relative_to(reference):raise ValueError('Built reference leaves the uploaded bundle: '+role)
    result=dict(pipeline_id=pid,species=species,assets={key:str(Path(value).relative_to(reference)) for key,value in assets.items()})
    for field, value in (('reference_snapshot', manifest.get('reference_snapshot')),
                         ('reference_revision', selected_revision),
                         ('reference_variant', selected_revision),
                         ('reference_schema', selected_schema)):
        if value is not None:
            result[field] = value
    # Publish the resolver only after every build command has succeeded.
    (reference/'web-assets.json').write_text(json.dumps(result,indent=2)+'\n')
    report=dict(pipeline_id=pid,species=species,commands=commands,annotation_integrity=summary(annotation_audit),
                inputs={role:dict(path=str(path.relative_to(reference)),sha256=sha256(path)) for role,path in sources.items()},
                assets=result['assets'],status='completed')
    for field in ('reference_snapshot', 'reference_revision', 'reference_variant', 'reference_schema'):
        if field in result:
            report[field] = result[field]
    (built/'build-report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


def patch_runtime(text,pid):
    """Require a completed uploaded-reference resolver in a job's source snapshot."""
    marker='def resolve_assets(study, reference, species):\n'
    if text.count(marker)!=1:raise ValueError('Native reference resolver signature changed')
    addition='''    reference_root=Path(reference).resolve()
    payload=json.loads((reference_root/'web-assets.json').read_text())
    if payload['species']!=species or payload['pipeline_id']!=PIPELINE_ID:
        raise ValueError('Uploaded reference does not match the native workflow')
    selected={key:str(reference_root/value) for key,value in payload['assets'].items()}
    if any(not Path(value).resolve().is_relative_to(reference_root) for value in selected.values()):
        raise ValueError('Uploaded reference asset leaves the job')
    return selected
'''.replace('PIPELINE_ID',repr(pid))
    text=text.replace(marker,marker+addition)
    if pid=='scoops':
        marker="def kallisto_executable(config, reference):\n"
        if text.count(marker)!=1:raise ValueError('Native kallisto selector signature changed')
        text=text.replace(marker,marker+"    return config['tools']['kallisto']\n")
    if pid=='surface':
        old="adapter=self.project/'rawdata/newdata-csRNA/20 GB Surface-seq/GSE150237/reference/surface_seq_3prime_adapter.fa'"
        if old not in text:raise ValueError('Surface adapter binding changed')
        text=text.replace(old,"adapter=Path(self.assets['adapter'])")
    return text
