#!/usr/bin/env python3
# Purpose: Export index-free unified source bundles that satisfy the Webserver's full-library upload annotation contract
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Build offline distribution material; do not change the production catalogue."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import sys
import tempfile
import zipfile

MAIN=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('unified_bundle_indexes',Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder=importlib.util.module_from_spec(spec);spec.loader.exec_module(builder)


def ont_table(destination,source_rows,common,common_report):
    """Retain the full source-position schema expected by existing ONT results."""
    source={r['role']:Path(r['absolute_path']) for r in source_rows}
    gtf=common/'annotation.gtf'
    if builder.ensembl.digest(gtf)!=common_report['artifacts']['annotation.gtf']['sha256']:
        raise ValueError('Direct gene annotation changed before ONT export')
    annotation=builder.ensembl.transcripts(gtf)
    fields=['transcript_id','source_transcript_id','gene_id','source_gene_id','gene_name','gene_type','transcript_type',
            'chromosome','strand','start_1','end_1','exon_count','spliced_length','fasta_length','exon_blocks','reference_sha256','assembly']
    seen=set()
    with source['rna_coordinates'].open() as stream,destination.open('w') as out:
        writer=csv.DictWriter(out,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader()
        for row in csv.DictReader(stream,delimiter='\t'):
            identity=row['reference_id'];info=annotation.get(identity)
            if identity in seen:raise ValueError('ONT export has multiple transcript occurrences requiring explicit contract support: '+identity)
            seen.add(identity)
            if info is None or info['gene_id']!=row['gene_id'] or row['location_kind']!='genomic':
                raise ValueError('ONT export requires directly verified same-release transcript annotations: '+identity)
            writer.writerow(dict(transcript_id=identity,source_transcript_id=identity,gene_id=info['gene_id'],source_gene_id=info['gene_id'],
                                 gene_name=info['gene_name'],gene_type=info['gene_type'],transcript_type=row['rna_type'],chromosome=row['chrom'],strand=row['strand'],
                                 start_1=int(row['start_0'])+1,end_1=row['end_exclusive'],exon_count=len(json.loads(row['exon_blocks'])),
                                 spliced_length=row['sequence_length'],fasta_length=row['sequence_length'],exon_blocks=row['exon_blocks'],
                                 reference_sha256=row['reference_sha256'],assembly=row['assembly']))
    return dict(records=len(seen),annotation_gtf_sha256=common_report['artifacts']['annotation.gtf']['sha256'])


def export(pid,species,stage,webserver,archive=False,reference_revision=None,
           native_reference_revision=None,native_manifest_sha256=None):
    sys.path.insert(0,str(webserver/'main/webserver'))
    from glycoserver.reference_contracts import required_roles,optional_roles
    from glycoserver.reference_integrity import audit_reference,summary
    for value in (reference_revision,native_reference_revision):
        if value is not None and not re.fullmatch('[a-z0-9][a-z0-9-]*',value):
            raise ValueError('Reference revision must be a safe lowercase identifier')
    if native_manifest_sha256 is not None and not re.fullmatch('[a-f0-9]{64}',native_manifest_sha256):
        raise ValueError('Native manifest pin must be a full SHA-256')
    parent=stage/'result/workflows'/pid
    native_revision=native_reference_revision if native_reference_revision is not None else reference_revision
    native=(parent/native_revision if native_revision else parent)/species
    native_sha256=builder.ensembl.digest(native/'complete.json')
    if native_manifest_sha256 is not None and native_manifest_sha256 != native_sha256:
        raise ValueError('Selected native manifest differs from its explicit checksum pin')
    source_report=json.loads((native/'complete.json').read_text())
    if native_revision is not None:
        identity=source_report['identity']
        recorded=identity.get('reference_revision',identity.get('source_library',{}).get('reference_revision'))
        revision_verified=(recorded==native_revision or recorded is None and native_manifest_sha256==native_sha256)
        if (not revision_verified or identity.get('pipeline_id')!=pid or identity.get('species')!=species
                or identity.get('reference_snapshot')!=builder.SNAPSHOT):
            raise ValueError('Selected source reference revision/identity does not match its package')
    builder.verify(native,source_report['identity'])
    raw_manifest=json.loads((native/'reference-sources.json').read_text())
    rows=[dict(row,absolute_path=str(native/row['path'])) for row in raw_manifest['files']]
    identity=dict(pipeline_id=pid,species=species,reference_snapshot=builder.SNAPSHOT,
                  native_manifest_sha256=native_sha256,
                  export_revision='source-only-cell24-v1' if pid=='cell24' else
                                  'source-only-cell21-v1' if pid=='cell21' else
                                  'source-sequences-v3' if pid=='ev' and reference_revision=='source-sequences-v3'
                                  else 'source-only-v1')
    if reference_revision is not None:identity['reference_revision']=reference_revision
    if native_reference_revision is not None:
        identity.update(native_reference_revision=native_reference_revision,
                        native_revision_binding='explicit-manifest-sha256' if native_manifest_sha256 else 'declared-native-revision')
    parent=stage/'result/source-bundles'/pid
    folder=(parent/reference_revision if reference_revision else parent)/species
    folder.parent.mkdir(parents=True,exist_ok=True)
    with folder.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (folder/'complete.json').is_file():
            result=builder.verify(folder,identity)
        else:
            if folder.exists():raise ValueError('Incomplete source bundle requires inspection: '+str(folder))
            temporary=Path(tempfile.mkdtemp(prefix=species+'-',dir=folder.parent))
            reference=temporary/'reference';(reference/'sources').mkdir(parents=True)
            sources={};files=[];derivation={}
            required=required_roles(pid,species,builder.SNAPSHOT,reference_revision)
            allowed=required|optional_roles(pid,builder.SNAPSHOT)
            for row in rows:
                role='genome' if pid in {'cell24','cell21'} and row['role']=='genome_fasta' else row['role']
                if pid=='ont' and role=='rna_coordinates':continue  # Encoded in the native ONT metadata table below.
                if role not in allowed:raise ValueError('Source role is not supported by the upload contract: '+role)
                if role in sources:raise ValueError('Duplicate uploaded source role: '+role)
                path=Path(row['absolute_path'])
                relative='sources/'+role+path.suffix;target=reference/relative
                if pid=='ont' and role=='tx2gene':
                    common=stage/'result/common/ensembl'/builder.ensembl.PREPARATION_REVISION/species
                    common_report=json.loads((common/'complete.json').read_text())
                    derivation['ont_metadata']=ont_table(target,rows,common,common_report)
                else:builder.link_file(path,target)
                sources[role]=target
                kind=('FASTA' if role.endswith('_fasta') or role in {'genome','transcripts','adapter','mature','hairpin'}
                      else 'GTF' if role in {'gtf','gene_annotation'} else 'BED' if role in {'features','annotation','compatible_annotation'}
                      else 'CSV' if path.suffix=='.csv' else 'TSV')
                files.append(dict(role=role,path=relative,format=kind,required=True,sha256=builder.ensembl.digest(target)))
            if not required<=set(sources):raise ValueError('Source bundle lacks required upload roles')
            audit=audit_reference(pid,species,sources,temporary/'library-integrity.json',reference_snapshot=builder.SNAPSHOT)
            assembly=(source_report['identity']['source_library']['assembly'] if pid in {'cell24','cell21'}
                      else source_report['identity']['assembly'])
            manifest=dict(contract_version=3,pipeline_id=pid,species=species,reference_snapshot=builder.SNAPSHOT,reference_root='reference',
                          assembly=assembly,annotation_integrity=summary(audit),files=files,
                          index_policy='Built in the job from uploaded source files')
            if reference_revision is not None:manifest['reference_revision']=reference_revision
            if native_reference_revision is not None:
                manifest.update(native_reference_revision=native_reference_revision,native_manifest_sha256=native_sha256)
            (temporary/'web-reference.json').write_text(json.dumps(manifest,indent=2)+'\n')
            result=dict(status='source_bundle_audited_not_upload_execution_accepted',identity=identity,derivation=derivation,
                        completed_at=datetime.now(timezone.utc).isoformat(),artifacts=builder.artifacts(temporary))
            (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n');temporary.rename(folder)
        if archive:
            target=folder.with_suffix('.zip')
            if target.exists():raise ValueError('Source archive already exists; verify before replacing: '+str(target))
            partial=target.with_suffix('.zip.partial')
            manifest=json.loads((folder/'web-reference.json').read_text())
            with zipfile.ZipFile(partial,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=1,allowZip64=True) as out:
                out.write(folder/'web-reference.json','web-reference.json')
                for row in manifest['files']:
                    name='reference/'+row['path'];out.write(folder/name,name)
            from glycoserver.reference_uploads import inspect_bundle
            inspect_bundle(partial)
            partial.rename(target)
            (target.with_suffix('.zip.sha256')).write_text(builder.ensembl.digest(target)+'  '+target.name+'\n')
    print(json.dumps(dict(pipeline_id=pid,species=species,status=result['status'],path=str(folder),archive=archive)),flush=True)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workflow',choices=['surface','merr','amour','scoops','ont','cell24','cell21','spcgrna','tnorna','rpal','vegf','ev'],required=True)
    parser.add_argument('--species',required=True)
    parser.add_argument('--webserver',type=Path,default=Path('/mnt/raid/wutian/project/GlycoRNA_webserver'))
    parser.add_argument('--archive',action='store_true')
    parser.add_argument('--reference-revision')
    parser.add_argument('--native-reference-revision',help='Explicit immutable native package when its revision differs from the distributed reference revision')
    parser.add_argument('--native-manifest-sha256',help='Required checksum pin when the immutable native identity predates declared revisions')
    args=parser.parse_args();export(args.workflow,args.species,Path(__file__).resolve().parents[1],args.webserver,args.archive,
                                   args.reference_revision,args.native_reference_revision,args.native_manifest_sha256)


if __name__=='__main__':main()
