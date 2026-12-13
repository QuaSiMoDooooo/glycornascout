#!/usr/bin/env python3
# Purpose: Add complete source RNA sequences to all seven EV references without changing native analysis assets
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-27
"""Publish an immutable metadata extension; preserve historical/native references."""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[4]
WEB = Path(__file__).resolve().parents[4]
sys.path.insert(0,str(WEB))
from glycoserver.reference_sequences import fasta,table

REVISION = 'source-sequences-v3'


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def source_sequences(mapping,providers):
    result = {}
    for provider,path in providers.items():
        wanted = {row['reference_id'] for row in mapping if row['source_provider']==provider}
        records = fasta(path,wanted)
        for row in mapping:
            if row['source_provider']!=provider:continue
            sequence = records[row['reference_id']]
            if len(sequence)!=int(row['sequence_length']) or hashlib.sha256(sequence.encode()).hexdigest()!=row['reference_sha256']:
                raise ValueError('EV full source RNA differs from feature metadata: '+row['feature_id'])
            if row['feature_id'] in result:raise ValueError('Duplicate EV feature sequence identity')
            result[row['feature_id']] = sequence
    if set(result)!={row['feature_id'] for row in mapping}:raise ValueError('EV full source FASTA omits library members')
    return result


def augment(species):
    stage = ROOT/'02-reference-rebuild/main/01-build-reference'
    parent = stage/'result/workflows/ev'
    original = parent/('gene-v2/human' if species=='human' else species)
    manifest_path = original/'reference-sources.json';manifest = json.loads(manifest_path.read_text())
    complete = json.loads((original/'complete.json').read_text())
    mapping_path = original/next(row['path'] for row in manifest['files'] if row['role']=='feature_map')
    mapping = list(table(mapping_path))
    providers = {'RNAcentral':stage/'result/common/rnacentral/direct-joined-v2'/species/'rna.fa',
                 'miRBase':stage/'result/common/mirbase/direct-v1'/species/'mature.fa'}
    provenance = {}
    for name,path in providers.items():
        report = json.loads((path.parent/'complete.json').read_text())
        if sha(path)!=report['artifacts'][path.name]['sha256']:raise ValueError('EV complete source FASTA changed: '+name)
        provenance[name] = dict(path=str(path),sha256=sha(path),preparation_sha256=sha(path.parent/'complete.json'))
    sequences = source_sequences(mapping,providers)
    before = {row['role']:row['sha256'] for row in manifest['files']}
    identity = dict(complete['identity'],reference_revision=REVISION,source_sequence_augmentation=dict(
        original_reference=str(original),original_complete_sha256=sha(original/'complete.json'),
        original_sources_sha256=sha(manifest_path),sources=provenance,script_sha256=sha(__file__)))
    target = parent/REVISION/species
    if target.exists():raise ValueError('Preserve existing EV sequence reference revision: '+str(target))
    target.parent.mkdir(parents=True,exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=species+'-',dir=target.parent))
    try:
        # Copy immutable payload via hard links; unlink every edited JSON first.
        shutil.copytree(original,temporary,dirs_exist_ok=True,copy_function=os.link,symlinks=True)
        for name in ('complete.json','reference-sources.json','web-assets.json'):(temporary/name).unlink()
        sequence_path = temporary/'sources/rna_fasta.fa'
        with sequence_path.open('w') as stream:
            for name,sequence in sorted(sequences.items()):stream.write('>'+name+'\n'+sequence+'\n')
        manifest['files'].append(dict(role='rna_fasta',path='sources/rna_fasta.fa',sha256=sha(sequence_path)))
        (temporary/'reference-sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
        assets = json.loads((original/'web-assets.json').read_text());assets['assets']['rna_fasta']='sources/rna_fasta.fa'
        (temporary/'web-assets.json').write_text(json.dumps(assets,indent=2)+'\n')
        for row in manifest['files']:
            if sha(temporary/row['path'])!=row['sha256']:raise ValueError('EV source extension changed native source bytes')
        artifacts = dict(complete['artifacts'])
        for name in ('reference-sources.json','web-assets.json','sources/rna_fasta.fa'):
            path = temporary/name;artifacts[name]=dict(bytes=path.stat().st_size,sha256=sha(path))
        report = dict(complete,identity=identity,artifacts=artifacts,source_sequence_contract='complete-source-rna-v1',
            source_sequence_counts=dict(features=len(mapping),unique_sequences=len(set(sequences.values())),
                per_rna_type=dict(Counter(row['feature_class'] for row in mapping))),
            original_source_roles_unchanged=before,completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n')
        if sha(original/'complete.json')!=identity['source_sequence_augmentation']['original_complete_sha256']:
            raise ValueError('Original EV reference changed during metadata extension')
        temporary.rename(target)
        print(json.dumps(dict(species=species,reference=str(target),features=len(mapping),status='full_source_rna_reference_published')),flush=True)
        return report
    except Exception as error:
        (temporary/'failure.json').write_text(json.dumps(dict(error=str(error)),indent=2)+'\n');raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True)
    args=parser.parse_args()
    for name in args.species:
        if name not in {'human','mouse','rat','zebrafish','fruit-fly','yeast','arabidopsis'}:parser.error('Choose a core species')
        augment(name)
