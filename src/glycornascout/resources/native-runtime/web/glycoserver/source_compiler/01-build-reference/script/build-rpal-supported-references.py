#!/usr/bin/env python3
# Purpose: Build versioned rPAL references using complete current miRBase support and direct annotations with unchanged native QC
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""No sample inputs, historical reference membership or worker network fallback."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
from itertools import chain
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile

MAIN = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(MAIN/'src'))
import rpal_source_policy as policy
import rpal_mirbase_evidence as mirbase
from reference_model import Locus

spec = importlib.util.spec_from_file_location('rpal_reference_dependencies',Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(spec);spec.loader.exec_module(builder)
spec = importlib.util.spec_from_file_location('rpal_metadata_fetch',Path(__file__).with_name('fetch-rpal-metadata.py'))
metadata = importlib.util.module_from_spec(spec);spec.loader.exec_module(metadata)
REVISION = 'source-supported-v2'
EXCLUDED = {'circRNA','lncRNA','Gene','antisense RNA','piRNA'}
csv.field_size_limit(64*1024*1024)


def table(path):
    with Path(path).open() as stream:
        yield from csv.DictReader(stream,delimiter='\t')


def write_table(path,rows,fields):
    with Path(path).open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        writer.writeheader();writer.writerows(rows)


def select(records,sequences,config,evidence):
    """Keep the prior source-supported QC and non-transitive substitution rule."""
    rows={};identities={};passing=[]
    for identity,record in sorted(records.items()):
        if record['id']!=identity:
            raise ValueError('rPAL source metadata identity differs from its key')
        rule,admitted=policy.admission(record,config)
        if policy.field(record,'rna_type')[0] in EXCLUDED:
            rule,admitted='A_OUTSIDE_DEFINED_NCRNA_SCOPE',False
        reasons,partial=policy.qc(record,config)
        sequence=sequences.get(identity)
        if sequence is None:
            reasons.append('Q_NOT_IN_PINNED_RELEASE28_SEQUENCE_LIBRARY')
        else:
            if not sequence or len(sequence)!=int(policy.field(record,'length')[0]):
                raise ValueError('rPAL source sequence length mismatch: '+identity)
            md5=policy.field(record,'md5')[0]
            hashes={hashlib.md5(sequence.encode()).hexdigest(),hashlib.md5(sequence.replace('T','U').encode()).hexdigest()}
            if md5 not in hashes:
                raise ValueError('rPAL live metadata does not match pinned release-28 sequence: '+identity)
            if set(sequence)-set('ACGT'):
                reasons.append('Q_AMBIGUOUS_OR_INVALID_SOURCE_BASES')
        if policy.field(record,'active')[0]!='Active':reasons.append('Q_INACTIVE')
        identities[identity]=policy.function_identity(record,config)
        category,compartment=policy.category(record),policy.compartment(record)
        biotype=(('mt-' if compartment=='mitochondrial' else 'plastid-')+category
                 if category in {'rRNA','tRNA'} and compartment!='nuclear_or_cytosolic' else category)
        original_rule = rule
        proof = mirbase.decision_proof(dict(sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest() if sequence else '',
                                           length=int(policy.field(record,'length')[0])), evidence)
        if rule == 'A_MIRNA_INSUFFICIENT_CLASS_SUPPORT' and policy.category(record) == 'miRNA' and proof:
            rule, admitted = 'A_CURRENT_MIRBASE_WHOLE_SEQUENCE_SUPPORTED', True
        if admitted and not reasons:passing.append(identity)
        names=[v for v in policy.field(record,'gene') if v] or [v for v in policy.field(record,'product') if v]
        name=names[0] if names else policy.field(record,'description')[0] or identity
        rows[identity]=dict(transcript_id=identity,rna_name=name,biotype=biotype,
            rna_type=policy.field(record,'rna_type')[0],compartment=compartment,
            length=int(policy.field(record,'length')[0]),function_key=identities[identity][0],
            identity_evidence=identities[identity][1],admission_rule=rule,admission_pass=admitted,
            original_admission_rule=original_rule,current_mirbase_records=json.dumps(proof,sort_keys=True),
            qc_pass=not reasons,qc_rules='|'.join(sorted(set(reasons))) or 'Q_PASS',
            status='pending' if admitted and not reasons else 'excluded',representative_id='',
            description=policy.joined(record,'description'),expert_db=policy.joined(record,'expert_db'),
            rfam_ids=policy.joined(record,'rfam_id'),qc_warning=policy.joined(record,'qc_warning'),
            partial_annotation=partial,sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest() if sequence else '')
    retained,mapping,steps,effective=policy.collapse(passing,sequences,records,identities,config)
    for identity,representative in mapping.items():
        rows[identity].update(representative_id=representative,status=steps[identity],
                             effective_sequence_function_key=effective[sequences[identity]])
    return retained,mapping,rows


def read_metadata(root,report):
    records={}
    for name,entry in sorted(report['artifacts'].items()):
        if builder.ensembl.digest(root/name)!=entry['sha256']:
            raise ValueError('Frozen rPAL metadata changed: '+name)
        value=metadata.validate_page(json.loads((root/name).read_text()),report['records'])
        for record in value['entries']:
            if record['id'] in records:raise ValueError('Duplicate rPAL source metadata RNA')
            records[record['id']]=record
    if len(records)!=report['records']:raise ValueError('Frozen rPAL metadata membership is incomplete')
    return records


def read_sequences(path,identities):
    result={};ordered=sorted(identities)
    with sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True) as connection:
        for offset in range(0,len(ordered),500):
            chunk=ordered[offset:offset+500]
            for identity,sequence,checksum in connection.execute(
                    'SELECT reference_id,sequence,sequence_sha256 FROM sequence WHERE reference_id IN ('+','.join('?' for _ in chunk)+')',chunk):
                if hashlib.sha256(sequence.encode()).hexdigest()!=checksum:
                    raise ValueError('Pinned RNAcentral sequence row SHA differs: '+identity)
                result[identity]=sequence
    return result


def coordinate_rows(coordinates,retained,mapping,decisions,assembly=None):
    """Only identical source sequences may share direct genomic occurrences."""
    targets=set(retained);found=set();seen=set();counts=Counter()
    for row in coordinates:
        identity=row['reference_id'];representative=mapping.get(identity)
        if representative not in targets or decisions[identity]['sequence_sha256']!=decisions[representative]['sequence_sha256']:
            continue
        if row['reference_sha256']!=decisions[identity]['sequence_sha256'] or int(row['sequence_length'])!=decisions[identity]['length']:
            raise ValueError('rPAL direct coordinate sequence identity differs: '+identity)
        kind=row['location_kind']
        if kind=='genomic':
            if assembly is not None and row['assembly']!=assembly:
                raise ValueError('rPAL direct genomic occurrence uses a different assembly: '+identity)
            blocks=json.loads(row['exon_blocks'])
            locus=Locus(row['chrom'],row['strand'],tuple(tuple(x) for x in blocks),row['assembly'],row['source'])
            if (locus.sequence_length!=decisions[identity]['length']
                    or int(row['start_0'])!=blocks[0][0] or int(row['end_exclusive'])!=blocks[-1][1]):
                raise ValueError('rPAL genomic annotation lacks exact full-length exon support: '+identity)
        elif not row['reason']:
            raise ValueError('Unlocated rPAL RNA requires a specific direct-source reason: '+identity)
        item=dict(row,reference_id=representative,rna_name=decisions[representative]['rna_name'],
                  rna_type=decisions[representative]['biotype'])
        key=json.dumps(item,sort_keys=True)
        if key in seen:continue
        seen.add(key);found.add(representative);counts[kind]+=1
        yield item
    missing=targets-found
    if missing:
        raise ValueError('Retained rPAL sequences lack full source location/reason records: '+', '.join(sorted(missing)[:5]))


def source_library(species,stage,config):
    name=species['species'];common=stage/'result/common'
    source=common/'rnacentral/direct-joined-v2'/name
    source_report=json.loads((source/'complete.json').read_text())
    if source_report['species']!=name or source_report['assembly']!=species['assembly']:
        raise ValueError('rPAL source library belongs to a different species or assembly')
    meta=stage/'data/sources/rpal'/metadata.REVISION/name
    meta_report=json.loads((meta/'complete.json').read_text())
    if meta_report['identity']['species']!=name or meta_report['identity']['taxid']!=species['taxid']:
        raise ValueError('rPAL metadata belongs to a different species')
    specifications={r['id']:r for r in json.loads((MAIN/'config/sources.json').read_text())['sources']}
    evidence=mirbase.prepare_evidence(species,stage,specifications,builder.ensembl)
    inputs={'reference.sqlite':source_report['artifacts']['reference.sqlite']['sha256'],
            'rna_coordinates.tsv':source_report['artifacts']['rna_coordinates.tsv']['sha256']}
    identity=dict(reference_snapshot=builder.SNAPSHOT,species=name,assembly=species['assembly'],
        input_sha256=inputs,metadata_sha256=builder.ensembl.digest(meta/'complete.json'),policy=config,
        builder_sha256=builder.ensembl.digest(Path(__file__)),policy_sha256=builder.ensembl.digest(Path(policy.__file__)),
        baseline_builder_sha256=builder.ensembl.digest(Path(__file__).with_name('build-rpal-workflow-references.py')),
        mirbase_evidence_sha256=mirbase.digest(Path(mirbase.__file__)),mirbase_input_sha256=evidence['inputs'],
        reference_revision=REVISION,admission_evidence='same-species selected miRBase 23.1 complete sequence; native QC and collapse unchanged')
    root=common/'rpal'/REVISION/name;root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete rPAL source library requires inspection')
        for filename,checksum in inputs.items():
            if builder.ensembl.digest(source/filename)!=checksum:raise ValueError('RNAcentral source preparation changed: '+filename)
        records=read_metadata(meta,meta_report)
        sequences=read_sequences(source/'reference.sqlite',records)
        retained,mapping,decisions=select(records,sequences,config,evidence)
        if not retained:raise ValueError('Unified rPAL source selection is empty')
        temporary=Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent))
        with (temporary/'ncrna.fa').open('w') as out:
            for target in sorted(retained):out.write('>'+target+'\n'+sequences[target]+'\n')
        write_table(temporary/'transcripts.tsv',(decisions[i] for i in sorted(retained)),list(decisions[retained[0]]))
        write_table(temporary/'candidate-decisions.tsv',(decisions[i] for i in sorted(decisions)),
                    list(decisions[retained[0]]))
        with (temporary/'transcript2family.csv').open('w') as out:
            writer=csv.writer(out);writer.writerow(['transcript_id','biotype','family'])
            for target in sorted(retained):writer.writerow([target,decisions[target]['biotype'],decisions[target]['function_key'] or target])
        write_table(temporary/'transcript-to-representative.tsv',
            (dict(member_id=i,representative_id=mapping[i],status=decisions[i]['status'],
                  sequence_distance=sum(a!=b for a,b in zip(sequences[i],sequences[mapping[i]])),
                  member_sequence_sha256=decisions[i]['sequence_sha256'],representative_sequence_sha256=decisions[mapping[i]]['sequence_sha256'])
             for i in sorted(mapping)),['member_id','representative_id','status','sequence_distance','member_sequence_sha256','representative_sequence_sha256'])
        with (source/'rna_coordinates.tsv').open() as stream:
            coordinate_fields=next(csv.reader(stream,delimiter='\t'))
        # Read the entire source coordinate table, not the test/demo hits.
        coordinates=list(coordinate_rows(chain(table(source/'rna_coordinates.tsv'),
            mirbase.supplementary_coordinates(evidence,mapping,decisions)),retained,mapping,decisions,species['assembly']))
        write_table(temporary/'rna_coordinates.tsv',coordinates,coordinate_fields)
        by_rna=defaultdict(list)
        for row in coordinates:by_rna[row['reference_id']].append(row)
        exact_aliases=defaultdict(list)
        for member,representative in mapping.items():
            if member!=representative and decisions[member]['sequence_sha256']==decisions[representative]['sequence_sha256']:
                exact_aliases[representative].append(member)
        catalog=[]
        for target in sorted(retained):
            row=decisions[target];loci=by_rna[target];genomic=[r for r in loci if r['location_kind']=='genomic']
            aliases=sorted(exact_aliases[target])
            catalog.append(dict(reference_id=target,rna_name=row['rna_name'],rna_type=row['biotype'],sequence_length=row['length'],
                sequence_sha256=row['sequence_sha256'],valid_genomic_occurrences=len(genomic),alignment_eligible=True,
                reason='' if genomic else '; '.join(sorted({r['reason'] for r in loci})),alternate_reference_ids=json.dumps(aliases)))
        write_table(temporary/'rna_catalog.tsv',catalog,list(catalog[0]))
        categories=[]
        for category in sorted({r['biotype'] for r in decisions.values()}):
            subset=[r for r in decisions.values() if r['biotype']==category]
            categories.append(dict(rna_type=category,source_records=len(subset),admitted=sum(r['admission_pass'] for r in subset),
                qc_pass=sum(r['admission_pass'] and r['qc_pass'] for r in subset),retained=sum(r['status']=='retained' for r in subset)))
        write_table(temporary/'rna-category-summary.tsv',categories,list(categories[0]))
        result=dict(status='rpal_sources_prepared_not_execution_accepted',identity=identity,
            counts=dict(source_records=len(records),release28_sequence_matches=len(sequences),retained=len(retained),
                        current_mirbase_species_records=evidence['source_records'],
                        newly_admitted_source_records=sum(r['original_admission_rule']=='A_MIRNA_INSUFFICIENT_CLASS_SUPPORT'
                            and r['admission_pass'] for r in decisions.values()),
                        newly_admitted_qc_pass_records=sum(r['original_admission_rule']=='A_MIRNA_INSUFFICIENT_CLASS_SUPPORT'
                            and r['admission_pass'] and r['qc_pass'] for r in decisions.values()),
                        decisions=dict(Counter(r['status'] for r in decisions.values())),
                        genomic_rnas=sum(int(r['valid_genomic_occurrences'])>0 for r in catalog),rna_categories=categories),
            artifacts=builder.artifacts(temporary),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n');temporary.rename(root)
        return root,result


def build(species,stage,config,workflow,threads,sources_only=False):
    library,report=source_library(species,stage,config)
    if sources_only:return report
    name=species['species'];root=stage/'result/workflows/rpal'/REVISION/name;root.parent.mkdir(parents=True,exist_ok=True)
    identity=dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='rpal',species=name,assembly=species['assembly'],
                  source_library=report['identity'],environment_prefix=workflow['legacy_config']['environment_prefix'])
    tools=Path(identity['environment_prefix'])/'bin'
    identity['index_tool_sha256']={tool:builder.ensembl.digest((tools/tool).resolve()) for tool in ('bowtie2-build','bowtie2-build-s','bowtie2-build-l','samtools')}
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete rPAL workflow bundle requires inspection')
        temporary=Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent))
        names=dict(transcripts='ncrna.fa',transcript_family='transcript2family.csv',rna_metadata='transcripts.tsv',
                   rna_coordinates='rna_coordinates.tsv',rna_catalog='rna_catalog.tsv')
        roles={}
        for role,filename in names.items():
            # long_rrna_annotation intentionally resolves transcripts.tsv beside the family table.
            relative='sources/'+filename;builder.link_file(library/filename,temporary/relative);roles[role]=relative
        index=temporary/'indexes/bowtie2/ncrna';index.parent.mkdir(parents=True)
        commands=[[str(tools/'bowtie2-build'),'--threads',str(threads),str(temporary/roles['transcripts']),str(index)],
                  [str(tools/'samtools'),'faidx',str(temporary/roles['transcripts'])]]
        env=dict(os.environ,PATH=str(tools)+':'+os.environ.get('PATH',''))
        with (temporary/'index-build.log').open('w') as log:
            for command in commands:subprocess.run(command,check=True,env=env,stdout=log,stderr=log)
        for suffix in ('1','2','3','4','rev.1','rev.2'):
            if not any(Path(str(index)+'.'+suffix+extension).is_file() for extension in ('.bt2','.bt2l')):
                raise ValueError('rPAL Bowtie2 index is missing a component')
        assets=dict(bowtie2='indexes/bowtie2/ncrna',transcripts=roles['transcripts'],
                    transcript_family=roles['transcript_family'],rna_coordinates=roles['rna_coordinates'],rna_metadata=roles['rna_metadata'])
        (temporary/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='rpal',species=name,assets=assets),indent=2)+'\n')
        (temporary/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='rpal',species=name,
            files=[dict(role=role,path=path,sha256=builder.ensembl.digest(temporary/path)) for role,path in roles.items()]),indent=2)+'\n')
        result=dict(status='reference_built_not_workflow_execution_accepted',identity=identity,counts=report['counts'],
                    commands=commands,artifacts=builder.artifacts(temporary),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n');temporary.rename(root)
        return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--species',action='append',required=True)
    parser.add_argument('--threads',type=int,default=4);parser.add_argument('--sources-only',action='store_true');args=parser.parse_args()
    if args.threads<1:parser.error('Threads must be positive')
    species={r['species']:r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']}
    config=json.loads((MAIN/'config/rpal-reference-policy.json').read_text())
    workflow=next(r for r in json.loads((MAIN.parents[1]/'03-workflow-templates/main/config/workflows.json').read_text())['workflows'] if r['pipeline_id']=='rpal')
    for name in args.species:
        if name not in species:parser.error('Unknown core species: '+name)
        result=build(species[name],Path(__file__).resolve().parents[1],config,workflow,args.threads,args.sources_only)
        print(json.dumps(dict(species=name,status=result['status'],counts=result['counts'])),flush=True)


if __name__=='__main__':main()
