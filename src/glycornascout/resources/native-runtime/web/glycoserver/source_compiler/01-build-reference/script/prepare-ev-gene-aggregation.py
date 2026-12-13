#!/usr/bin/env python3
# Purpose: Preserve human EV native class/strand/maximum-overlap gene aggregation using the selected unified Ensembl GTF
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Prepare whole-library gene links; no historical gene lists or sequence alignment."""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from datetime import datetime, timezone
import fcntl
import importlib.util
import json
from pathlib import Path
import re
import tempfile

spec=importlib.util.spec_from_file_location('ev_aggregation_sources',Path(__file__).with_name('build-ev-workflow-references.py'))
ev=importlib.util.module_from_spec(spec);spec.loader.exec_module(ev)
builder=ev.builder
REVISION='gene-aggregation-v1'
FIELDS=['feature_id','gene_id','gene_name','feature_class','overlap','chrom','start','end','strand','assembly','annotation_source']


def gene_index(path, lengths):
    """Retain the native three exact classes; do not add pseudogene classes."""
    groups=defaultdict(list);seen=set()
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():continue
            row=line.rstrip('\r\n').split('\t')
            if len(row)!=9:raise ValueError('EV gene aggregation requires a nine-column GTF')
            if row[2]!='gene':continue
            attrs=dict(re.findall(r'(\S+)\s+"([^"]*)"',row[8]))
            kind=attrs.get('gene_biotype') or attrs.get('gene_type')
            if kind not in {'rRNA','snRNA','snoRNA'}:continue
            identity=attrs.get('gene_id')
            if not identity or identity in seen:raise ValueError('Missing or duplicate EV GTF gene ID')
            seen.add(identity)
            start,end=int(row[3])-1,int(row[4])
            if row[0] not in lengths or not 0<=start<end<=lengths[row[0]] or row[6] not in {'+','-'}:
                raise ValueError('EV gene annotation is incompatible with the selected genome: '+identity)
            groups[row[0]].append(dict(gene_id=identity,gene_name=attrs.get('gene_name') or identity,
                                      feature_class=kind,chrom=row[0],start=start,end=end,strand=row[6]))
    index={}
    for chrom,rows in groups.items():
        rows.sort(key=lambda r:(r['start'],r['end'],r['gene_id']))
        ends=[];running=-1
        for row in rows:
            running=max(running,row['end']);ends.append(running)
        index[chrom]=(rows,[r['start'] for r in rows],ends)
    return index


def select_gene(index, feature):
    """Match the original reverse-scan and stable overlap/start tie policy."""
    entry=index.get(feature['chrom'])
    if not entry:return None
    rows,starts,ends=entry;start,end=int(feature['start']),int(feature['end'])
    i=bisect_right(starts,end)-1;hits=[]
    while i>=0 and ends[i]>start:
        row=rows[i]
        overlap=min(end,row['end'])-max(start,row['start'])
        if overlap>0 and row['strand']==feature['strand'] and row['feature_class']==feature['feature_class']:
            hits.append((overlap,-row['start'],row))
        i-=1
    hits.sort(key=lambda hit:(-hit[0],-hit[1]))
    return hits[0] if hits else None


def mappings(index, features, assembly):
    rows=[];counts=Counter();seen=set()
    for feature in features:
        identity=feature['feature_id']
        if identity in seen:raise ValueError('EV non-miRNA aggregation feature must have one native locus')
        seen.add(identity)
        kind=feature['feature_class']
        if kind not in {'rRNA','snRNA','snoRNA'}:
            counts['unchanged_native_class_'+kind]+=1;continue
        found=select_gene(index,feature)
        if found is None:
            counts['native_rnacentral_fallback_'+kind]+=1;continue
        overlap,_,gene=found
        rows.append(dict(feature_id=identity,gene_id=gene['gene_id'],gene_name=gene['gene_name'],feature_class=kind,
                         overlap=overlap,chrom=gene['chrom'],start=gene['start'],end=gene['end'],strand=gene['strand'],
                         assembly=assembly,annotation_source='Selected unified Ensembl GTF; native class/strand/span-overlap assignment'))
        counts['mapped_features_'+kind]+=1
    counts['mapped_feature_total']=len(rows)
    counts['aggregated_gene_total']=len({row['gene_id'] for row in rows})
    return rows,dict(counts)


def prepare(stage):
    common=stage/'result/common';source=common/'ev/sources-v1/human'
    ensembl=common/'ensembl'/builder.ensembl.PREPARATION_REVISION/'human'
    source_report=json.loads((source/'complete.json').read_text());ensembl_report=json.loads((ensembl/'complete.json').read_text())
    inputs={'features.annotation.tsv':source/'features.annotation.tsv',
            'annotation.gtf':ensembl/'annotation.gtf','genome.fa.fai':ensembl/'genome.fa.fai'}
    hashes={name:builder.ensembl.digest(path) for name,path in inputs.items()}
    for name in inputs:
        report=source_report if name=='features.annotation.tsv' else ensembl_report
        if hashes[name]!=report['artifacts'][name]['sha256']:raise ValueError('EV gene aggregation source changed: '+name)
    assembly=source_report['identity']['assembly']
    if assembly!=ensembl_report['assembly']:raise ValueError('EV gene aggregation requires matching source assemblies')
    identity=dict(reference_snapshot=builder.SNAPSHOT,species='human',assembly=assembly,source_sha256=hashes,
                  script_sha256=builder.ensembl.digest(Path(__file__)),
                  policy='Original three exact RNA classes, same strand, largest positive genomic span overlap, then native start and stable reverse-scan ties; current Ensembl genes; native fallback for unmatched features')
    root=common/'ev'/REVISION/'human';root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete EV gene aggregation requires inspection')
        temp=Path(tempfile.mkdtemp(prefix='human-',dir=root.parent))
        with inputs['genome.fa.fai'].open() as stream:
            lengths={row.split('\t')[0]:int(row.split('\t')[1]) for row in stream}
        index=gene_index(inputs['annotation.gtf'],lengths)
        # miRNA has multiple loci but is not gene-aggregated by the native method.
        features=(row for row in ev.table(inputs['features.annotation.tsv']) if row['feature_class']!='miRNA')
        rows,counts=mappings(index,features,assembly)
        if not rows:raise ValueError('No human EV features have selected-GTF gene assignments')
        ev.write_table(temp/'feature-gene-aggregation.tsv',rows,FIELDS)
        builder.link_file(inputs['annotation.gtf'],temp/'annotation.gtf')
        report=dict(status='gene_aggregation_prepared_not_fastq_accepted',identity=identity,counts=counts,
                    artifacts=builder.artifacts(temp),completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temp.rename(root)
        return root,report


def materialize(stage):
    """Keep the indexed first revision intact; publish an explicit second bundle."""
    extra,extra_report=prepare(stage)
    native=stage/'result/workflows/ev/human'
    native_report=json.loads((native/'complete.json').read_text())
    builder.verify(native,native_report['identity'])
    identity=dict(native_manifest_sha256=builder.ensembl.digest(native/'complete.json'),gene_aggregation=extra_report['identity'],
                  reference_snapshot=builder.SNAPSHOT,pipeline_id='ev',species='human',assembly=extra_report['identity']['assembly'])
    root=stage/'result/workflows/ev/gene-v2/human';root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file():return root,builder.verify(root,identity)
        if root.exists():raise ValueError('Incomplete EV gene reference revision requires inspection')
        temp=Path(tempfile.mkdtemp(prefix='human-',dir=root.parent))
        for name in native_report['artifacts']:
            if name not in {'web-assets.json','reference-sources.json'}:builder.link_file(native/name,temp/name)
        assets=json.loads((native/'web-assets.json').read_text())
        assets['assets'].update(feature_gene_map='sources/feature-gene-aggregation.tsv',gene_annotation='sources/annotation.gtf')
        sources=json.loads((native/'reference-sources.json').read_text())
        for role,name in [('feature_gene_map','feature-gene-aggregation.tsv'),('gene_annotation','annotation.gtf')]:
            relative='sources/'+name;builder.link_file(extra/name,temp/relative)
            sources['files'].append(dict(role=role,path=relative,sha256=builder.ensembl.digest(extra/name)))
        (temp/'web-assets.json').write_text(json.dumps(assets,indent=2)+'\n')
        (temp/'reference-sources.json').write_text(json.dumps(sources,indent=2)+'\n')
        report=dict(status='reference_built_not_workflow_execution_accepted',identity=identity,counts=extra_report['counts'],
                    artifacts=builder.artifacts(temp),completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temp.rename(root)
        return root,report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--materialize',action='store_true')
    args=parser.parse_args();stage=Path(__file__).resolve().parents[1]
    root,report=materialize(stage) if args.materialize else prepare(stage)
    print(json.dumps(dict(path=str(root),status=report['status'],counts=report['counts'])),flush=True)


if __name__=='__main__':main()
