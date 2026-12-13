#!/usr/bin/env python
# Purpose: Publish indexed browser resources from the active unified reference.
# Created: 2026-11-25
# Creator: Quasimodo
# Last modified: 2026-11-25
"""Read immutable source bundles; publish a complete generation atomically."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from urllib.parse import quote

SERVER_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SERVER_ROOT))
SPECIES = ('human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis')
TAXA = dict(zip(SPECIES, ('9606','10090','10116','7955','7227','559292','3702')))
VERSION = 3

def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def receipt(path, expected=None):
    path = Path(path).resolve(strict=True)
    value = digest(path)
    if expected and value != expected:
        raise ValueError('Source checksum mismatch: ' + str(path))
    s = path.stat()
    return dict(path=str(path), sha256=value, bytes=s.st_size, mtime_ns=s.st_mtime_ns)

def run(*args, stdout=None):
    subprocess.run(list(map(str,args)), check=True, stdout=stdout)

def selected_entry(root, registry):
    from glycoserver import create_app
    from glycoserver.workflow_selection import current_entry
    app = create_app({'TESTING':True, 'UNIFIED_ROOT':root,
                      'UNIFIED_REGISTRY':registry, 'RUNTIME':SERVER_ROOT/'runtime'})
    with app.test_request_context():
        entry = current_entry()
    if entry is None or not entry.registry['reference_snapshot'].startswith('unified-'):
        raise ValueError('Select a unified reference registry before preparing JBrowser.')
    return entry

def table(path):
    with Path(path).open(newline='') as h:
        yield from csv.DictReader(h, delimiter='\t')

def fasta(path):
    name, seq = None, []
    with Path(path).open() as h:
        for line in h:
            if line.startswith('>'):
                if name is not None: yield name, ''.join(seq)
                name, seq = line[1:].split()[0], []
            else: seq.append(line.strip())
    if name is not None: yield name, ''.join(seq)

def index_track(path, kind, scratch):
    sorted_path = path.with_suffix('.sorted')
    keys = ['-k1,1','-k2,2n'] if kind == 'bed' else ['-k1,1','-k4,4n','-k5,5n']
    subprocess.run(['sort','-T',str(scratch),*keys,str(path),'-o',str(sorted_path)],
                   check=True, env={**os.environ,'LC_ALL':'C'})
    gz = Path(str(path)+'.gz')
    with gz.open('wb') as h: run('bgzip','-@','4','-c', sorted_path, stdout=h)
    run('tabix','-f','-p',kind,gz)
    path.unlink(); sorted_path.unlink()

def bed(chrom, start, end, name, strand, blocks=None):
    start,end=int(start),int(end)
    blocks = blocks or [[start,end]]
    if start < 0 or end <= start or any(a < start or b > end or a >= b for a,b in blocks):
        raise ValueError('Invalid annotation blocks: '+name)
    return '\t'.join(map(str,[chrom,start,end,name.replace('\t',' ').replace('\n',' '),0,strand,
                              start,end,0,len(blocks),','.join(str(b-a) for a,b in blocks),
                              ','.join(str(a-start) for a,b in blocks)]))+'\n'

def search_row(db, label, keywords, chrom, start, end, view, track):
    db.execute('INSERT OR IGNORE INTO features VALUES (?,?,?,?,?,?,?,?)',
               (label,keywords.lower(),chrom,int(start),int(end),view,track,label.lower()))

def convert_gtf(source, target, db):
    counts = Counter()
    attr_re = re.compile(r'(\w+) "([^"]*)"')
    with Path(source).open() as inp, target.open('w') as out:
        for line in inp:
            if line.startswith('#'): continue
            f=line.rstrip('\n').split('\t')
            if len(f)!=9: raise ValueError('Malformed GTF record')
            a=dict(attr_re.findall(f[8])); kind=f[2]; gene=a.get('gene_id'); tx=a.get('transcript_id')
            if not gene: raise ValueError('GTF record has no gene_id')
            props={**a}
            if kind=='gene': props.update(ID='gene:'+gene,Name=a.get('gene_name',gene))
            elif kind=='transcript':
                props.update(ID='transcript:'+tx,Parent='gene:'+gene,Name=a.get('transcript_name',tx))
            elif tx: props['Parent']='transcript:'+tx
            else: props['Parent']='gene:'+gene
            f[8]=';'.join(quote(k,safe='')+'='+quote(v,safe=':,') for k,v in props.items())
            out.write('\t'.join(f)+'\n'); counts[kind]+=1
            if kind in {'gene','transcript'}:
                label=props['Name']
                search_row(db,label,' '.join(a.values()),f[0],int(f[3])-1,int(f[4]),'genome','genes')
    return dict(counts)

def prepare_species(entry, species, stage, mapping, mapping_receipt):
    directory=stage/species;directory.mkdir()
    db=sqlite3.connect(directory/'search.sqlite')
    db.execute('CREATE TABLE features (label TEXT, keywords TEXT, chrom TEXT, start INTEGER, end INTEGER, view TEXT, track TEXT, sort_name TEXT, UNIQUE(label,chrom,start,end,view,track))')
    roles={'cell21':('genome','metadata','compatible_annotation','reference_catalog','rna_fasta','trna_fasta'),
           'cell24':('genome','gtf'), 'spcgrna':('blast_fasta','blast_metadata','rna_coordinates')}
    sources={}; manifests={}; paths={}
    for pid, wanted in roles.items():
        manifest=entry.source_manifest(pid,species);files=entry.reference_files(pid,species)
        manifests[pid]=entry.entry(pid)['references'][species]['source_manifest_sha256']
        paths[pid]=files;sources[pid]={}
        for role in wanted:
            item=next(x for x in manifest['files'] if x['role']==role)
            sources[pid][role]=receipt(files[role],item['sha256'])
    assembly=entry.source_manifest('cell21',species)['assembly']
    if sources['cell21']['genome']['sha256'] != sources['cell24']['genome']['sha256']:
        raise ValueError('Cell21 and Cell24 genome versions differ: '+species)
    os.symlink(paths['cell21']['genome'],directory/'genome.fa')
    run('samtools','faidx',directory/'genome.fa')
    lengths={l.split('\t')[0]:int(l.split('\t')[1]) for l in (directory/'genome.fa.fai').read_text().splitlines()}
    gene_counts=convert_gtf(paths['cell24']['gtf'],directory/'genes.gff3',db)
    index_track(directory/'genes.gff3','gff',directory)
    tracks={k:(directory/(k+'.bed')).open('w') for k in ['rna','rnacentral','mirbase','gtrnadb']}
    counts=Counter(); sequence_names=defaultdict(list); metadata={r['annotation_record_id']:r for r in table(paths['cell21']['metadata'])}
    gtrna=mapping.get(TAXA[species],{})
    for row in table(paths['cell21']['reference_catalog']):
        sequence_names[row['sequence_sha256']].append(row)
    with Path(paths['cell21']['compatible_annotation']).open() as h:
        for line in h:
            f=line.rstrip().split('\t');r=metadata[f[3]]
            if f[0] not in lengths or int(f[2])>lengths[f[0]]: raise ValueError('RNA interval outside selected assembly')
            label=r['rna_name']+' | '+r['primary_rna_id']+' | '+r['rna_type']
            f[3]=label;record='\t'.join(f)+'\n'
            ids={r['primary_rna_id'].split('_')[0]}
            ids.update(x['source_reference_id'].split('_')[0] for x in json.loads(r['source_annotations']) if x.get('source_provider')=='RNAcentral')
            linked=[x for urn in ids for x in gtrna.get(urn,[])]
            providers=set(r['databases'].split(','))
            for track in ['rna']+(['rnacentral'] if 'RNAcentral' in providers else [])+(['mirbase'] if 'miRBase' in providers else [])+(['gtrnadb'] if linked else []):
                tracks[track].write(record); counts[track]+=1
            search_row(db,label,label+' '+r['source_annotations']+' '+' '.join(linked),f[0],f[1],f[2],'genome','rna')
    for stream in tracks.values():stream.close()
    for track in tracks:
        if counts[track]: index_track(directory/(track+'.bed'),'bed',directory)
        else: (directory/(track+'.bed')).unlink()

    # Retain Rfam's original accession intervals in a downloadable provenance table.
    # Its selected RNA sequences are browsed in their own coordinate system.
    rfam_rows=defaultdict(list)
    for row in table(paths['spcgrna']['rna_coordinates']):
        if row['source'].startswith('Rfam '):rfam_rows[row['reference_id']].append(row)
    with (directory/'rfam-source-coordinates.tsv').open('w',newline='') as h:
        fields=['reference_id','rna_name','chrom','start_0','end_exclusive','strand','assembly','location_kind','source','reason']
        w=csv.DictWriter(h,fields,delimiter='\t',extrasaction='ignore');w.writeheader()
        for rows in rfam_rows.values():w.writerows(rows)
    blast_metadata={r['subject_id']:r for r in table(paths['spcgrna']['blast_metadata'])}
    seq_count=Counter(); first_rna=None
    with (directory/'rna-reference.fa').open('w') as out, (directory/'rna-reference.bed').open('w') as features:
        for identity,seq in fasta(paths['cell21']['rna_fasta']):
            sha=hashlib.sha256(seq.upper().replace('U','T').encode()).hexdigest()
            names=sequence_names.get(sha,[])
            if not names: raise ValueError('RNA sequence lacks source catalog: '+identity)
            label=' | '.join(dict.fromkeys(x['rna_name'] for x in names))[:160]
            providers=','.join(sorted(set(x['source_provider'] for x in names)))
            name=label+' | '+providers
            out.write('>'+identity+'\n'+ '\n'.join(seq[i:i+80] for i in range(0,len(seq),80))+'\n')
            features.write(bed(identity,0,len(seq),name,'+'))
            keys=' '.join(x['source_reference_id'] for x in names)+' '+name
            search_row(db,label,keys,identity,0,len(seq),'rna','rna_reference')
            seq_count['unified']+=1
            first_rna=first_rna or f'{identity}:1..{len(seq)}'
        for n,(identity,seq) in enumerate(fasta(paths['spcgrna']['blast_fasta'])):
            meta=blast_metadata[identity]
            canonical=meta['canonical_id']
            if canonical not in rfam_rows: continue
            sha=hashlib.sha256(seq.upper().replace('U','T').encode()).hexdigest()
            if sha!=meta['sequence_sha256']:
                raise ValueError('Rfam sequence checksum mismatch: '+identity)
            token='RFAM_'+identity;rows=rfam_rows[canonical]
            label=canonical+' | '+'; '.join(sorted(set(r['source'] for r in rows)))
            out.write('>'+token+'\n'+ '\n'.join(seq[i:i+80] for i in range(0,len(seq),80))+'\n')
            features.write(bed(token,0,len(seq),label,'+'))
            keys=label+' '+meta['rna_name']+' '+meta['alternate_reference_ids']+' '+meta['alternate_rna_names']
            search_row(db,canonical,keys,token,0,len(seq),'rna','rna_reference');seq_count['rfam']+=1
    run('samtools','faidx',directory/'rna-reference.fa')
    index_track(directory/'rna-reference.bed','bed',directory)
    db.execute('CREATE INDEX feature_view_name ON features(view,sort_name)');db.commit();db.close()
    first=next(iter(lengths)); default=f'{first}:1..{min(lengths[first],100000)}'
    assets={'genome':'genome.fa','fai':'genome.fa.fai','genes':'genes.gff3.gz','genes_index':'genes.gff3.gz.tbi',
            'rna_genome':'rna-reference.fa','rna_fai':'rna-reference.fa.fai','rna_reference':'rna-reference.bed.gz',
            'rna_reference_index':'rna-reference.bed.gz.tbi','rfam_coordinates':'rfam-source-coordinates.tsv',
            'search':'search.sqlite','gtf':str(paths['cell24']['gtf'])}
    for k in tracks:
        if counts[k]:assets[k]=k+'.bed.gz';assets[k+'_index']=k+'.bed.gz.tbi'
    assets['trna_fasta']=str(paths['cell21']['trna_fasta'])
    assets['rna_fasta']=str(paths['cell21']['rna_fasta'])
    out_receipts={k:receipt(v if Path(v).is_absolute() else directory/v) for k,v in assets.items()}
    return dict(assembly=assembly,default_location=default,rna_default_location=first_rna,
                source_manifest_sha256=manifests,sources=sources,genome_sha256=sources['cell21']['genome']['sha256'],
                gtf_feature_counts=gene_counts,track_counts=dict(counts),sequence_counts=dict(seq_count),
                rfam_source_occurrences=sum(map(len,rfam_rows.values())),assets=assets,asset_receipts=out_receipts)

def main():
    csv.field_size_limit(64*1024*1024)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',required=True,type=Path);p.add_argument('--registry',required=True,type=Path)
    p.add_argument('--runtime',type=Path,default=SERVER_ROOT/'runtime');args=p.parse_args()
    for tool in ['samtools','bgzip','tabix','sort']:
        if not shutil.which(tool):raise SystemExit('Activate glycorna: missing '+tool)
    root=args.runtime/'jbrowse';root.mkdir(parents=True,exist_ok=True)
    with (root/'prepare.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        entry=selected_entry(args.root,args.registry)
        mapping_path=args.root/'02-reference-rebuild/main/01-build-reference/data/sources/rnacentral/28.0/mappings/gtrnadb.tsv'
        mapping_receipt=receipt(mapping_path)
        mapping=defaultdict(lambda:defaultdict(list))
        with mapping_path.open() as h:
            for row in csv.reader(h,delimiter='\t'):
                if len(row)>=6 and row[3] in TAXA.values(): mapping[row[3]][row[0]].append(row[2])
        stage=Path(tempfile.mkdtemp(prefix='generation-',dir=root))
        catalog=dict(schema_version=VERSION,reference_snapshot=entry.registry['reference_snapshot'],
                     registry_sha256=digest(args.registry/'registry.json'),builder_sha256=digest(__file__),
                     gtrnadb_mapping=mapping_receipt,species={})
        for species in SPECIES:
            catalog['species'][species]=prepare_species(entry,species,stage,mapping,mapping_receipt)
            print(species,json.dumps(catalog['species'][species]['track_counts']),flush=True)
        catalog['generation']=stage.name
        path=root/'catalog.json.tmp';path.write_text(json.dumps(catalog,indent=2)+'\n');path.replace(root/'catalog.json')
        print('Published',stage.name,flush=True)

if __name__=='__main__': main()
