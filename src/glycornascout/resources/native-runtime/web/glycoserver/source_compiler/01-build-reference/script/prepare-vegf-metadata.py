#!/usr/bin/env python3
# Purpose: Freeze complete VEGF source names, descriptions and exact NCBI RNA-to-gene associations
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Offline source preparation; neither historical reference membership nor sample hits are inputs."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import importlib.util
import json
from pathlib import Path
import re
import sqlite3
import tempfile
from urllib.parse import unquote

MAIN = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('vegf_metadata_dependencies', Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)
REVISION = 'metadata-v1'
EXTRA_PROVIDERS = ('hgnc', 'snornadb', 'snodb', 'snopy')


def rows(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        yield from csv.reader(stream, delimiter='\t')


def ncbi_rows(path, fields):
    source = rows(path)
    header = next(source, [])
    header = [v.lstrip('#') for v in header]
    if not set(fields) <= set(header):
        raise ValueError('NCBI source lacks required columns: '+str(path))
    indices = [header.index(field) for field in fields]
    for line in source:
        if not line or line[0].startswith('#'):
            continue
        if len(line) != len(header):
            raise ValueError('Truncated NCBI source row: '+str(path))
        yield tuple(line[index] for index in indices)


def populate(connection, sources, species):
    """Read complete tables once; keep species/strain identities explicit."""
    counts = Counter()
    allowed = {int(taxid) for row in species for taxid in [row['taxid'], *row.get('annotation_taxids', [])]}
    connection.executescript('''
      CREATE TABLE gene(taxid INTEGER,gene_id TEXT,symbol TEXT,description TEXT,
                        PRIMARY KEY(taxid,gene_id)) WITHOUT ROWID;
      CREATE TABLE accession(taxid INTEGER,accession TEXT,gene_id TEXT,
                             PRIMARY KEY(taxid,accession,gene_id)) WITHOUT ROWID;
      CREATE TABLE expert(taxid INTEGER,urs TEXT,provider TEXT,accession TEXT,rna_type TEXT,name TEXT,
                          PRIMARY KEY(taxid,urs,provider,accession,rna_type,name)) WITHOUT ROWID;
      CREATE TABLE description(species TEXT,reference_id TEXT,description TEXT,
                               PRIMARY KEY(species,reference_id,description)) WITHOUT ROWID;
    ''')
    for item in species:
        name = item['species']
        permitted = {item['taxid'], *item.get('annotation_taxids', [])}
        for taxid, gene_id, symbol, description in ncbi_rows(sources['ncbi-gene-'+name+'-info'], ['tax_id', 'GeneID', 'Symbol', 'description']):
            if int(taxid) not in permitted:
                continue
            if not gene_id.isdigit():
                raise ValueError('NCBI GeneID is not numeric')
            connection.execute('INSERT INTO gene VALUES(?,?,?,?)', (int(taxid), gene_id, symbol, description))
            counts[name+':gene_info'] += 1
        if not counts[name+':gene_info']:
            raise ValueError('NCBI gene_info has no declared species/strain rows: '+name)
    batch = []
    for taxid, gene_id, accession in ncbi_rows(sources['ncbi-gene-rna-accessions'], ['tax_id', 'GeneID', 'RNA_nucleotide_accession.version']):
        if int(taxid) not in allowed or not accession.startswith(('NR_', 'XR_')):
            continue
        if not re.fullmatch(r'[NX]R_\d+\.\d+', accession) or not gene_id.isdigit():
            raise ValueError('NCBI RNA accession lacks an explicit version or GeneID')
        batch.append((int(taxid), accession, gene_id))
        counts['refseq_rna_gene_rows'] += 1
        if len(batch) >= 5000:
            connection.executemany('INSERT OR IGNORE INTO accession VALUES(?,?,?)', batch)
            connection.commit(); batch.clear()
    connection.executemany('INSERT OR IGNORE INTO accession VALUES(?,?,?)', batch)
    for provider in EXTRA_PROVIDERS:
        if 'vegf-rnacentral-mapping-'+provider not in sources:
            continue
        batch = []
        for line in rows(sources['vegf-rnacentral-mapping-'+provider]):
            if len(line) != 6 or line[1].lower() != provider or not re.fullmatch(r'URS[0-9A-F]{10}', line[0]):
                raise ValueError('Invalid complete RNAcentral provider mapping: '+provider)
            if int(line[3]) not in allowed:
                continue
            batch.append((int(line[3]), line[0], line[1], line[2], line[4], line[5]))
            counts['provider:'+provider] += 1
            if len(batch) >= 5000:
                connection.executemany('INSERT OR IGNORE INTO expert VALUES(?,?,?,?,?,?)', batch)
                batch.clear()
        connection.executemany('INSERT OR IGNORE INTO expert VALUES(?,?,?,?,?,?)', batch)
    for item in species:
        name = item['species']
        allowed_ids = {str(item['taxid']), *(str(x) for x in item.get('annotation_taxids', []))}
        for line in rows(sources['rnacentral-'+name+'-gff3']):
            if not line or line[0].startswith('#'):
                continue
            if len(line) != 9:
                raise ValueError('RNAcentral GFF3 requires nine fields: '+name)
            attrs = {k: unquote(v) for part in line[8].split(';') if '=' in part for k, v in [part.split('=', 1)]}
            identity = attrs.get('Name', '')
            if not re.fullmatch(r'URS[0-9A-F]{10}_\d+', identity):
                continue
            if identity.rsplit('_', 1)[1] not in allowed_ids:
                raise ValueError('RNAcentral GFF3 belongs to an undeclared taxon: '+name)
            description = attrs.get('description', '')
            if description:
                # The species FASTA uses the species taxid even when the GFF uses a declared strain taxid.
                identity = identity.split('_')[0]+'_'+str(item['taxid'])
                connection.execute('INSERT OR IGNORE INTO description VALUES(?,?,?)', (name, identity, description))
                counts[name+':gff_description_rows'] += 1
        connection.commit()
    return dict(counts)


def prepare(stage, species, specifications):
    root = stage/'result/common/vegf'/REVISION
    root.parent.mkdir(parents=True, exist_ok=True)
    ids = ['ncbi-gene-rna-accessions']+['vegf-rnacentral-mapping-'+name for name in EXTRA_PROVIDERS
           if 'vegf-rnacentral-mapping-'+name in specifications]
    ids += [identifier for row in species for identifier in ['ncbi-gene-'+row['species']+'-info', 'rnacentral-'+row['species']+'-gff3']]
    paths = {}; checksums = {}
    for identifier in ids:
        paths[identifier], checksums[identifier] = builder.ensembl.validated_source(identifier, stage, specifications)
    identity = dict(revision=REVISION, species=[dict(species=r['species'],taxid=r['taxid'],annotation_taxids=r.get('annotation_taxids',[])) for r in species],
                    input_sha256=checksums, builder_sha256=builder.ensembl.digest(Path(__file__)))
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete VEGF metadata requires inspection')
        temporary = Path(tempfile.mkdtemp(prefix='metadata-',dir=root.parent))
        with sqlite3.connect(temporary/'metadata.sqlite') as connection:
            counts = populate(connection, paths, species)
        report = dict(status='source_metadata_prepared_not_reference_or_execution_accepted',identity=identity,
                      counts=counts,artifacts=builder.artifacts(temporary),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n')
        temporary.rename(root)
        return report


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    species = [r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']]
    specifications = {r['id']:r for name in ['sources.json','ncbi-gene-sources.json']
                      for r in json.loads((MAIN/'config'/name).read_text())['sources']}
    result = prepare(Path(__file__).resolve().parents[1],species,specifications)
    print(json.dumps({k:v for k,v in result.items() if k!='artifacts'}),flush=True)


if __name__ == '__main__':
    main()
