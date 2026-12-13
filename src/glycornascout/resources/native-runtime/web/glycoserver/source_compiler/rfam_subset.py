# Purpose: Parse original Rfam dumps while retaining only the selected species' source records
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations

import gzip
import fcntl
import json
from pathlib import Path
import re
import sqlite3


def _metadata_table(table, stage, sources, model, taxids, accessions):
    """Stream complete original dumps; keep matching rows without changing their order."""
    schema_id = 'rfam-database_files-'+table+'-sql'
    if schema_id in sources:
        sql, sql_sha = model.ensembl.validated_source(schema_id,stage,sources)
        columns = model.sql_columns(sql,table)
        charset = re.search(r'DEFAULT CHARSET=([a-z0-9]+)',sql.read_text())
        encoding = 'latin-1' if charset and charset[1]=='latin1' else 'utf-8'
    else:
        schema_path = Path(__file__).resolve().parent/'config/rfam-table-formats.json'
        schema = json.loads(schema_path.read_text())['tables'][table]
        columns, encoding = schema['columns'], schema['encoding']
        sql_sha = model.ensembl.digest(schema_path)
    data, data_sha = model.ensembl.validated_source('rfam-database_files-'+table+'-txt-gz',stage,sources)
    root = stage/'result/common/rfam/source-v1'/table
    hashes = dict(sql=sql_sha,data=data_sha)
    if (root/'complete.json').exists():
        report=json.loads((root/'complete.json').read_text())
        if report['source_sha256'] != hashes or model.ensembl.digest(root/'metadata.sqlite') != report['sqlite_sha256']:
            raise ValueError('Selected Rfam metadata source changed')
        return
    root.mkdir(parents=True,exist_ok=True)
    taxidx = columns.index('ncbi_id') if table in {'rfamseq','taxonomy'} else None
    accidx = columns.index('rfamseq_acc') if table == 'genseq' else None
    allowed_taxa = {str(t).encode() for t in taxids}
    allowed_acc = {a.encode(encoding) for a in accessions}
    count = source_count = 0
    with sqlite3.connect(root/'metadata.sqlite') as connection:
        fields = ','.join('"'+c+'" TEXT' for c in columns)
        primary = {'rfamseq':'rfamseq_acc','taxonomy':'ncbi_id','family':'rfam_acc'}.get(table)
        if primary:
            fields += ', PRIMARY KEY ("'+primary+'")'
        connection.execute('CREATE TABLE "'+table+'" ('+fields+')')
        insert = 'INSERT INTO "'+table+'" VALUES ('+','.join('?' for _ in columns)+')'
        batch = []
        with gzip.open(data,'rb') as inp:
            for line in inp:
                source_count += 1
                if taxidx is not None:
                    if line.split(b'\t',taxidx+1)[taxidx].rstrip(b'\r\n') not in allowed_taxa:
                        continue
                elif accidx is not None:
                    if line.split(b'\t',accidx+1)[accidx].rstrip(b'\r\n') not in allowed_acc:
                        continue
                row = [model.mysql_value(x) for x in line.decode(encoding).rstrip('\r\n').split('\t')]
                if len(row) != len(columns):
                    raise ValueError('Original Rfam row differs from its SQL schema: '+table)
                batch.append(row); count += 1
                if len(batch) >= 10000:
                    connection.executemany(insert,batch); connection.commit();batch.clear()
        connection.executemany(insert,batch)
        if table in {'rfamseq','genseq'}:
            connection.execute('CREATE INDEX source_accession ON "'+table+'"(rfamseq_acc)')
        connection.commit()
    report = dict(status='prepared',database='Rfam',release='15.1',table=table,
                  source_sha256=hashes,rows=count,original_rows_streamed=source_count,
                  selection_taxids=sorted(taxids),sqlite_sha256=model.ensembl.digest(root/'metadata.sqlite'))
    (root/'complete.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(stage='rfam_original_metadata',table=table,rows=count,original_rows=source_count)),flush=True)


def metadata_table(table, stage, sources, model, taxids, accessions):
    root = stage/'result/common/rfam/source-v1'/table
    root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _metadata_table(table,stage,sources,model,taxids,accessions)


def prepare(stage, sources, spec, load_module):
    metadata = load_module('prepare-rfam-metadata')
    taxids = {spec['taxid'], *spec.get('annotation_taxids', [])}
    for table in ['family','rfamseq','taxonomy','genome']:
        if 'rfam-database_files-'+table+'-txt-gz' in sources:
            metadata_table(table,stage,sources,metadata,taxids,set())
    db = stage/'result/common/rfam/source-v1/rfamseq/metadata.sqlite'
    with sqlite3.connect(db) as connection:
        accessions = set()
        for key,base,version in connection.execute('SELECT rfamseq_acc,accession,version FROM rfamseq'):
            accessions.add(key)
            if int(version)>0:
                accessions.add(base+'.'+version)
    metadata_table('genseq',stage,sources,metadata,taxids,accessions)
    selected_families = set(json.loads((Path(__file__).resolve().parent/'config/rfam-required-families.json').read_text())['families'][spec['species']])
    library = load_module('prepare-rfam-library')
    # Preserve the original record_order over every family FASTA record.
    library.SELECTED_ACCESSIONS = accessions
    library.SELECTED_FAMILIES = selected_families
    library.prepare(stage,sources)
    load_module('join-rfam-source-origins').join(stage)
