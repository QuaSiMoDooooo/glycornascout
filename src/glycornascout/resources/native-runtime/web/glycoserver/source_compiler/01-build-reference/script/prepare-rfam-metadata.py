#!/usr/bin/env python3
# Purpose: Index complete official Rfam sequence, taxonomy and family provenance for source-coordinate annotation
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Load immutable source tables without inferring molecular origin from accession spelling."""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import fcntl
import gzip
import importlib.util
import json
from pathlib import Path
import re
import shutil
import sqlite3
import tempfile

MAIN=Path(__file__).resolve().parents[2]
_spec=importlib.util.spec_from_file_location('rfam_ensembl_sources',Path(__file__).with_name('prepare-ensembl.py'))
ensembl=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(ensembl)
REVISION='source-v1'


def sql_columns(path,table):
    text=path.read_text()
    match=re.search(r'CREATE TABLE `'+re.escape(table)+r'` \((.*?)\) ENGINE=',text,re.S)
    if match is None:raise ValueError('Rfam SQL does not define the expected table: '+table)
    result=re.findall(r'^\s*`([^`]+)`',match[1],re.M)
    if not result or len(result)!=len(set(result)):raise ValueError('Rfam SQL has missing or duplicate columns')
    return result


def mysql_value(value):
    if value in {'NULL',r'\N'}:return None
    escapes={'t':'\t','n':'\n','r':'\r','0':'\0','b':'\b','Z':'\x1a','\\':'\\'}
    return re.sub(r'\\(.)',lambda m:escapes.get(m[1],m[1]),value)


def accession_state(accession, base, version):
    """Preserve exact dump IDs even when the version is a separate SQL field."""
    version=int(version)
    if version<0:raise ValueError('Negative Rfam source version')
    if accession==base+'.'+str(version):return 'versioned_accession'
    if accession==base and version>0 and not re.search(r'\.\d+$',accession):
        return 'accession_version_in_separate_column'
    if version==0 and not re.search(r'\.\d+$',accession):return 'unversioned_source_record'
    raise ValueError('Rfam source accession/version disagree: '+str(accession))


def prepare(table,stage,sources,resume_from=None):
    root=stage/'result/common/rfam'/REVISION/table
    root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        sql,sql_hash=ensembl.validated_source('rfam-database_files-'+table+'-sql',stage,sources)
        data,data_hash=ensembl.validated_source('rfam-database_files-'+table+'-txt-gz',stage,sources)
        hashes=dict(sql=sql_hash,data=data_hash)
        if (root/'complete.json').is_file():
            report=json.loads((root/'complete.json').read_text())
            if report['source_sha256']!=hashes or ensembl.digest(root/'metadata.sqlite')!=report['sqlite_sha256']:
                raise ValueError('Prepared Rfam metadata changed: '+table)
            return report
        if root.exists():raise ValueError('Incomplete Rfam metadata needs inspection: '+str(root))
        columns=sql_columns(sql,table)
        charset=re.search(r'DEFAULT CHARSET=([a-z0-9]+)',sql.read_text())
        encoding='latin-1' if charset and charset[1]=='latin1' else 'utf-8'
        temporary=Path(tempfile.mkdtemp(prefix=table+'-',dir=root.parent));count=0;types=Counter();accession_states=Counter()
        resume_rows=0;resume_identity=None
        if resume_from is not None:
            resume_from=Path(resume_from).resolve(strict=True)
            if resume_from.parent!=root.parent.resolve() or not resume_from.name.startswith(table+'-'):
                raise ValueError('Rfam resume input must be a preserved same-table partial directory')
            if (resume_from/'complete.json').exists():
                raise ValueError('A published Rfam table is not a partial resume input')
            source_db=resume_from/'metadata.sqlite'
            # Copy only after the previous process is known terminal. Never
            # mutate the preserved partial database, including on validation failure.
            with sqlite3.connect(source_db.as_uri()+'?mode=ro',uri=True) as previous:
                actual=[row[1] for row in previous.execute('PRAGMA table_info("'+table+'")')]
                if actual!=columns:raise ValueError('Rfam resume schema differs from fixed source SQL')
                resume_rows=previous.execute('SELECT count(*) FROM "'+table+'"').fetchone()[0]
            resume_identity=dict(path=str(source_db),bytes=source_db.stat().st_size,
                                 sha256=ensembl.digest(source_db),rows=resume_rows,
                                 validation='every preserved row compared with the original source prefix')
            shutil.copyfile(source_db,temporary/'metadata.sqlite')
            if ensembl.digest(temporary/'metadata.sqlite')!=resume_identity['sha256']:
                raise ValueError('Rfam preserved partial changed while being copied')
        conn=sqlite3.connect(temporary/'metadata.sqlite')
        try:
            conn.execute('PRAGMA journal_mode=DELETE')
            fields=','.join('"'+name+'" TEXT' for name in columns)
            primary={'rfamseq':'rfamseq_acc','taxonomy':'ncbi_id','family':'rfam_acc'}.get(table)
            if primary:fields+=', PRIMARY KEY ("'+primary+'")'
            if resume_from is None:conn.execute('CREATE TABLE "'+table+'" ('+fields+')')
            prefix=conn.execute('SELECT * FROM "'+table+'" ORDER BY rowid') if resume_rows else None
            insert='INSERT INTO "'+table+'" VALUES ('+','.join('?' for _ in columns)+')'
            batch=[]
            with gzip.open(data,'rt',encoding=encoding) as stream:
                for line in stream:
                    row=[mysql_value(value) for value in line.rstrip('\r\n').split('\t')]
                    if len(row)!=len(columns):raise ValueError('Rfam '+table+' field count differs from SQL schema at row '+str(count+1))
                    if table=='rfamseq':
                        accession,base,version=row[:3]
                        accession_states[accession_state(accession,base,version)]+=1
                        if int(row[5])<0:raise ValueError('Invalid Rfam source length')
                        types[row[4]]+=1
                    if count<resume_rows:
                        if tuple(row)!=prefix.fetchone():
                            raise ValueError('Rfam resume content differs from the immutable source prefix at row '+str(count+1))
                        if count+1==resume_rows:
                            if prefix.fetchone() is not None:raise ValueError('Rfam preserved prefix row count changed')
                            prefix.close();prefix=None
                    else:batch.append(row)
                    count+=1
                    if len(batch)>=10000:
                        conn.executemany(insert,batch);conn.commit();batch.clear()
            if count<resume_rows:
                raise ValueError('Rfam resume table is longer than the immutable source')
            conn.executemany(insert,batch);conn.commit()
            if table=='genseq':conn.execute('CREATE INDEX source_accession ON genseq(rfamseq_acc)')
            if table=='rfamseq':conn.execute('CREATE INDEX source_taxonomy ON rfamseq(ncbi_id)')
            conn.commit()
        finally:conn.close()
        report=dict(status='prepared',database='Rfam',release='15.1',table=table,source_encoding=encoding,columns=columns,rows=count,molecular_types=dict(types),accession_states=dict(accession_states),source_sha256=hashes,resumed_prefix=resume_identity,
                    sqlite_sha256=ensembl.digest(temporary/'metadata.sqlite'),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n');temporary.rename(root)
        print(json.dumps(report),flush=True);return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--table',choices=['family','taxonomy','rfamseq','genseq','genome'],action='append',required=True)
    parser.add_argument('--resume-from-partial',type=Path,help='Preserved terminal partial; every existing row must match the source prefix')
    args=parser.parse_args();stage=Path(__file__).resolve().parents[1]
    if args.resume_from_partial is not None and len(args.table)!=1:parser.error('Resume exactly one source table at a time')
    sources={r['id']:r for r in json.loads((MAIN/'config/rfam-sources.json').read_text())['sources']}
    for table in args.table:prepare(table,stage,sources,args.resume_from_partial)


if __name__=='__main__':main()
