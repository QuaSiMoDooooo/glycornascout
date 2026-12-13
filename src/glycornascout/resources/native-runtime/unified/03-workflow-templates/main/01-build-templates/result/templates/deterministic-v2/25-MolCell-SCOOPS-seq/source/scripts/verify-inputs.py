#!/usr/bin/env python3
# Purpose: Verify immutable input checksums against supplied manifest without reading other workspaces
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import concurrent.futures,csv,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def check(row):
 p=RAW/row['path'];h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
 digest=h.hexdigest();return {'path':row['path'],'bytes':p.stat().st_size,'sha256':digest,'expected_sha256':row['sha256'],'pass':digest==row['sha256'] and p.stat().st_size==int(row['bytes'])}
def main():
 with (RAW/'file-manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter=chr(9)))
 selected=[r for r in rows if '/fastq/' in r['path'] and r['path'].endswith('.gz') or r['path'].startswith('supplementary/') and r['path'].endswith('.xlsx') or r['path']=='reference/gencode.v47.transcripts.fa.gz' or r['path'].endswith('.pdf') or r['path'].startswith('author-results/') and r['path'].endswith('.tsv')]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:result=list(pool.map(check,selected))
 with (ROOT/'results/input-integrity.tsv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(result[0]),delimiter=chr(9));writer.writeheader();writer.writerows(result)
 summary={'checked':len(result),'passed':sum(r['pass'] for r in result),'fastq_checked':sum('/fastq/' in r['path'] for r in result)};(ROOT/'results/input-integrity.json').write_text(json.dumps(summary,indent=2));print(summary)
 if summary['checked']!=summary['passed']:raise SystemExit(1)
if __name__=='__main__':main()
