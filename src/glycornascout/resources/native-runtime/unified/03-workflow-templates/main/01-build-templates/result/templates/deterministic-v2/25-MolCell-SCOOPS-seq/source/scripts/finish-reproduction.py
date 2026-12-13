#!/usr/bin/env python3
# Purpose: Resume remaining RNA jobs and run both normalization comparisons with validation
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import concurrent.futures,json,logging,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def run(args,name):
 with (ROOT/'logs'/name).open('a') as log:
  logging.info('Run %s',args)
  subprocess.run([sys.executable,'-u',*[str(x) for x in args]],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
def main():
 logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  fs=[]
  if not (ROOT/'work/rna/ERR14836181/umi.done').exists():fs.append(pool.submit(run,['scripts/extract-umi-shards.py','ERR14836181','--split-done'],'ERR14836181.shard-recovery.log'))
  fs.append(pool.submit(run,['scripts/run-rna.py','--jobs','4','--threads','8','--wait-umi'],'rna-driver.log'))
  for f in concurrent.futures.as_completed(fs):f.result()
 for args,name in [(['scripts/compare-rna.py','--normalization','rpm'],'rna-finalize.log'),(['scripts/compare-rna.py','--normalization','author-recovered'],'rna-author-finalize.log'),(['scripts/validate-rna.py'],'rna-validation.log'),(['scripts/validate-crispr.py'],'crispr-validation.log'),(['scripts/diagnose-rna-differences.py'],'rna-differences.log'),(['scripts/write-readme.py'],'readme-generation.log')]:run(args,name)
 (ROOT/'results/reproduction-complete.json').write_text(json.dumps({'completed_at':time.strftime('%Y-%m-%dT%H:%M:%S%z'),'all_commands_pass':True},indent=2));logging.info('COMPLETE')
if __name__=='__main__':main()
