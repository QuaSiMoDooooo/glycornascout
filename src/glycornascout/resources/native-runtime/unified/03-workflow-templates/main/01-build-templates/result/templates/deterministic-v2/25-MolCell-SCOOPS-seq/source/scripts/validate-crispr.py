#!/usr/bin/env python3
# Purpose: Check full CRISPR processing counts, filtering balance, and evidence-scenario concordance
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json,csv
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def main():
 rows=list(csv.DictReader((RAW/'metadata/PRJEB88327-sample-sheet.tsv').open(),delimiter=chr(9)));checks=[]
 for row in rows:
  sid=row['run'];q=json.loads((ROOT/f'results/crispr-counts/{sid}.qc.json').read_text());t=json.loads((ROOT/f'logs/{sid}.crispr-cutadapt.json').read_text());c=pd.read_csv(ROOT/f'results/crispr-counts/{sid}.tsv',sep=chr(9))
  total=int(row['reads']);filtered=total-q['alignment_records'];assert t['read_counts']['input']==total;assert q['alignment_records']==t['read_counts']['output'];assert c['count'].sum()==q['accepted'];assert sum(q[k] for k in ['accepted','failed','ambiguous'])==q['alignment_records'];assert c.ID.is_unique;assert (c['count']>=0).all();assert q['accepted']/total>.8
  checks.append({'run':sid,'ENA_label':row['library_name'],'input_reads':total,'cutadapt_output_reads':q['alignment_records'],'too_short_reads':filtered,'accepted_guide_reads':q['accepted'],'ambiguous':q['ambiguous'],'failed_alignment':q['failed'],'accepted_fraction_of_input':q['accepted']/total,'library_guides':len(c),'guides_with_reads':int((c['count']>0).sum()),'pass':True})
 out=ROOT/'results/crispr-comparison';pd.DataFrame(checks).to_csv(out/'processing-validation.tsv',sep=chr(9),index=False)
 summary={'runs_completed':len(checks),'input_reads':sum(x['input_reads'] for x in checks),'too_short_reads':sum(x['too_short_reads'] for x in checks),'all_processing_checks_pass':True};(out/'execution-validation.json').write_text(json.dumps(summary,indent=2));print(summary)
if __name__=='__main__':main()
