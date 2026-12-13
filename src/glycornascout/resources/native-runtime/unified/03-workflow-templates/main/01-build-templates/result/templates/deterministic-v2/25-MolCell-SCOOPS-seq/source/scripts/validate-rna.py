#!/usr/bin/env python3
# Purpose: Validate full RNA run counts, UMI sequence edits, quantification, and candidate schemas
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import csv,gzip,json,re
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def main():
 rows=list(csv.DictReader((RAW/'metadata/PRJEB88260-sample-sheet.tsv').open(),delimiter=chr(9)));checks=[];raw_counts=[];shardchecks=[]
 for row in rows:
  sid=row['run'];w=ROOT/'work/rna'/sid;out=ROOT/'results/rna-quant'/sid;expected=int(row['reads'])//2
  assert (w/'umi.done').exists() and (w/'trim.done').exists()
  trim=json.loads((ROOT/f'logs/{sid}.cutadapt.json').read_text());info=json.loads((out/'run_info.json').read_text());assert trim['read_counts']['input']==trim['read_counts']['output']==expected;assert info['n_processed']==expected
  q=pd.read_csv(out/'abundance.tsv',sep=chr(9));assert len(q)==385659 and q.target_id.is_unique;assert np.isfinite(q.est_counts).all() and (q.est_counts>=0).all();assert abs(q.est_counts.sum()-info['n_pseudoaligned'])<max(1,info['n_pseudoaligned']*1e-4);assert abs(q.tpm.sum()-1e6)<10
  raw_counts.append(q.est_counts.to_numpy())
  with gzip.open(RAW/f'PRJEB88260/fastq/{sid}_1.fastq.gz','rt') as r1,gzip.open(RAW/f'PRJEB88260/fastq/{sid}_2.fastq.gz','rt') as r2,gzip.open(w/'umi.1.fastq.gz','rt') as u1,gzip.open(w/'umi.2.fastq.gz','rt') as u2:
   for _ in range(100):
    a,b,c,d=[[next(f).strip() for k in range(4)] for f in [r1,r2,u1,u2]];umi=a[1][:5];assert c[0]==d[0];assert c[0].endswith('_'+umi);assert c[1]==a[1][5:] and c[3]==a[3][5:];assert d[1]==b[1] and d[3]==b[3]
  checks.append({'run':sid,'sample':row['library_name'],'expected_pairs':expected,'cutadapt_pairs':trim['read_counts']['output'],'kallisto_pairs':info['n_processed'],'pseudoaligned_pairs':info['n_pseudoaligned'],'pseudoaligned_percent':info['p_pseudoaligned'],'estimated_count_sum':float(q.est_counts.sum()),'reference_transcripts':len(q),'UMI_first100_pairs_pass':True,'pass':True})
  # Check each recovery shard against its own raw segment, including every join boundary's prefix.
  shards=sorted((ROOT/'work/rna-shards'/sid).glob(sid+'_1.part_*.fastq.gz'))
  shardtotal=0
  for path in shards:
   tag=path.stem.replace('.fastq','');log=(ROOT/'logs'/(tag+'.shard-umi.log')).read_text()
   incount=int(re.findall(r'INFO Input Reads: (\d+)',log)[-1]);outcount=int(re.findall(r'INFO Reads output: (\d+)',log)[-1]);assert incount==outcount;shardtotal+=outcount
   r2path=path.with_name(path.name.replace('_1.part_','_2.part_'));prefix=path.parent/'umi'
   with gzip.open(path,'rt') as r1,gzip.open(r2path,'rt') as r2,gzip.open(prefix/(tag+'.umi.1.fastq.gz'),'rt') as u1,gzip.open(prefix/(tag+'.umi.2.fastq.gz'),'rt') as u2:
    for _ in range(min(100,incount)):
     a,b,c,d=[[next(f).strip() for k in range(4)] for f in [r1,r2,u1,u2]];assert c[0]==d[0] and c[0].endswith('_'+a[1][:5]);assert c[1]==a[1][5:] and c[3]==a[3][5:];assert d[1]==b[1] and d[3]==b[3]
   shardchecks.append({'run':sid,'shard':tag,'input_pairs':incount,'output_pairs':outcount,'first100_sequence_quality_pass':True})
  if shards:assert shardtotal==expected
 out=ROOT/'results/rna-comparison';pd.DataFrame(checks).to_csv(out/'processing-validation.tsv',sep=chr(9),index=False)
 if shardchecks:pd.DataFrame(shardchecks).to_csv(out/'recovery-shard-validation.tsv',sep=chr(9),index=False)
 q=pd.read_csv(out/'transcript-quantification.tsv.gz',sep=chr(9),usecols=['transcript_id','log2FC','high_confidence',*[f'RPM__{r["library_name"]}' for r in rows]])
 assert q.transcript_id.is_unique;cols=[c for c in q if c.startswith('RPM__')];assert np.allclose(q[cols].sum(),1e6,rtol=1e-12)
 # Independently verify the saved primary table against the original eight quant files.
 primary=ROOT/'results/rna-author-recovered';names=[r['library_name'] for r in rows]
 normcols=['S5_normalized_count__'+s for s in names];correctcols=['background_corrected_S5_normalized_count__'+s for s in names[4:]]
 saved=pd.read_csv(primary/'transcript-quantification.tsv.gz',sep=chr(9),usecols=['transcript_id','background','log2FC','high_confidence',*normcols,*correctcols])
 counts=np.rint(np.column_stack(raw_counts));positive=(counts>0).all(axis=1)
 logcounts=np.log(counts[positive]);factors=np.exp(np.median(logcounts-logcounts.mean(axis=1)[:,None],axis=0));normalized=counts/factors
 assert np.allclose(saved[normcols],normalized,rtol=1e-12,atol=1e-10)
 x=normalized[:,4:];bg=(x>=32).all(axis=1)&(x[:,:2].mean(axis=1)<x[:,2:].mean(axis=1)/2)
 assert np.array_equal(bg,saved.background)
 bgfactors=np.median(x[bg]/np.prod(x[bg],axis=1)[:,None]**0.25,axis=0);corrected=x/bgfactors
 assert np.allclose(saved[correctcols],corrected,rtol=1e-12,atol=1e-10)
 with np.errstate(divide='ignore'):fold=np.log2(corrected[:,:2].mean(axis=1)/(corrected[:,2:].mean(axis=1)+1))
 assert np.allclose(saved.log2FC,fold,rtol=1e-12,atol=1e-10)
 mask=(fold>2)&(corrected[:,:2]>32).all(axis=1);assert np.array_equal(mask,saved.high_confidence)
 candidates=pd.read_csv(primary/'hepRNA-candidates.tsv',sep=chr(9),usecols=['transcript_id'])
 assert set(candidates.transcript_id)==set(saved.loc[mask,'transcript_id'])
 metrics=pd.read_csv(primary/'rpm-correlations.tsv',sep=chr(9));stats=json.loads((primary/'summary.json').read_text())
 summary={'RNA_runs_completed':8,'input_pairs':sum(x['expected_pairs'] for x in checks),'input_reads':2*sum(x['expected_pairs'] for x in checks),'all_processing_checks_pass':True,'standard_RPM_sum_pass':True,'UMI_sequence_and_quality_checks':800,'recovery_shards_checked':len(shardchecks),'recovery_shard_sequence_quality_checks':100*len(shardchecks),'primary_saved_normalization_and_selection_pass':True,'primary_all8_positive_transcripts':int(positive.sum()),'primary_min_log2_Pearson':float(metrics.pearson_log2_abundance.min()),'primary_correlation_threshold_pass':bool((metrics.pearson_log2_abundance>=0.95).all()),'primary_recall_threshold_pass':stats['recall']>=0.90}
 (out/'execution-validation.json').write_text(json.dumps(summary,indent=2));(primary/'execution-validation.json').write_text(json.dumps(summary,indent=2));print(summary)
if __name__=='__main__':main()
