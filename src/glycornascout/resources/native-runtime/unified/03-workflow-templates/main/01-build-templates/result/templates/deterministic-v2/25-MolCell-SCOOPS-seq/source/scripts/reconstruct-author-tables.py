#!/usr/bin/env python3
# Purpose: Validate published S5/S6 arithmetic and document normalization-unit discrepancies
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];RAW=ROOT.parents[1]/'rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq'
def main():
 out=ROOT/'results/author-table-validation';out.mkdir(exist_ok=True);a=np.load(ROOT/'work/author-s5.npz');s=a['rpm'][:,4:];bg=(s>=32).all(axis=1)&(s[:,:2].mean(axis=1)<s[:,2:].mean(axis=1)/2);b=s[bg];sf=np.median(b/np.exp(np.log(b).mean(axis=1))[:,None],axis=0);n=s/sf
 with np.errstate(divide='ignore'):fc=np.log2(n[:,:2].mean(axis=1)/(n[:,2:].mean(axis=1)+1))
 selected=(fc>2)&(n[:,:2]>32).all(axis=1);c=pd.read_csv(RAW/'author-results/author-hepRNA-candidates.tsv',sep=chr(9));original=set(c['transcript_id.version']);called=set(a['ids'][selected]);assert original==called
 i=pd.Index(a['ids']).get_indexer(c['transcript_id.version']);err=np.max(np.abs(fc[i]-c.author_log2FC_SCOOPS_WT_over_KO.values));assert err<1e-12
 summary={'table_rows':len(a['ids']),'background_transcripts':int(bg.sum()),'scaling_factors':sf.tolist(),'author_candidates':len(original),'reconstructed_candidates':len(called),'shared':len(original&called),'extra':len(called-original),'missing':len(original-called),'max_abs_log2FC_error':float(err),'filter_FC_only':int((fc>2).sum()),'filter_FC_and_WTmean_gt32':int(((fc>2)&(n[:,:2].mean(axis=1)>32)).sum()),'filter_FC_and_both_WT_gt32':int(selected.sum())}
 rows=[]
 for j in range(8):
  x=a['rpm'][:,j];pos=x[x>0];unit=pos.min();grid=np.abs(pos/unit-np.round(pos/unit));rows.append({'sample_index':j+1,'author_column_sum':float(x.sum()),'smallest_positive_value':float(unit),'fraction_on_integer_grid':float(np.mean(grid<1e-6)),'inferred_integer_count_sum':float(x.sum()/unit),'inferred_denominator_if_RPM':float(1e6/unit),'sum_is_standard_RPM':bool(np.isclose(x.sum(),1e6))})
 pd.DataFrame(rows).to_csv(out/'author-rpm-unit-audit.tsv',sep=chr(9),index=False)
 units=np.array([r['smallest_positive_value'] for r in rows]);integer_counts=np.round(a['rpm']/units);valid=(integer_counts>0).all(axis=1);logc=np.log(integer_counts[valid]);library_sf=np.exp(np.median(logc-logc.mean(axis=1)[:,None],axis=0));relative_error=np.max(np.abs(library_sf*units-1));assert relative_error<1e-12
 summary.update({'S5_is_DESeq2_normalized_rounded_counts':True,'all8_positive_transcripts':int(valid.sum()),'all8_library_factors':library_sf.tolist(),'all8_factor_reconstruction_max_relative_error':float(relative_error)})
 pd.DataFrame({'sample_index':range(1,9),'factor_inferred_from_integer_grid':1/units,'independent_log_median_ratio_factor':library_sf}).to_csv(out/'s5-library-size-factors.tsv',sep=chr(9),index=False)
 pd.DataFrame({'transcript_id':a['ids'][bg],'transcript_name':a['names'][bg]}).to_csv(out/'author-background-transcripts.tsv',sep=chr(9),index=False)
 d=c[['transcript_id.version','transcript_name','author_log2FC_SCOOPS_WT_over_KO']].copy();d['reconstructed_log2FC']=fc[i];d['abs_error']=np.abs(d.reconstructed_log2FC-d.author_log2FC_SCOOPS_WT_over_KO);d.to_csv(out/'s6-arithmetic-validation.tsv',sep=chr(9),index=False)
 (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
