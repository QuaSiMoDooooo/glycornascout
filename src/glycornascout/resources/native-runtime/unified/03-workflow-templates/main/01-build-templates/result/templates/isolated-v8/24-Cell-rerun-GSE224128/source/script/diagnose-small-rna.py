#!/usr/bin/env python3
# Purpose: Trace missing author sequences to actual mapped counts and threshold behavior
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import json
import pathlib
import numpy as np
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
SOURCE=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
def main():
    geo=pd.read_csv(SOURCE/'GSE224128/processed/GSE224128_Mouse_nonmiR_isoform_Normalized_Unique_Seq_summary_f100.txt.gz',sep='\t').set_index('ReadSeq')
    raw=pd.read_csv(ROOT/'result/small-rna-raw-counts.tsv.gz',sep='\t',index_col=0)
    samples=list(raw.columns);counts=pd.DataFrame(0,index=geo.index,columns=samples,dtype='int64')
    for sample in samples:
        with (ROOT/'data'/f'{sample}.mapped.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['ReadSeq'] in counts.index:counts.at[r['ReadSeq'],sample]=max(counts.at[r['ReadSeq'],sample],int(r['count']))
    missing=counts.loc[~counts.index.isin(raw.index)].copy();missing['mapped_total_nine']=missing.sum(axis=1);missing['reason']=np.where(missing.mapped_total_nine==0,'not_mapped',np.where(missing.mapped_total_nine<=100,'mapped_but_nine_library_total_le_100','other'))
    missing.join(geo[['RNAname','RNAtype','ReadLength']]).to_csv(ROOT/'result/author-missing-sequence-diagnosis.tsv',sep='\t')
    key='TCTTAGATCGATGTGGTGCTC';denoms=[];mismatch=[]
    for sample in samples:
        # Diagnostic only: infer an author RPM denominator from the known identical key count.
        implied=int(round(counts.loc[key,sample]*1e6/geo.loc[key,sample]))
        authorcounts=np.rint(geo[sample]*implied/1e6).astype('int64')
        denoms.append({'sample':sample,'inferred_author_total_mapped':implied,'rerun_total_mapped':int(pd.read_csv(ROOT/'result/small-rna-mapping-qc.tsv',sep='\t').set_index('sample').loc[sample,'total_mapped']),'GEO_implied_counts_equal_rerun':int((authorcounts==counts[sample]).sum()),'GEO_sequences':len(geo),'inference':'45S key raw count / author RPM; diagnostic only, not used for normalization'})
        mismatch.append(authorcounts.rename(sample))
    author_implied=pd.concat(mismatch,axis=1)
    geo_total=author_implied.sum(axis=1)
    pd.DataFrame(denoms).to_csv(ROOT/'result/normalization-denominator-diagnosis.tsv',sep='\t',index=False)
    report={'missing_author_sequences':len(missing),'missing_reason_counts':missing.reason.value_counts().to_dict(),'missing_max_nine_mapped_total':int(missing.mapped_total_nine.max()),'GEO_implied_nine_count_le_100':int((geo_total<=100).sum()),'GEO_implied_nine_count_gt_100':int((geo_total>100).sum()),'author_MATLAB_samples':10,'public_small_RNA_samples':9,'interpretation':'threshold across publicly available nine libraries applied independently; author MATLAB lists additional HoxB8_BioPNG absent from GEO; author filtering universe not fully deposited'}
    (ROOT/'result/small-rna-diagnosis.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
