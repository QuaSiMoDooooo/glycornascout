#!/usr/bin/env python3
# Purpose: Test whether original GEO TPM columns follow class-wise RPKM normalization
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import gzip
from pathlib import Path
import statistics

ROOT=Path(__file__).resolve().parents[1]
SOURCE=Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697/processed')


def main():
    with (ROOT/'result/author-normalization-audit.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t')
        writer.writerow(['file','rows','counts_sum','tpm_sum','median_tpm_per_count',
                         'median_tpm_length_per_count','rpkm_formula_rows_within_rounding',
                         'max_abs_rpkm_formula_error'])
        for path in sorted(SOURCE.glob('*csv.gz')):
            with gzip.open(path,'rt',encoding='utf-8-sig') as handle:
                rows=list(csv.DictReader(handle))
            ratios=[float(row['TPM'])/float(row['Counts']) for row in rows]
            lengths=[int(row.get('length',row.get('Length'))) for row in rows]
            total=sum(float(row['Counts']) for row in rows)
            errors=[abs(float(row['TPM'])-float(row['Counts'])/length/total*1e9)
                    for row,length in zip(rows,lengths)]
            writer.writerow([path.name,len(rows),total,sum(float(r['TPM']) for r in rows),
                             statistics.median(ratios),statistics.median(r*l for r,l in zip(ratios,lengths)),
                             sum(error<=.00501 for error in errors),max(errors)])


if __name__=='__main__':
    main()
