#!/usr/bin/env python3
# Purpose: Validate full preprocessing pair retention and summarize all 56 FastQC reports
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
import json
import zipfile
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
RESULT=ROOT/'main/01-preprocess/result'

def main():
    samples=pd.read_csv(ROOT/'main/config/samples.tsv',sep=chr(9))
    rows=[]
    for sample in samples.itertuples():
        stats=json.loads((RESULT/f'{sample.run}.cutadapt.json').read_text())
        n=stats['read_counts']['input'];out=stats['read_counts']['output']
        assert n==out==int(sample.ena_spots)
        row={'run':sample.run,'sample':sample.count_column,'raw_pairs':n,'output_pairs':out,
             'adapter_fraction_r1':stats['read_counts']['read1_with_adapter']/n,
             'adapter_fraction_r2':stats['read_counts']['read2_with_adapter']/n}
        bases=stats['basepair_counts']
        for mate in [1,2]:
            row[f'mean_trimmed_length_r{mate}']=bases[f'output_read{mate}']/out
        rows.append(row)
    pd.DataFrame(rows).to_csv(RESULT/'preprocessing-qc.tsv',sep=chr(9),index=False)
    reports=[];adapters=[]
    files=list((RESULT/'fastqc').glob('*_fastqc.zip'))
    assert len(files)==56,len(files)
    for path in files:
        with zipfile.ZipFile(path) as archive:
            summary=archive.read(next(x for x in archive.namelist() if x.endswith('/summary.txt'))).decode()
            detail=archive.read(next(x for x in archive.namelist() if x.endswith('/fastqc_data.txt'))).decode()
        lines=detail.split('>>Adapter Content',1)[1].split('>>END_MODULE',1)[0].strip().splitlines()
        labels=lines[1].split(chr(9))[1:]
        values=[line.split(chr(9))[1:] for line in lines[2:]]
        for i,label in enumerate(labels):
            adapters.append({'file':path.name,'stage':'trimmed' if '.trim_' in path.name else 'raw','module_status':lines[0].strip(),'adapter':label,'max_pct':max(float(row[i]) for row in values)})
        for line in summary.splitlines():
            status,module,sample=line.split(chr(9))
            reports.append({'file':path.name,'sample':sample,'status':status,'module':module})
    frame=pd.DataFrame(reports)
    frame.to_csv(RESULT/'fastqc-module-status.tsv',sep=chr(9),index=False)
    pd.DataFrame(adapters).to_csv(RESULT/'fastqc-adapter-summary.tsv',sep=chr(9),index=False)
    print('Preprocessing PASS:',len(rows),'libraries;',sum(x['raw_pairs'] for x in rows),'pairs; FastQC reports',len(files),flush=True)

if __name__=='__main__':
    main()
