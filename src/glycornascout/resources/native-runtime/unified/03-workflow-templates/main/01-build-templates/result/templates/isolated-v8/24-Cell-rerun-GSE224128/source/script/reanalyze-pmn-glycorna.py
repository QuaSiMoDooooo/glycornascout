#!/usr/bin/env python3
# Purpose: Recompute PMN glycoRNA enrichment and compare author Table S2 candidates by RNA type
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
import hashlib
from contextlib import closing
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
R = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin/Rscript')
TYPE_ORDER = ['rRNA', 'tRNA', 'snoRNA', 'snRNA', 'miRNA', 'pre_miRNA', 'ncRNA',
              'precursor_RNA', 'sRNA', 'antisense_RNA', 'SRP_RNA', 'Y_RNA',
              'RNase_MRP_RNA', 'RNase_P_RNA', 'other', 'Genome']
AUTHOR_XLSX = ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128/supplementary/1-s2.0-S0092867423014435-mmc2.xlsx'


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def compare_types(reference, query):
    if not reference.index.is_unique or not query.index.is_unique:
        raise ValueError('ReadSeq must be unique before comparing candidate sets')
    ref_ids, query_ids = set(reference.index), set(query.index)
    types = TYPE_ORDER + sorted((set(reference.RNAtype) | set(query.RNAtype))-set(TYPE_ORDER))
    rows = []
    for typ in types:
        ref = set(reference.index[reference.RNAtype.eq(typ)])
        native = set(query.index[query.RNAtype.eq(typ)])
        found = ref & query_ids
        same = found & native
        rows.append({'RNAtype': typ, 'reference_1915_candidates': len(ref),
                     'current_glycorna_candidates': len(native),
                     'recovered_sequences': len(found), 'same_type_recovered': len(same),
                     'reclassified_recovered': len(found-same), 'missed_reference': len(ref-query_ids),
                     'current_only_native_type': len(native-ref_ids),
                     'sequence_recall_pct': len(found)/len(ref)*100 if ref else np.nan,
                     'same_type_recall_pct': len(same)/len(ref)*100 if ref else np.nan})
    return pd.DataFrame(rows)


def compare_author_candidates(current):
    """Use the publisher workbook's original PMN flags, preserving the S2 scope."""
    with closing(openpyxl.load_workbook(AUTHOR_XLSX, read_only=True, data_only=True)) as book:
        sheet = book.worksheets[0]
        rows = list(sheet.values)
        selection_text = str(rows[1][0])
        assert '> 200 RPM in any' in selection_text
        header = next(i for i, row in enumerate(rows) if row[:3] == ('RNAname', 'RNAtype', 'ReadSeq'))
        assert rows[header][7:11] == ('PMN_Input', 'PMN_WGA', 'FDR', 'Enriched')
        author = pd.DataFrame([{'ReadSeq': row[2], 'RNAname': row[0], 'RNAtype': row[1],
            'source_excel_row': i+1, 'PMN_Input': row[7], 'PMN_WGA': row[8],
            'PMN_WGA_FDR': row[9], 'PMN_WGA_Enriched': row[10]}
            for i, row in enumerate(rows) if i>header and row[0] is not None]).set_index('ReadSeq')
        sheet_name = sheet.title
    assert author.index.is_unique and len(author)==865
    ref = author.loc[pd.to_numeric(author.PMN_WGA_Enriched, errors='coerce').eq(1)]
    ref.to_csv(ROOT/'result/pmn-author-original-candidates.tsv', sep='\t')
    reference, queries, scope = set(ref.index), set(current.index), set(author.index)
    types = TYPE_ORDER + sorted((set(author.RNAtype)|set(current.RNAtype))-set(TYPE_ORDER))
    records=[]
    for typ in types:
        a=set(ref.index[ref.RNAtype.eq(typ)])
        q=set(current.index[current.RNAtype.eq(typ)])
        found=a&queries
        fixed={seq for seq in queries&scope if author.at[seq,'RNAtype']==typ}
        records.append({'RNAtype':typ,'author_S2_candidates':len(a),
            'current_full_candidates_native_type':len(q),'current_S2_candidates_native_type':len(q&scope),
            'current_S2_candidates_author_type':len(fixed),'recovered_author_sequences':len(found),
            'same_type_recovered':len(found&q),'reclassified_recovered':len(found-q),
            'missed_author_sequences':len(a-queries),'additional_within_S2_author_type':len(fixed-a),
            'current_outside_S2_native_type':len(q-scope),
            'author_sequence_recall_pct':len(found)/len(a)*100 if a else np.nan,
            'author_same_type_recall_pct':len(found&q)/len(a)*100 if a else np.nan})
    pd.DataFrame(records).to_csv(ROOT/'result/pmn-glycorna-current-vs-author-by-type.tsv',sep='\t',index=False,na_rep='NA')
    detail=pd.DataFrame(index=pd.Index(sorted(reference|queries),name='ReadSeq'))
    detail['current_candidate']=detail.index.isin(queries)
    detail['in_author_S2_table']=detail.index.isin(scope)
    detail['author_original_candidate']=detail.index.isin(reference)
    detail['author_RNAtype']=author.RNAtype.reindex(detail.index)
    detail['current_RNAtype']=current.RNAtype.reindex(detail.index)
    detail['author_original_flag']=author.PMN_WGA_Enriched.reindex(detail.index)
    detail['comparison_status']=['recovered_author_candidate' if seq in reference&queries else
        'missed_author_candidate' if seq in reference else
        'additional_within_S2' if seq in scope else 'outside_author_S2_scope' for seq in detail.index]
    detail.to_csv(ROOT/'result/pmn-glycorna-current-vs-author-details.tsv',sep='\t',na_rep='NA')
    return {'source':os.path.relpath(AUTHOR_XLSX,ROOT),'sha256':sha(AUTHOR_XLSX),
            'sheet':sheet_name,'header_row':header+1,'table_sequences':len(author),
            'publisher_selection_text':selection_text,
            'author_original_candidates':len(ref),'current_S2_candidates':len(queries&scope),
            'current_outside_S2_candidates':len(queries-scope),'recovered_author_sequences':len(reference&queries),
            'same_type_recovered':int(sum(ref.at[seq,'RNAtype']==current.at[seq,'RNAtype'] for seq in reference&queries)),
            'missed_author_candidates':len(reference-queries),'additional_within_S2':len((queries&scope)-reference),
            'author_complete_set_recall':None,
            'author_complete_set_recall_reason':'The supplied S2 is a high-abundance subset; full GEO RPM table has no full PMN FDR/call labels.'}


def freeze_baseline():
    source = ROOT/'result/pmn-glycorna-candidates.tsv'
    snapshot = ROOT/'data/pmn-baseline-1915.tsv'
    manifest_path = ROOT/'config/pmn-baseline-1915.json'
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        if not snapshot.exists():
            if not source.exists() or sha(source) != manifest['sha256']:
                raise ValueError('Frozen baseline missing and source does not match its recorded SHA256')
            snapshot.parent.mkdir(exist_ok=True)
            shutil.copyfile(source, snapshot)
        if sha(snapshot) != manifest['sha256']:
            raise ValueError('Frozen PMN baseline SHA256 changed; refusing comparison')
    else:
        if snapshot.exists():
            raise ValueError('Baseline file exists without provenance; refusing overwrite')
        baseline = pd.read_csv(source, sep='\t').set_index('ReadSeq')
        if len(baseline) != 1915 or not baseline.index.is_unique:
            raise ValueError('Expected 1915 distinct sequences in the prior PMN result')
        snapshot.parent.mkdir(exist_ok=True)
        shutil.copyfile(source, snapshot)
        manifest = {'frozen_date': '2026-11-06', 'path': str(snapshot.relative_to(ROOT)),
                    'source': str(source.relative_to(ROOT)), 'sha256': sha(snapshot),
                    'bytes': snapshot.stat().st_size, 'sequence_isoforms': len(baseline),
                    'role': 'prior result of this same rerun, not an independent published author truth set',
                    'contrast': 'pMN_WGA versus pMN_Input',
                    'definition': 'nine-library total count >100; right-tail Fisher/BH FDR<0.05; RPM fold>=4'}
        manifest_path.write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
    return pd.read_csv(snapshot, sep='\t').set_index('ReadSeq')


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    baseline = freeze_baseline()
    raw_path = ROOT/'result/small-rna-raw-counts.tsv.gz'
    qc_path = ROOT/'result/small-rna-mapping-qc.tsv'
    annotation_path = ROOT/'result/small-rna-normalized-and-tests.tsv.gz'
    raw = pd.read_csv(raw_path, sep='\t').set_index('ReadSeq')
    qc = pd.read_csv(qc_path, sep='\t').set_index('sample')
    # Read only annotation columns: prior P/FDR/fold/call columns do not enter this selection.
    annotations = pd.read_csv(annotation_path, sep='\t',
                              usecols=['ReadSeq', 'RNAname', 'RNAtype', 'stage']).set_index('ReadSeq')
    assert raw.index.is_unique and annotations.index.is_unique
    assert set(raw.index) == set(annotations.index)
    assert (raw.sum(axis=1) > 100).all() and all(len(seq) >= 16 for seq in raw.index)
    assert np.isfinite(raw.to_numpy()).all() and (raw.to_numpy() >= 0).all()
    assert (raw.to_numpy() == raw.to_numpy().astype('int64')).all()
    nt, ni = (int(qc.at[sample, 'total_mapped']) for sample in ['pMN_WGA', 'pMN_Input'])
    pur, inp = raw.pMN_WGA.to_numpy(), raw.pMN_Input.to_numpy()
    assert (pur <= nt).all() and (inp <= ni).all()
    pvalues = []
    for i, (a, c) in enumerate(zip(pur, inp), 1):
        pvalues.append(float(fisher_exact([[int(a), nt-int(a)], [int(c), ni-int(c)]],
                                         alternative='greater').pvalue))
        if i % 2000 == 0:
            logging.info('PMN Fisher tests: %d/%d', i, len(raw))
    p_file, q_file = ROOT/'data/pmn-recomputed-pvalues.txt', ROOT/'data/pmn-recomputed-bh.txt'
    np.savetxt(p_file, pvalues, fmt='%.17g')
    command = [str(R), '-e', 'a<-commandArgs(TRUE);p<-scan(a[1],quiet=TRUE);'
               'writeLines(sprintf("%.17g",p.adjust(p,method="BH")),a[2])', str(p_file), str(q_file)]
    subprocess.run(command, check=True)
    fdr = np.loadtxt(q_file)
    pur_rpm, inp_rpm = pur/nt*1e6, inp/ni*1e6
    fold = np.divide(pur_rpm, inp_rpm, out=np.full(len(raw), np.inf), where=inp_rpm != 0)
    fold[(inp == 0) & (pur == 0)] = np.nan
    tests = annotations.reindex(raw.index).copy()
    tests['pMN_WGA_raw_reads'], tests['pMN_Input_raw_reads'] = pur, inp
    tests['pMN_WGA_RPM'], tests['pMN_Input_RPM'] = pur_rpm, inp_rpm
    tests['pMN_WGA_P'], tests['pMN_WGA_FDR'], tests['pMN_WGA_fold'] = pvalues, fdr, fold
    tests['glycorna_candidate'] = (fdr < .05) & (fold >= 4)
    tests.to_csv(ROOT/'result/pmn-glycorna-recomputed-tests.tsv.gz', sep='\t', na_rep='NA',
                 compression={'method': 'gzip', 'mtime': 0})
    current = tests.loc[tests.glycorna_candidate].copy()
    current.to_csv(ROOT/'result/pmn-glycorna-current-candidates.tsv', sep='\t', na_rep='NA')
    author_comparison=compare_author_candidates(current)
    (ROOT/'result/pmn-glycorna-current-vs-author-summary.json').write_text(json.dumps(author_comparison,indent=2)+'\n')
    comparison = compare_types(baseline, current)
    comparison.to_csv(ROOT/'result/pmn-glycorna-current-vs-1915-by-type.tsv', sep='\t', index=False, na_rep='NA')
    ref_ids, query_ids = set(baseline.index), set(current.index)
    all_ids = sorted(ref_ids | query_ids)
    details = pd.DataFrame(index=pd.Index(all_ids, name='ReadSeq'))
    details['in_reference_1915'], details['in_current_glycorna'] = details.index.isin(ref_ids), details.index.isin(query_ids)
    details['reference_RNAtype'], details['current_RNAtype'] = baseline.RNAtype.reindex(all_ids), current.RNAtype.reindex(all_ids)
    details['same_type'] = details.in_reference_1915 & details.in_current_glycorna & details.reference_RNAtype.eq(details.current_RNAtype)
    details.to_csv(ROOT/'result/pmn-glycorna-current-vs-1915-details.tsv', sep='\t', na_rep='NA')
    summary = {'analysis_date': '2026-11-06', 'primary_object': 'PMN glycoRNA enrichment candidates',
               'contrast': 'pMN_WGA versus pMN_Input', 'tested_sequences': len(tests),
               'BH_family': 'all nine-library-total-count>100 sequences; no S2 restriction',
               'reference_1915_candidates': len(baseline), 'current_glycorna_candidates': len(current),
               'intersection': len(ref_ids & query_ids), 'same_type_intersection': int(details.same_type.sum()),
               'missed_reference': len(ref_ids-query_ids), 'current_only': len(query_ids-ref_ids),
               'sequence_recall_pct': len(ref_ids & query_ids)/len(ref_ids)*100,
               'same_type_recall_pct': int(details.same_type.sum())/len(ref_ids)*100,
               'current_native_categories': int(current.RNAtype.nunique()),
               'percent_all_PMN_WGA_mapped_reads': float(pur[tests.glycorna_candidate.to_numpy()].sum()/nt*100),
               'reference_role': 'previous candidate set generated by this same rerun',
               'comparison_interpretation': 'same-data enrichment recomputation consistency, not independent biological or author full-set recall',
               'statistics': 'scipy.stats.fisher_exact alternative=greater; R stats::p.adjust BH',
               'prior_statistics_used_for_selection': False,
               'sources': [{'path': str(p.relative_to(ROOT)), 'sha256': sha(p)}
                           for p in [raw_path, qc_path, annotation_path, ROOT/'data/pmn-baseline-1915.tsv']],
               'BH_command': command}
    (ROOT/'result/pmn-glycorna-current-vs-1915-summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    logging.info('PMN candidates %d; prior baseline recovered %d/%d', len(current), len(ref_ids & query_ids), len(ref_ids))


if __name__ == '__main__':
    main()
