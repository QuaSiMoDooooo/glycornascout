#!/usr/bin/env python3
# Purpose: Verify output contracts, normalization identities, calls, links and checksums
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-11-06
import hashlib
import json
import pathlib
import re
import numpy as np
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
def main():
    raw=pd.read_csv(ROOT/'result/small-rna-raw-counts.tsv.gz',sep='\t',index_col=0)
    norm=pd.read_csv(ROOT/'result/small-rna-normalized-and-tests.tsv.gz',sep='\t',index_col=0)
    qc=pd.read_csv(ROOT/'result/small-rna-mapping-qc.tsv',sep='\t',index_col=0)
    assert raw.index.is_unique and norm.index.equals(raw.index)
    assert (raw.sum(axis=1)>100).all() and all(len(s)>=16 for s in raw.index)
    assert (raw.to_numpy()>=0).all() and (raw.to_numpy()==raw.to_numpy().astype('int64')).all()
    for sample in raw.columns:
        assert np.allclose(raw[sample]/qc.loc[sample,'total_mapped']*1e6,norm[sample],rtol=1e-12,atol=1e-9)
        assert qc.loc[sample,'retained_reads']==qc.loc[sample,'total_mapped']+qc.loc[sample,'adapter_reads']+qc.loc[sample,'unmapped_reads']
    calls=pd.read_csv(ROOT/'result/glycorna-enriched-by-comparison.tsv',sep='\t')
    assert not calls.duplicated(['ReadSeq','comparison']).any()
    assert (calls.FDR<.05).all() and (calls.fold>=4).all()
    assert calls.ReadSeq.isin(raw.index).all()
    comparisons=['HoxB8_Bio','HoxB8_WGA','DiffHoxB8_Bio','DiffHoxB8_WGA','DiffHoxB8_BioPNG','pMN_WGA']
    for comparison in comparisons:
        expected=set(norm.index[(norm[comparison+'_FDR']<.05)&(norm[comparison+'_fold']>=4)])
        assert set(calls.loc[calls.comparison==comparison,'ReadSeq'])==expected
    stage=pd.read_csv(ROOT/'result/small-rna-stage-qc.tsv',sep='\t').set_index('sample')
    assert len(stage)==9 and int(stage.raw_reads.sum())==257015364
    assert (stage.raw_reads==stage.retained_ge16_reads+stage.discarded_length_lt16_reads).all()
    assert (stage.retained_ge16_reads==stage.adapter_filter_reads+stage.ncRNA_mapped_reads+stage.mm10_fallback_reads+stage.unmapped_reads).all()
    assert stage.all_mapped_reads.sort_index().equals(qc.total_mapped.sort_index())
    dist=pd.read_csv(ROOT/'result/small-rna-type-distribution.tsv',sep='\t')
    universes=pd.read_csv(ROOT/'result/small-rna-counting-universes.tsv',sep='\t').set_index('scope')
    assert dist.groupby('scope').sequence_isoforms.sum().sort_index().equals(universes.sequence_isoforms.sort_index())
    assert np.allclose(dist.groupby('scope').sequence_percent.sum(),100)
    bytype=pd.read_csv(ROOT/'result/small-rna-s2-type-call-comparison.tsv',sep='\t')
    origcounts=pd.read_csv(ROOT/'result/small-rna-s2-call-comparison.tsv',sep='\t').set_index('comparison')
    totals=bytype.groupby('comparison')[['author_calls','rerun_native_type_calls','rerun_author_type_calls']].sum()
    assert np.array_equal(totals.author_calls,origcounts.author_S2_calls.reindex(totals.index))
    assert np.array_equal(totals.rerun_native_type_calls,origcounts.rerun_S2_calls.reindex(totals.index))
    assert (totals.rerun_author_type_calls==totals.rerun_native_type_calls).all()
    assert (bytype.author_calls==bytype.shared_calls_fixed_type+bytype.missed_author_calls).all()
    assert (bytype.rerun_author_type_calls==bytype.shared_calls_fixed_type+bytype.additional_rerun_calls).all()
    source=ROOT.parents[1]/'rawdata/newdata/24-Cell-rerun-GSE224128'
    author_summary=pd.read_csv(source/'author-results/author-glycorna-summary.tsv',sep='\t')
    for row in author_summary.itertuples(index=False):
        comparison=row.purified_sample.replace('PMN','pMN')
        actual=bytype.loc[bytype.comparison==comparison].set_index('RNAtype').author_calls
        expected=json.loads(row.RNA_types)
        assert {k:int(v) for k,v in actual.items() if v}==expected
        assert int(actual.sum())==int(row.enriched_sequence_isoforms)
    s2=pd.read_csv(source/'author-results/table-s2-all-sequence-isoforms.tsv',sep='\t').set_index('ReadSeq')
    pmn=pd.read_csv(ROOT/'result/pmn-glycorna-candidates.tsv',sep='\t').set_index('ReadSeq')
    selected=set(norm.index[(norm.pMN_WGA_FDR<.05)&(norm.pMN_WGA_fold>=4)])
    assert pmn.index.is_unique and set(pmn.index)==selected and len(pmn)==1915
    assert np.array_equal(pmn.pMN_WGA_raw_reads,raw.loc[pmn.index,'pMN_WGA'])
    assert np.array_equal(pmn.pMN_Input_raw_reads,raw.loc[pmn.index,'pMN_Input'])
    for col in ['pMN_WGA','pMN_Input','pMN_WGA_FDR','pMN_WGA_fold']:
        assert np.allclose(pmn[col],norm.loc[pmn.index,col],rtol=1e-12,atol=1e-9)
    pmn_types=pd.read_csv(ROOT/'result/pmn-glycorna-type-distribution.tsv',sep='\t').set_index('RNAtype')
    assert pmn_types.candidate_sequences.sum()==1915
    assert np.isclose(pmn_types.percent_1915_sequences.sum(),100)
    for typ,row in pmn_types.iterrows():
        members=pmn.index[pmn.RNAtype.eq(typ)]
        assert row.candidate_sequences==len(members)
        assert row.pMN_WGA_raw_reads==raw.loc[members,'pMN_WGA'].sum()
        assert np.isclose(row.percent_all_PMN_WGA_mapped_reads,norm.loc[members,'pMN_WGA'].sum()/10000)
    pmn_recall=pd.read_csv(ROOT/'result/pmn-glycorna-type-recall.tsv',sep='\t').set_index('RNAtype')
    author_pmn=set(s2.index[pd.to_numeric(s2.PMN_WGA_Enriched,errors='coerce').eq(1)])
    for typ,row in pmn_recall.iterrows():
        expected={seq for seq in author_pmn if s2.at[seq,'RNAtype']==typ}
        found=expected&selected
        same={seq for seq in found if norm.at[seq,'RNAtype']==typ}
        extra={seq for seq in (selected&set(s2.index))-author_pmn if s2.at[seq,'RNAtype']==typ}
        assert (row.author_S2_candidates,row.recovered_sequences,row.missed_sequences)==(len(expected),len(found),len(expected-selected))
        assert (row.same_type_recovered,row.reclassified_recovered)==(len(same),len(found-same))
        assert row.additional_S2_candidates_author_type==len(extra)
        if expected:
            assert np.isclose(row.sequence_recall_pct,len(found)/len(expected)*100)
            assert np.isclose(row.same_type_recall_pct,len(same)/len(expected)*100)
        else:
            assert pd.isna(row.sequence_recall_pct) and pd.isna(row.same_type_recall_pct)
    assert pmn_recall.author_S2_candidates.sum()==102 and pmn_recall.recovered_sequences.sum()==102
    assert pmn_recall.same_type_recovered.sum()==91 and pmn_recall.reclassified_recovered.sum()==11
    extra_pmn=pd.read_csv(ROOT/'result/pmn-glycorna-s2-additional.tsv',sep='\t')
    assert set(extra_pmn.ReadSeq)==(selected&set(s2.index))-author_pmn and len(extra_pmn)==3
    assert extra_pmn.PMN_Input.eq(0).all() and extra_pmn.PMN_WGA_Enriched.eq('#DIV/0!').all()
    pmn_summary=json.loads((ROOT/'result/pmn-glycorna-reproduction-summary.json').read_text())
    assert pmn_summary['candidate_sequences']==1915 and pmn_summary['in_author_S2']==105
    assert pmn_summary['outside_author_S2']==1810 and pmn_summary['full_set_author_recall'] is None
    baseline_info=json.loads((ROOT/'config/pmn-baseline-1915.json').read_text())
    baseline_path=ROOT/baseline_info['path']
    with baseline_path.open('rb') as handle:
        assert hashlib.file_digest(handle,'sha256').hexdigest()==baseline_info['sha256']
    baseline=pd.read_csv(baseline_path,sep='\t').set_index('ReadSeq')
    recomputed=pd.read_csv(ROOT/'result/pmn-glycorna-recomputed-tests.tsv.gz',sep='\t').set_index('ReadSeq')
    current=pd.read_csv(ROOT/'result/pmn-glycorna-current-candidates.tsv',sep='\t').set_index('ReadSeq')
    assert recomputed.index.equals(raw.index)
    assert np.array_equal(recomputed.pMN_WGA_raw_reads,raw.pMN_WGA)
    assert np.array_equal(recomputed.pMN_Input_raw_reads,raw.pMN_Input)
    assert np.allclose(recomputed.pMN_WGA_RPM,norm.pMN_WGA,rtol=1e-12,atol=1e-9)
    assert np.allclose(recomputed.pMN_Input_RPM,norm.pMN_Input,rtol=1e-12,atol=1e-9)
    assert np.allclose(recomputed.pMN_WGA_P,norm.pMN_WGA_P,rtol=1e-10,atol=1e-12)
    assert np.allclose(recomputed.pMN_WGA_FDR,norm.pMN_WGA_FDR,rtol=1e-10,atol=1e-12)
    expected=set(recomputed.index[(recomputed.pMN_WGA_FDR<.05)&(recomputed.pMN_WGA_fold>=4)])
    assert set(current.index)==expected==set(baseline.index)==selected
    current_ids=set(current.index)
    type_check=pd.read_csv(ROOT/'result/pmn-glycorna-current-vs-1915-by-type.tsv',sep='\t')
    for row in type_check.itertuples(index=False):
        ref=set(baseline.index[baseline.RNAtype.eq(row.RNAtype)])
        query=set(current.index[current.RNAtype.eq(row.RNAtype)])
        assert row.reference_1915_candidates==len(ref)
        assert row.current_glycorna_candidates==len(query)
        assert row.recovered_sequences==len(ref&current_ids)
        assert row.same_type_recovered==len(ref&query)
        assert row.reclassified_recovered==len((ref&current_ids)-query)
        assert row.missed_reference==len(ref-current_ids)
        assert row.current_only_native_type==len(query-set(baseline.index))
        if ref:
            assert np.isclose(row.sequence_recall_pct,len(ref&current_ids)/len(ref)*100)
            assert np.isclose(row.same_type_recall_pct,len(ref&query)/len(ref)*100)
        else:
            assert pd.isna(row.sequence_recall_pct) and pd.isna(row.same_type_recall_pct)
    assert type_check.reference_1915_candidates.sum()==1915
    assert type_check.current_glycorna_candidates.sum()==len(current)==1915
    current_summary=json.loads((ROOT/'result/pmn-glycorna-current-vs-1915-summary.json').read_text())
    assert current_summary['intersection']==current_summary['same_type_intersection']==1915
    assert not current_summary['prior_statistics_used_for_selection']
    for item in current_summary['sources']:
        with (ROOT/item['path']).open('rb') as handle:
            assert hashlib.file_digest(handle,'sha256').hexdigest()==item['sha256']
    author_info=json.loads((ROOT/'result/pmn-glycorna-current-vs-author-summary.json').read_text())
    with (ROOT/author_info['source']).open('rb') as handle:
        assert hashlib.file_digest(handle,'sha256').hexdigest()==author_info['sha256']
    direct_author=pd.read_csv(ROOT/'result/pmn-author-original-candidates.tsv',sep='\t').set_index('ReadSeq')
    assert set(direct_author.index)==author_pmn and len(direct_author)==102
    assert direct_author.RNAtype.eq(s2.loc[direct_author.index,'RNAtype']).all()
    assert np.array_equal(direct_author.source_excel_row,s2.loc[direct_author.index,'source_excel_row'])
    author_comparison=pd.read_csv(ROOT/'result/pmn-glycorna-current-vs-author-by-type.tsv',sep='\t')
    for row in author_comparison.itertuples(index=False):
        a=set(direct_author.index[direct_author.RNAtype.eq(row.RNAtype)])
        q=set(current.index[current.RNAtype.eq(row.RNAtype)])
        fixed={seq for seq in current_ids&set(s2.index) if s2.at[seq,'RNAtype']==row.RNAtype}
        assert row.author_S2_candidates==len(a)
        assert row.current_full_candidates_native_type==len(q)
        assert row.current_S2_candidates_native_type==len(q&set(s2.index))
        assert row.current_S2_candidates_author_type==len(fixed)
        assert row.recovered_author_sequences==len(a&current_ids)
        assert row.same_type_recovered==len(a&q)
        assert row.reclassified_recovered==len((a&current_ids)-q)
        assert row.missed_author_sequences==len(a-current_ids)
        assert row.additional_within_S2_author_type==len(fixed-a)
        assert row.current_outside_S2_native_type==len(q-set(s2.index))
        if a:
            assert np.isclose(row.author_sequence_recall_pct,len(a&current_ids)/len(a)*100)
            assert np.isclose(row.author_same_type_recall_pct,len(a&q)/len(a)*100)
        else:
            assert pd.isna(row.author_sequence_recall_pct) and pd.isna(row.author_same_type_recall_pct)
    assert author_comparison.author_S2_candidates.sum()==102
    assert author_comparison.current_full_candidates_native_type.sum()==1915
    assert author_comparison.current_S2_candidates_native_type.sum()==105
    assert author_comparison.recovered_author_sequences.sum()==102
    assert author_comparison.same_type_recovered.sum()==91
    assert author_comparison.current_outside_S2_native_type.sum()==1810
    author_details=pd.read_csv(ROOT/'result/pmn-glycorna-current-vs-author-details.tsv',sep='\t').set_index('ReadSeq')
    assert set(author_details.index)==author_pmn|current_ids
    assert author_details.comparison_status.value_counts().to_dict()=={
        'outside_author_S2_scope':1810,'recovered_author_candidate':102,'additional_within_S2':3}
    assert author_info['author_original_candidates']==102 and author_info['same_type_recovered']==91
    shared_annotations=pd.read_csv(ROOT/'result/small-rna-shared-annotation-comparison.tsv.gz',sep='\t').set_index('ReadSeq')
    assert (shared_annotations.rerun_RNAtype==norm.loc[shared_annotations.index,'RNAtype']).all()
    assert int((s2.RNAtype!=norm.loc[s2.index,'RNAtype']).sum())==119
    fulltypes=pd.read_csv(ROOT/'result/small-rna-full-type-calls-by-comparison.tsv',sep='\t')
    assert np.array_equal(fulltypes.groupby('comparison').sequence_isoforms.sum().sort_index(),calls.groupby('comparison').size().sort_index())
    geo_types=pd.read_csv(ROOT/'result/small-rna-geo-type-comparison.tsv',sep='\t')
    assert (geo_types.delta==-geo_types.author_only_sequences+geo_types.rerun_only_sequences-geo_types.shared_reclassified_out+geo_types.shared_reclassified_in).all()
    transitions=pd.read_csv(ROOT/'result/small-rna-type-transitions.tsv',sep='\t')
    assert int(transitions.sequence_isoforms.sum())==16947
    assert int(transitions.loc[transitions.author_RNAtype!=transitions.rerun_RNAtype,'sequence_isoforms'].sum())==1765
    abundance=pd.read_csv(ROOT/'result/small-rna-all-mapped-type-abundance.tsv',sep='\t')
    assert np.allclose(abundance.groupby('sample').percent_all_mapped.sum(),100)
    assert np.array_equal(abundance.groupby('sample').raw_read_weight.sum().sort_index(),qc.total_mapped.sort_index())
    gene_ids=None
    for kind in ['author','rerun']:
        x=pd.read_csv(ROOT/f'result/rnaseq-{kind}-tpm.tsv.gz',sep='\t',index_col=0)
        assert x.shape==(55536,4) and x.index.is_unique and (x>=0).all().all()
        if gene_ids is None:gene_ids=set(x.index)
        else:assert set(x.index)==gene_ids
        assert np.allclose(x.sum(axis=0),1e6,atol=100,rtol=0)
    pairs=pd.read_csv(ROOT/'result/rnaseq-mapping-qc.tsv',sep='\t')
    assert len(pairs)==4 and (pairs['Number of input reads']==pairs['ENA_pairs']).all()
    runs=['SRR23286303','SRR23286302','SRR23286301','SRR23286300']
    assert all(json.loads((ROOT/'config'/f'{s}.ucsc-completed.json').read_text())['exit_code']==0 for s in runs)
    for report_name in ['README.md','SUPPLEMENTARY.md']:
        for link in re.findall(r'\]\(([^)]+)\)',(ROOT/report_name).read_text()):
            if not link.startswith(('http://','https://')):assert (ROOT/link).exists(),link
    graw=pd.read_csv(ROOT/'result/grcm39-raw-counts.tsv.gz',sep='\t',index_col=0)
    assert graw.shape[1]==4 and graw.index.is_unique and (graw>=0).all().all()
    gqc=pd.read_csv(ROOT/'result/grcm39-mapping-qc.tsv',sep='\t')
    assert len(gqc)==4 and gqc.set_index('run')['Number of input reads'].sort_index().equals(pairs.set_index('run')['Number of input reads'].sort_index())
    assert json.loads((ROOT/'config/grcm39-completed.json').read_text())['exit_code']==0
    fixture=json.loads((ROOT/'config/ucsc-fixture-test.json').read_text())
    assert fixture['transcript_ids_exactly_equal']
    assert fixture['STAR_transcripts']==fixture['RSEM_transcripts']==141862
    checks=pd.read_csv(ROOT/'config/input-checksums.tsv',sep='\t')
    assert len(checks)==17 and checks['PASS'].all()
    stats=json.loads((ROOT/'config/statistics-test.json').read_text())
    assert stats['hypergeom_matches_scipy_fisher'] and stats['BH_matches_R_p_adjust']
    acceptance=pd.read_csv(ROOT/'result/acceptance.tsv',sep='\t')
    assert not acceptance.status.eq('FAIL').any()
    assert not list((ROOT/'data/rnaseq-ucsc').glob('*.Aligned*.bam'))
    manifest=[]
    for folder in ['result','figure']:
        for p in sorted((ROOT/folder).iterdir()):
            if not p.is_file():continue
            h=hashlib.sha256()
            with p.open('rb') as f:
                while b:=f.read(4<<20):h.update(b)
            manifest.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':h.hexdigest()})
    pd.DataFrame(manifest).to_csv(ROOT/'config/output-manifest.tsv',sep='\t',index=False)
    report={'status':'PASS','primary_object':'PMN glycoRNA enrichment candidates','current_PMN_candidates':len(current),'prior_1915_recovered':int(type_check.recovered_sequences.sum()),'prior_1915_same_type_recovered':int(type_check.same_type_recovered.sum()),'prior_1915_comparison_role':'same-data recomputation consistency','small_rna_sequences':len(raw),'six_comparison_calls':len(calls),'rna_seq_libraries':4,'manifest_files':len(manifest),'shared_sequence_type_changes':1765,'S2_type_changes':119,'PMN_candidates':len(pmn),'PMN_author_S2_recovered':int(pmn_recall.recovered_sequences.sum()),'PMN_author_S2_same_type_recovered':int(pmn_recall.same_type_recovered.sum()),'validated':'schema; exact IDs; count thresholds; integer counts; stage read conservation; RPM denominator; FDR/fold; counting-universe/type totals; independent author type counts; type transitions; PMN raw-count recomputation and frozen-baseline per-type comparison; PMN author S2 recall; input SHA256; all-mapped type weights; TPM total; pair counts; completed runs; primary/supplementary links'}
    template_results=ROOT.parents[1]/'test/multi-species-pipeline-validation/main/03-execution/result'
    pair_folder=template_results/'cell24-thresholds-2026-11-06/pmn-pair/cohort'
    definition=json.loads((pair_folder/'glycorna-identification.json').read_text())
    author=json.loads((pair_folder/'glycorna-author-summary.json').read_text())
    assert definition['policy']['counts_per_library']==30
    assert definition['prefilter_families'][0]['total_count_gt']==60
    pair_calls=pd.read_csv(pair_folder/'glycorna-candidates.tsv',sep='\t')
    assert len(pair_calls)==author['current_full_candidates']==3244
    assert author['recovered']==101 and author['same_type']==91
    manifest=json.loads((pair_folder/'complete.json').read_text())
    for item in manifest['outputs']:
        with (pair_folder/item['path']).open('rb') as handle:
            assert hashlib.file_digest(handle,'sha256').hexdigest()==item['sha256']
    assert '3,244' in (ROOT/'README.md').read_text() and '30×' in (ROOT/'README.md').read_text()
    report.update(scope='Existing numeric fields describe historical nine-library >100 reproduction',
        selected_template=dict(policy=definition['policy'], libraries=2, total_count_gt=60,
            tested_sequences=5478, PMN_candidates=len(pair_calls), author_recovered=101,
            same_type_recovered=91, products_sha_verified=True))
    (ROOT/'config/delivery-validation.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main()
