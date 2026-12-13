"""Convert native study outputs while retaining their identity and statistical units."""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import math
import tarfile
from pathlib import Path

from glycornascout.runtime import public_native_label

from .effect_size import finite_effect, screening_effect
from .mouse_results import write_tsv
from .literature import METHODS, effective, root, settings
from .result_groups import surface_tag


CELL24_RESULT_VIEW = 'cell24-sequence-representative-v2'


def rows(path):
    with Path(path).open(newline='') as handle:
        yield from csv.DictReader(handle,delimiter=',' if str(path).endswith('.csv') else '\t')


def truth(value):
    return str(value).lower() in {'true','1'}


def num(value):
    try:return float(value)
    except (TypeError,ValueError):return math.nan


def surface_comparisons(cohort, design):
    """Yield one native fit for each declared Surface group, with verified membership."""
    groups = {}
    for sample in design['samples']:
        groups.setdefault(sample['group_id'], []).append(sample)
    used_tags = set()
    for group, samples in groups.items():
        tag = surface_tag(design['species'], group)
        if tag in used_tags:
            raise ValueError(f'{group}: Surface groups resolve to the same native output name')
        used_tags.add(tag)
        identities = {key: (sample['sample_id'], sample['condition']) for sample in samples
                      for key in (sample['sample_id'], sample.get('sample_key')) if key}
        manifest = cohort/f'{tag}.samples.tsv'
        if not manifest.is_file():
            raise ValueError(f'{group}: missing Surface comparison sample manifest')
        members = list(rows(manifest))
        observed = [identities.get(row['sample']) for row in members]
        expected = {(sample['sample_id'], sample['condition']) for sample in samples}
        if (len(observed) != len(expected) or set(observed) != expected
                or any(item[1] != row.get('condition') or row.get('comparison', group) != group
                       for item, row in zip(observed, members))):
            raise ValueError(f'{group}: Surface comparison libraries differ from the submitted group')
        el4 = {sample['condition'] for sample in samples} == {'A', 'B'}
        suffix = '_B_enriched_all.tsv' if el4 else '_DESeq2_all.tsv'
        result = cohort/(tag+suffix)
        if not result.is_file():
            raise ValueError(f'{group}: missing Surface comparison result')
        yield group, result, el4


def convert(directory, design, native=None, output=None, finalize=True):
    directory=Path(directory);native=Path(native or directory/'analysis/native');cohort=native/'cohort'
    pid=design['pipeline_id']
    report=json.loads((cohort/'complete.json').read_text())
    if report.get('status')!='completed' or report.get('study')!=settings(pid)['study']:
        raise ValueError('Native result completion report does not match the selected workflow')
    required={'surface':'*_DESeq2*.tsv','merr':'**/*.deseq2.tsv','ont':'*/edger/edgeR_transcript_*_nonzero.tsv',
              'rpal':'**/wald-all.csv','ev':'*-edger/edger-results.tsv','vegf':'*-deseq2/deseq2-combined.tsv'}
    if pid in required and not any(cohort.glob(required[pid])):raise ValueError('Missing native statistical result tables')
    p=effective(design);out=Path(output or directory/'analysis/result');out.mkdir(parents=True,exist_ok=True)
    from .rna_types import candidate_selector
    accepts_type = candidate_selector(directory, design)
    candidates={};evidence=[]
    def add(row,identity,contrast,kind='Transcript',description='',sequence='', *, group_id=''):
        if not identity:raise ValueError('Native candidate has no identity')
        if not accepts_type(identity):
            return
        key=identity
        item=candidates.setdefault(key,dict(candidate_id=identity,rna_id=identity,rna_type=kind,
            evidence_level='rna',evidence_state='rna_enrichment_candidate',locus='',
            description=description or identity,sequence=sequence,native_contrasts=set(),native_method=METHODS[pid]))
        item['native_contrasts'].add(f'{group_id}:{contrast}' if group_id else contrast)
        effect, effect_state = screening_effect({}, row)
        evidence.append(dict(candidate_id=identity,evidence_level='rna',group_id=group_id or contrast,
            comparison=contrast if group_id else '',
            sample_id='',run_id='',condition='',count='',rpm='',
            log2fc=effect, fold_change_status=effect_state,
            p_value=row.get('pvalue',row.get('PValue','')),fdr=row.get('FDR',row.get('padj',row.get('padj_pI',''))),
            native_result=json.dumps(row,ensure_ascii=False),evidence_state='rna_abundance_candidate' if pid in {'spcgrna','tnorna','amour'} else 'rna_enrichment_candidate'))
    if pid=='cell24':
        for row in rows(cohort/'glycorna-candidates.tsv'):
            if not truth(row['enriched']):
                raise ValueError('Cell24 primary candidate table contains an unselected sequence')
            # Genome-only matches stay in native statistics, including the BH
            # background, but are not displayed as an annotated RNA category.
            if row['RNAtype'].strip().casefold() == 'genome':
                continue
            seq=row['sequence']
            identity='SEQ_'+hashlib.sha256((row['species']+'|'+seq).encode()).hexdigest()[:24]
            add(row,identity,row['cohort']+':'+row['comparison'],row['RNAtype'],row['RNAname'],seq)
    elif pid=='amour':
        for row in rows(cohort/'surface-rna-candidates.tsv'):
            add(row,row['transcript_id'],row['cohort'])
    elif pid=='scoops':
        from .sample_schema import SCOOPS_METHOD
        for row in scoops_candidates(cohort, design, p, accepts_type):
            add(row, row['transcript_id'], 'SCOOPS vs Input', group_id=row['group_id'])
            candidates[row['transcript_id']]['native_method'] = SCOOPS_METHOD
    elif pid in {'spcgrna','tnorna'}:
        from .sample_schema import public_sample, small_rna_condition
        sample_contexts = {}
        for sample in design.get('samples', []):
            public = public_sample(pid, sample, frozen_example=design.get('sample_source') == 'literature-validation')
            context = dict(sample_id=sample.get('sample_id') or '',
                           run_id=sample.get('run_id') or sample.get('sample_id') or '',
                           group_id=public.get('group_id') or 'Unassigned',
                           condition=small_rna_condition(pid))
            for identifier in (sample.get('sample_id'), sample.get('run_id')):
                if identifier:
                    sample_contexts[str(identifier)] = context
        threshold = p['minimum_count']
        for row in rows(cohort/'identified-rna-counts.tsv'):
            identity = row['feature_id']
            kind = identity.split('|')[0]
            for identifier, value in row.items():
                if identifier == 'feature_id' or not num(value) > threshold:
                    continue
                sample = sample_contexts.get(identifier)
                if sample is None:
                    raise ValueError(
                        f'{identifier}: small-RNA count column does not match a submitted sample'
                    )
                prior = len(evidence)
                add(row, identity, small_rna_condition(pid), kind,
                    group_id=sample['group_id'])
                if len(evidence) > prior:
                    evidence[-1].update(sample_id=sample['sample_id'], run_id=sample['run_id'],
                                        condition=sample['condition'], count=value)
    elif pid=='surface':
        for group, path, el4 in surface_comparisons(cohort, design):
            for row in rows(path):
                if el4:
                    add(row, row['gene_id'], 'B vs A', row.get('gene_type') or 'Gene',
                        row.get('gene_name', ''), group_id=group)
                elif num(row['padj']) < p['pbmc_alpha'] and num(row['log2FoldChange']) > p['pbmc_log2fc']:
                    add(row, row['gene'], 'Test vs Control', 'Gene', group_id=group)
    elif pid=='merr':
        for path in cohort.glob('**/*.deseq2.tsv'):
            if not any(path.name.startswith(s['group_id']+'.') or path.name.startswith(s['group_id']+'_') for s in design['samples']):continue
            for row in rows(path):
                if truth(row.get('paper_enriched')) or truth(row.get('diagnostic_enriched')):
                    add(row,row['GeneID'],path.stem,'Gene')
    elif pid=='ont':
        for path in cohort.glob('*/edger/edgeR_transcript_*_nonzero.tsv'):
            for row in rows(path):
                if num(row['logFC'])>p['log2fc'] and num(row['FDR'])<p['fdr']:
                    add(row,row['feature_id'],path.stem,'Transcript',row.get('gene_name',''))
    elif pid=='rpal':
        for path in cohort.glob('**/wald-all.csv'):
            for row in rows(path):
                if truth(row.get('true_positive')):add(row,row['transcript_id'],path.parent.name)
    elif pid=='ev':
        for path in cohort.glob('*-edger/edger-results.tsv'):
            for row in rows(path):
                if row['Regulation']=='Up':add(row,row['feature_id'],path.parent.name,row['feature_id'].split(':')[0])
    elif pid=='vegf':
        for path in cohort.glob('*-deseq2/deseq2-combined.tsv'):
            for row in rows(path):
                if truth(row['TP']):add(row,row['transcript_id'],path.parent.name)
    elif pid=='cell21':
        return convert_site(directory,design,native,output=out,finalize=finalize)
    else:raise ValueError('Unsupported native result converter')
    for item in candidates.values():
        if pid in {'spcgrna','tnorna','amour'}:item['evidence_state']='rna_abundance_candidate'
        item['enriched_comparisons']=','.join(sorted(item['native_contrasts']))
        item['native_contrast_count']=len(item.pop('native_contrasts'))
    fields=['candidate_id','evidence_level','locus','rna_id','rna_type','evidence_state','description','sequence',
            'enriched_comparisons','native_contrast_count','native_method']
    write_tsv(out/'candidates.tsv',fields,list(candidates.values()))
    write_tsv(out/'evidence.tsv',['candidate_id','evidence_level','group_id','comparison','sample_id','run_id','condition','count','rpm',
                               'log2fc','fold_change_status','p_value','fdr','native_result','evidence_state'],evidence)
    if finalize:finish(directory,native,design,output=out)
    else:write_qc(out,native)
    return out/'candidates.tsv'


def scoops_comparisons(cohort, design, parameters, accepts_type):
    """Compute the same within-group result from new and frozen native quantification."""
    import pandas as pd

    from .replicate_runtime import scoops_statistics
    from .result_groups import public_samples

    matrix_path = cohort/'scoops.counts.tsv'
    with matrix_path.open(newline='', encoding='utf-8') as stream:
        header = next(csv.reader(stream, delimiter='\t'), [])
    if not header or header[0] != 'feature_id' or len(header) != len(set(header)):
        raise ValueError('Invalid SCOOPS count matrix header.')
    matrix = pd.read_csv(matrix_path, sep='\t', index_col='feature_id')
    samples = [dict(sample=row['sample_id'], group_id=row['group_id'], condition=row['condition'])
               for row in public_samples(design)]
    calls, normalization = scoops_statistics(matrix, samples, parameters)
    selected = calls.loc[calls['high_confidence']].copy()
    selected = selected.loc[selected['transcript_id'].map(accepts_type).astype(bool)]
    return calls, selected, normalization


def scoops_candidates(cohort, design, parameters, accepts_type):
    calls, selected, normalization = scoops_comparisons(cohort, design, parameters, accepts_type)
    output = cohort/'csrna'
    output.mkdir(exist_ok=True)
    calls.to_csv(output/'transcripts.tsv', sep='\t', index=False)
    selected.to_csv(output/'candidates.tsv', sep='\t', index=False)
    (output/'normalization.json').write_text(json.dumps(normalization, indent=2)+'\n')
    return rows(output/'candidates.tsv')


def convert_site(directory,design,native,output=None,finalize=True):
    cohort=native/'cohort'/design['species'];out=Path(output or directory/'analysis/result');out.mkdir(parents=True,exist_ok=True)
    sites={r['site_id']:r for r in rows(cohort/'enriched-source-sites.tsv')}
    entities={r['entity_key']:r for r in rows(cohort/'rna-coordinate-entities.tsv')}
    execution=design.get('group_execution') or {}
    group=str(execution.get('label') or '') if int(execution.get('count') or 0)>1 else ''
    def scoped(value):return group+':'+value if group else value
    candidates=[];evidence=[]
    for row in rows(cohort/'annotation-evidence.tsv'):
        entity=entities[row['entity_key']];site=sites[row['site_id']]
        source_site=scoped(row['site_id'])
        identity=hashlib.sha256((source_site+'|'+row['projection_id']+'|'+row['entity_key']).encode()).hexdigest()[:24]
        locus=f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})"
        annotation=f"{entity['chrom']}:{entity['start']}-{entity['end']}({entity['strand']})"
        candidates.append(dict(candidate_id=identity,evidence_level='site',locus=locus,rna_id=row['primary_rna_id'],
            rna_type=row['rna_type'],annotation_locus=annotation,description=entity['description'],
            evidence_state='candidate_without_chemical_validation',sources=row['branch'],
            source_site_id=source_site,source_reference=row['reference_id'],source_position=site['reference_position'],
            projection_locus_count=row['projection_locus_count'],projection_source=row['projection_source']))
        evidence.append(dict(candidate_id=identity,evidence_level='site',group_id=group or row['cohort'],sample_id='',
            site=locus,log2fc=site['log2FC'] if finite_effect(site['log2FC']) is not None else '',
            fold_change_status='finite' if finite_effect(site['log2FC']) is not None else 'unavailable',
            p_value='',fdr='',reads_input=site['reads_input'],reads_enriched=site['reads_enriched'],
            rpm_input=site['RPM_input'],rpm_enriched=site['RPM_enriched'],branch=row['branch'],
            evidence_state='candidate_without_chemical_validation'))
    fields=['candidate_id','evidence_level','locus','rna_id','rna_type','annotation_locus','description','evidence_state','sources',
            'source_site_id','source_reference','source_position','projection_locus_count','projection_source']
    write_tsv(out/'candidates.tsv',fields,candidates)
    write_tsv(out/'evidence.tsv',['candidate_id','evidence_level','group_id','sample_id','site','log2fc','fold_change_status','p_value','fdr',
                                 'reads_input','reads_enriched','rpm_input','rpm_enriched','branch','evidence_state'],evidence)
    if finalize:finish(directory,native,design,output=out)
    else:write_qc(out,native)
    return out/'candidates.tsv'


def write_qc(out,native):
    qc=[]
    for path in (Path(native)/'samples').glob('*/quantification.json'):
        report=json.loads(path.read_text())
        qc.append(dict(sample=path.parent.name,stage=report['stage'],qc=json.dumps(report.get('qc',{}))))
    write_tsv(Path(out)/'qc.tsv',['sample','stage','qc'],qc)
    return Path(out)/'qc.tsv'


def finish(directory,native,design,output=None):
    directory=Path(directory);native=Path(native);out=Path(output or directory/'analysis/result');out.mkdir(parents=True,exist_ok=True)
    if 'samples' in design:
        from .result_annotations import save_annotations
        from .result_distributions import save_distribution
        save_annotations(directory,design,native=native)
        save_distribution(directory,design,native)
    write_qc(out,native)
    comparison = dict(
        applicable=False,
        reason='Native literature workflow',
        workflow_id=public_native_label(design['pipeline_id']),
    )
    (out/'archive-comparison.json').write_text(json.dumps(comparison)+'\n')
    # Native count matrices, statistics, metadata and provenance remain directly inspectable.
    if (native/'group-runtime.json').is_file():
        _write_grouped_archive(out/'native-results.tar.gz',native,directory)
    else:
        with tarfile.open(out/'native-results.tar.gz','w:gz',dereference=True) as archive:
            for base in [native/'cohort',native/'config']:
                if base.exists():
                    filter_entry = _scoops_archive_entry if design['pipeline_id'] == 'scoops' else None
                    archive.add(base, arcname=str(base.relative_to(native)), recursive=True, filter=filter_entry)
            for path in (native/'samples').glob('*/*.json'):
                archive.add(path,arcname=str(path.relative_to(native)))


def _scoops_archive_entry(entry):
    # The frozen native run keeps its original genotype outputs for provenance.
    if entry.name in {'cohort/heprna-candidates.tsv', 'cohort/scoops-transcripts.tsv',
                     'cohort/normalization.json'}:
        return None
    return entry


def _write_grouped_archive(destination,native,directory):
    """Archive native group results without submitter paths or internal sample keys."""
    from .group_runtime import PRIVATE_KEY, sanitize_record
    text_suffixes={
        '.bed','.csv','.fa','.fasta','.fna','.gff','.gff3','.gtf',
        '.json','.log','.tsv','.txt',
    }
    temporary=destination.with_name('.'+destination.name+'.tmp')
    temporary.unlink(missing_ok=True)
    try:
        with tarfile.open(temporary,'w:gz') as archive:
            for base in (native/'cohort',):
                if not base.exists():continue
                for root,_,files in __import__('os').walk(base,followlinks=True):
                    root=Path(root)
                    for name in sorted(files):
                        path=root/name;arcname=path.relative_to(native);suffix=path.suffix.casefold()
                        if suffix in text_suffixes:
                            if suffix in {'.tsv','.csv'}:
                                delimiter='\t' if suffix=='.tsv' else ','
                                import io
                                with path.open(encoding='utf-8',errors='replace',newline='') as handle:
                                    reader=csv.reader(handle,delimiter=delimiter)
                                    rows=list(reader)
                                if not rows:payload=b''
                                else:
                                    keep=[i for i,field in enumerate(rows[0]) if not PRIVATE_KEY.search(field)]
                                    output=io.StringIO(newline='')
                                    writer=csv.writer(output,delimiter=delimiter,lineterminator='\n')
                                    writer.writerow([rows[0][i] for i in keep])
                                    for row in rows[1:]:
                                        writer.writerow([sanitize_record(row[i],directory) if i<len(row) else '' for i in keep])
                                    payload=output.getvalue().encode('utf-8')
                                data=io.BytesIO(payload)
                                info=archive.gettarinfo(str(path),arcname=str(arcname));info.size=len(payload)
                                archive.addfile(info,data)
                            elif suffix=='.json':
                                try:value=json.loads(path.read_text(encoding='utf-8'))
                                except (OSError,ValueError):payload=sanitize_record(path.read_text(encoding='utf-8',errors='replace'),directory).encode('utf-8')
                                else:payload=(json.dumps(sanitize_record(value,directory),ensure_ascii=False,indent=2)+'\n').encode('utf-8')
                                import io
                                data=io.BytesIO(payload)
                                info=archive.gettarinfo(str(path),arcname=str(arcname));info.size=len(payload)
                                archive.addfile(info,data)
                            else:
                                import io
                                payload=sanitize_record(path.read_text(encoding='utf-8',errors='replace'),directory).encode('utf-8')
                                data=io.BytesIO(payload)
                                info=archive.gettarinfo(str(path),arcname=str(arcname));info.size=len(payload)
                                archive.addfile(info,data)
                        # Native binary outputs can embed absolute task paths in headers.
                        # Public downloads already expose the converted scientific tables.
            for path in (native/'samples').glob('*/*.json'):
                try:value=json.loads(path.read_text(encoding='utf-8'))
                except (OSError,ValueError):value=path.read_text(encoding='utf-8',errors='replace')
                import io
                payload=(json.dumps(sanitize_record(value,directory),ensure_ascii=False,indent=2)+'\n').encode('utf-8')
                data=io.BytesIO(payload)
                info=archive.gettarinfo(str(path),arcname=str(path.relative_to(native)));info.size=len(payload)
                archive.addfile(info,data)
            marker=native/'group-runtime.json'
            if marker.is_file():
                payload=(json.dumps(sanitize_record(json.loads(marker.read_text()),directory),
                                    ensure_ascii=False,indent=2)+'\n').encode('utf-8')
                import io
                data=io.BytesIO(payload)
                info=archive.gettarinfo(str(marker),arcname='group-runtime.json');info.size=len(payload)
                archive.addfile(info,data)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


@__import__('functools').lru_cache(maxsize=84)
def assets(pid,species):
    path=root(pid)/'main/src/workflow-runtime.py'
    spec=importlib.util.spec_from_file_location('native_assets_'+pid,path);module=importlib.util.module_from_spec(spec);exec(compile(path.read_text(),str(path),'exec'),module.__dict__)
    return module.resolve_assets(settings(pid)['study'],settings(pid)['references'][species],species)


def sequence_for(directory,design,candidate):
    from .reference_sequences import selected_reference
    selected = selected_reference(directory,design)
    if selected is not None:
        item = selected.lookup([candidate])[0]
        return item['sequence'],item['source']
    if candidate.get('sequence'):
        return candidate['sequence'],'Native exact RNA sequence'
    pid=design['pipeline_id']
    selected_root=Path(settings(pid)['references'][design['species']])
    if (design.get('reference_source')=='custom' or
            (design.get('sample_source')=='literature-validation' and design.get('example_mode')=='de-novo')):
        import yaml
        selected_root=Path(yaml.safe_load((Path(directory)/'config.yaml').read_text())['references'][design['species']])
        from .reference_uploads import resolve_assets
        _,reference=resolve_assets(pid,design['species'],selected_root)
    else:reference=assets(pid,design['species'])
    if pid=='cell21':
        import pysam
        from .rna_views import interval_parts
        interval=interval_parts(candidate.get('annotation_locus'))
        fasta=Path(reference.get('genome_fasta',selected_root/'main/02-build/data/genome.fa'))
        if interval and fasta.is_file():
            chrom,start,end,strand=interval
            with pysam.FastaFile(str(fasta)) as handle:
                names=[chrom,'chr'+chrom,'chrM' if chrom=='MT' else chrom]
                name=next((x for x in names if x in handle.references),None)
                if name:
                    seq=handle.fetch(name,start,end).upper()
                    if strand=='-':seq=seq.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
                    return seq,'Selected genome annotation interval'
        return None,None
    fasta=next((Path(reference[k]) for k in ('transcripts','fasta','ncrna_fasta','mature') if k in reference and Path(reference[k]).is_file()),None)
    if not fasta:
        from .literature import reference_files
        fasta=(next(iter(selected_root.rglob('*.fa')),None) if design.get('reference_source')=='custom' else
               next((path for key,path in reference_files(pid,design['species']).items() if key=='transcripts'),None))
    if not fasta:return None,None
    identity=candidate['rna_id'].split('|')[-1] if pid in {'spcgrna','tnorna'} else candidate['rna_id']
    current=None;sequence=[]
    opener=gzip.open if fasta.suffix=='.gz' else open
    with opener(fasta,'rt') as handle:
        for line in handle:
            if line.startswith('>'):
                if current==identity:return ''.join(sequence),'Selected native RNA reference'
                current=line[1:].split()[0];sequence=[]
            elif current==identity:sequence.append(line.strip())
    return (''.join(sequence),'Selected native RNA reference') if current==identity else (None,None)
