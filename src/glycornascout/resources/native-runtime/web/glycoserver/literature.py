"""Published workflow catalogue, validated sample roles and isolated native execution."""
from __future__ import annotations

import copy
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import re
import shutil
from functools import lru_cache
from pathlib import Path

from .workflow import PIPELINE, sha256

TEMPLATES = PIPELINE / 'test/multi-species-pipeline'
VALIDATION = PIPELINE / 'test/multi-species-pipeline-validation'
STUDIES = {
    'surface': '20 GB Surface-seq', 'cell21': '21-Cell-GSE136967',
    'merr': '23-AcsBiochem-MERR-HRP-seq', 'spcgrna': '23-AnalChem-N-glycosylated-SPCgRNA',
    'cell24': '24-Cell-rerun-GSE224128', 'ont': '25 NCB GalNAz-seq exosome ONT',
    'rpal': '25 biorixv rPAL-seq', 'tnorna': '25-AnalChem-O‑Glycosylated-TnORNA',
    'scoops': '25-MolCell-SCOOPS-seq', 'amour': '25-proteincell-AMOUR',
    'ev': '26 NSMB EV', 'vegf': '26 Nature VEGF',
}
METHODS = {
    'surface': 'STAR / featureCounts / DESeq2; EL4 and PBMC contrasts',
    'cell21': 'Cascade mapping / repeat, tRNA and genome RT-stops / RNAcentral 28 projection',
    'merr': 'HISAT2 / HTSeq / DESeq2; assay-specific contrasts',
    'spcgrna': 'miRNA alignment and targeted BLAST; class-specific TPM, CPM and RPKM',
    'cell24': 'GlycoRNA enrichment / matched capture-Input right-tail Fisher test / BH / RNA-type annotation',
    'ont': 'Minimap2 / Salmon ONT / edgeR; transcript, gene and label results',
    'rpal': 'UMI assignment / long-rRNA normalization / paired DESeq2 contrasts',
    'tnorna': 'miRNA alignment and targeted BLAST; class-specific TPM, CPM and RPKM',
    'scoops': 'Kallisto / eight-library normalization / background correction / high-confidence calls',
    'amour': 'Clumpify / Kallisto / transcript TPM selection',
    'ev': 'Bowtie2 / strand-aware feature counting / edgeR',
    'vegf': 'Bowtie2 / UMI deduplication / DESeq2 / centered IP-control contrast',
}
SAFE = re.compile(r'[A-Za-z0-9._-]{1,100}\Z')


def workflow_name(pipeline_id):
    """Public study name; preserve the source directory spelling in STUDIES."""
    return re.sub(r'[\s\u2010-\u2015]+', '-', STUDIES[pipeline_id])


def demo_job_id(pipeline_id):
    return f'{workflow_name(pipeline_id)}-demo'


def root(pipeline_id):
    if pipeline_id not in STUDIES:
        raise ValueError('Select a listed literature workflow')
    return TEMPLATES / STUDIES[pipeline_id]


@lru_cache(maxsize=12)
def settings(pipeline_id):
    return json.loads((root(pipeline_id) / 'main/config/config.json').read_text())


def selection_path(pipeline_id, *, roles=False):
    if pipeline_id == 'cell24' and not roles:
        return VALIDATION / 'main/03-execution/result/cell24-thresholds-2026-11-06/pmn-pair/samples.tsv'
    return VALIDATION / 'main/02-example-data/result/sample-selection' / STUDIES[pipeline_id] / 'samples.tsv'


def selected_rows(pipeline_id, species, *, roles=False):
    path = selection_path(pipeline_id, roles=roles)
    with path.open() as handle:
        rows = [r for r in csv.DictReader(handle, delimiter='\t') if r['species'] == species]
    if pipeline_id == 'vegf' and species == 'human':
        # GEO GSE279647 GSM8577448--GSM8577456: HUVEC. The legacy
        # selection sheet inherited an incorrect hard-coded HEK293T cohort.
        for row in rows:
            row['cohort'] = 'HUVEC'
    return rows


def catalogue():
    from .literature_examples import locked_parameters
    return [dict(id=pid, label=workflow_name(pid), route='site' if pid == 'cell21' else 'rna', method=METHODS[pid],
                 species=list(settings(pid)['references']),
                 example_species=sorted({r for r in settings(pid)['references'] if selected_rows(pid, r)}),
                 precomputed_locked_parameters=locked_parameters(pid))
            for pid, study in STUDIES.items()]


# A binding is (file relative to template main/ or source workflow, exact source text,
# replacement format). Source text is asserted before every job, even at defaults.
BINDINGS = {}
PARAMETERS = {pid: {} for pid in STUDIES}


def number(pid, name, label, default, low, high, group, purpose, adjustment, bindings=(), integer=False):
    PARAMETERS[pid][name] = dict(label=label, kind='integer' if integer else 'number', default=default,
        minimum=low, maximum=high, exclusive_min=False, formats=['fastq'], group=group,
        help=dict(purpose=purpose, default_reason=f'The validated {STUDIES[pid]} template uses {default}.',
                  adjustment=adjustment))
    BINDINGS[(pid, name)] = bindings


C = 'src/cohort-analysis.py'
R = 'src/workflow-runtime.py'
number('cell24','counts_per_library','Minimum pooled counts per input library',30,0,1000000,'results',
       'Retain sequences with total counts strictly greater than this value times the actual number of independent libraries supplied for the same species. Two libraries use >60 by default; technical runs and mates do not add libraries.',
       'Raise to require stronger pooled support before testing; all mapped reads remain the RPM denominator.',integer=True)
number('cell24','fdr','BH FDR cutoff',.05,.000001,1,'results',
       'Select glycoRNA enrichment candidates using the right-tail Fisher test; BH covers every retained sequence within each matched capture/Input comparison.',
       'Lower values require stronger statistical support.')
number('cell24','rpm_fold','Minimum RPM fold enrichment',4,1,1000,'results',
       'Require capture/Input RPM fold at least this value, including zero-Input sequences that pass the Fisher/BH cutoff.',
       'Raise to select larger enrichment changes.')
number('cell24','seed_length','Bowtie2 seed length',18,4,32,'mapping','Seed length for ncRNA and genome alignments.',
       'Shorter seeds increase sensitivity and mapping work.',[(R,"'-L','18'","'-L','{v}'")],True)
number('cell24','seed_mismatches','Bowtie2 seed mismatches',0,0,1,'mapping','Allowed mismatches per Bowtie2 seed.',
       'One mismatch increases seed sensitivity.',[(R,"'-N','0'","'-N','{v}'")],True)
for pid in ('spcgrna','tnorna'):
    number(pid,'minimum_length','Minimum trimmed length (nt)',17,10,100,'quality','Minimum retained read length in Trimmomatic and cutadapt.',
           'Increase to remove shorter reads from both independent counting branches.',
           [(R,"'MINLEN:17'","'MINLEN:{v}'"),(R,"'-m','17'","'-m','{v}'")],True)
    number(pid,'adapter_overlap','Minimum adapter overlap (nt)',8,3,30,'quality','Minimum cutadapt adapter overlap.',
           'Raise for more specific clipping.',[(R,"'-O','8'","'-O','{v}'")],True)
    number(pid,'adapter_error','Adapter error rate',.1,0,.5,'quality','Maximum cutadapt adapter error fraction.',
           'Lower values make adapter matching more stringent.',[(R,"'-e','0.1'","'-e','{v}'")])
number('amour','tpm','Transcript TPM threshold (strictly greater than)',50,0,1000000,'results',
       'Select transcripts exceeding this TPM in at least one replicate within a cohort.',
       'Raise to select more abundant surface RNAs.',[(C,'tpm[ids]>50','tpm[ids]>{v}')])
number('amour','fragment_mean','Single-end mean fragment length (nt)',30,1,1000,'mapping',
       'Mean fragment length used by single-end Kallisto quantification.',
       'Set this from the library fragment distribution.',[(R,"'--single','-l','30'","'--single','-l','{v}'")],True)
number('amour','fragment_sd','Single-end fragment length SD (nt)',10,1,1000,'mapping',
       'Fragment length standard deviation for single-end Kallisto.',
       'Use the measured library dispersion.',[(R,"'-s','10'","'-s','{v}'")],True)
number('scoops','background_count','Background minimum normalized abundance',32,1,10000,'statistics',
       'All four SCOOPS libraries must meet this abundance for background normalization.',
       'Changing this threshold changes the background factors.',[(C,'s>=32','s>={v}')])
number('scoops','background_ratio','KO/WT background ratio',2,1,100,'statistics','Require mean WT below mean KO divided by this ratio.',
       'Raise to select a stronger KO background.',[(C,'wt<ko/2','wt<ko/{v}')])
number('scoops','log2fc','High-confidence log2 fold threshold',2,0,20,'results','Require corrected WT/(KO+1) log2 fold above this value.',
       'Raise to select greater WT enrichment.',[(C,'fc>2','fc>{v}')])
number('scoops','replicate_count','Minimum corrected WT abundance',32,0,10000,'results','Both corrected WT replicate abundances must exceed this value.',
       'Raise to require stronger support in each WT library.',[(C,'adjusted[:,:2]>32','adjusted[:,:2]>{v}')])
for name,label,default,pattern in [('el4_alpha','EL4 DESeq2 alpha',.05,"self.dest/tag,'0.05'"),('pbmc_alpha','PBMC DESeq2 alpha',.15,"self.dest/tag,'0.15'")]:
    number('surface',name,label,default,.000001,1,'results','DESeq2 alpha for the corresponding assay contrast and independent filtering.',
           'Lower values select stronger adjusted significance.',[(C,pattern,"self.dest/tag,'{v}'")])
number('surface','trim_window_quality','Trimming window mean Phred score',15,0,40,'quality','Mean Phred cutoff in a four-base Trimmomatic window.',
       'Raise to trim lower-quality tails more aggressively.',[(R,'SLIDINGWINDOW:4:15','SLIDINGWINDOW:4:{v}')],True)
for name,label,default,old,new in [
    ('small_log2fc','Small-RNA log2 fold threshold',2,'result$log2FoldChange > 2','result$log2FoldChange > {v}'),
    ('p_value','Small-RNA raw P-value cutoff',.05,'result$pvalue < 0.05','result$pvalue < {v}'),
    ('total_log2fc','Total-RNA diagnostic log2 fold threshold',4,'result$log2FoldChange > 4','result$log2FoldChange > {v}'),
    ('fdr','Total-RNA diagnostic FDR cutoff',.05,'result$padj < 0.05','result$padj < {v}')]:
    number('merr',name,label,default,.000001,1 if 'value' in name or name=='fdr' else 20,'results',
           'Apply the source-defined small-RNA or total-RNA diagnostic contrast threshold.',
           'Small-RNA calls use raw P-values; total-RNA diagnostic calls use adjusted P-values.',[('src/merr-deseq2.R',old,new)])
number('merr','adapter_overlap','Minimum paired adapter overlap (nt)',3,1,30,'quality','Minimum cutadapt overlap for paired reads.',
       'Raise for more specific adapter matching.',[(R,"'-O','3'","'-O','{v}'")],True)
number('merr','adapter_error','Paired adapter error rate',.1,0,.5,'quality','Maximum adapter error fraction on paired reads.',
       'Lower values make matching more stringent.',[(R,"'-e','0.1'","'-e','{v}'")])
number('ont','log2fc','Transcript log2 fold threshold',4,0,20,'results','Web candidate selection from the native nonzero-filter edgeR transcript results.',
       'Raise for stronger IP/negative-control changes. All native gene, label and filterByExpr tables remain downloadable.')
number('ont','fdr','Transcript edgeR FDR cutoff',.05,.000001,1,'results','Web candidate cutoff for native edgeR transcript tests.',
       'Lower for stronger adjusted significance; native complete test tables are preserved.')
number('ont','secondary','Minimap2 secondary alignments',100,1,1000,'mapping','Maximum secondary transcript alignments in map-ont.',
       'Raise to retain more alternative transcript alignments.',[(R,"'-N','100'","'-N','{v}'")],True)
number('ont','min_count','filterByExpr minimum count',1,0,1000,'statistics','Minimum count in the native sensitivity branch.',
       'The nonzero branch and filterByExpr branch are both exported.',[('src/ont-edger.R','min.count = 1','min.count = {v}')])
for pid,file in [('rpal','src/rpal-enrichment.R'),('vegf','source:main/03-differential-compare/script/fit-deseq2.R')]:
    number(pid,'log2fc','IP/Input log2 fold threshold',.5,0,20,'results','Require IP/Input log2 fold above this threshold in the dual-contrast candidate call.',
           'Raise to select stronger IP enrichment.',[(file,'log2FoldChange_pI > 0.5','log2FoldChange_pI > {v}')])
    number(pid,'fdr','Dual-contrast adjusted P-value cutoff',.05,.000001,1,'results','Require adjusted significance in IP/Input and corrected IP/Control contrasts.',
           'Lower to require stronger support in both contrasts.',[(file,'< 0.05','< {v}')])
    number(pid,'adapter_overlap','Adapter overlap (nt)',12 if pid=='rpal' else 5,1,30,'quality','Overlap for the final adapter clipping pass.',
           'Raise for more specific final clipping.', [] if pid=='rpal' else [(R,"'-O','5'","'-O','{v}'")],True)
number('ev','log2fc','edgeR log2 fold threshold',2.5,0,20,'results','Positive log2 fold threshold for native edgeR Up calls.',
       'Raise to select larger changes; native two-sided regulation tables are preserved.',
       [('source:main/03-differential-compare/script/fit-edger.R','result$log2FoldChange > 2.5','result$log2FoldChange > {v}')])
number('ev','p_value','edgeR raw P-value cutoff',.05,.000001,1,'results','Raw P-value cutoff for native Up and Down regulation labels.',
       'Lower to require stronger raw significance.',[('source:main/03-differential-compare/script/fit-edger.R','result$pvalue < 0.05','result$pvalue < {v}')])
number('ev','minimum_length','Minimum clipped length (nt)',15,10,100,'quality','Minimum read length after library-specific adapter clipping.',
       'Raise to remove shorter reads.',[(R,"'-m','15'","'-m','{v}'")],True)
number('ev','adapter_overlap','Adapter overlap (nt)',8,1,30,'quality','Minimum overlap for linker or Illumina adapter matching.',
       'Raise for more specific clipping.',[(R,"'-O','8'","'-O','{v}'")],True)
for name,label,default,low,high,group,purpose in [
    ('log2fc_strict_threshold','RT-stop log2 fold threshold',1,0,20,'results','Select repeat, tRNA and genome source sites with log2 fold strictly above this threshold.'),
    ('pseudocount','RPM pseudocount',.001,.000001,100,'statistics','Add this RPM pseudocount to numerator and denominator before log2 fold calculation.')]:
    number('cell21',name,label,default,low,high,group,purpose,'Keep the validated value for direct comparison with the source analysis.')
number('cell21','quality_phred','Minimum base Phred score',25,0,40,'quality','FASTX base quality threshold before sequence collapsing.',
       'Raise to require higher-quality reads.',[(R,"'-q25'","'-q{v}'")],True)
number('cell21','quality_percent','Required passing bases (%)',80,1,100,'quality','Percentage of bases that must pass the Phred threshold.',
       'Raise to require more passing bases per read.',[(R,"'-p80'","'-p{v}'")],True)

number('cell21','mapq','Minimum mapping quality',30,30,42,'results',
       'Select the MAPQ 30 or MAPQ 42 signal computed by the native cascade, in all three RT-stop branches.',
       'MAPQ 42 selects more stringent source alignments.',
       [(R,"['rtstops_unmasked']['30']","['rtstops_unmasked']['{v}']"),
        ('src/cell21-analysis.py',"['rtstops_unmasked']['30']","['rtstops_unmasked']['{v}']")],True)
PARAMETERS['cell21']['mapq'].update(kind='choice',options=[30,42])
for pid in ('spcgrna','tnorna'):
    number(pid,'minimum_count','Minimum identified count (strictly greater than)',0,0,1000000,'results',
           'Display RNA identities with a positive count above this threshold in at least one sample.',
           'This is an abundance filter on independently counted classes; all class normalization tables are exported.',integer=True)
number('rpal','umi_iterations','UMI assignment iterations',30,1,200,'statistics',
       'Maximum iterations in abundance-weighted UMI assignment.',
       'Increase if assignment needs more iterations to converge.',[(R,"'--max-iters','30'","'--max-iters','{v}'")],True)
number('rpal','umi_tolerance','UMI convergence tolerance',.001,.000001,.1,'statistics',
       'Convergence tolerance for abundance-weighted UMI assignment.',
       'Lower values require closer convergence.',[(R,"'--tol','1e-3'","'--tol','{v}'")])

BINDINGS[('surface','el4_alpha')].append(('source:scripts/06_deseq2_el4.R','res_out$padj < 0.05','res_out$padj < {v}'))
for name,label,filename in [('el4_log2fc','EL4 log2 fold threshold','06_deseq2_el4.R'),('pbmc_log2fc','PBMC log2 fold threshold','10_deseq2_pbmc.R')]:
    stem='res_out' if name=='el4_log2fc' else 'res_df'
    bindings=[('source:scripts/'+filename,stem+'$log2FoldChange > 1',stem+'$log2FoldChange > {v}')]
    if name=='pbmc_log2fc':bindings.append(('source:scripts/'+filename,stem+'$log2FoldChange < -1',stem+'$log2FoldChange < -{v}'))
    number('surface',name,label,1,0,20,'results','Minimum positive log2 fold for the corresponding DESeq2 assay contrast.',
           'Raise to select a larger effect within this assay.',bindings)
BINDINGS[('ev','log2fc')].append(('source:main/03-differential-compare/script/fit-edger.R','result$log2FoldChange < -2.5','result$log2FoldChange < -{v}'))
BINDINGS[('merr','total_log2fc')].append(('src/merr-deseq2.R','result$log2FoldChange < -4','result$log2FoldChange < -{v}'))


def effective(design):
    pid = design['pipeline_id']; root(pid)
    given = design.get('analysis_parameters', {})
    if not isinstance(given, dict):
        raise ValueError('analysis_parameters must be an object')
    values = {k: s['default'] for k, s in PARAMETERS[pid].items()}
    for key, value in given.items():
        spec = PARAMETERS[pid].get(key)
        if not spec or type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError(f'analysis_parameters.{key}: unknown or invalid parameter')
        if spec['kind']=='choice' and (type(value) is not type(spec['default']) or value not in spec['options']):
            raise ValueError(f'analysis_parameters.{key}: select a listed option')
        if spec['kind'] == 'integer' and type(value) is not int:
            raise ValueError(f'analysis_parameters.{key}: integer required')
        if not spec['minimum'] <= value <= spec['maximum']:
            raise ValueError(f'analysis_parameters.{key}: outside the supported range')
        values[key] = value
    return values


def reference(pid, species, include_downloads=True):
    paths = settings(pid)['references']
    if species not in paths:
        raise ValueError('Select a supported reference species')
    path = Path(paths[species])
    manifests = (sorted(path.glob('main/**/result/*manifest*.json')) + sorted(path.glob('main/config/*.json'))) if include_downloads else []
    return dict(species=species, assembly='Literature bundle · '+path.name, route='site' if pid=='cell21' else 'rna',
        pipeline_id=pid, source='literature', reference=f'{pid}:{species}',
        annotation=METHODS[pid], manifest_sha256=sha256(root(pid)/'main/config/references.json'),
        files=download_catalogue(pid,species) if include_downloads else [],
        path=str(path), manifests=[str(p.relative_to(path)) for p in manifests])


def download_catalogue(pid,species):
    from .literature_downloads import describe, example_downloads, precomputed_downloads
    files = [describe(name,path,f'/api/pipelines/{pid}/reference/{species}/asset/{index}')
              for index,(name,path) in enumerate(reference_files(pid,species).items())]
    for entry,item in zip(files,reference_input_manifest(pid,species)['files']):
        entry['name']=item['path']
    return files+example_downloads(pid,species)+precomputed_downloads(pid,species)


def template(pid, species=None, example=False, include_downloads=True):
    cfg = settings(pid)
    species = species or ('mouse' if pid in {'cell24','amour'} else 'human')
    ref = reference(pid, species, include_downloads=include_downloads)
    rows = selected_rows(pid, species, roles=pid=='cell24' and not example)
    # Other supported species reuse the assay design, with the selected species reference.
    if not rows and not example:
        rows = selected_rows(pid, 'mouse' if pid in {'cell24','amour'} else 'human', roles=pid=='cell24' and not example)
    if not rows:
        raise ValueError('No validated example samples are available for this species')
    samples = []
    for i, row in enumerate(rows):
        keys1 = [f's{i+1}_r1_{j+1}' for j,p in enumerate(row['fastq1'].split(';')) if p]
        keys2 = [f's{i+1}_r2_{j+1}' for j,p in enumerate(row['fastq2'].split(';')) if p]
        samples.append(dict(sample_id=row['sample'], run_id=row['run'], group_id=row['cohort'],
            condition=row['condition'], replicate_id=row['replicate'], template_role=row['sample'],
            file_key=keys1[0], read1_keys=keys1, read2_keys=keys2,
            assay=row['assay'], library_structure=row['library_structure'],paired_end=bool(keys2),slot_id=i+1))
    return dict(project_name=workflow_name(pid),experiment_name=workflow_name(pid) if example else '',
        pipeline_id=pid, species=species, reference_source='literature', reference=ref['reference'],
        assembly=ref['assembly'], protocol='rt_stop' if pid=='cell21' else 'rna_enrichment',
        input_format='fastq', adapter=cfg['parameters'].get('adapter','Template-specific adapters'),
        read_layout='paired_end' if any(s['read2_keys'] for s in samples) else 'single_end',
        barcode_length=17 if pid=='cell21' else 0,
        sample_source='literature-validation' if example else None,
        example_mode='quick-demo' if example else None,
        example_start='quantified' if example else 'fastq', samples=samples, comparisons=[],
        analysis_parameters={k:s['default'] for k,s in PARAMETERS[pid].items()},method=METHODS[pid])


def file_keys(design):
    return {key for s in design['samples'] for key in s['read1_keys']+s['read2_keys']}


def validate(design):
    pid = design['pipeline_id']; root(pid)
    expected = template(pid,design.get('species'),include_downloads=False)
    for name in ('protocol','input_format'):
        if design.get(name) != expected[name]:
            raise ValueError(f'{name}: use the selected workflow reference and raw FASTQ')
    custom=design.get('reference_source')=='custom'
    if custom:
        if design.get('sample_source') or design.get('reference')!='custom':
            raise ValueError('Custom references require your own sequencing data')
        if not isinstance(design.get('assembly'),str) or not 1<=len(design['assembly'])<=120:
            raise ValueError('Specify the reference assembly from web-reference.json')
    elif any(design.get(k)!=expected[k] for k in ('reference_source','reference')):
        raise ValueError('Use the selected workflow reference or upload a native reference ZIP')
    if design.get('sample_source')=='literature-validation':
        mode=design.get('example_mode','quick-demo')
        if mode not in ('quick-demo','de-novo'):
            raise ValueError('Select Quick demo or De novo run')
        design['example_mode']=mode
        design['example_start']='quantified' if mode=='quick-demo' else 'fastq'
    else:
        design['example_mode']=None
        design['example_start']='fastq'
    experiment = design.get('experiment_name', '')
    if experiment is None:
        experiment = ''
    if not isinstance(experiment, str) or len(experiment.strip()) > 120:
        raise ValueError('Analysis name must contain at most 120 characters')
    design['experiment_name'] = experiment.strip()
    if design.get('sample_source') not in (None,'literature-validation'):
        raise ValueError('Unknown example source')
    samples=design.get('samples');roles={s['template_role']:s for s in expected['samples']}
    if not isinstance(samples,list) or not samples:
        raise ValueError('Sample configuration is required')
    seen=set();keys=set();seen_roles=[]
    for s in samples:
        role=roles.get(s.get('template_role'))
        if not role:
            raise ValueError('Each sample must select a valid template role')
        for name in ('sample_id','replicate_id','group_id'):
            if not isinstance(s.get(name),str) or not SAFE.fullmatch(s[name]) or s[name] in {'.','..'}:
                raise ValueError(f'{name}: use 1–100 letters, digits, dots, underscores or hyphens')
        if s['sample_id'].lower() in seen:
            raise ValueError('Duplicate sample name')
        seen.add(s['sample_id'].lower());seen_roles.append(s['template_role'])
        if not design.get('sample_source'):s['run_id']=s['sample_id']
        for name in ('condition','assay','library_structure'):
            if s.get(name)!=role[name]:
                raise ValueError(f'{name}: preserve the selected template role; rename sample names to match your data')
        for side in ('read1_keys','read2_keys'):
            values=s.get(side)
            if not isinstance(values,list) or (not values and role[side]) or (values and not role[side]):
                raise ValueError(f'{side}: supply files for the selected single/paired library role')
            for key in values:
                if not isinstance(key,str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,60}',key) or key in keys:
                    raise ValueError('Each technical FASTQ needs a unique valid file key')
                keys.add(key)
        if s.get('file_key') != s['read1_keys'][0]:
            raise ValueError('Primary file key must match the first R1 file')
    # Native models have specific replicate and condition requirements. Complete role sets
    # prevent silently turning technical runs into biological replicates or losing controls.
    validate_groups(pid,samples)
    if design.get('sample_source'):
        original=template(pid,design['species'],True,include_downloads=False)
        if samples!=original['samples']:
            raise ValueError('Validated example sample identities and file associations must remain unchanged')
    design['analysis_parameters']=effective(design)
    if design.get('example_mode')=='quick-demo':
        from .literature_examples import locked_parameters, cache_samples
        for key in locked_parameters(pid):
            if design['analysis_parameters'][key]!=PARAMETERS[pid][key]['default']:
                raise ValueError('Quick demos use the validated default parameters: '+key)
        cache_samples(design)
    return design


def validate_groups(pid,samples):
    groups=defaultdict(list)
    for sample in samples:groups[sample['group_id']].append(sample)
    if pid=='scoops' and len(groups)!=1:
        raise ValueError('SCOOPS requires one four-condition, eight-library experiment per job')
    if pid in {'ev','vegf'} and len(groups)!=1:
        raise ValueError('Select one independent cohort per job for this workflow')
    for name,members in groups.items():
        if len({s['assay'] for s in members})!=1:
            raise ValueError(f'{name}: each cohort must use one assay')
        condition=Counter(s['condition'] for s in members)
        if pid!='surface' and len({(s['condition'],s['replicate_id']) for s in members})!=len(members):
            raise ValueError(f'{name}: each condition needs distinct replicate/run identifiers')
        required=None;minimum=2
        if pid=='cell24':
            if condition['Input']!=1 or len(condition)<2:
                raise ValueError(f'{name}: Cell24 requires exactly one Input and at least one capture library')
            if set(condition)-{'Input','Bio','WGA','BioPNG'} or any(n!=1 for n in condition.values()):
                raise ValueError(f'{name}: Cell24 requires one library per selected Input/Bio/WGA/BioPNG condition')
        elif pid=='cell21':
            if set(condition)!={'Input','Enriched'} or min(condition.values())<2:
                raise ValueError(f'{name}: RT-stop analysis requires at least two independent libraries each for Input and Enriched')
        elif pid=='scoops':
            if condition!=Counter(Input_WT=2,Input_KO=2,SCOOPS_WT=2,SCOOPS_KO=2):
                raise ValueError('SCOOPS requires exactly two libraries for each of its four conditions')
        elif pid=='ont':required={'IP','negCtrl'}
        elif pid=='rpal':
            required={'Input','IP','Control'}
            replicates=[{s['replicate_id'] for s in members if s['condition']==c} for c in required]
            if any(r!=replicates[0] for r in replicates):
                raise ValueError(f'{name}: rPAL requires matching replicate labels in Input, IP and Control')
        elif pid=='ev':required={'input','enriched'}
        elif pid=='vegf':required={'input','vegf','control'}
        elif pid=='surface':
            required={'A','B'} if members[0]['assay']=='surface-seq' else {'Control','Test'}
            minimum=2 if members[0]['assay']=='surface-seq' else 1
            if len(members)<=2:raise ValueError(f'{name}: Surface-seq requires residual degrees of freedom for DESeq2')
        elif pid=='merr':
            allowed=[{'label_enriched','control_enriched'},{'HRP_ER','no_HRP_ER'},{'label_enriched','label_input'}]
            if set(condition) not in allowed:raise ValueError(f'{name}: select a source-defined MERR condition pair')
            required=set(condition)
        if required and (set(condition)!=required or min(condition.values())<minimum):
            raise ValueError(f'{name}: at least {minimum} independent replicate libraries are required in each of {sorted(required)}')


def example_paths(design):
    validate(design)
    if design.get('sample_source')!='literature-validation':
        raise ValueError('Select the validated example first')
    rows={r['sample']:r for r in selected_rows(design['pipeline_id'],design['species'])}
    paths={}
    for sample in design['samples']:
        row=rows[sample['template_role']]
        for field,side in [('fastq1','read1_keys'),('fastq2','read2_keys')]:
            values=[p for p in row[field].split(';') if p]
            for key,path in zip(sample[side],values,strict=True):
                target=Path(path)
                if not target.is_file() or not target.stat().st_size:
                    raise ValueError(f'Validated example FASTQ missing: {key}')
                paths[key]=str(target.absolute())
    return paths


def source_fingerprints(pid):
    paths=[root(pid)/'main/Snakefile',*sorted((root(pid)/'main/src').glob('*')),
           *sorted((root(pid)/'main/config').glob('*.json'))]
    paths += [Path(__file__).with_name(name) for name in ('literature.py','literature_results.py','literature_worker.py','literature_examples.py','reference_uploads.py','reference_contracts.py','reference_builders.py','reproducibility.py','cohort_bindings.py','cell24_bindings.py','cell24_cache.py','result_distributions.py','result_annotations.py')]
    source=Path(settings(pid)['source_workflow'])
    for bindings in [BINDINGS[key] for key in BINDINGS if key[0]==pid]:
        paths += [source/f.removeprefix('source:') for f,_,_ in bindings if f.startswith('source:')]
    paths += [p for folder in ('scripts','script','main') for p in (source/folder).rglob('*') if p.is_file() and p.suffix in {'.py','.R','.pl','.sh'} and not any(x in p.parts for x in ('data','result','__pycache__'))]
    return {str(p):sha256(p) for p in dict.fromkeys(paths) if p.is_file()}


def _apply_native_sample_fields(original, sample, species):
    """Apply user-facing sample fields to a representative native source row."""
    row = copy.deepcopy(original)
    row.update(
        sample=sample['sample_id'],
        species=species,
        cohort=sample['group_id'],
        replicate=sample['replicate_id'],
        condition=sample['condition'],
        assay=sample.get('assay') or '',
        library_structure=sample.get('library_structure') or '',
    )
    return row


def configuration(design, input_files=None):
    validate(design)
    hashes=source_fingerprints(design['pipeline_id'])
    digest=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest()
    metadata=(input_files or {}).get('reference_bundle',{})
    reference_digest=(metadata.get('sha256') if isinstance(metadata,dict) else None) if design.get('reference_source')=='custom' else reference(design['pipeline_id'],design['species'],include_downloads=False)['manifest_sha256']
    return dict(schema_version='2.0',analysis=design['experiment_name'],route='site' if design['pipeline_id']=='cell21' else 'rna',
        reference=design['reference'],reference_manifest_sha256=reference_digest,
        pipeline_version=digest[:12],pipeline_sha256=digest,source_sha256=hashes,
        workflow_sha256=sha256(root(design['pipeline_id'])/'main/Snakefile'),analysis_parameters=effective(design),
        design=copy.deepcopy(design),input_files=input_files or {})


def overlay(source, target, changed):
    """Copy modified scripts; link all other source resources without writing through links."""
    target.mkdir(parents=True,exist_ok=True)
    for child in source.iterdir():
        rel=child.relative_to(source)
        nested=[p.relative_to(rel) for p in changed if p.parts[0]==child.name]
        dest=target/child.name
        if nested and child.is_dir():
            overlay(child,dest,nested)
        elif nested:
            shutil.copy2(child,dest)
        else:
            dest.symlink_to(child.absolute(),target_is_directory=child.is_dir())


def make_config(directory,design,paths):
    import yaml
    validate(design);pid=design['pipeline_id'];values=effective(design)
    de_novo_example=design.get('sample_source')=='literature-validation' and design.get('example_mode')=='de-novo'
    local_reference=design.get('reference_source')=='custom' or de_novo_example
    directory=Path(directory);snapshot=directory/'native-template';snapshot.mkdir()
    shutil.copytree(root(pid)/'main',snapshot/'main',ignore=shutil.ignore_patterns('__pycache__'))
    cfg=copy.deepcopy(settings(pid));patches=[]
    source_changes={Path(f.removeprefix('source:')) for (p,_),bs in BINDINGS.items() if p==pid for f,_,_ in bs if f.startswith('source:')}
    if pid=='ev':
        source_changes.update(Path('main/02-align-count/script')/name for name in ('count-reads.py','count-reads-position.py'))
    if source_changes:
        source=directory/'native-source';overlay(Path(cfg['source_workflow']),source,source_changes)
        cfg['source_workflow']=str(source)
    for name,value in values.items():
        for filename,old,new in BINDINGS[(pid,name)]:
            target=(Path(cfg['source_workflow'])/filename.removeprefix('source:') if filename.startswith('source:') else snapshot/'main'/filename)
            text=target.read_text();count=text.count(old)
            if not count:
                raise ValueError(f'Native parameter binding changed: {pid}/{name}/{filename}')
            if value!=PARAMETERS[pid][name]['default']:
                updated=text.replace(old,new.format(v=value));target.write_text(updated)
                patches.append(dict(parameter=name,file=filename,matches=count,before=hashlib.sha256(text.encode()).hexdigest(),after=sha256(target)))
    from .cohort_bindings import patch_native_cohort
    from .cell24_bindings import patch_cell24
    patches.extend(patch_native_cohort(snapshot,cfg,values))
    patches.extend(patch_cell24(snapshot,cfg,values))
    if pid=='ev':
        # A max-end tree skips disjoint intervals while preserving the native
        # reverse feature order and its inclusive start/end search boundary.
        target=Path(cfg['source_workflow'])/'main/02-align-count/script/count-reads.py'
        text=target.read_text()
        marker='    def overlaps(self, chrom, start, end, strand, strand_mode):'
        if text.count(marker)!=1:raise ValueError('EV interval lookup binding changed')
        updated=text.replace('from bisect import bisect_right','from bisect import bisect_right\nfrom functools import lru_cache')
        original_lookup='''        feats, starts, prefix_max_end = entry
        hi = bisect_right(starts, end)
        hits = []
        i = hi - 1
        while i >= 0 and prefix_max_end[i] > start:
            f = feats[i]
            if f.end > start and (strand_mode == "ignore" or f.strand == strand):
                hits.append(f)
            i -= 1
        return hits'''
        tree_lookup='''        feats, starts, _ = entry
        trees = getattr(self, "_web_overlap_trees", None)
        if trees is None:
            trees = self._web_overlap_trees = {}
        if chrom not in trees:
            size = 1 << (len(feats) - 1).bit_length()
            maximum = [float("-inf")] * (2 * size)
            for i, feature in enumerate(feats):
                maximum[size + i] = feature.end
            for i in range(size - 1, 0, -1):
                maximum[i] = max(maximum[2 * i], maximum[2 * i + 1])
            trees[chrom] = size, maximum
        size, maximum = trees[chrom]
        hi = bisect_right(starts, end)
        hits = []
        pending = [(1, 0, size)]
        while pending:
            node, left, right = pending.pop()
            if left >= hi or maximum[node] <= start:
                continue
            if right - left == 1:
                feature = feats[left]
                if strand_mode == "ignore" or feature.strand == strand:
                    hits.append(feature)
            else:
                middle = (left + right) // 2
                pending.append((2 * node, left, middle))
                pending.append((2 * node + 1, middle, right))
        return hits'''
        if updated.count(original_lookup)!=1:raise ValueError('EV interval scan binding changed')
        updated=updated.replace(original_lookup,tree_lookup)
        best_overlap='''
    @lru_cache(maxsize=65536)
    def best_overlap(self, chrom, start, end, strand, strand_mode):
        hits = self.overlaps(chrom, start, end, strand, strand_mode)
        return min(hits, key=lambda f: (
            f.priority, -(min(end, f.end) - max(start, f.start)),
            f.start, f.feature_id), default=None)
'''
        class_marker='\n\nclass MatureAssigner:'
        if updated.count(class_marker)!=1:raise ValueError('EV feature assignment binding changed')
        updated=updated.replace(class_marker,'\n'+best_overlap+class_marker)
        target.write_text(updated.replace(marker,'    @lru_cache(maxsize=65536)\n'+marker))
        patches.append(dict(parameter='index_and_memoize_interval_queries',file='source:main/02-align-count/script/count-reads.py',
                            before=hashlib.sha256(text.encode()).hexdigest(),after=sha256(target)))
        position=target.with_name('count-reads-position.py');text=position.read_text()
        assignment='''            hits = index.overlaps(
                rec.reference_name, start, end, strand, args.strand_mode
            )
            if not hits:
                stats["unassigned"] += 1
                continue
            scored = []
            for f in hits:
                overlap = min(end, f.end) - max(start, f.start)
                scored.append((f.priority, -overlap, f.start, f.feature_id, f))
            scored.sort(key=lambda x: x[:4])
            chosen = scored[0][4]'''
        cached_assignment='''            chosen = index.best_overlap(
                rec.reference_name, start, end, strand, args.strand_mode
            )
            if chosen is None:
                stats["unassigned"] += 1
                continue'''
        if text.count(assignment)!=1:raise ValueError('EV position assignment binding changed')
        position.write_text(text.replace(assignment,cached_assignment))
        patches.append(dict(parameter='memoize_feature_assignment',file='source:main/02-align-count/script/count-reads-position.py',
                            before=hashlib.sha256(text.encode()).hexdigest(),after=sha256(position)))
    runtime=snapshot/'main/src/workflow-runtime.py'
    original=runtime.read_text()
    original_merge=original
    original=original.replace("if len(parts)==1:files.append(parts[0]);continue","if len(parts)==1 and parts[0].name.endswith('.gz'):files.append(parts[0]);continue")
    old="with part.open('rb') as inp:shutil.copyfileobj(inp,out,8*1024*1024)"
    new="""if part.name.endswith('.gz'):
                        with part.open('rb') as inp:shutil.copyfileobj(inp,out,8*1024*1024)
                    else:
                        with part.open('rb') as inp,gzip.GzipFile(fileobj=out,mode='wb') as compressed:
                            shutil.copyfileobj(inp,compressed,8*1024*1024)"""
    if old not in original:raise ValueError('Native FASTQ concatenation binding changed')
    runtime.write_text(original.replace(old,new))
    patches.append(dict(parameter='plain_fastq_concatenation',file='src/workflow-runtime.py',
                        before=hashlib.sha256(original_merge.encode()).hexdigest(),after=sha256(runtime)))
    if pid=='vegf':
        before=runtime.read_text()
        old="['bowtie2','-x',a['bowtie2'],'-U',f[0],"
        if before.count(old)!=1:raise ValueError('VEGF alignment ordering binding changed')
        runtime.write_text(before.replace(old,"['bowtie2','--reorder','-x',a['bowtie2'],'-U',f[0],"))
        patches.append(dict(parameter='seeded_umi_read_order',file='src/workflow-runtime.py',
                            before=hashlib.sha256(before.encode()).hexdigest(),after=sha256(runtime)))
    from . import reproducibility
    if pid in reproducibility.PIPELINES:
        before=runtime.read_text()
        runtime.write_text(reproducibility.patch_runtime(before,pid))
        reproducibility.configure(cfg,pid)
        if pid=='vegf':
            counter=snapshot/'main/src/vegf-counts.py'
            before_counter=counter.read_text()
            start=before_counter.index('def counter_class(source):')
            end=before_counter.index('\n\ndef main():',start)
            # Ship the implementation inside the immutable per-job snapshot.
            shutil.copyfile(Path(reproducibility.__file__),snapshot/'main/src/web_reproducibility.py')
            counter.write_text(before_counter[:start]+'from web_reproducibility import counter_class\n'+before_counter[end:])
        patches.append(dict(parameter=reproducibility.VERSION,file='src/workflow-runtime.py',
                            before=hashlib.sha256(before.encode()).hexdigest(),after=sha256(runtime)))
    if local_reference:
        from .reference_builders import patch_runtime
        before=runtime.read_text();runtime.write_text(patch_runtime(before,pid))
        patches.append(dict(parameter='uploaded_reference_resolver',file='src/workflow-runtime.py',
                            before=hashlib.sha256(before.encode()).hexdigest(),after=sha256(runtime)))
        if pid=='cell21':
            projection=snapshot/'main/src/cell21-analysis.py'
            before=projection.read_text()
            old="current=reference.parent/'human-official'"
            if old not in before:raise ValueError('Cell21 projection binding changed')
            updated=before.replace(old,"current=reference/'projection'")
            old_fai="reference/'main/02-build/data/genome.fa.fai'"
            if old_fai not in updated:raise ValueError('Cell21 genome-length binding changed')
            updated=updated.replace(old_fai,"Path(str(rt.resolve_assets(cohort.c['study'], reference, species)['genome_fasta'])+'.fai')")
            projection.write_text(updated)
            patches.append(dict(parameter='uploaded_projection',file='src/cell21-analysis.py',
                                before=hashlib.sha256(before.encode()).hexdigest(),after=sha256(projection)))
    cfg['parameters']['web_parameters']=values
    if pid=='cell21':
        cfg['parameters'].update({k:values[k] for k in ('pseudocount','log2fc_strict_threshold')})
    if pid=='rpal':
        args=cfg['parameters']['cutadapt_pass2'];args[args.index('-O')+1]=str(values['adapter_overlap'])
    fallback='mouse' if pid in {'amour','cell24'} else 'human'
    rows=selected_rows(pid,design['species'],roles=pid=='cell24' and not design.get('sample_source')) or selected_rows(pid,fallback,roles=pid=='cell24' and not design.get('sample_source'))
    originals={r['sample']:r for r in rows};native=[]
    for s in design['samples']:
        row = _apply_native_sample_fields(
            originals[s['template_role']], s, design['species'],
        )
        metadata=json.loads(row['source_record_json'])
        if not design.get('sample_source'):
            fields={'sample','sample_id','library_name','count_column','condition','group','species','cohort',
                    'variation','comparison','donor','replicate','rep','run','run_accession','cell','cell_material',
                    'label_capture','experiment_group','library_structure','cell_type'}
            metadata={k:v for k,v in metadata.items() if k in fields}
            metadata.update(input_origin='user_upload',template_role=s['template_role'])
            if 'donor' in metadata:metadata['donor']='unspecified'
            if 'library_structure' in metadata:
                metadata['library_structure']=s.get('library_structure') or ''
            row['source_metadata']='user_upload'
            row['run']=s['sample_id']
        # These adapters consume the source column identities as well as native sample IDs.
        for key in ('sample','sample_id','library_name','run','run_accession','count_column'):
            if key in metadata: metadata[key]=s['sample_id']
        for key in ('replicate','rep','group','condition','variation','label_capture'):
            if key in metadata:metadata[key]=s['replicate_id'] if key in {'replicate','rep'} else s['condition']
        for key in ('cohort','cell','cell_material','experiment_group','comparison','cell_type'):
            if key in metadata:metadata[key]=s['group_id']
        row['source_record_json']=json.dumps(metadata)
        row['fastq1']=';'.join(str(Path(paths[k]).resolve()) for k in s['read1_keys'])
        row['fastq2']=';'.join(str(Path(paths[k]).resolve()) for k in s['read2_keys'])
        native.append(row)
    samples_path=directory/'native-samples.tsv'
    with samples_path.open('w',newline='') as handle:
        w=csv.DictWriter(handle,fieldnames=list(native[0]),delimiter='\t');w.writeheader();w.writerows(native)
    cfg.update(samples=str(samples_path),output=str(directory/'analysis/native'),threads=4,
               web_design=design,files=paths)
    if design.get('reference_source')=='custom':
        from .reference_uploads import inspect_bundle
        profile=inspect_bundle(paths['reference_bundle'],design)
        cfg['references']={design['species']:str(directory/'custom-reference'/profile['reference_root'])}
        cfg['web_reference_profile']=profile
    elif de_novo_example:
        from .reference_contracts import source_manifest
        profile=source_manifest(pid,design['species'])
        cfg['references']={design['species']:str(directory/'example-reference'/profile['reference_root'])}
        cfg['web_reference_profile']=profile
    else:
        cfg['references']={design['species']:settings(pid)['references'][design['species']]}
    cfg['web_provenance']=dict(source_sha256=source_fingerprints(pid),patches=patches,snapshot_sha256={str(p.relative_to(snapshot)):sha256(p) for p in snapshot.rglob('*') if p.is_file() and '__pycache__' not in p.parts},
        sample_selection_sha256=sha256(selection_path(pid,roles=pid=='cell24' and not design.get('sample_source'))),
        example_scope='validated complete FASTQ samples; no read subsampling')
    path=directory/'config.yaml';path.write_text(yaml.safe_dump(cfg,sort_keys=False,allow_unicode=True))
    return path


def reference_files(pid,species):
    from .reference_contracts import prepared_sources
    return prepared_sources(pid,species)


def reference_input_manifest(pid,species):
    from .reference_contracts import source_manifest
    return source_manifest(pid,species)
