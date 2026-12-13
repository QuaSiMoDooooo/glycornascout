# Purpose: Bind sealed unified templates to task-local sources, samples, references and exposed parameters
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Prepare native task configuration; scientific execution remains a separate gate."""
from __future__ import annotations

import copy
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import shutil

import yaml

_SPEC = importlib.util.spec_from_file_location('unified_task_registry',
    Path(__file__).with_name('unified-workflow-registry.py'))
REGISTRY = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(REGISTRY)
_SOURCE_SPEC = importlib.util.spec_from_file_location('unified_task_sources',
    Path(__file__).with_name('unified-job-sources.py'))
SOURCES = importlib.util.module_from_spec(_SOURCE_SPEC)
_SOURCE_SPEC.loader.exec_module(SOURCES)
_EXAMPLE_SPEC = importlib.util.spec_from_file_location('unified_task_examples',
    Path(__file__).with_name('unified-example-results.py'))
EXAMPLES = importlib.util.module_from_spec(_EXAMPLE_SPEC)
_EXAMPLE_SPEC.loader.exec_module(EXAMPLES)
RUNTIME_FILES = ('unified-job-runtime.py', 'unified-job-sources.py', 'prepared-reference-contract.py',
    'unified-example-results.py', 'unified-result-runtime.py', 'reference-rna-categories.py',
    'ev-result-annotations.py', 'reference-gene-labels.py', 'reference-coordinate-labels.py')
SAFE = re.compile(r'[A-Za-z0-9._-]{1,100}\Z')
METADATA_FIELDS = frozenset({'sample', 'sample_id', 'library_name', 'count_column', 'condition',
    'group', 'species', 'cohort', 'variation', 'comparison', 'donor', 'replicate', 'rep', 'run',
    'run_accession', 'cell', 'cell_material', 'label_capture', 'experiment_group', 'library_structure', 'cell_type'})


def json_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def effective_parameters(given, baseline, specs):
    """Use the selected template's defaults and the existing exposed parameter schema."""
    if not isinstance(given, dict) or set(baseline) != set(specs) or set(given)-set(specs):
        raise ValueError('Task parameters must match the selected workflow schema')
    values = dict(baseline, **given)
    for name, value in values.items():
        spec = specs[name]
        if type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError('Invalid task parameter: '+name)
        if spec['kind'] == 'integer' and type(value) is not int:
            raise ValueError('Task parameter requires an integer: '+name)
        if spec['kind'] == 'choice' and (
                type(value) is not type(spec['default']) or value not in spec['options']):
            raise ValueError('Task parameter requires a listed choice: '+name)
        if not spec['minimum'] <= value <= spec['maximum']:
            raise ValueError('Task parameter is outside its supported range: '+name)
    return values


def patch_parameters(snapshot, pid, values, baseline, specs, bindings):
    """Change only declared task-local parameter spans, including executed cohort adapters."""
    patches = []
    for name, value in values.items():
        contracts = list(bindings[(pid, name)])
        if pid == 'cell24' and name in {'seed_length', 'seed_mismatches'}:
            # The unified quantifier reads these values directly from config;
            # replacing old Runner constants would change an unused method.
            helper = snapshot/'main/src/web_cell24_annotations.py'
            text = helper.read_text()
            if text.count("parameters.get('"+name+"',") != 1:
                raise ValueError('Unified Cell24 configured seed binding changed: '+name)
            contracts = []
        extra = {
            ('surface', 'el4_alpha'): [('src/surface-el4.R', 'res_out$padj < 0.05', 'res_out$padj < {v}')],
            ('surface', 'el4_log2fc'): [('src/surface-el4.R', 'res_out$log2FoldChange > 1', 'res_out$log2FoldChange > {v}')],
            ('vegf', 'fdr'): [('src/vegf-deseq2.R', '< 0.05', '< {v}')],
            ('vegf', 'log2fc'): [('src/vegf-deseq2.R', 'log2FoldChange_pI > 0.5', 'log2FoldChange_pI > {v}')],
        }
        contracts += extra.get((pid, name), [])
        for filename, original, replacement in contracts:
            relative = ('source/'+filename.removeprefix('source:') if filename.startswith('source:')
                        else 'main/'+filename)
            path = REGISTRY.local(snapshot, relative)
            old = replacement.format(v=baseline[name]) if baseline[name] != specs[name]['default'] else original
            text = path.read_text()
            count = text.count(old)
            if not count:
                raise ValueError('Unified task parameter binding changed: '+pid+'/'+name+'/'+filename)
            if value != baseline[name]:
                changed = text.replace(old, replacement.format(v=value))
                path.write_text(changed)
                patches.append(dict(parameter=name, file=relative, matches=count,
                    before=hashlib.sha256(text.encode()).hexdigest(), after=REGISTRY.sha(path)))
    return patches


def rebind(value, original, destination):
    """Rebase exact template path prefixes, never arbitrary substrings or data IDs."""
    if isinstance(value, dict):
        return {k: rebind(v, original, destination) for k, v in value.items()}
    if isinstance(value, list):
        return [rebind(v, original, destination) for v in value]
    if isinstance(value, str) and (value == str(original) or value.startswith(str(original)+'/')):
        return str(destination)+value[len(str(original)):]
    return value


def native_samples(design, frozen, paths, validate_groups):
    """Keep native assay roles; replace sample identities and uploaded input associations."""
    roles = {row['sample']: row for row in frozen}
    if len(roles) != len(frozen):
        raise ValueError('Frozen template has duplicate native sample roles')
    samples = design.get('samples')
    if not isinstance(samples, list) or not samples:
        raise ValueError('Configure native workflow samples')
    seen, keys, result = set(), set(), []
    example = design.get('sample_source') == 'literature-validation'
    for sample in samples:
        original = roles.get(sample.get('template_role'))
        if original is None:
            raise ValueError('Unknown native sample role')
        for field in ('sample_id', 'replicate_id', 'group_id'):
            name = sample.get(field)
            if not isinstance(name, str) or not SAFE.fullmatch(name) or name in {'.', '..'}:
                raise ValueError('Unsafe native sample identity: '+field)
        if sample['sample_id'].casefold() in seen:
            raise ValueError('Duplicate task sample identity')
        seen.add(sample['sample_id'].casefold())
        for field in ('condition', 'assay', 'library_structure'):
            if sample.get(field) != original[field]:
                raise ValueError('Preserve the selected native assay role: '+field)
        row = copy.deepcopy(original)
        for side, field in [('read1_keys', 'fastq1'), ('read2_keys', 'fastq2')]:
            names = sample.get(side)
            if not isinstance(names, list) or bool(names) != bool(original[field]):
                raise ValueError('FASTQ layout differs from the selected assay role')
            resolved = []
            for key in names:
                if not isinstance(key, str) or not re.fullmatch('[A-Za-z0-9_-]{1,60}', key) or key in keys:
                    raise ValueError('Each technical FASTQ requires a unique file key')
                keys.add(key)
                path = Path(paths[key]).resolve() if key in paths else None
                if (path is None or not path.is_file() or ';' in str(path) or '\n' in str(path)
                        or not str(path).lower().endswith(('.fq', '.fq.gz', '.fastq', '.fastq.gz'))):
                    raise ValueError('Task sequencing inputs must be existing FASTQ or FASTQ.gz files')
                resolved.append(str(path))
            if example and resolved != [str(Path(p).resolve()) for p in original[field].split(';') if p]:
                raise ValueError('Workflow examples must retain their complete frozen FASTQ associations')
            row[field] = ';'.join(resolved)
        if not sample['read1_keys'] or sample.get('file_key') != sample['read1_keys'][0]:
            raise ValueError('Primary FASTQ key must match the first R1 file')
        if example and any(sample[k] != original[v] for k, v in (
                ('sample_id', 'sample'), ('replicate_id', 'replicate'), ('group_id', 'cohort'))):
            raise ValueError('Workflow examples must retain their frozen sample identities')
        metadata = json.loads(original['source_record_json'])
        if not isinstance(metadata, dict):
            raise ValueError('Native sample metadata must be an object')
        if not example:
            metadata = {k: v for k, v in metadata.items() if k in METADATA_FIELDS}
            metadata.update(input_origin='user_upload', template_role=sample['template_role'])
            if 'donor' in metadata:
                metadata['donor'] = 'unspecified'
            row.update(source_metadata='user_upload', run=sample['sample_id'])
        for key in ('sample', 'sample_id', 'library_name', 'run', 'run_accession', 'count_column'):
            if key in metadata:
                metadata[key] = sample['sample_id']
        for key in ('replicate', 'rep', 'group', 'condition', 'variation', 'label_capture'):
            if key in metadata:
                metadata[key] = sample['replicate_id'] if key in {'replicate', 'rep'} else sample['condition']
        for key in ('cohort', 'cell', 'cell_material', 'experiment_group', 'comparison', 'cell_type'):
            if key in metadata:
                metadata[key] = sample['group_id']
        if 'species' in metadata:
            metadata['species'] = design['species']
        row.update(sample=sample['sample_id'], species=design['species'], cohort=sample['group_id'],
            replicate=sample['replicate_id'], condition=sample['condition'], source_record_json=json.dumps(metadata))
        result.append(row)
    if set(paths)-{'reference_bundle'} != keys:
        raise ValueError('Task FASTQ associations contain missing or unused files')
    if example and {s['template_role'] for s in samples} != set(roles):
        raise ValueError('Workflow examples require every frozen sample role')
    validate_groups(design['pipeline_id'], samples)
    return result


def local_resolver(text, pid, snapshot):
    """Bind custom references without requiring a known species or a fabricated release."""
    start = text.index('def resolve_assets(study, reference, species):\n')
    end = text.index('\ndef asset_files(', start)
    replacement = '''def resolve_assets(study, reference, species):
    root = Path(reference).resolve()
    payload = json.loads((root/'web-assets.json').read_text())
    if payload.get('pipeline_id') != PIPELINE or payload.get('species') != species:
        raise ValueError('Task-local reference identity differs from this workflow')
    if payload.get('reference_snapshot') != SNAPSHOT:
        raise ValueError('Task-local reference snapshot differs from its uploaded manifest')
    assets = {key: str(root/value) for key, value in payload['assets'].items()}
    if any(not Path(value).resolve().is_relative_to(root) for value in assets.values()):
        raise ValueError('Task-local reference asset leaves its uploaded bundle')
    return assets

'''.replace('PIPELINE', repr(pid)).replace('SNAPSHOT', repr(snapshot))
    return text[:start]+replacement+text[end:]


def make_config(root, entry, directory, design, paths, *, baseline, specs, bindings,
                validate_groups, prepared_contract=None, local_manifest=None, threads=4):
    """Stage a complete delivery template and produce an explicit per-task native config."""
    root, directory = Path(root).resolve(), Path(directory).resolve()
    pid, species = design.get('pipeline_id'), design.get('species')
    custom = design.get('reference_source') == 'custom'
    example = design.get('sample_source') == 'literature-validation'
    mode = design.get('example_mode', 'quick-demo') if example else None
    if (pid != entry['pipeline_id'] or pid not in REGISTRY.WORKFLOWS
            or design.get('reference_source') not in {'custom', 'literature'}
            or not isinstance(species, str) or not SAFE.fullmatch(species) or species in {'.', '..'}
            or (not custom and species not in entry['references']) or (custom and example)
            or design.get('sample_source') not in (None, 'literature-validation')
            or (example and mode not in {'quick-demo', 'de-novo'})
            or (example and species != entry['example']['species'])
            or design.get('input_format') != 'fastq'
            or design.get('protocol') != ('rt_stop' if pid == 'cell21' else 'rna_enrichment')
            or type(threads) is not int or not 1 <= threads <= 64):
        raise ValueError('Task does not match its explicit unified workflow/reference selection')
    values = effective_parameters(design.get('analysis_parameters', {}), baseline, specs)
    example_run = None
    if mode == 'quick-demo':
        if values != baseline:
            raise ValueError('Quick demos require the frozen native parameters')
        example_run = REGISTRY.completed_example(root, entry)
    profile = None
    if custom:
        if prepared_contract is not None or local_manifest is None or 'reference_bundle' not in paths:
            raise ValueError('Custom tasks require only their uploaded source manifest and reference bundle')
        manifest = copy.deepcopy(local_manifest)
    else:
        profile = entry['references'][species]
        if local_manifest is not None or prepared_contract is None:
            raise ValueError('Prepared tasks require their exact verified source contract')
        manifest = copy.deepcopy(prepared_contract['manifest'])
        if (prepared_contract['native_manifest_sha256'] != profile['native_manifest_sha256']
                or prepared_contract['bundle_complete_sha256'] != profile['bundle_complete_sha256']
                or json_sha(manifest) != json_sha(REGISTRY.read(root/profile['source_bundle']/'web-reference.json'))):
            raise ValueError('Prepared task source contract differs from its registry binding')
    if (manifest.get('contract_version') != 3 or manifest.get('pipeline_id') != pid
            or manifest.get('species') != species or manifest.get('assembly') != design.get('assembly')
            or (not custom and manifest.get('reference_snapshot') != REGISTRY.SNAPSHOT)):
        raise ValueError('Task source manifest identity/assembly differs from its selected design')
    prefix = manifest.get('reference_root')
    if (not isinstance(prefix, str) or not prefix or Path(prefix).is_absolute() or '\\' in prefix
            or any(p in {'', '.', '..'} for p in prefix.split('/'))):
        raise ValueError('Task source manifest has an unsafe reference root')
    binding = dict(entry['delivery_template'], pipeline_id=pid)
    original = REGISTRY.local(root, binding['path'], file=False)
    if directory.is_relative_to(original) or original.is_relative_to(directory):
        raise ValueError('Task staging cannot overlap the sealed template')
    with (original/'main/config/samples.tsv').open() as stream:
        frozen = list(csv.DictReader(stream, delimiter='\t'))
    rows = native_samples(design, frozen, paths, validate_groups)
    directory.mkdir(parents=True, exist_ok=True)
    if any((directory/name).exists() or (directory/name).is_symlink()
           for name in ('config.yaml', 'task-binding.json', SOURCES.FILENAME)):
        raise FileExistsError('Task configuration already exists')
    snapshot = REGISTRY.stage_template(root, binding, directory/'native-template')
    before = {str(p.relative_to(snapshot)): REGISTRY.sha(p) for p in snapshot.rglob('*') if p.is_file()}
    cfg = rebind(REGISTRY.read(snapshot/'main/config/config.json'), original, snapshot)
    patches = patch_parameters(snapshot, pid, values, baseline, specs, bindings)
    cfg['parameters']['web_parameters'] = values
    if pid == 'cell21':
        cfg['parameters'].update({k: values[k] for k in ('pseudocount', 'log2fc_strict_threshold')})
    if pid == 'cell24':
        cfg['parameters'].update(values)
        policy = cfg['cell24_identification']
        policy.update(counts_per_library=values['counts_per_library'], FDR_strictly_less_than=values['fdr'],
                      RPM_fold_at_least=values['rpm_fold'], author_benchmark=None)
        (snapshot/'main/config/cell24-identification.json').write_text(json.dumps(policy, indent=2)+'\n')
        cfg['cell24_identification_file'] = str(snapshot/'main/config/cell24-identification.json')
        cfg['cell24_author_benchmark'] = None
    if pid == 'rpal':
        args = cfg['parameters']['cutadapt_pass2']
        args[args.index('-O')+1] = str(values['adapter_overlap'])
        cfg['parameters']['umi_em'].update(max_iters=values['umi_iterations'], tol=values['umi_tolerance'])
    local = custom or mode == 'de-novo'
    if local:
        reference = directory/('custom-reference' if custom else 'example-reference')/prefix
        runtime = snapshot/'main/src/workflow-runtime.py'
        runtime.write_text(local_resolver(runtime.read_text(), pid, manifest.get('reference_snapshot')))
        cfg['web_reference_profile'] = manifest
    else:
        reference = REGISTRY.local(root, profile['native_reference'], file=False)
        if REGISTRY.sha(reference/'complete.json') != profile['native_manifest_sha256']:
            raise ValueError('Prepared native reference changed before task binding')
    effective_design = copy.deepcopy(design)
    effective_design['analysis_parameters'] = values
    samples_path = directory/'native-samples.tsv'
    for path in (samples_path, snapshot/'main/config/samples.tsv'):
        with path.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
            writer.writeheader(); writer.writerows(rows)
    cfg.update(project_root=str(directory), source_workflow=str(snapshot/'source'),
        references={species: str(reference)}, samples=str(samples_path), output=str(directory/'analysis/native'),
        threads=threads, species=species, web_design=effective_design, files={k: str(v) for k, v in paths.items()},
        reference_snapshot=manifest.get('reference_snapshot'), reference_revision=manifest.get('reference_revision'))
    cfg['web_source_binding'] = SOURCES.write_binding(directory, cfg, manifest,
        prepared_contract=prepared_contract, profile=profile, base=root)
    runtime = directory/'reference-runtime'
    runtime.mkdir()
    runtime_hashes = {}
    for name in RUNTIME_FILES:
        source = Path(__file__).with_name(name)
        shutil.copy2(source, runtime/name)
        runtime_hashes[name] = REGISTRY.sha(runtime/name)
    cfg['web_source_runtime'] = dict(schema_version=2, directory='reference-runtime', entry='unified-job-runtime.py',
                                     sha256=runtime_hashes)
    if example_run is not None:
        cfg['web_example_results'] = EXAMPLES.write_binding(directory,cfg,entry,example_run,manifest)
    (snapshot/'main/config/config.json').write_text(json.dumps(cfg, indent=2)+'\n')
    (snapshot/'main/config/references.json').write_text(json.dumps(dict(reference_snapshot=cfg['reference_snapshot'],
        references=cfg['references'], reference_revision=cfg['reference_revision']), indent=2)+'\n')
    source_report = snapshot/'main/config/source-workflow.json'
    if source_report.is_file():
        source_report.write_text(json.dumps(rebind(REGISTRY.read(source_report), original, snapshot), indent=2)+'\n')
    after = {str(p.relative_to(snapshot)): REGISTRY.sha(p) for p in snapshot.rglob('*') if p.is_file()}
    changes = {name: dict(before=before.get(name), after=value) for name, value in after.items()
               if value != before.get(name)}
    cfg['web_provenance'] = dict(template=binding, original_payload_sha256=before,
        task_payload_sha256=after, task_changes=changes, parameter_patches=patches,
        source_manifest_sha256=json_sha(manifest), baseline_parameters=baseline)
    config_path = directory/'config.yaml'
    config_path.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True))
    receipt = dict(status='task_configuration_bound_not_scientific_execution_accepted', pipeline_id=pid,
        species=species, mode='custom' if custom else mode or 'prepared', source_manifest_sha256=json_sha(manifest),
        native_reference=str(reference), template=binding, config_sha256=REGISTRY.sha(config_path),
        samples_sha256=REGISTRY.sha(samples_path), parameter_patches=patches, task_changes=changes,
        source_binding=cfg['web_source_binding'], source_runtime=cfg['web_source_runtime'], production_cutover=False)
    (directory/'task-binding.json').write_text(json.dumps(receipt, indent=2)+'\n')
    return config_path
