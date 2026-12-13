"""Self-described access to the existing workflow, tool and result contracts."""

from importlib import import_module
from pathlib import Path
from urllib.parse import urlencode

from flask import Blueprint, abort, current_app, jsonify, request

from .motif_analysis import INPUT_FILES, METHODS
from .public_results import public_reference_content
from .workflow_identity import demo_job_id, workflow_name
from .blast_analysis import BLAST_TASKS
from .workflow_selection import catalogue, template

analysis = import_module('.api', __package__)
blast_api = import_module('.blast_api', __package__)
jbrowser_api = import_module('.jbrowser_api', __package__)
motif_api = import_module('.motif_api', __package__)
secondary_api = import_module('.secondary_api', __package__)
api = Blueprint('agentic_workbench', __name__)
ROOT = '/api/agentic'
SAMPLE_FIELDS = ('project_name', 'experiment_name', 'samples', 'comparisons', 'read_layout',
                 'analysis_parameters', 'target_rna_types')


def invoke_native(fn, **values):
    response = current_app.make_response(fn(**values))
    if response.status_code != 200:
        abort(response.status_code)
    return response.get_json()


def fields(row, names):
    return {key: row[key] for key in names if row.get(key) not in (None, '')}


def schema(properties, required=(), **extras):
    return dict(type='object', properties=properties, required=list(required), additionalProperties=False, **extras)


def text(description, **options):
    return dict(type='string', description=description, **options)


def attachment(description):
    return text(description, format='chat-attachment')


def workflow_spec(value):
    kind = value['kind']
    prop = {'type': {'choice': 'string', 'number': 'number', 'integer': 'integer', 'boolean': 'boolean'}[kind],
            'title': value['label'], 'description': value['help']['purpose'], 'default': value['default']}
    if kind == 'choice':
        options = value.get('choices') or value.get('options') or []
        prop['enum'] = [v['value'] if isinstance(v, dict) else v for v in options]
        if prop['enum']:
            prop['type'] = 'integer' if type(prop['enum'][0]) is int else 'string'
        else:
            prop.pop('enum')
    elif kind in ('number', 'integer'):
        if 'minimum' in value:
            prop['exclusiveMinimum' if value.get('exclusive_min') else 'minimum'] = value['minimum']
        if 'maximum' in value:
            prop['maximum'] = value['maximum']
    return prop


def job_contract(path, summary=None):
    return dict(id_field='job_id', status_path=path, summary_path=summary or path + '/summary')


def entry(ident, title, description, props, required, method, path, **extra):
    return dict(id=ident, title=title, description=description, kind=extra.pop('kind', 'tool'),
                input_schema=schema(props, required), invoke=dict(method=method, path=path, **extra.pop('invoke', {})),
                **extra)


def workflow_entry(row, specs):
    pid = row['id']
    label = 'Site-level' if row['route'] == 'site' else 'RNA-level'
    return entry('run_' + pid.replace('-', '_'), row['label'], f"{label}. {row['method']}",
                 {'species': text('Species code from the workflow catalogue.', enum=row['species']),
                  'mode': text('De novo reruns the published example FASTQ. Upload uses conversation attachments.',
                               enum=['de-novo', 'upload']),
                  'analysis_parameters': schema({key: workflow_spec(spec) for key, spec in specs.items()}),
                  'experiment_name': text('Optional label for this run.', maxLength=120),
                  'notification_email': text('Optional email for the Classic notification.', maxLength=254),
                  'custom_reference': {'type': 'boolean', 'default': False},
                  'samples': {'type': 'array', 'maxItems': 100, 'items': {'type': 'object'},
                              'description': 'For Upload, use native fields and add read1/read2 arrays of attachment IDs per sample.'},
                  'reference_bundle': attachment('Optional prepared reference source bundle for Upload.')},
                 ['species', 'mode'], 'POST', ROOT + f'/workflows/{pid}/runs', kind='skill', category=label,
                 example_species=row['example_species'], pipeline_id=pid, confirmation=True,
                 invoke={'encoding': 'workflow', 'upload': {'prepare_path': ROOT + f'/workflows/{pid}/prepare',
                         'session_path': '/api/uploads'}}, job=job_contract(ROOT + '/analyses/{job_id}', '/api/jobs/{job_id}/summary'))


def motif_linked_examples():
    """Only publish pairings backed by prepared, mode-specific input sets."""
    linked = {}
    for mode in INPUT_FILES:
        directory = motif_api.example_directory(mode)
        if all((directory / name).is_file() for field, name in INPUT_FILES[mode].items() if field != 'annotations'):
            if (directory / 'result.json').is_file():
                linked[motif_api.example_prefix(mode)] = mode
    return linked


@api.get('/capabilities')
def capabilities():
    parameters = invoke_native(analysis.parameters)['pipelines']
    workflows = catalogue()
    demo = invoke_native(analysis.demo_results)['results']
    links = motif_linked_examples()
    fasta = text('Nucleotide FASTA or an owned conversation FASTA attachment ID.', format='chat-text-or-attachment')
    methods = dict(type='array', items=dict(type='string', enum=list(METHODS)), minItems=1,
                   uniqueItems=True, default=list(METHODS))
    motif_species = motif_api.catalog()['species'] if (motif_api.resources() / 'catalog.json').is_file() else []
    independent = [
        entry('workflow_template', 'Inspect workflow template', 'Get the native sample fields, filenames and defaults before choosing inputs.',
              {'pipeline_id': text('Workflow ID.', enum=[row['id'] for row in workflows]), 'species': text('Species code.'),
               'example': {'type': 'boolean', 'default': False}}, ['pipeline_id', 'species'], 'GET', ROOT + '/template'),
        entry('motif_examples', 'Inspect Motif demo inputs', 'Find published workflow outputs prepared as paired positive and control inputs for Motif.',
              {}, [], 'GET', ROOT + '/motif-examples'),
        entry('run_motif', 'Motif analysis', 'Analyze enrichment in published demo results, paired site windows or paired complete RNA FASTAs.',
              {'source_demo': text('Published result ID from the example index. Omit for uploads.', enum=list(links)),
               'mode': text('Site windows or complete RNA sequences.', enum=list(INPUT_FILES)),
               'species': text('Organism in the installed motif library.', enum=[row['value'] for row in motif_species]),
               'methods': methods, **{key: attachment(f'Motif input file for {key}.')
                                      for files in INPUT_FILES.values() for key in files}},
              [], 'POST', ROOT + '/motif', confirmation=True, invoke={'encoding': 'multipart', 'check_path': ROOT + '/motif/check'},
              job=job_contract(ROOT + '/tools/motif/jobs/{job_id}')),
        entry('run_blast', 'BLAST', 'Compare nucleotide FASTA query and target sequences and save local alignments.',
              {'query': fasta, 'target': fasta, 'task': text('BLAST search mode.', enum=list(BLAST_TASKS), default='blastn-short'),
               'evalue': dict(type='number', description='Maximum E-value.', minimum=1e-20, maximum=100, default=10)},
              ['query', 'target'], 'POST', '/api/tools/blast/jobs', confirmation=True,
              job=job_contract(ROOT + '/tools/blast/jobs/{job_id}')),
        entry('run_secondary_structure', 'Secondary structure', 'Fold and compare two RNA FASTA records.',
              {'query': fasta, 'target': fasta}, ['query', 'target'], 'POST', '/api/tools/secondary-structure/jobs', confirmation=True,
              job=job_contract(ROOT + '/tools/secondary-structure/jobs/{job_id}')),
        entry('jbrowse_search', 'JBrowse reference search', 'Find RNA references or genome features and open the selected region in Classic.',
              {'species': text('Species code.', enum=list(jbrowser_api.SPECIES)), 'q': text('Name or accession.', minLength=2, maxLength=120),
               'view': text('Reference view.', enum=['genome', 'rna'], default='genome')},
              ['species', 'q'], 'GET', ROOT + '/jbrowse'),
    ]
    examples = [{**fields(row, ('pipeline_id', 'label', 'job_id', 'species', 'assembly', 'sample_count', 'result_url', 'route', 'rna_candidates', 'site_candidates')),
                 'tool_inputs': {'run_motif': dict(source_demo=row['job_id'])} if row['job_id'] in links else {},
                 'status_path': f"{ROOT}/analyses/{row['job_id']}", 'summary_path': f"/api/jobs/{row['job_id']}/summary"}
                for row in demo if row['available']]
    return jsonify(version=1, capabilities=[workflow_entry(row, parameters.get(row['id'], {})) for row in workflows] + independent,
                   examples=examples)


@api.get('/template')
def describe_template():
    try:
        result = template(request.args['pipeline_id'], request.args['species'], request.args.get('example') == 'true')
    except (KeyError, ValueError) as error:
        return jsonify(error=str(error)), 400
    return jsonify(template=public_reference_content(fields(result, (*SAMPLE_FIELDS, 'sample_schema', 'input_format',
                                  'species', 'assembly', 'example_files', 'reference_source'))))


@api.get('/motif-examples')
def motif_examples():
    return jsonify(examples=[{'source_demo': ident, 'mode': mode, 'result_url': '/#/results?' + urlencode({'id': ident})}
                             for ident, mode in motif_linked_examples().items()])


@api.get('/jbrowse')
def jbrowse():
    species = request.args.get('species')
    result = invoke_native(jbrowser_api.annotation_search, species=species)
    return jsonify(matches=[{**row, 'url': '/#/jbrowser?' + urlencode(
        dict(species=species, view=request.args.get('view', 'genome'), location=row['location']))} for row in result['matches'][:8]])


@api.post('/motif/check')
def check_motif():
    values = request.get_json(silent=True) or {}
    try:
        if ident := values.get('source_demo'):
            mode = motif_linked_examples().get(ident)
            if not mode or values.get('mode', mode) != mode:
                raise ValueError('Choose a compatible published demo result.')
            native = motif_api.available_example(mode)
            import json
            species = json.loads((native / 'result.json').read_text())['species']
            if values.get('species', species) != species:
                raise ValueError('Use the demonstration species for these inputs.')
        else:
            mode = motif_api.checked_mode(values['mode'])
            if not all(values.get(key) for key in INPUT_FILES[mode] if key != 'annotations') or not values.get('species'):
                raise ValueError('Provide the paired input files and select a motif-library species.')
        motif_api.checked_methods(values.get('methods', list(METHODS)))
    except (KeyError, ValueError, TypeError) as error:
        return jsonify(error=str(error) if not isinstance(error, KeyError) else 'Select a Motif mode.'), 400
    return jsonify(ready=True)


@api.post('/motif')
def submit_motif():
    ident = request.form.get('source_demo')
    if ident:
        mode = motif_linked_examples().get(ident)
        record = analysis.job_record(ident) if mode else None
        if not (record and record.get('permanent') and record.get('state') == 'completed'
                and record['design'].get('sample_source') == 'literature-validation'
                and demo_job_id(record['design']['pipeline_id']) == ident):
            return jsonify(error='Select a published compatible workflow result.'), 400
        if request.files or request.form.get('mode', mode) != mode:
            return jsonify(error='Provide a compatible demo result or independent uploads.'), 400
        return motif_api.submit(source_mode=mode, source_job_id=ident)
    return motif_api.submit()


@api.post('/workflows/<pipeline_id>/prepare')
def prepare_workflow(pipeline_id):
    payload = request.get_json(silent=True) or {}
    try:
        species = payload['species']
        example = payload['mode'] == 'de-novo'
        result = template(pipeline_id, species, example=example)
        for key in ('project_name', 'experiment_name', 'analysis_parameters'):
            if key in payload:
                result[key] = ({**result['analysis_parameters'], **payload[key]} if key == 'analysis_parameters' else payload[key])
        if example:
            result.update(example_mode='de-novo', example_start='fastq')
            analysis.validate_design(result)
            analysis.validate_submission_format(result)
            from .workflow_selection import example_paths
            example_paths(result)
            return jsonify(ready=True)
        files = {}
        samples = []
        for slot, library in enumerate(payload['samples'], 1):
            row = dict(library, slot_id=slot)
            for mate in (1, 2):
                attachments = row.pop(f'read{mate}', [])
                if not isinstance(attachments, list) or not all(isinstance(value, str) for value in attachments):
                    raise ValueError('Each library read direction accepts a list of attachment IDs.')
                keys = [f's{slot}_r{mate}_{i}' for i in range(1, len(attachments) + 1)]
                files.update(zip(keys, attachments, strict=True))
                row[f'read{mate}_keys'] = keys
            if not row['read1_keys']:
                raise ValueError('Every library needs a Read 1 input.')
            row.update(file_key=row['read1_keys'][0], paired_end=bool(row['read2_keys']))
            samples.append(row)
        if not samples or len(files) > 300 or len(set(files.values())) != len(files):
            raise ValueError('Provide a nonempty sample design with distinct read files.')
        result.update(samples=samples, read_layout='paired_end' if any(row['paired_end'] for row in samples) else 'single_end')
        reference_fields = {}
        if payload.get('custom_reference') or payload.get('reference_bundle'):
            from .workflow_selection import _public_reference
            reference = _public_reference(pipeline_id, species)
            contract = reference.get('input_schema')
            if not contract or not payload.get('reference_bundle'):
                raise ValueError('Provide the workflow’s reference source bundle.')
            result.update(reference_source='custom', reference_input_schema=contract)
            reference_fields = {key: result[key] for key in ('pipeline_id', 'species', 'reference_input_schema')}
            files['reference_bundle'] = payload['reference_bundle']
        analysis.validate_design(result)
        analysis.validate_submission_format(result)
        return jsonify(design=result, file_map=files, session=fields(result, ('input_format', 'pipeline_id', 'species')),
                       reference_upload_fields=reference_fields,
                       reference_roles={'reference_bundle': 'reference_bundle'} if reference_fields else {})
    except (KeyError, TypeError, ValueError, FileNotFoundError) as error:
        return jsonify(error=str(error)), 400


@api.get('/analyses/<job_id>')
def workflow_status(job_id):
    record = analysis.authorized(job_id)
    return jsonify(fields(record, ('state', 'candidate_rows', 'expires_at', 'failure_stage')))


@api.post('/workflows/<pipeline_id>/runs')
def run_workflow(pipeline_id):
    """Delegate both input modes to the review and launch paths used by Classic."""
    payload = request.get_json(silent=True) or {}
    try:
        mode, species = payload['mode'], payload['species']
        if mode not in {'upload', 'de-novo'}:
            raise ValueError('Choose Upload or De novo.')
        if mode == 'upload':
            from .uploads import submit_staged
            design = payload['reviewed_design']
            if design.get('pipeline_id') != pipeline_id or design.get('species') != species:
                raise ValueError('The reviewed design differs from the requested workflow or species.')
            return submit_staged({'design': design, **fields(payload, ('upload_id', 'review_id', 'file_map', 'notification_email'))})
        design = template(pipeline_id, species, example=True)
        for key in SAMPLE_FIELDS:
            if key in payload:
                design[key] = ({**design.get(key, {}), **payload[key]} if key == 'analysis_parameters' else payload[key])
        email = analysis.validate_recipient(payload.get('notification_email'))
        design.update(example_mode='de-novo', example_start='fastq')
        analysis.validate_design(design)
        analysis.validate_submission_format(design)
        from .workflow_selection import example_paths
        paths = example_paths(design)
        analysis.validate_files(design, paths, deep=False)
        file_meta = {key: dict(sha256=None, validation='pending', bytes=Path(path).stat().st_size, source='example')
                     for key, path in paths.items()}
        return analysis.launch(design, paths, file_meta, notification_email=email)
    except (KeyError, TypeError, ValueError, FileNotFoundError, PermissionError) as error:
        return jsonify(error=str(error)), 400


def workflow_summary(job_id):
    from .result_alignment import public_qc_rows
    from .effect_size import evidence_effect
    import csv
    from itertools import islice

    job = analysis.authorized(job_id)
    directory = analysis.job_dir(job_id)
    design = job['design']
    code = design.get('pipeline_id')
    limit = min(max(request.args.get('limit', 6, type=int), 1), 12)
    if job['state'] != 'completed':
        return jsonify(job_id=job_id, state=job['state']), 409
    result = directory / 'analysis/result'
    candidates = []
    if (result / 'candidates.tsv').is_file():
        with (result / 'candidates.tsv').open(encoding='utf-8-sig', newline='') as file:
            mapped = {}
            for row in islice(csv.DictReader(file, delimiter='\t'), limit):
                mapped[row.get('candidate_id')] = len(candidates)
                candidates.append(fields(row, ('rna_id', 'rna_name', 'description', 'rna_type', 'locus', 'evidence_level')))
        from .cell21_statistics import evidence_path
        evidence_file = evidence_path(directory, design)
        if mapped and evidence_file.is_file():
            with evidence_file.open(encoding='utf-8-sig', newline='') as file:
                for row in csv.DictReader(file, delimiter='\t'):
                    if row.get('candidate_id') not in mapped:
                        continue
                    candidate = candidates[mapped.pop(row['candidate_id'])]
                    effect, _ = evidence_effect(row)
                    candidate.update(fields(row, ('comparison', 'p_value', 'fdr', 'evidence_state', 'rpm', 'count')))
                    if effect is not None:
                        candidate['log2_fold_change'] = effect
                    if not mapped:
                        break
    names = ('samples.tsv', 'alignment.tsv', 'qc.tsv', 'candidates.tsv', 'evidence.tsv', 'signals.tsv',
             'candidate-annotations.json', 'rna-distribution.json', 'native-results.tar.gz')
    label = workflow_name(code) if code else design.get('project_name')
    return jsonify(public_reference_content(dict(kind='analysis', job_id=job_id, state=job['state'], title=label,
        design=fields(design, ('pipeline_id', 'species', 'assembly', 'method', 'experiment_name')),
        parameters=job.get('analysis_parameters', design.get('analysis_parameters', {})), candidate_rows=job.get('candidate_rows'),
        candidate_order='Saved result order', candidates=candidates, qc=(public_qc_rows(directory) or [])[:12],
        files=[name for name in names if (result / name).is_file()], result_url='/#/results?' + urlencode({'id': job_id}))))


@api.get('/tools/<tool>/jobs/<ident>')
@api.get('/tools/<tool>/jobs/<ident>/summary')
def tool_job(tool, ident):
    module = {'motif': motif_api, 'blast': blast_api, 'secondary-structure': secondary_api}.get(tool)
    if not module:
        abort(404)
    directory, state = module.job(ident)
    payload = fields(state, ('job_id', 'state', 'stage', 'expires_at', 'summary'))
    if not request.path.endswith('/summary') or state['state'] != 'completed':
        return jsonify(payload)
    import json
    result = json.loads((directory / 'result.json').read_text())
    payload.update(kind=tool, result_url=f'/#/{tool}?' + urlencode({'id': ident}),
                   files=sorted(path.name for path in directory.iterdir()
                                if path.is_file() and path.suffix in {'.tsv', '.fasta'} and not path.name.startswith('alignments.raw'))[:28])
    if tool == 'motif':
        payload.update(fields(result, ('mode', 'species', 'summary', 'parameters')))
        payload.update(source_demo=state.get('source_job_id'), motifs={})
        for method in state['methods']:
            rows = result[method]
            payload['motifs'][method] = dict(tested=len(rows), significant=sum(bool(row.get('significant')) for row in rows),
                top=[fields(row, ('consensus', 'rbp', 'width', 'p_value', 'adjusted_p', 'e_value', 'q_value',
                                  'bonferroni_p', 'positive_hits', 'control_hits', 'significant')) for row in rows[:6]])
    elif tool == 'blast':
        payload.update(fields(result, ('summary', 'settings')))
        payload['top_hits'] = [fields(row, ('query_id', 'target_id', 'identity', 'length', 'evalue', 'bitscore',
                                             'query_coverage', 'strand')) for row in result['hsps'][:6]]
    else:
        for key in ('query', 'target'):
            row = result.get(key) or {}
            payload[key] = dict(**fields(row, ('id', 'mfe_kcal_mol')), length=len(row.get('sequence', '')),
                                structure_preview=row.get('structure', '')[:180])
        payload['distances'] = result.get('distances', [])[:6]
    return jsonify(public_reference_content(payload))
