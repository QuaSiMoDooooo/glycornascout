"""Build a copyable native-workflow reproduction command for a completed job."""
from __future__ import annotations

import os
import shlex
from pathlib import Path

import yaml

from .literature import BINDINGS, PARAMETERS, effective
from .parameter_contract import parameter_report, parameter_specs
from .workflow_identity import IDENTITIES, workflow_name


def _example_directory(runtime, job_id, store):
    """Resolve the public example using its saved generation receipt."""
    from .result_locations import resolve_directory

    job = store.get(job_id)
    identity = IDENTITIES.get((job or {}).get('design', {}).get('pipeline_id'), {})
    if not job or identity.get('demo_id') != job_id or not job.get('demo_generation'):
        raise ValueError('A saved generation for this public example is unavailable.')
    return resolve_directory(runtime, job_id, job)


def _directory_argument(job, directory, environment, lines):
    if not job.get('demo_generation'):
        return shlex.quote(str(directory.resolve()))
    server = Path(__file__).resolve().parents[1]
    python = str(Path(environment) / 'bin/python') if environment else 'python'
    command = shlex.join([python, '-m', 'glycoserver.reproduction', job['_id'], str(directory.parent.parent)])
    lines.extend([f'cd {shlex.quote(str(server))} || exit 1',
                  f'job_directory="$({command})" || exit 1'])
    return '"$job_directory"'


def payload(job, directory):
    """Return the effective parameters, source bindings and native command."""
    design = job['design']
    pid = design.get('pipeline_id')
    if not pid:
        return {'available': False, 'reason': 'Reproduction code is available for native literature workflows.'}
    directory = Path(directory)
    config_path = directory / 'config.yaml'
    if not config_path.is_file():
        return {'available': False, 'reason': 'The retained job configuration is no longer available.'}

    configuration = job.get('configuration') or {}
    values = configuration.get('analysis_parameters') or effective(design)
    specs = parameter_specs(PARAMETERS).get(pid, {})
    scoops = pid == 'scoops' and (directory/'analysis/native/cohort/csrna/normalization.json').is_file()
    if scoops:
        from .sample_schema import scoops_parameters
        values = scoops_parameters(values)
    name = workflow_name(pid) if pid in IDENTITIES else design.get('reference', pid)
    quick = (design.get('sample_source') == 'literature-validation' and
             design.get('example_mode', 'quick-demo') == 'quick-demo')
    lines = [f'# GlycoRNAScout reproduction — {name}', f"# Job: {job['_id']}"]
    if not job.get('permanent') and job.get('expires_at'):
        lines.append(f"# Expires: {job['expires_at']}")
    lines.append('# Effective parameters')
    for label, value in parameter_report(pid, design, values, specs, within_group_scoops=scoops):
        lines.append(f"#   {label}: {value}")

    cfg = yaml.safe_load(config_path.read_text(encoding='utf-8'))
    environment = cfg.get('environment_prefix', '')
    if scoops:
        python = str(Path(environment) / 'bin/python') if environment else 'python'
        lines.extend(['', '# Calculate SCOOPS vs Input within each group from the saved transcript counts.'])
        if not job.get('demo_generation'):
            lines.append(f'cd {shlex.quote(str(Path(__file__).resolve().parents[1]))} || exit 1')
        directory_argument = _directory_argument(job, directory, environment, lines)
        lines.extend([
            f"{shlex.quote(python)} - {directory_argument} <<'PY'",
            'import sys', 'from pathlib import Path', 'import yaml',
            'from glycoserver.literature_results import scoops_comparisons',
            'from glycoserver.rna_types import candidate_selector',
            'job = Path(sys.argv[1])',
            'config = yaml.safe_load((job / "config.yaml").read_text())',
            'design = config["web_design"]',
            '_, candidates, _ = scoops_comparisons(job / "analysis/native/cohort", design,',
            '    design["analysis_parameters"], candidate_selector(job, design))',
            'candidates.to_csv(sys.stdout, sep="\\t", index=False)', 'PY',
        ])
        return {'available': True, 'quick_demo': quick, 'code': '\n'.join(lines), 'notes': []}

    bindings = []
    for name, value in (values.items() if pid not in {'surface', 'scoops'} else ()):
        spec = specs.get(name)
        if not spec:
            continue
        for filename, old, new in BINDINGS.get((pid, name), []):
            line = old if value == spec['default'] else new.replace('{v}', str(value))
            shown = ('native-source/' + filename[7:]) if filename.startswith('source:') else ('native-template/main/' + filename)
            bindings.append(f"#   {spec['label']} -> {shown}: {line}")
    if bindings:
        lines.append("# Parameter bindings in the native source")
        lines.extend(bindings)

    lines.append("")
    if quick:
        lines.extend([
            "# This demo reused validated preprocessing, alignment and cohort outputs.",
            "# The command below reruns the native workflow from the same FASTQ inputs.",
        ])
    if environment:
        lines.append(f"export PATH={shlex.quote(str(Path(environment) / 'bin'))}:$PATH")
    lines.append("export PYTHONDONTWRITEBYTECODE=1")
    directory_argument = _directory_argument(job, directory, environment, lines)
    lines.append(f'cd {directory_argument} || exit 1')
    command = None if job.get('demo_generation') else job.get('command')
    if isinstance(command, list) and command and command[0] != 'quick-demo':
        lines.append(shlex.join(command))
    elif isinstance(command, str) and command:
        lines.append(command)
    else:
        snakemake = str(Path(environment) / 'bin/snakemake') if environment else 'snakemake'
        cores = os.environ.get('GLYCO_JOB_CORES', '32')
        lines.extend([
            f"{shlex.quote(snakemake)} -s native-template/main/Snakefile \\",
            "  --configfile config.yaml \\",
            f"  --cores {cores} --resources mem_mb=128000 \\",
            "  --rerun-incomplete --quiet progress",
        ])

    notes = []
    notes.append('The command writes to analysis/native inside the job directory. '
                 'Copy the directory and update samples/output in config.yaml if you need to keep the saved result.')
    if job.get('demo_generation'):
        notes.append('Run this code on the WebServer host to resolve the saved configuration for this example.')
    else:
        notes.append('Paths are valid while this job is retained.')
    return {'available': True, 'quick_demo': quick, 'code': '\n'.join(lines), 'notes': notes}


def main():
    import argparse

    from .store import JobStore

    parser = argparse.ArgumentParser(description='Find the saved configuration directory for a published example.')
    parser.add_argument('example_id')
    parser.add_argument('runtime', type=Path)
    args = parser.parse_args()
    store = JobStore(os.environ.get('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                     os.environ.get('GLYCO_MONGO_DB', 'glycorna_webserver'),
                     initialize_email_indexes=False)
    try:
        print(_example_directory(args.runtime, args.example_id, store))
    except (OSError, TypeError, ValueError) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
