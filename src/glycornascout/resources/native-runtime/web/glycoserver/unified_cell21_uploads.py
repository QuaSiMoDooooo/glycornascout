# Purpose: Rebuild the native Cell21 cascade and direct projections using uploaded unified sources only
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-12-15
"""The complete source auditor and native 2.4.4 indexes share one explicit contract."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import pysam

from .reference_cell21 import (OPTIONAL, REQUIRED, PAPERLIKE_REQUIRED, PAPERLIKE_REVISION,
                               PAPERLIKE_SCHEMA, audit, audit_paperlike)

SNAPSHOT = 'unified-2026-11-07-v1'
HUMAN_FILTERS = ('DV', 'ZV', 'HCV_JFH1', 'retroviral')
COMPONENTS = ('1', '2', '3', '4', 'rev.1', 'rev.2')
OPTIONAL_HUMAN_PROJECTIONS = OPTIONAL


def roles(species):
    return REQUIRED | ({role + '_fasta' for role in HUMAN_FILTERS} | {'retroviral_metadata'}
                       if species == 'human' else set())


def allowed_roles(species):
    return roles(species) | (OPTIONAL_HUMAN_PROJECTIONS if species == 'human' else set())


def paperlike_roles():
    return PAPERLIKE_REQUIRED | {role + '_fasta' for role in HUMAN_FILTERS} | {'retroviral_metadata'}


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def sources(reference, manifest):
    """Validate all source roles, paths and bytes before any native command."""
    reference = Path(reference).resolve()
    if (manifest.get('pipeline_id') != 'cell21' or manifest.get('reference_snapshot') != SNAPSHOT
            or not isinstance(manifest.get('species'), str) or not manifest['species']
            or not isinstance(manifest.get('assembly'), str) or not manifest['assembly'].strip()):
        raise ValueError('Select an explicitly identified unified Cell21 source bundle')
    from .reference_contracts import reference_schema
    selected_schema = reference_schema(
        manifest.get('pipeline_id'), manifest.get('species'),
        manifest.get('reference_revision'), manifest.get('reference_schema'))
    paperlike = selected_schema == PAPERLIKE_SCHEMA
    paths, names = {}, set()
    for row in manifest['files']:
        name, role = row['path'], row['role']
        if (not isinstance(name, str) or '\\' in name or Path(name).is_absolute()
                or any(part in {'', '.', '..'} for part in name.split('/'))
                or role in paths or name.casefold() in names
                or not re.fullmatch('[0-9a-f]{64}', row.get('sha256', ''))):
            raise ValueError('Cell21 source manifest has unsafe or duplicate paths/roles/checksums')
        path = reference / name
        if not path.resolve().is_relative_to(reference) or not path.is_file() or sha(path) != row['sha256']:
            raise ValueError('Uploaded Cell21 source is missing, changed or outside the bundle: ' + role)
        paths[role] = path
        names.add(name.casefold())
    required = paperlike_roles() if paperlike else roles(manifest['species'])
    allowed = paperlike_roles() if paperlike else allowed_roles(manifest['species'])
    selected = set(paths)
    if not required <= selected <= allowed:
        raise ValueError('Unified Cell21 requires its complete RNA/source/annotation contract')
    return paths


def tool(config, environment):
    value = config.get('tools', {}).get('cell21_bowtie2_build')
    if not value:
        raise ValueError('Configure the native Cell21 Bowtie2 2.4.4 index builder explicitly')
    executable = Path(value).resolve()
    files = {name: executable.with_name(name) for name in ('bowtie2-build', 'bowtie2-build-s', 'bowtie2-build-l')}
    if executable.name != 'bowtie2-build' or any(not path.is_file() for path in files.values()):
        raise ValueError('The configured Cell21 index builder lacks its native companion executables')
    version = subprocess.check_output([str(executable), '--version'], text=True, env=environment).splitlines()[0]
    if 'version 2.4.4' not in version:
        raise ValueError('Cell21 requires native Bowtie2 2.4.4 for uploaded reference indexes')
    return executable, dict(version=version, path=str(executable),
                            sha256={name: sha(path) for name, path in files.items()})


def build_reference(reference, manifest, config, threads=4):
    """Produce a task-local native resolver; preserve all source annotations and aliases."""
    if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
        raise ValueError('Cell21 index construction requires positive integer threads')
    reference = Path(reference).resolve()
    from .reference_contracts import reference_schema
    selected_schema = reference_schema(
        manifest.get('pipeline_id'), manifest.get('species'),
        manifest.get('reference_revision'), manifest.get('reference_schema'))
    if selected_schema == PAPERLIKE_SCHEMA:
        manifest = dict(manifest, reference_revision=PAPERLIKE_REVISION,
                        reference_schema=PAPERLIKE_SCHEMA)
    supplied = sources(reference, manifest)
    expected = {row['role']: row['sha256'] for row in manifest['files']}
    environment = dict(os.environ)
    environment['PATH'] = str(Path(config['environment_prefix']) / 'bin') + os.pathsep + environment.get('PATH', '')
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        environment[name] = '1'
    executable, software = tool(config, environment)
    built = reference / 'built'
    if built.exists():
        raise ValueError('Cell21 build output already exists; inspect the preserved build before retrying')
    built.mkdir()
    commands, selected = [], {}
    def run(arguments):
        command = list(map(str, arguments))
        commands.append(command)
        with (built / 'commands.log').open('a', encoding='utf-8') as log:
            log.write(json.dumps(command) + '\n')
            log.flush()
            subprocess.run(command, check=True, env=environment, cwd=built, stdout=log, stderr=log)
    for role, path in supplied.items():
        if path.name.endswith('.gz'):
            extension = '.fa' if role.endswith('_fasta') or role == 'genome' else '.bed' if role in {
                'annotation', 'compatible_annotation'} else '.tsv'
            target = built / (role + extension)
            with gzip.open(path, 'rb') as source, target.open('wb') as destination:
                shutil.copyfileobj(source, destination, 8 * 1024 * 1024)
            selected[role] = target
        else:
            selected[role] = path
    # The FAI is always derived beside a job-local file, never beside a Prepared source.
    genome = built / 'genome.fa'
    if selected['genome'] != genome:
        genome.hardlink_to(selected['genome'])
        selected['genome'] = genome
    run(['samtools', 'faidx', genome])
    with pysam.FastaFile(str(genome)) as fasta:
        lengths = dict(zip(fasta.references, fasta.lengths))
        report = (audit_paperlike(selected, manifest['species'], lengths, fasta.fetch)
                  if manifest.get('reference_schema') == PAPERLIKE_SCHEMA
                  else audit(selected, manifest['species'], lengths, fasta.fetch))
    report['annotation_sha256'] = {role: expected[role] for role in supplied if role != 'genome'}
    report['reference_snapshot'] = SNAPSHOT
    report['reference_revision'] = manifest.get('reference_revision')
    report['reference_schema'] = manifest.get('reference_schema')
    (built / 'library-integrity.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    for role, checksum in manifest.get('annotation_integrity', {}).get('annotation_sha256', {}).items():
        if report['annotation_sha256'].get(role) != checksum:
            raise ValueError('Cell21 annotation audit differs from its uploaded manifest: ' + role)
    assets = dict(selected)
    assets['genome_fasta'] = assets.pop('genome')
    assets['genome_fai'] = Path(str(genome) + '.fai')
    order = ['DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome'] if manifest['species'] == 'human' else ['repeat', 'trna', 'genome']
    for role in order:
        source = genome if role == 'genome' else selected[role + '_fasta']
        prefix = built / 'indexes' / role / role
        prefix.parent.mkdir(parents=True)
        run([executable, '--threads', threads, source, prefix])
        if not any(all((path := Path(str(prefix) + '.' + part + suffix)).is_file()
                       and path.stat().st_size for part in COMPONENTS) for suffix in ('.bt2', '.bt2l')):
            raise ValueError('Cell21 native index components are incomplete: ' + role)
        assets[role] = prefix
    relative = {role: str(path.relative_to(reference)) for role, path in assets.items()}
    bundle = dict(species=manifest['species'], assembly=manifest['assembly'], genome_mask=False,
        cascade=[dict(name=role, fasta=str((genome if role == 'genome' else selected[role + '_fasta']).relative_to(reference)),
                      bowtie2_index=relative[role]) for role in order],
        annotation_bed12=relative['annotation'], annotation_genome_compatible_bed12=relative['compatible_annotation'],
        annotation_metadata=relative['metadata'], reference_loci=relative['reference_loci'],
        reference_catalog=relative['reference_catalog'], viral_layers=list(HUMAN_FILTERS) if manifest['species'] == 'human' else [],
        reference_snapshot=SNAPSHOT, reference_revision=manifest.get('reference_revision'),
        reference_variant=manifest.get('reference_revision'), reference_schema=manifest.get('reference_schema'),
        repeat_segments=relative.get('repeat_segments'), trna_sequences=relative.get('trna_sequences'),
        path_resolution='relative_to_bundle_directory')
    folder = reference / 'main/config'
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'bundle.json').write_text(json.dumps(bundle, indent=2) + '\n', encoding='utf-8')
    if any(sha(path) != expected[role] for role, path in supplied.items()):
        raise ValueError('Uploaded Cell21 source changed during native index construction')
    if tool(config, environment)[1] != software:
        raise ValueError('Native Cell21 index software changed during construction')
    audit_summary = dict(version=('cell21-paperlike-source-v1' if manifest.get('reference_schema') == PAPERLIKE_SCHEMA
                                  else 'unified-cell21-source-v1'), scope=report['scope'], status='passed',
        annotation_units=report['full_rna_sequences'], with_genomic_annotation=report['with_direct_genomic_annotation'],
        without_genomic_annotation=report['without_direct_genomic_annotation'],
        records_with_alternate_names=report['records_with_alternate_sources'],
        reason_counts=report['reason_counts'], annotation_sha256=report['annotation_sha256'])
    result = dict(pipeline_id='cell21', species=manifest['species'], reference_snapshot=SNAPSHOT,
                  reference_revision=manifest.get('reference_revision'), reference_variant=manifest.get('reference_revision'),
                  reference_schema=manifest.get('reference_schema'),
                  commands=commands, software=software, annotation_integrity=audit_summary,
                  inputs={role: dict(path=str(path.relative_to(reference)), sha256=expected[role]) for role, path in supplied.items()},
                  assets=relative, status='completed', projection_policy='supplied_same_assembly_direct_source_map')
    (built / 'build-report.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    (reference / 'web-assets.json').write_text(json.dumps(dict(pipeline_id='cell21', species=manifest['species'],
        reference_snapshot=SNAPSHOT, reference_revision=manifest.get('reference_revision'),
        reference_variant=manifest.get('reference_revision'), reference_schema=manifest.get('reference_schema'),
        assets=relative), indent=2) + '\n', encoding='utf-8')
    return result
