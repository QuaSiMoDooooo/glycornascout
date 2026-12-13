#!/usr/bin/env python3
# Purpose: Build immutable seven-species AnalChem references from pinned complete Ensembl, Rfam and miRBase sources
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Keep native BLAST/miRDeep methods; exclude author hit lists from new references."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

MAIN = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(MAIN/'src'))
import analchem_reference as model

_spec = importlib.util.spec_from_file_location('analchem_reference_dependencies', Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(builder)
REVISION = model.REVISION
FILES = {'blast_fasta': 'blast-target.fa', 'blast_metadata': 'blast-metadata.tsv',
         'rna_coordinates': 'rna-coordinates.tsv', 'mature': 'mature.fa', 'hairpin': 'hairpin.fa'}


def index_sequences(path):
    result = {}
    for header, sequence in model.fasta(path):
        identity = header.split()[0].removeprefix('lcl|')
        if identity in result:
            raise ValueError('Native source/index contains duplicate sequence IDs: '+identity)
        result[identity] = sequence
    return result


def verified_files(folder, names):
    report = json.loads((folder/'complete.json').read_text())
    result = {}
    for name in names:
        path = folder/name
        item = report['artifacts'][name]
        if path.stat().st_size != item['bytes'] or builder.ensembl.digest(path) != item['sha256']:
            raise ValueError('Frozen full-library source changed: '+str(path))
        result[name] = item['sha256']
    return report, result


def shared_sources(stage):
    common = stage/'result/common/rfam'
    library = common/'library-v2'
    origin = common/'direct-origin-v1'
    left, lh = verified_files(library, ['library.sqlite'])
    right, rh = verified_files(origin, ['origins.sqlite'])
    if (left['identity']['release'] != '15.1' or right['identity']['release'] != '15.1'
            or left['counts']['source_records'] != right['counts']['records']):
        raise ValueError('Rfam complete sequence/origin catalog scopes differ')
    if right['identity']['inputs']['library_sha256'] != lh['library.sqlite']:
        raise ValueError('Rfam origin catalog was built against a different sequence library')
    return dict(library=library/'library.sqlite', origins=origin/'origins.sqlite',
                sha256=dict(library=lh['library.sqlite'], origins=rh['origins.sqlite']))


def build_library(spec, stage, shared, config):
    common = stage/'result/common'
    ensembl = common/'ensembl/complete-v2'/spec['species']
    mirbase = common/'mirbase/direct-v1'/spec['species']
    er, eh = verified_files(ensembl, ['ncrna.fa', 'annotation_supplement.fa', 'rna_coordinates.tsv'])
    mr, mh = verified_files(mirbase, ['mature.fa', 'hairpin.fa', 'rna_coordinates.tsv', 'rna_catalog.tsv'])
    if er['species'] != spec['species'] or er['assembly_accession'] != spec['assembly_accession'] or mr['species'] != spec['species']:
        raise ValueError('Selected species/assembly differs from prepared complete sources')
    tools = {name: Path(config['environment_prefix'])/'bin'/name for name in ('makeblastdb', 'blastdbcmd', 'bowtie-build', 'bowtie-inspect')}
    identity = dict(reference_snapshot=builder.SNAPSHOT, reference_revision=REVISION, species=spec['species'],
        assembly=spec['assembly'], assembly_accession=spec['assembly_accession'], species_spec=spec,
        database_releases=dict(Ensembl=spec['release'],Rfam='15.1',miRBase='23.1'),
        policy=model.POLICY, sources=dict(ensembl=eh, mirbase=mh, rfam=shared['sha256']),
        scripts={p.name: builder.ensembl.digest(p) for p in (Path(__file__), Path(model.__file__),
            Path(builder.__file__),Path(builder.ensembl.__file__),Path(sys.modules['reference_model'].__file__))},
        tools={name: dict(path=str(p), sha256=builder.ensembl.digest(p.resolve())) for name, p in tools.items()})
    root = common/'analchem'/REVISION/spec['species']
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return root, builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete AnalChem reference requires inspection: '+str(root))
        temporary = Path(tempfile.mkdtemp(prefix=spec['species']+'-', dir=root.parent))
        records = model.ensembl_records(ensembl, spec)
        records.extend(model.rfam_records(shared['library'], shared['origins'], spec))
        source = temporary/'sources'
        counts = model.write_library(source, records, mirbase)
        for role in ('mature', 'hairpin'):
            builder.link_file(mirbase/(role+'.fa'), source/(role+'.fa'))
        indexes = temporary/'indexes'
        indexes.mkdir()
        env = dict(os.environ, PATH=config['environment_prefix']+'/bin:'+os.environ.get('PATH', ''),
                   OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
        commands = []
        def execute(command, name):
            commands.append([str(x) for x in command])
            with (temporary/(name+'.log')).open('w') as log:
                subprocess.run(command, check=True, env=env, stdout=log, stderr=log)
        execute([str(tools['makeblastdb']), '-in', str(source/'blast-target.fa'), '-dbtype', 'nucl', '-out', str(indexes/'blast-target')], 'makeblastdb')
        export = temporary/'index-probe.fa'
        with export.open('w') as out:
            subprocess.run([str(tools['blastdbcmd']), '-db', str(indexes/'blast-target'), '-entry', 'all', '-outfmt', '%f'], check=True, env=env, stdout=out)
        expected = index_sequences(source/'blast-target.fa')
        actual = index_sequences(export)
        if actual != expected:
            raise ValueError('Native BLAST index does not retain the complete target sequence/ID library')
        if (source/'hairpin.fa').stat().st_size:
            execute([str(tools['bowtie-build']), str(source/'hairpin.fa'), str(indexes/'mirna-precursor')], 'bowtie-build')
            with (temporary/'hairpin-index-probe.fa').open('w') as out:
                subprocess.run([str(tools['bowtie-inspect']), str(indexes/'mirna-precursor')], check=True, env=env, stdout=out)
            if index_sequences(temporary/'hairpin-index-probe.fa') != index_sequences(source/'hairpin.fa'):
                raise ValueError('Native hairpin index differs from the complete selected miRBase source')
        elif spec.get('mirbase_prefix'):
            raise ValueError('A selected miRBase species has an empty hairpin library')
        report = dict(status='whole_library_and_native_indexes_built_not_fastq_acceptance', identity=identity,
            counts=counts, commands=commands, completed_at=datetime.now(timezone.utc).isoformat(), artifacts=builder.artifacts(temporary))
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n')
        temporary.rename(root)
        print(json.dumps(dict(species=spec['species'], counts=counts, path=str(root))), flush=True)
        return root, report


def publish(pid, species, stage, common, report):
    identity = dict(reference_snapshot=builder.SNAPSHOT, reference_revision=REVISION, pipeline_id=pid,
        species=species, assembly=report['identity']['assembly'], source_library=report['identity'])
    root = stage/'result/workflows'/pid/REVISION/species
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete workflow package requires inspection: '+str(root))
        temporary = Path(tempfile.mkdtemp(prefix=species+'-', dir=root.parent))
        for name in report['artifacts']:
            builder.link_file(common/name, temporary/name)
        roles = {role: 'sources/'+name for role, name in FILES.items()}
        assets = dict(blast='indexes/blast-target', blast_metadata=roles['blast_metadata'],
            mature=roles['mature'], hairpin=roles['hairpin'], rna_coordinates=roles['rna_coordinates'])
        (temporary/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,
            pipeline_id=pid, species=species, assets=assets), indent=2)+'\n')
        (temporary/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,
            pipeline_id=pid, species=species, files=[dict(role=role, path=path,
            sha256=report['artifacts'][path]['sha256']) for role, path in roles.items()]), indent=2)+'\n')
        result = dict(status='reference_built_not_workflow_execution_accepted', identity=identity,
            artifacts=builder.artifacts(temporary), completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(result, indent=2)+'\n')
        temporary.rename(root)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', action='append', required=True)
    parser.add_argument('--workflow', choices=['spcgrna', 'tnorna'], action='append', required=True)
    args = parser.parse_args()
    specs = {r['species']: r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']}
    if set(args.species)-set(specs) or len(args.species) != len(set(args.species)):
        parser.error('Choose distinct configured core species')
    stage = Path(__file__).resolve().parents[1]
    root = MAIN.parents[1]
    workflows = {r['pipeline_id']: r for r in json.loads((root/'03-workflow-templates/main/config/workflows.json').read_text())['workflows']}
    shared = shared_sources(stage)
    for species in args.species:
        common, report = build_library(specs[species], stage, shared, workflows[args.workflow[0]]['legacy_config'])
        for pid in args.workflow:
            publish(pid, species, stage, common, report)


if __name__ == '__main__':
    main()
