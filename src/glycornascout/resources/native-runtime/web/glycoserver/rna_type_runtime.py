# Purpose: Apply task-local RNA type selection without changing native backgrounds
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-27
"""Copied into a task; depends only on the standard library and native executables."""
from __future__ import annotations

import csv
from functools import lru_cache
import gzip
import json
import os
from pathlib import Path
import re
import subprocess


@lru_cache(maxsize=1)
def policy():
    path = Path(__file__).with_name('rna-type-selection.json')
    return json.loads(path.read_text()) if path.is_file() else {'all_types': True}


def allowed(value):
    settings = policy()
    return settings['all_types'] or value in settings['target_rna_types']


def table(path, *, header=True, delimiter='\t'):
    csv.field_size_limit(2**30)
    with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt') as stream:
        yield from (csv.DictReader(stream, delimiter=delimiter) if header else csv.reader(stream, delimiter=delimiter))


def identity_types(pid, assets):
    """Native type strings and identities; no sequence-level reclassification."""
    result = {}
    def add(identity, kind):
        result.setdefault(identity, set()).add(kind)
    if pid in {'surface', 'merr'}:
        path = assets['gtf']
        with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt') as stream:
            for line in stream:
                if line.startswith('#'):
                    continue
                fields = line.rstrip().split('\t')
                if len(fields) != 9:
                    continue
                attrs = dict(re.findall(r'(\S+) "([^"]*)"', fields[8]))
                if attrs.get('gene_id'):
                    add(attrs['gene_id'], attrs.get('gene_biotype') or attrs.get('gene_type') or 'unknown')
    elif pid in {'amour', 'scoops'}:
        for row in table(assets['tx2type'], header=False):
            add(row[0], row[1])
    elif pid == 'ont':
        for row in table(assets['tx2gene']):
            add(row['transcript_id'], row['transcript_type'])
    elif pid == 'rpal':
        for row in table(assets['transcript_family'], delimiter=','):
            add(row['transcript_id'], row['biotype'])
    elif pid == 'vegf':
        for row in table(assets['transcripts_metadata']):
            add(row['transcript_id'], row['type'])
    elif pid == 'ev':
        for row in table(assets['feature_map']):
            kind = row['feature_class']
            for identity in (row['feature_id'], 'miRNA:'+row['display_name'] if kind == 'miRNA'
                             else 'rnacentral:'+kind+'|'+row['display_name']):
                add(identity, kind)
        if 'feature_gene_map' in assets:
            for row in table(assets['feature_gene_map']):
                # Human native aggregation combines feature counts into genes.
                gene = row.get('gene_id')
                feature = row.get('feature_id')
                if gene and feature in result:
                    for kind in result[feature].copy():
                        add('gene:'+gene, kind)
    return result


def selected_ids(pid, assets):
    return {identity for identity, kinds in identity_types(pid, assets).items() if any(allowed(k) for k in kinds)}


def write_fasta(source, target, keep):
    """Copy original records verbatim, preserving IDs, order and representatives."""
    count = 0
    with open(source) as inp, open(target, 'w') as out:
        emit = False
        for line in inp:
            if line.startswith('>'):
                emit = line[1:].split()[0] in keep
                count += emit
            if emit:
                out.write(line)
    return count


def filter_assets(pid, assets):
    settings = policy()
    if settings['all_types'] or pid in {'surface', 'merr', 'ev', 'scoops'}:
        return assets
    import fcntl
    root = Path(settings['directory'])
    root.mkdir(parents=True, exist_ok=True)
    with (root/'selection.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        receipt = root/'assets.json'
        if receipt.is_file():
            return json.loads(receipt.read_text())
        # Source roles supplement (never replace) the native resolved asset paths.
        assets = dict(settings['sources'], **assets)
        selected = dict(assets)
        env = os.environ.copy()
        env['PATH'] = str(Path(settings['environment_prefix'])/'bin')+os.pathsep+env.get('PATH', '')
        env['LD_LIBRARY_PATH'] = str(Path(settings['environment_prefix'])/'lib')+os.pathsep+env.get('LD_LIBRARY_PATH', '')
        def build(command):
            with (root/'commands.log').open('a') as log:
                log.write(json.dumps(list(map(str, command)))+'\n'); log.flush()
                subprocess.run(list(map(str, command)), env=env, stdout=log, stderr=log, check=True)
        def reference(fasta_role, index_role, keep, method):
            path = root/(fasta_role+'.fa')
            n = write_fasta(assets[fasta_role], path, keep)
            selected[fasta_role] = str(path)
            prefix = root/index_role
            if not n:
                selected.pop(index_role, None)
                return
            if method == 'bowtie2':
                build(['bowtie2-build', '--threads', str(settings['threads']), path, prefix])
            elif method == 'kallisto':
                build([settings['tools']['kallisto'], 'index', '-i', prefix, path])
            elif method == 'minimap2':
                build(['minimap2', '-d', prefix, path])
            elif method == 'blast':
                build(['makeblastdb', '-in', path, '-dbtype', 'nucl', '-out', prefix])
            selected[index_role] = str(prefix)
        if pid == 'cell21':
            # Catalog includes unlocated sequences; BED must never gate admission.
            catalog = Path(settings['reference_catalog'])
            rows = list(table(catalog))
            for branch in ('repeat', 'trna'):
                keep = {r['reference_id'] for r in rows if r['branch'] == branch and allowed(r['rna_type'])}
                reference(branch+'_fasta', branch, keep, 'bowtie2')
        elif pid == 'cell24':
            keep = {r['reference_id'] for r in table(assets['ncrna_metadata']) if allowed(r['type'])}
            reference('ncrna_fasta', 'ncrna', keep, 'bowtie2')
        elif pid in {'amour', 'ont', 'rpal', 'vegf'}:
            keep = selected_ids(pid, assets)
            index = {'amour': 'kallisto', 'ont': 'transcript_index', 'rpal': 'bowtie2', 'vegf': 'bowtie2'}[pid]
            reference('transcripts', index, keep, {'amour': 'kallisto', 'ont': 'minimap2'}.get(pid, 'bowtie2'))
        elif pid in {'spcgrna', 'tnorna'}:
            keep = {r['subject_id'] for r in table(assets['blast_metadata']) if allowed(r['rna_class'])}
            reference('blast_fasta', 'blast', keep, 'blast')
            if not allowed('miRNA'):
                for role in ('mature', 'hairpin'):
                    path = root/(role+'.fa'); path.touch(); selected[role] = str(path)
        partial = receipt.with_suffix('.part')
        partial.write_text(json.dumps(selected, indent=2)+'\n'); partial.replace(receipt)
        return selected


def install(runtime):
    """Wrap only the job's copied module. All-type execution is an exact no-op."""
    settings = policy()
    if settings['all_types']:
        return
    original = runtime['resolve_assets']
    runtime['resolve_assets'] = lambda study, reference, species: filter_assets(
        settings['pipeline_id'], original(study, reference, species))
    if settings['pipeline_id'] != 'cell21':
        return
    stages = runtime['cell21_stages']
    def selected_stages(species, assets):
        complete = dict(assets)
        # Validate only enabled stages; fixed human filters and genome remain.
        order = ['DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome'] if species == 'human' else ['repeat', 'trna', 'genome']
        result = []
        for name in order:
            if name in {'repeat', 'trna'} and name not in complete:
                continue
            prefix = Path(complete[name])
            if not any(all(Path(str(prefix)+'.'+s+'.'+ext).is_file() for s in ['1','2','3','4','rev.1','rev.2']) for ext in ['bt2','bt2l']):
                raise FileNotFoundError('Incomplete selected Cell21 index: '+str(prefix))
            result.append((name, prefix))
        return result
    runtime['cell21_stages'] = selected_stages


def empty_quantification(directory, *, salmon=False):
    """Write an empty native-schema quantification when a selected branch has no sequences."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    if salmon:
        (directory/'quant.sf').write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\n')
        (directory/'aux_info').mkdir(exist_ok=True)
        (directory/'aux_info/meta_info.json').write_text(json.dumps({'num_processed':0,'num_mapped':0})+'\n')
    else:
        (directory/'abundance.tsv').write_text('target_id\tlength\teff_length\test_counts\ttpm\n')
        (directory/'run_info.json').write_text(json.dumps({'n_targets':0,'n_bootstraps':0,'n_processed':0,'n_pseudoaligned':0,'p_pseudoaligned':0})+'\n')
