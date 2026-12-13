"""Validate selection and bind changes only to a task's copied native workflow."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shutil

import yaml

from . import rna_type_runtime
from .source_compiler.source_contract import config


def supported(pid, species):
    return config('rna-types.json')[pid][species]


def validate(design):
    pid, species = design['pipeline_id'], design['species']
    if species == 'custom':
        return
    choices = supported(pid, species)
    target = design.get('target_rna_types')
    if target is None:
        return
    if (not isinstance(target, list) or not target or
            any(not isinstance(t, str) or t not in choices for t in target) or len(set(target)) != len(target)):
        raise ValueError('target_rna_types must be a nonempty list of distinct supported RNA types')
    if design.get('example_mode') == 'quick-demo' and set(target) != set(choices):
        raise ValueError('Quick demo requires all supported RNA types')


def subset(design):
    target = design.get('target_rna_types')
    return target is not None and set(target) != set(supported(design['pipeline_id'], design['species']))


def replace(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise ValueError('RNA type binding anchor changed: '+str(path)+': '+old[:80])
    path.write_text(text.replace(old, new))


def bind_task(directory, design):
    validate(design)
    if design['pipeline_id'] == 'scoops':
        return
    # No payload, assets or executable changes for old and all-type tasks.
    if not subset(design):
        return
    directory = Path(directory)
    config_path = directory/'config.yaml'
    cfg = yaml.safe_load(config_path.read_text())
    folder = directory/'native-template/main/src'
    if any(p.is_symlink() for p in folder.glob('*.py')):
        raise ValueError('RNA selection requires task-local script copies')
    from .reference_sequences import selected_reference
    selected = selected_reference(directory, design)
    if selected is None:
        raise ValueError('RNA type selection requires the selected unified reference')
    sources = {role: str(selected._declared_path(role)) for role in selected.files}
    settings = dict(all_types=False, pipeline_id=design['pipeline_id'],
                    target_rna_types=design['target_rna_types'], sources=sources,
                    directory=str(directory/'selected-rna-reference'),
                    environment_prefix=cfg['environment_prefix'], tools=cfg['tools'],
                    threads=cfg['threads'])
    if design['pipeline_id'] == 'cell21':
        settings['reference_catalog'] = sources['reference_catalog']
    shutil.copyfile(rna_type_runtime.__file__, folder/'web_rna_types.py')
    (folder/'rna-type-selection.json').write_text(json.dumps(settings, indent=2)+'\n')
    runtime = folder/'workflow-runtime.py'
    # Make source-only roles available to the selector, while indexes are resolved natively.
    replace(runtime, "if __name__=='__main__':main()", "import web_rna_types\nweb_rna_types.install(globals())\n\nif __name__=='__main__':main()")
    pid = design['pipeline_id']
    if pid == 'cell21':
        path = folder/'cell21-analysis.py'
        replace(path, '    design=collections.defaultdict(list)', '    import web_rna_types\n    design=collections.defaultdict(list)')
        replace(path, '    for species in sorted({row[\'species\'] for row in cohort.rows}):\n        reference=Path(cohort.c[\'references\'][species])',
                "    for species in sorted({row['species'] for row in cohort.rows}):\n        BRANCHES=[name for name in ['repeat','trna','genome'] if name in rt.resolve_assets(cohort.c['study'],cohort.c['references'][species],species)]\n        reference=Path(cohort.c['references'][species])")
        replace(path, "                if ann['strand'] not in ['.',point['strand']]:",
                "                if not web_rna_types.allowed(ann['rna_type']):\n                    continue\n                if ann['strand'] not in ['.',point['strand']]:")
        replace(path, "                        if total<=0:\n                            raise ValueError(f'Zero source RPM denominator: {species}/{group}/{condition}/{branch}/{strand}')",
                "                        if total<=0:\n                            continue")
        replace(path, "                for strand in STRANDS:\n                    control=merged[(group,'Input',branch,strand)]",
                "                for strand in STRANDS:\n                    if totals.get(('Input',strand),0)<=0 or totals.get(('Enriched',strand),0)<=0:\n                        continue\n                    control=merged[(group,'Input',branch,strand)]")
    elif pid == 'cell24':
        path = folder/'cell24-analysis.py'
        replace(path, "                selected = result.loc[result.enriched]",
                "                import web_rna_types\n                target_mask=result.RNAtype.map(web_rna_types.allowed)\n                selected = result.loc[result.enriched & target_mask]")
        replace(path, "                candidates.extend(r for r in records if r['enriched'])",
                "                candidates.extend(r for r in records if r['enriched'] and web_rna_types.allowed(r['RNAtype']))")
        helper = folder/'web_cell24_annotations.py'
        replace(helper, "    for stage, index, source, unaligned, k, extra in [\n        ('ncrna', runner.assets['ncrna'], un1, un2, '3', ['--norc']),\n        ('genome', runner.assets['genome'], un2, Path(str(base)+'.unmapped.fa'), '10', [])]:\n        sam = Path(str(base)+'.'+stage+'.sam')",
                "    stages=[('ncrna',runner.assets.get('ncrna'),un1,un2,'3',['--norc']),\n            ('genome',runner.assets['genome'],un2,Path(str(base)+'.unmapped.fa'),'10',[])]\n    for stage,index,source,unaligned,k,extra in stages:\n        if stage=='ncrna' and index is None:\n            shutil.copyfile(source,unaligned)\n            continue\n        sam = Path(str(base)+'.'+stage+'.sam')")
        replace(helper, 'import re\nfrom pathlib import Path', 'import re\nimport shutil\nfrom pathlib import Path')
    elif pid in {'amour','ont','rpal','vegf','spcgrna','tnorna'}:
        helper = "import web_rna_types\n"
        runtime = folder/'workflow-runtime.py'
        if pid == 'amour':
            replace(runtime, "            self.execute(command+f)\n            rows=read_table(folder/'abundance.tsv');counts={r['target_id']:float(r['est_counts']) for r in rows}\n            qc=json.loads((folder/'run_info.json').read_text())",
                    "            if 'kallisto' in a:\n                self.execute(command+f)\n                rows=read_table(folder/'abundance.tsv');counts={r['target_id']:float(r['est_counts']) for r in rows}\n                qc=json.loads((folder/'run_info.json').read_text())\n            else:\n                web_rna_types.empty_quantification(folder)\n                counts={};qc={'reference_status':'no_selected_sequences'}")
        elif pid == 'ont':
            replace(runtime, "            self.pipeline([['minimap2','-ax','map-ont','-N','100','--secondary=yes','-t',t,a['transcript_index'],f[0]],\n                           ['samtools','sort','-n','-@','2','-o',bam,'-']])",
                    "            if 'transcript_index' in a:\n                self.pipeline([['minimap2','-ax','map-ont','-N','100','--secondary=yes','-t',t,a['transcript_index'],f[0]],\n                               ['samtools','sort','-n','-@','2','-o',bam,'-']])\n            else:\n                web_rna_types.empty_quantification(self.result/'salmon',salmon=True)")
            replace(runtime, "            self.execute([self.config['tools']['salmon'],'quant','--ont','-t',a['transcripts'],'-a',bam,\n                          '-l','U','-p','1','-o',folder])",
                    "            if 'transcript_index' in a:\n                self.execute([self.config['tools']['salmon'],'quant','--ont','-t',a['transcripts'],'-a',bam,\n                              '-l','U','-p','1','-o',folder])")
        elif pid == 'rpal':
            replace(runtime, "        p=self.config['parameters'];bam=self.work/'qname.bam';raw=self.result/'em-counts.tsv'",
                    "        if 'bowtie2' not in self.assets:\n            return {},{'reference_status':'no_selected_sequences'}\n        p=self.config['parameters'];bam=self.work/'qname.bam';raw=self.result/'em-counts.tsv'")
        elif pid == 'vegf':
            replace(runtime, "        elif self.study=='26 Nature VEGF':\n            raw=self.result/'dedup-counts.tsv'",
                    "        elif self.study=='26 Nature VEGF':\n            if 'bowtie2' not in a:\n                counts={};qc={'reference_status':'no_selected_sequences'}\n            else:\n                raw=self.result/'dedup-counts.tsv'")
            start="            seed=int(subprocess.check_output(['cksum'],input=self.sid.encode()).split()[0])"
            text=runtime.read_text()
            start_index=text.index(start)
            marker="        elif self.study=='26 NSMB EV':"
            stop_index=text.index(marker,start_index)
            block=text[start_index:stop_index]
            runtime.write_text(text[:start_index]+''.join('    '+line for line in block.splitlines(keepends=True))+text[stop_index:])
        cohort = folder/'cohort-analysis.py'
        if pid == 'ont':
            replace(cohort, "            self.execute(['Rscript',Path(__file__).with_name('ont-edger.R'),samples,folder/'transcript_numreads.tsv',\n                          folder/'gene_numreads.tsv',folder/'edger'])",
                    "            if matrices.get('transcripts',0):\n                self.execute(['Rscript',Path(__file__).with_name('ont-edger.R'),samples,folder/'transcript_numreads.tsv',\n                              folder/'gene_numreads.tsv',folder/'edger'])\n            else:\n                empty=folder/'edger';empty.mkdir(exist_ok=True)\n                (empty/'edgeR_transcript_selected_nonzero.tsv').write_text('feature_id\\tlogFC\\tlogCPM\\tLR\\tPValue\\tFDR\\n')")
        elif pid == 'rpal':
            replace(cohort, "        self.execute(['Rscript',Path(__file__).with_name('rpal-enrichment.R'),workspace,'raw','enrichment'])\n        sites=runtime.load_module(Path(__file__).with_name('rpal-sites.py'),'rpal_sites')\n        sites.run(self)",
                    "        selected=runtime.resolve_assets(self.study,self.c['references'][self.c['species']],self.c['species'])\n        if Path(selected['transcripts']).stat().st_size:\n            self.execute(['Rscript',Path(__file__).with_name('rpal-enrichment.R'),workspace,'raw','enrichment'])\n            sites=runtime.load_module(Path(__file__).with_name('rpal-sites.py'),'rpal_sites')\n            sites.run(self)\n        else:\n            empty=self.dest/'empty-selected-reference';empty.mkdir(exist_ok=True)\n            (empty/'wald-all.csv').write_text('transcript_id,true_positive\\n')")
        elif pid == 'vegf':
            replace(cohort, "            self.execute(['Rscript',Path(__file__).with_name('vegf-deseq2.R'),\n                self.dest/(species+'.counts.tsv'),meta,assets['transcripts_metadata'],self.dest/(species+'-deseq2')])",
                    "            output=self.dest/(species+'-deseq2')\n            if Path(assets['transcripts']).stat().st_size:\n                self.execute(['Rscript',Path(__file__).with_name('vegf-deseq2.R'),\n                    self.dest/(species+'.counts.tsv'),meta,assets['transcripts_metadata'],output])\n            else:\n                output.mkdir(exist_ok=True)\n                (output/'deseq2-combined.tsv').write_text('transcript_id\\tTP\\n')")
        if pid in {'spcgrna','tnorna'}:
            replace(runtime, "        qc=module.run_query(query,raw,indexed,metadata,100,Path(self.assets['blast']))",
                    "        if 'blast' in self.assets:\n            qc=module.run_query(query,raw,indexed,metadata,100,Path(self.assets['blast']))\n        else:\n            write_table(raw,[],['rna_class','canonical_id','count'])\n            qc={'blast_status':'skipped_no_selected_reference'}")
    elif pid in {'spcgrna', 'tnorna'}:
        replace(runtime, "        qc=module.run_query(query,raw,indexed,metadata,100,Path(self.assets['blast']))",
                "        if 'blast' in self.assets:\n            qc=module.run_query(query,raw,indexed,metadata,100,Path(self.assets['blast']))\n        else:\n            write_table(raw,[],['rna_class','canonical_id','count'])\n            qc={'blast_status':'skipped_no_selected_reference'}")
    cfg['web_design']['target_rna_types'] = list(design['target_rna_types'])
    cfg['target_rna_types'] = list(design['target_rna_types'])
    if pid == 'cell21':
        cfg.setdefault('parameters', {})['allowed_rna_types'] = list(design['target_rna_types'])
    native_config = directory/'native-template/main/config/config.json'
    native_config.write_text(json.dumps({k:v for k,v in cfg.items() if k!='web_provenance'}, indent=2)+'\n')
    snapshot = directory/'native-template'
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    after = {str(p.relative_to(snapshot)): digest(p) for p in snapshot.rglob('*') if p.is_file()}
    before = cfg['web_provenance']['original_payload_sha256']
    changes = {name:dict(before=before.get(name),after=value) for name,value in after.items() if before.get(name)!=value}
    cfg['web_provenance'].update(task_payload_sha256=after,task_changes=changes)
    config_path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    receipt_path = directory/'task-binding.json'
    receipt = json.loads(receipt_path.read_text())
    receipt.update(config_sha256=digest(config_path), task_changes=changes, target_rna_types=design['target_rna_types'])
    receipt_path.write_text(json.dumps(receipt, indent=2)+'\n')


def candidate_selector(directory, design):
    """Native candidate gate, after complete counts/statistical background."""
    if not subset(design) or design['pipeline_id'] not in {'surface', 'merr', 'ev', 'scoops'}:
        return lambda identity: True
    from .reference_sequences import selected_reference
    selected = selected_reference(directory, design)
    if selected is None:
        raise ValueError('Candidate type selection requires the selected unified reference')
    assets = {role: str(selected._declared_path(role)) for role in selected.files}
    types = rna_type_runtime.identity_types(design['pipeline_id'], assets)
    target = set(design['target_rna_types'])
    def accepts(identity):
        if identity not in types:
            raise ValueError('Candidate has no type in its selected source: '+identity)
        return bool(types[identity] & target)
    return accepts
