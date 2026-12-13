"""Typed, allowlisted reference and validation-example downloads for native workflows."""
from __future__ import annotations

import json
from pathlib import Path


def describe(name, path, url, category=None, group=None, description=None):
    lower=path.name.lower()
    if category is None:
        if lower.endswith(('.fa','.fasta','.fna','.fa.gz','.fasta.gz','.fna.gz')):
            category='Reference sequences'; description='Original nucleotide sequences uploaded by the user.'
        elif lower.endswith(('.bed','.gtf','.gff','.gtf.gz','.gff3','.tsv','.tsv.gz','.csv')):
            category='Annotations'; description='RNA identities, features or coordinate mappings.'
        else:
            category='Annotations'; description='Required scientific annotation or mapping input.'
    role=name.split(':',1)[0]
    if role=='sequence':role='Primary sequences'
    return dict(name=path.name,url=url,category=category,group=group or role,
                description=description,bytes=path.stat().st_size,format=''.join(path.suffixes).lstrip('.') or 'file')


def example_files(pid,species):
    from .literature import selected_rows, root
    root(pid)
    result=[]
    for row in selected_rows(pid,species):
        for field,mate in [('fastq1','R1'),('fastq2','R2')]:
            for item in filter(None,row[field].split(';')):
                path=Path(item)
                if path.is_file():
                    result.append((row['sample'],mate,path))
    return result


def example_downloads(pid,species):
    return [describe('',path,f'/api/pipelines/{pid}/examples/{species}/fastq/{i}',
                     'Raw FASTQ',f'{sample} · {mate}','Complete FASTQ from the validated test sample selection.')
            for i,(sample,mate,path) in enumerate(example_files(pid,species))]


def precomputed_files(pid,species):
    from .literature_examples import sample_cache_directory
    from .literature import selected_rows
    result=[]
    suffixes=('.bam','.bai','.sam','.tsv','.sf','.json','.txt')
    for row in selected_rows(pid,species):
        folder=sample_cache_directory(pid,row['sample'])
        report=folder/'quantification.json'
        if not report.is_file() or json.loads(report.read_text()).get('species')!=species:continue
        for path in sorted(folder.rglob('*')):
            if path.is_file() and path.name.endswith(suffixes):
                result.append((row['sample'],path))
    return result


def precomputed_downloads(pid,species):
    return [describe('',path,f'/api/pipelines/{pid}/examples/{species}/precomputed/{i}',
                     'Precomputed example',sample,'Validated alignment, quantification or signal output.')
            for i,(sample,path) in enumerate(precomputed_files(pid,species))]
