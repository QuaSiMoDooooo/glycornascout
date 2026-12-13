#!/usr/bin/env python3
# Purpose: Capture actual rPAL-seq software versions, cpup provenance and conda packages
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[3]
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna')
CONFIG = ROOT / 'main/config'
CPUP = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/bin/rpal-cpup-source/cpup')


def output(command):
    return subprocess.check_output([str(x) for x in command], stderr=subprocess.STDOUT).decode('utf-8', errors='replace').strip()


def main():
    rows, details = [], {}
    for name, options in [('cutadapt', ['--version']), ('bowtie2', ['--version']), ('samtools', ['--version']), ('Rscript', ['--version']), ('python', ['--version']), ('pigz', ['--version'])]:
        text = output([ENV / 'bin' / name, *options])
        details[name] = text
        if name == 'bowtie2':
            version = re.search(r'version (\S+)', text).group(1)
        else:
            version = text.splitlines()[0]
        rows.append((name, version, str(ENV / 'bin' / name)))
    packages = ['DESeq2', 'limma', 'ggplot2', 'umap', 'MASS']
    code = 'for(p in c(' + ','.join(json.dumps(p) for p in packages) + ')) cat(p, as.character(packageVersion(p)), sep="\\t", fill=TRUE)'
    text = output([ENV / 'bin/Rscript', '-e', code])
    details['R-packages'] = text
    for line in text.splitlines():
        package, version = line.split('\t')
        rows.append((package, version.strip(), str(ENV / 'bin/Rscript')))
    for name in ['numpy', 'pandas', 'pysam', 'scipy', 'openpyxl', 'matplotlib']:
        rows.append((name, importlib.metadata.version(name), str(ENV / 'bin/python')))
    commit = output(['git', '-C', CPUP.parent, 'rev-parse', 'HEAD'])
    sha256 = hashlib.sha256(CPUP.read_bytes()).hexdigest()
    rows.append(('cpup', f'{commit}; sha256={sha256}', str(CPUP)))
    details['cpup'] = {'commit': commit, 'binary': str(CPUP), 'sha256': sha256}
    with (CONFIG / 'software-versions.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['software', 'version', 'executable'])
        writer.writerows(rows)
    (CONFIG / 'software-version-details.json').write_text(json.dumps(details, indent=2) + '\n')
    spec = output(['/mnt/raid/wutian/miniconda3/bin/conda', 'list', '--explicit', '-p', ENV])
    (CONFIG / 'conda-explicit.txt').write_text(spec + '\n')
    print(f'Captured {len(rows)} software entries and conda explicit environment')


if __name__ == '__main__':
    main()
