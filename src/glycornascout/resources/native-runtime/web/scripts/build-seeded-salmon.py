#!/usr/bin/env python3
# Purpose: Build pinned Salmon with explicit auxiliary-model RNG seed support
# Created: 2026-11-05
# Creator: Quasimodo
# Last modified: 2026-11-05
"""Build locally; preserve the installed environment and original Salmon binary."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

COMMIT = '35558d518584869f482abbbd35296d2c42afb8e5'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[3]
    base = root/'bin/salmon-seeded-1.10.0'
    source = base/'source'
    def run(cmd):
        subprocess.run(list(map(str, cmd)), check=True)
    if not source.exists():
        run(['git', 'clone', '--depth', '1', '--branch', 'v1.10.0',
             'https://github.com/COMBINE-lab/salmon.git', source])
    revision = subprocess.check_output(['git', '-C', source, 'rev-parse', 'HEAD'], text=True).strip()
    if revision != COMMIT:
        raise ValueError('Unexpected Salmon source revision: '+revision)
    target = source/'src/SalmonQuantifyAlignments.cpp'
    old = 'std::default_random_engine eng(rd());'
    if old in target.read_text():
        run(['git', '-C', source, 'apply', Path(__file__).with_name('salmon-seed.patch')])
    if 'GLYCO_SALMON_SEED' not in target.read_text():
        raise ValueError('Seed patch is absent')
    run(['git', '-C', source, 'apply', '--reverse', '--check',
         Path(__file__).with_name('salmon-seed.patch')])
    run(['cmake', '-S', source, '-B', base/'build', '-DFETCH_BOOST=TRUE',
         f'-DBOOST_BUILD_THREADS={args.threads}', '-DNO_IPO=TRUE',
         '-DCMAKE_DISABLE_FIND_PACKAGE_Jemalloc=TRUE',
         '-DCMAKE_INSTALL_PREFIX='+str(base/'install')])
    run(['cmake', '--build', base/'build', '-j', args.threads])
    run(['cmake', '--install', base/'build'])
    binary = base/'install/bin/salmon'
    def digest(path):
        with path.open('rb') as handle:
            return hashlib.file_digest(handle, 'sha256').hexdigest()
    (base/'build-provenance.json').write_text(json.dumps(dict(
        upstream_commit=COMMIT, upstream_version='1.10.0', patch_version='seed-v1',
        patch_sha256=digest(Path(__file__).with_name('salmon-seed.patch')),
        source_sha256=digest(target), binary_sha256=digest(binary)), indent=2)+'\n')


if __name__ == '__main__':
    main()
