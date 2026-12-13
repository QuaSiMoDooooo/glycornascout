#!/usr/bin/env python3
# Purpose: Install pinned fixed method filters as links to existing official source files
# Created: 2026-11-30
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations
import argparse
import hashlib
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from glycoserver.source_compiler.source_contract import config,source_path,ROOT


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-stage',type=Path,help='Existing official-source stage; its data/sources is read only')
    parser.add_argument('--check',action='store_true',help='Verify installed resources without writing files')
    args=parser.parse_args()
    if not args.check and args.source_stage is None:
        parser.error('--source-stage is required for installation')
    installed=ROOT.parents[1]/'runtime/method-reference-sources'
    entries=config('method-reference-sources.json')['sources']
    for entry in entries:
        target=installed/entry['path']
        source=target if args.check else args.source_stage/'data/sources'/source_path(entry['id'])
        if not source.is_file() or sha(source)!=entry['sha256']:
            raise ValueError('Fixed official method source is missing or changed: '+entry['id'])
        if args.check:
            continue
        if target.exists() or target.is_symlink():
            if not target.is_file() or sha(target)!=entry['sha256']:
                raise ValueError('Installed method resource differs: '+entry['id'])
            continue
        target.parent.mkdir(parents=True,exist_ok=True)
        target.symlink_to(source.resolve(strict=True))
    print(f'Verified {len(entries)} fixed method sources without database copies')


if __name__=='__main__':
    main()
