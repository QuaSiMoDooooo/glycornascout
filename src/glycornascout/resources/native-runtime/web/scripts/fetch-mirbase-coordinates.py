#!/usr/bin/env python3
# Purpose: Fetch checksum-pinned miRBase mature-coordinate annotation supplements
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
"""Explicit administrative download; production annotation never calls HTTP."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import urllib.request


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    manifest = json.loads((args.root/'glycoserver/mirbase-supplements.json').read_text())
    specs = list(manifest['sources'].values())+[entry['gff'] for entry in manifest['species'].values()]
    for spec in specs:
        destination = args.root/spec['path']
        if destination.is_file() and hashlib.sha256(destination.read_bytes()).hexdigest() == spec['sha256']:
            print('verified', spec['path'])
            continue
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with urllib.request.urlopen(spec['url'], timeout=180) as response:
                with tempfile.NamedTemporaryFile('wb', dir=destination.parent, delete=False) as handle:
                    temporary = Path(handle.name)
                    while block := response.read(1024*1024):
                        handle.write(block)
            if hashlib.sha256(temporary.read_bytes()).hexdigest() != spec['sha256']:
                raise ValueError('Downloaded miRBase checksum mismatch: '+spec['url'])
            temporary.replace(destination)
            print('downloaded', spec['path'])
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
