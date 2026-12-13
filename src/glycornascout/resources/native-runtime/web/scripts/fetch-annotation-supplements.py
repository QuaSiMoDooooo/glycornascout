#!/usr/bin/env python3
# Purpose: Fetch checksum-pinned annotation supplements for prepared reference bundles
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
"""Download declared public sources explicitly; analysis workers never fetch references."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile
import urllib.request

SERVER = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--no-proxy', action='store_true', help='Use a direct HTTPS connection')
    args = parser.parse_args()
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({})) if args.no_proxy else urllib.request.build_opener()
    specs = json.loads((SERVER/'glycoserver/annotation-supplements.json').read_text())
    for key, spec in specs.items():
        destination = SERVER/spec['path']
        if destination.is_file() and digest(destination) == spec['sha256']:
            print(key+': checksum verified')
            continue
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as output:
            temporary = Path(output.name)
            try:
                with opener.open(spec['url'], timeout=180) as response:
                    while block := response.read(1024*1024):
                        output.write(block)
                output.flush()
                os.fsync(output.fileno())
                if digest(temporary) != spec['sha256']:
                    raise ValueError('Downloaded annotation checksum mismatch: '+key)
                temporary.replace(destination)
            finally:
                temporary.unlink(missing_ok=True)
        print(key+': downloaded and verified')


if __name__ == '__main__':
    main()
