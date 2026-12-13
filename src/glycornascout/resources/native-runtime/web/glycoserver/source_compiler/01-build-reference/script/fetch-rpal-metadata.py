#!/usr/bin/env python3
# Purpose: Freeze complete EBI RNAcentral small-ncRNA metadata for unified rPAL reference construction
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-27
"""Public source preparation only; the execution worker never calls this tool."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import logging
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import urlopen

MAIN = Path(__file__).resolve().parents[2]
ENDPOINT = 'https://www.ebi.ac.uk/ebisearch/ws/rest/rnacentral'
FIELDS = ('description,rna_type,so_rna_type_name,length,expert_db,qc_warning,'
          'qc_warning_found,md5,gene,product,rfam_id,n_xrefs,organelle,active')
QUERY_SUFFIX = ' AND NOT rna_type:(circRNA OR lncRNA OR Gene OR "antisense RNA" OR piRNA)'
REVISION = 'ebi-2026-11-07-v1'


def digest(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b''):
            value.update(chunk)
    return value.hexdigest()


def validate_page(value, total=None, expected=None):
    if not isinstance(value, dict) or 'hitCount' not in value or not isinstance(value.get('entries'), list):
        raise ValueError('EBI response does not contain a metadata result page')
    found = int(value['hitCount'])
    if found < 1 or (total is not None and found != total):
        raise ValueError('EBI metadata membership changed during pagination')
    if expected is not None and len(value['entries']) != expected:
        raise ValueError('EBI metadata page is incomplete')
    for entry in value['entries']:
        if not re.fullmatch(r'URS[0-9A-F]{10}_\d+', entry.get('id', '')):
            raise ValueError('EBI metadata has a noncanonical RNAcentral identifier')
        fields = entry.get('fields', {})
        required = set(FIELDS.split(','))
        if not required <= fields.keys() or any(not isinstance(fields[k], list) for k in required):
            raise ValueError('EBI metadata lacks required explicit source/QC fields')
        if not fields['md5'] or not fields['length'] or not fields['active']:
            raise ValueError('EBI metadata lacks sequence identity or activity status')
    return value


def request(url, path):
    raise RuntimeError('Network retrieval is disabled; upload original RNAcentral metadata pages')


def fetch(species, stage, workers):
    raise RuntimeError('Network retrieval is disabled; upload original RNAcentral metadata pages')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species',action='append',required=True)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    if not 1 <= args.workers <= 4:
        parser.error('--workers must be between one and four')
    species = {r['species']:r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']}
    if set(args.species)-species.keys():
        parser.error('Only configured core species are supported')
    for name in args.species:
        result = fetch(species[name],Path(__file__).resolve().parents[1],args.workers)
        print(json.dumps(dict(species=name,records=result['records'],status=result['status'])),flush=True)


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    main()
