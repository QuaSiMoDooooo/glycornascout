# Purpose: Verify every versioned reference download through real Flask routes or the running service
# Created: 2026-11-08
# Creator: Unknown
# Last modified: 2026-11-08
"""Bounded HTTP reads validate catalogue, metadata, ZIP headers and each source role."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

SERVER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SERVER))
SPECIES = {'human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--base-url', help='Omit for real in-process Flask routes; use a loopback service URL after restart')
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError('Use a new acceptance receipt path')
    if args.base_url:
        from urllib.parse import urlsplit
        url = urlsplit(args.base_url)
        if url.scheme != 'http' or url.hostname not in {'localhost', '127.0.0.1'} or url.path:
            raise ValueError('Acceptance only reads the selected loopback service')
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))

        def get(path, *, head=False, ranged=False):
            request = urllib.request.Request(args.base_url+path, method='HEAD' if head else 'GET',
                headers={'Range': 'bytes=0-15'} if ranged else {})
            with opener.open(request, timeout=90) as response:
                return response.status, dict(response.headers), response.read()
    else:
        from glycoserver import create_app
        client = create_app({'TESTING': True}).test_client()

        def get(path, *, head=False, ranged=False):
            response = client.open(path, method='HEAD' if head else 'GET',
                headers={'Range': 'bytes=0-15'} if ranged else {})
            try:
                return response.status_code, dict(response.headers), response.data
            finally:
                response.close()
    receipt = dict(status='running', scope='Catalogue and source-role contracts; complete ZIP payload SHA verification is separate',
        base_url=args.base_url, started_at=datetime.now(timezone.utc).isoformat(), records=[], checks=0,
        source_sha256={str(p.relative_to(SERVER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in [
            SERVER/'glycoserver/reference_downloads.py', Path(__file__), SERVER/'workflow/reference-downloads.json']})
    args.output.parent.mkdir(parents=True, exist_ok=True)

    def checked(path, expected, **kwargs):
        status, headers, body = get(path, **kwargs)
        if status != expected:
            raise ValueError(f'{path}: expected {expected}, found {status}: {body[:200]!r}')
        receipt['checks'] += 1
        return headers, body

    _, raw = checked('/api/downloads', 200)
    catalogue = json.loads(raw)['versions']
    if [row['id'] for row in catalogue] != ['unified', 'paper']:
        raise ValueError('Reference version sections are incomplete')
    try:
        for section in catalogue:
            if not section['available'] or len(section['pipelines']) != 12 or section['pipelines'][0]['route'] != 'site':
                raise ValueError('All twelve workflows must be downloadable, with site-level first')
            count = 0
            for workflow in section['pipelines']:
                expected_species = SPECIES | ({'dog'} if section['id'] == 'paper' and workflow['id'] == 'rpal' else set())
                if set(workflow['species']) != expected_species or len(workflow['species']) != len(expected_species):
                    raise ValueError('The species catalogue differs from the unified seven or retained paper archive')
                for species in workflow['species']:
                    prefix = f"/api/downloads/{section['id']}/{workflow['id']}/{species}"
                    _, body = checked(prefix, 200)
                    data = json.loads(body)['reference']
                    headers, body = checked(prefix+'/manifest', 200)
                    manifest = json.loads(body)
                    if hashlib.sha256(body).hexdigest() != data['manifest_sha256']:
                        raise ValueError('Download manifest bytes differ from their metadata SHA')
                    if manifest['pipeline_id'] != workflow['id'] or manifest['species'] != species:
                        raise ValueError('Manifest selection drifted')
                    if len(manifest['files']) != len(data['files']) or not data['files']:
                        raise ValueError('Source manifest and file catalogue differ')
                    if section['id'] == 'unified':
                        headers, body = checked(prefix+'/bundle', 206, ranged=True)
                        if not body.startswith(b'PK\x03\x04') or headers['X-Checksum-SHA256'] != data['bundle']['sha256']:
                            raise ValueError('Wrong source ZIP or checksum header')
                    else:
                        headers, _ = checked(prefix+'/bundle', 200, head=True)
                        if headers['Content-Type'] != 'application/zip':
                            raise ValueError('Wrong archive bundle format')
                    for item in data['files']:
                        if not item['url'].startswith(prefix+'/assets/'):
                            raise ValueError('Source link escaped the selected reference version')
                        if item['bytes'] == 0:
                            checked(item['url'], 200, head=True)
                        else:
                            checked(item['url'], 206, ranged=True)
                    receipt['records'].append(dict(version=section['id'], pipeline_id=workflow['id'], species=species,
                        manifest_sha256=data['manifest_sha256'], files=len(data['files']),
                        zip_sha256=data['bundle']['sha256'], assembly=data['assembly']))
                    count += 1
                    args.output.write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
            if count != (84 if section['id'] == 'unified' else 85):
                raise ValueError('A download section lacks workflow/species combinations')
        for relative, checksum in receipt['source_sha256'].items():
            if hashlib.sha256((SERVER/relative).read_bytes()).hexdigest() != checksum:
                raise ValueError('Acceptance implementation changed while running')
        receipt.update(status='verified', finished_at=datetime.now(timezone.utc).isoformat())
    except Exception as error:
        receipt.update(status='failed', error=str(error), finished_at=datetime.now(timezone.utc).isoformat())
        raise
    finally:
        args.output.write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
        print(json.dumps({k: receipt[k] for k in ['status', 'checks']}), flush=True)


if __name__ == '__main__':
    main()
