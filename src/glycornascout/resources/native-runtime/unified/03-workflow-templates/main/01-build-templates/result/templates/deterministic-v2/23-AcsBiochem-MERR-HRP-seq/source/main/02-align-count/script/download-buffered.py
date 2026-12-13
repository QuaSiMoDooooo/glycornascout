#!/usr/bin/env python3
# Purpose: Download exact references with validated concurrent HTTP ranges and atomic writes
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-28
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import time
import requests
import io
import mmap
from importlib.machinery import SourceFileLoader

ROOT = Path(__file__).resolve().parents[3]
REFS = SourceFileLoader('prepare_reference', str(Path(__file__).with_name('prepare-reference.py'))).load_module().REFS

def download(ref, threads, proxy):
    role, name, url = ref
    path = ROOT / 'reference' / name
    marker = path.with_suffix(path.suffix + '.validated.json')
    if marker.exists():
        return
    proxies = {'http': proxy, 'https': proxy} if proxy else None
    for attempt in range(20):
        try:
            head = requests.head(url, proxies=proxies if attempt%3!=2 else None, timeout=60)
            head.raise_for_status()
            size = int(head.headers['Content-Length'])
            break
        except Exception:
            logging.exception('Retry HEAD %s attempt %d',name,attempt)
            if attempt==19:
                raise
            time.sleep(5)
    chunk = 4 * 1024 * 1024
    temp=path.with_suffix(path.suffix+'.range-partial')
    progress=path.with_suffix(path.suffix+'.ranges.json')
    completed=set(json.loads(progress.read_text())) if progress.exists() and temp.exists() else set()
    fd=os.open(temp,os.O_CREAT|os.O_WRONLY|os.O_DIRECT,0o644)
    def fetch(start):
        if start in completed:
            return start
        end = min(size - 1, start + chunk - 1)
        for attempt in range(30):
            try:
                response = requests.get(url, headers={'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'}, proxies=proxies if attempt%3!=2 else None, timeout=(30, 120))
                response.raise_for_status()
                assert response.status_code == 206
                assert response.headers['Content-Range'].startswith(f'bytes {start}-{end}/')
                assert len(response.content) == end-start+1
                padded=(len(response.content)+4095)//4096*4096
                buffer=mmap.mmap(-1,padded)
                buffer[:len(response.content)]=response.content
                try:
                    written=0
                    while written<padded:
                        view=memoryview(buffer)[written:padded]
                        try:
                            written+=os.pwrite(fd,view,start+written)
                        finally:
                            view.release()
                finally:
                    buffer.close()
                return start
            except Exception:
                logging.exception('Retry %s range %d attempt %d',name,start,attempt)
                if attempt == 29:
                    raise
                time.sleep(min(15, 2**attempt))
    count = 0
    starts = list(range(0, size, chunk))
    with ThreadPoolExecutor(threads) as pool:
        for future in as_completed([pool.submit(fetch, start) for start in starts]):
            future.result(); count += 1
            completed.add(future.result())
            progress.write_text(json.dumps(sorted(completed)))
            logging.info('%s chunks %d/%d', name, count, len(starts))
    os.ftruncate(fd,size)
    os.fsync(fd)
    os.close(fd)
    sha=hashlib.sha256()
    with temp.open('rb') as handle:
        for block in iter(lambda:handle.read(8*1024*1024),b''):
            sha.update(block)
    sha=sha.hexdigest()
    temp.replace(path)
    bases = 0
    with gzip.open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(8*1024*1024), b''):
            bases += len(block)
    marker.write_text(json.dumps({'url':url,'bytes':size,'sha256':sha,'decompressed_bytes':bases,'gzip_crc':'PASS','completed':time.time()},indent=2))
    logging.info('VALIDATED %s %s', name, sha)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--threads', type=int, default=24)
    parser.add_argument('--proxy', default='http://127.0.0.1:17890')
    args=parser.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    with ThreadPoolExecutor(4) as pool:
        for result in pool.map(lambda ref: download(ref,args.threads,args.proxy),REFS):
            pass

if __name__=='__main__':
    main()
