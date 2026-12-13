#!/usr/bin/env python3
# Purpose: Build a reproducible secondary structure comparison example from a saved RNA detail
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.secondary_analysis import run_analysis, save_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--detail', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    detail = json.loads(args.detail.read_text())
    assert detail['rna_id'] == 'URS000032B6B6_9606'
    interval, record = next(iter(detail['sequences'].items()))
    target = record['sequence'].upper().replace('T', 'U')
    assert len(target) == 164 and record['structure']
    query = list(target)
    for position in (45, 114):
        query[position - 1] = {'A': 'C', 'C': 'A', 'G': 'U', 'U': 'G'}[query[position - 1]]
    query[84:84] = list('AAC')
    query = ''.join(query)
    args.output.mkdir(parents=True, exist_ok=True)
    source = dict(job_id='21-Cell-GSE136967-demo', rna_id=detail['rna_id'], interval=interval, method=None)
    save_json(args.output / 'request.json', dict(query=f'>query\n{query}\n',
              target=f'>URS000032B6B6_9606 RNVU1-18\n{target}\n', target_source=source))
    save_json(args.output / 'target-source.json', {**record['structure_info'], 'sequence': target,
              'dot_bracket': record['structure'], 'coordinates': record['structure_coordinates']})
    save_json(args.output / 'example-source.json', dict(**source, rna_name='RNVU1-18',
              modifications='Two substitutions at target positions 45 and 114; AAC insertion after position 84.'))
    result = run_analysis(args.output)
    print(json.dumps(dict(query_length=len(query), target_length=len(target),
                         alignment=result['alignment']['summary'], score=result['alignment']['score'],
                         distances=result['distances'])))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
