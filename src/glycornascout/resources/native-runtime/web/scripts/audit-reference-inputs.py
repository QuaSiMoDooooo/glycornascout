#!/usr/bin/env python3
# Purpose: Audit all unified original-source input profiles and export their public file inventory
# Created: 2026-11-30
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.source_compiler import source_contract as contract
from glycoserver import raw_references


def inventory():
    profiles=[]
    for pid in sorted(contract.PIDS):
        for spec in (s for s in contract.config('species.json') if s['core']):
            species=spec['species']
            old=contract.requirements(pid,species,contract.ORIGINAL_SCHEMA)
            new=contract.requirements(pid,species)
            before={i for ids in contract.groups(pid,species).values() for i in ids}
            after={i for ids in contract.input_groups(pid,species).values() for i in ids}
            if not after <= before or len({r['role'] for r in new}) != len(new):
                raise ValueError('Invalid original-source contract: '+pid+'/'+species)
            profiles.append(dict(pipeline_id=pid,species=species,
                upload_slots_before=len(old),upload_slots_after=len(new),
                source_entries_before=len(before)+(pid=='surface'),
                source_entries_after=len(after)+(pid=='surface'),
                removed=sorted(before-after),required_files=new))
    if len(profiles)!=84:
        raise ValueError('Expected twelve workflows and seven core species')
    return profiles


def check_downloads(profiles):
    """Resolve every public original without creating packages or data copies."""
    from glycoserver.workflow import PIPELINE
    stage=PIPELINE/'test/multi-species-pipeline-unified-version/02-reference-rebuild/main/01-build-reference'
    checks=[]
    for profile in profiles:
        pid,species=profile['pipeline_id'],profile['species']
        count=0
        for group,ids in contract.input_groups(pid,species).items():
            for name,path,checksum in raw_references._group_sources(stage,pid,species,group,ids):
                if not path.is_file() or path.stat().st_size<=0:
                    raise ValueError('Required official source is unavailable: '+str(path))
                count+=1
        checks.append(dict(pipeline_id=pid,species=species,status='passed',official_files=count))
    return checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--check-downloads',action='store_true')
    args=parser.parse_args()
    profiles=inventory()
    result=dict(profiles=profiles)
    if args.check_downloads:
        result['download_checks']=check_downloads(profiles)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(f'Validated {len(profiles)} workflow/species input contracts')


if __name__=='__main__':
    main()
