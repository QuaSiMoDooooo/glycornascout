#!/usr/bin/env python3
# Purpose: Require verified repair receipts before accepting collision-affected outputs
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import json
from pathlib import Path


def recovery_gate(root):
    result = Path(root) / 'main/02-align-quantify/result'
    manifest = result / 'sort-collision-affected-libraries.json'
    if not manifest.exists():
        return dict(status='PASS', required=0, passed=0, pending=[])
    rows = json.loads(manifest.read_text())
    pending = []
    for row in rows:
        name = row['library']
        folder = result / name
        receipt = folder / ('sort-collision-reprocess.json' if row['stage'] == 'namesort'
                            else 'hard-repair-verification.json')
        try:
            check = json.loads(receipt.read_text())
            complete = json.loads((folder / 'complete.json').read_text())
            valid = check['status'] == 'PASS' and check['library'] == name
            if row['stage'] == 'namesort':
                valid &= check['umi_groups'] == complete['umi_groups']
                valid &= check['raw_reads'] == complete['raw_reads']
            else:
                valid &= check['direct_fingerprint'] == check['sorted_fingerprint']
                valid &= check['expected_groups'] == check['sorted_fingerprint']['records']
                valid &= check['expected_groups'] == complete['umi_groups'] == complete['hard_bam_reads']
        except (FileNotFoundError, KeyError, json.JSONDecodeError):
            valid = False
        if not valid:
            pending.append(dict(library=name, stage=row['stage']))
    return dict(status='WAIT' if pending else 'PASS', required=len(rows),
                passed=len(rows) - len(pending), pending=pending)
