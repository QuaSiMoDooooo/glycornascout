#!/usr/bin/env python3
# Purpose: Verify interrupted FASTQ and BAM checkpoint acceptance and rejection
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import datetime
import gzip
import importlib.util
import json
from pathlib import Path
import tempfile

import pysam

ROOT = Path(__file__).resolve().parents[3]
ALIGN = ROOT / 'main/02-align-quantify'


def main():
    spec = importlib.util.spec_from_file_location('rpal_runner', Path(__file__).with_name('run-libraries.py'))
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    checks = []
    with tempfile.TemporaryDirectory(prefix='checkpoint-verification-', dir=ALIGN / 'data') as td:
        directory = Path(td)
        fastq, metadata = directory / 'reads.fastq.gz', directory / 'reads.json'
        with (directory / 'verification.log').open('w') as log:
            with gzip.open(fastq, 'wt') as handle:
                handle.write('@read\nACGT\n+\nIIII\n')
            metadata.write_text(json.dumps({'read_counts': {'input': 1, 'output': 1}}))
            assert runner.reusable_fastq(fastq, metadata, 1, log) and fastq.exists()
            checks.append('valid gzip and matching read report retained')
            assert not runner.reusable_fastq(fastq, metadata, 2, log)
            assert not fastq.exists() and not metadata.exists()
            checks.append('mismatched read report rejected and invalid checkpoint removed')
            fastq.write_bytes(b'incomplete gzip')
            metadata.write_text(json.dumps({'read_counts': {'input': 1, 'output': 1}}))
            assert not runner.reusable_fastq(fastq, metadata, 1, log) and not fastq.exists()
            checks.append('invalid gzip rejected despite a plausible report')
            bam = directory / 'test.bam'
            with pysam.AlignmentFile(bam, 'wb', header={'HD': {'VN': '1.6'}, 'SQ': [{'SN': 'ref', 'LN': 100}]}):
                pass
            assert runner.reusable_bam(bam, log, 0) and bam.exists()
            checks.append('valid BAM and matching record count retained')
            assert not runner.reusable_bam(bam, log, 1) and not bam.exists()
            checks.append('valid BAM with wrong record count rejected')
            bam.write_bytes(b'incomplete BAM')
            assert not runner.reusable_bam(bam, log) and not bam.exists()
            checks.append('truncated BAM rejected')
    report = dict(status='PASS', verified_at=datetime.datetime.now().astimezone().isoformat(), checks=checks)
    (ALIGN / 'result/checkpoint-recovery-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
