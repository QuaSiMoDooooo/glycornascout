#!/usr/bin/env python3
# Purpose: Verify UMI grouping, AS pruning and record conservation against the author implementation
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import pysam

ROOT = Path(__file__).resolve().parents[3]
UPSTREAM = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq/rPAL-seq-source/scripts/workflow/python/umi_em_dedup.py')
PYTHON = '/mnt/raid/wutian/.conda/envs/glycorna/bin/python'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--implementation', type=Path, default=ROOT / 'main/02-align-quantify/script/umi-em-dedup.py')
    args = parser.parse_args()
    work = ROOT / 'main/02-align-quantify/data/synthetic-verification'
    work.mkdir(parents=True, exist_ok=True)
    bam = work / 'synthetic.qname.bam'
    header = {'HD': {'VN': '1.6', 'SO': 'queryname'}, 'SQ': [{'SN': 'synthetic_A', 'LN': 200}, {'SN': 'synthetic_B', 'LN': 200}]}
    groups = [('a_AAAAAAAAAAAA', 'ACGT' * 5, [(0, 40), (1, 38)]),
              ('b_AAAAAAAAAAAA', 'ACGT' * 5, [(0, 40), (1, 38)]),
              ('c_AAAAAAAAAAAA', 'TGCA' * 5, [(1, 40)]),
              ('d_CCCCCCCCCCCC', 'GGAA' * 5, [(0, 40), (1, 37)]),
              ('e_GGGGGGGGGGGG', 'CACA' * 5, [(0, 40), (1, 40)]),
              ('f_BAD', 'TCGA' * 5, [(1, 40)])]
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as handle:
        for qname, seq, candidates in groups:
            for j, (reference, score) in enumerate(candidates):
                read = pysam.AlignedSegment(handle.header)
                read.query_name, read.query_sequence = qname, seq
                read.flag = 256 if j else 0
                read.reference_id, read.reference_start = reference, 10
                read.mapping_quality = 0
                read.cigarstring = '20M'
                read.query_qualities = pysam.qualitystring_to_array('I' * 20)
                read.set_tag('AS', score)
                read.set_tag('NM', 0 if score == 40 else 1)
                handle.write(read)
    outputs = {}
    for name, script in [('upstream', UPSTREAM), ('local', args.implementation)]:
        folder = work / name
        if folder.exists():
            shutil.rmtree(folder)
        folder.mkdir(exist_ok=True)
        cmd = [PYTHON, script, bam, '--phase', 'all', '--out-counts', folder / 'counts.tsv',
               '--tempdb', folder / 'marker', '--out-bam', folder / 'hard.bam', '--shards', '2',
               '--tmpdir', folder, '--umi-from', 'qname', '--qname-umi-split', '_', '--umi-length', '12',
               '--weight-mode', 'AS', '--beta', '.1', '--gamma', '1', '--min-mapq', '0',
               '--perread-delta-as', '2', '--perread-topk', '0',
               '--max-iters', '30', '--tol', '.001', '--assign-workers', '1', '--io-threads', '1', '--assigned-mapq', '255', '--no-tags']
        with (folder / 'run.log').open('w') as log:
            subprocess.run([str(x) for x in cmd], stdout=log, stderr=subprocess.STDOUT, check=True)
        with pysam.AlignmentFile(str(folder / 'hard.bam'), 'rb') as handle:
            records = [rec.to_string() for rec in handle]
        meta = json.loads((folder / 'marker.state/meta.json').read_text())
        if int(meta['usable_groups']) != 4 or len(records) != 4:
            raise ValueError(f'{name}: expected four UMI-sequence groups/records')
        with (folder / 'counts.tsv').open() as handle:
            mass = sum(float(row['count']) for row in csv.DictReader(handle, delimiter='\t'))
        if abs(mass - 4) > 1e-5:
            raise ValueError(f'{name}: EM count mass does not equal four groups')
        for shard in (folder / 'marker.state').glob('shard.*.reduced.tsv'):
            for line in shard.read_text().splitlines():
                fields = line.split('\t')
                if fields[0] == 'CCCCCCCCCCCC' and fields[2] == 'synthetic_B':
                    raise ValueError(f'{name}: AS delta2 pruning did not remove AS37 candidate')
        outputs[name] = {'counts': (folder / 'counts.tsv').read_text(), 'hard_records': records, 'groups': meta['usable_groups']}
    if outputs['upstream'] != outputs['local']:
        raise ValueError('Author and local synthetic outputs differ')
    report = {'status': 'PASS', 'fixture_groups_expected': 4, 'groups_observed': 4, 'hard_bam_reads': 4,
              'upstream_and_local_counts_and_records_identical': True,
              'implementation': str(args.implementation),
              'tests': ['same UMI and sequence collapse across QNAME', 'same UMI distinct sequence retained',
                        'invalid length UMI filtered', 'AS delta=2 pruning', 'MAPQ0 retained',
                        'EM mass conservation', 'one hard record per group', 'all SAM fields equal to author']}
    (ROOT / 'main/02-align-quantify/result/synthetic-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
