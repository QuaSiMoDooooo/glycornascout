#!/usr/bin/env python3
# Purpose: Reconstruct author paired empirical-logit matrices from raw cpup or GEO counts
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
from collections import defaultdict
import gzip
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RAW = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq')
HEM = {'AML2', 'AML3', 'Molm13', 'Jurkat', 'Jeko1', 'Nalm6'}
NONHEM = {'HeLa', '293T', 'A549', 'Huh7', 'DiFi', 'LPS853', 'LN308'}
LONG_RRNA = {
    'rRNA_RNA18SN1_166629', 'rRNA_RNA18SN2_166610',
    'rRNA_RNA28SN1_166631', 'rRNA_RNA28SN2_166612', 'rRNA_RNA28SN3_166621',
    'rRNA_RNA28SN4_172372', 'rRNA_RNA28SN5_178714',
    'rRNA_RNA45SN1_166625', 'rRNA_RNA45SN2_166607', 'rRNA_RNA45SN3_166618',
    'rRNA_RNA45SN4_172369', 'rRNA_RNA45SN5_178711', 'rRNA_RNR1_192237', 'rRNA_RNR2_192239',
}


def raw_frames(samples):
    for sm in samples:
        if sm['experiment_group'] not in HEM | NONHEM or sm['condition'] not in {'IP', 'Input'}:
            continue
        name = sm['library_name']
        path = ROOT / 'main/03-differential-compare/data/pileup' / f'{name}.cpup.tsv.gz'
        if not path.is_file():
            raise FileNotFoundError(path)
        rows = []
        with gzip.open(path, 'rt') as handle:
            next(handle)
            for line in handle:
                chrom, pos, ref, packed = line.rstrip().split('\t')
                if chrom in LONG_RRNA:
                    continue
                numbers = np.fromstring(packed, sep=',', dtype=np.int64)[:10]
                depth, a, c, g, t, n, skip, gap, ins, deletion = numbers
                sgid = int(skip + gap + ins + deletion)
                mismatch = int(a + c + g + t - {'A': a, 'C': c, 'G': g, 'T': t}.get(ref, 0))
                rows.append((f'{chrom}_{pos}', depth, sgid, mismatch + sgid, ref))
        frame = pd.DataFrame(rows, columns=['chr_pos', 'depth_raw', 'SGID', 'total_variant', 'ref_base'])
        frame['condition'] = sm['condition']
        frame['pair_id'] = sm['experiment_group'] + '_' + str(sm['replicate'])
        frame['super_group'] = 'hematopoietic' if sm['experiment_group'] in HEM else 'non-hematopoietic'
        frame['sample'] = name
        yield frame


def author_frames():
    path = RAW / 'GSE308686/processed/GSE308686_counts_long.csv.gz'
    cols = ['chr_pos', 'chr', 'condition', 'pair_id', 'super_group', 'depth_raw', 'SGID', 'total_variant', 'ref_base', 'sample']
    for frame in pd.read_csv(path, usecols=cols, chunksize=500_000):
        yield frame.loc[frame.condition.isin(['Input', 'IP']) & ~frame.chr.isin(LONG_RRNA)].drop(columns='chr')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', choices=['raw', 'author'], required=True)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    buckets = defaultdict(list)
    refs = {}
    source = raw_frames(samples) if args.source == 'raw' else author_frames()
    for i, frame in enumerate(source):
        frame = frame.loc[frame.super_group.isin(['hematopoietic', 'non-hematopoietic'])]
        refs.update(zip(frame.chr_pos, frame.ref_base))
        grouped = frame.groupby(['super_group', 'chr_pos', 'pair_id', 'condition'], sort=False, observed=True)[['depth_raw', 'SGID', 'total_variant']].sum()
        for sg, part in grouped.groupby(level=0, sort=False):
            buckets[sg].append(part.droplevel(0))
        logging.info('Read %s frame %d with %d rows', args.source, i + 1, len(frame))
    out = ROOT / 'main/03-differential-compare/data' / f'{args.source}-variant-matrices'
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    for sg, parts in buckets.items():
        combined = pd.concat(parts).groupby(level=[0, 1, 2], sort=False).sum()
        wide = combined.unstack('condition', fill_value=0)
        del combined, parts
        for test, kcol, ncol, min_pairs in [('total', 'total_variant', 'depth_raw', 4), ('sgidshare', 'SGID', 'total_variant', 2)]:
            ki = np.minimum(wide[(kcol, 'Input')], wide[(ncol, 'Input')])
            kp = np.minimum(wide[(kcol, 'IP')], wide[(ncol, 'IP')])
            ni, np_ = wide[(ncol, 'Input')], wide[(ncol, 'IP')]
            keep = ((ni >= 20) & (np_ >= 20)) if test == 'total' else ((ni > 0) & (np_ > 0))
            ki, kp, ni, np_ = [x[keep] for x in (ki, kp, ni, np_)]
            delta = np.log((kp + .5) / (np_ - kp + .5)) - np.log((ki + .5) / (ni - ki + .5))
            pi, pp = (ki + .5) / (ni + 1), (kp + .5) / (np_ + 1)
            weight = (np.maximum(ni * pi * (1 - pi), 1e-6) + np.maximum(np_ * pp * (1 - pp), 1e-6)) / 2
            d = delta.unstack('pair_id')
            w = weight.unstack('pair_id').reindex(index=d.index, columns=d.columns)
            enough = w.gt(0).sum(axis=1) >= min_pairs
            d, w = d.loc[enough].fillna(0), w.loc[enough].fillna(0)
            d.to_csv(out / f'{sg}.{test}.delta.csv.gz', compression='gzip', index_label='chr_pos')
            w.to_csv(out / f'{sg}.{test}.weight.csv.gz', compression='gzip', index_label='chr_pos')
            summary.append({'super_group': sg, 'test': test, 'sites': len(d), 'pairs': len(d.columns), 'min_pairs': min_pairs})
            logging.info('Prepared %s %s: %d sites x %d pairs', sg, test, *d.shape)
    pd.DataFrame({'chr_pos': list(refs), 'ref_base': list(refs.values())}).to_csv(out / 'site-reference.csv.gz', index=False)
    (out / 'summary.json').write_text(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
