#!/usr/bin/env python3
# Purpose: Reproduce position-matched 11-mer GC bootstrap, permutation and motif analysis
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
"""Use union(total, SGID) hits and tested sites; coordinates are transcript 1-based."""
import argparse
import json
import logging
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd
import pysam
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[3]
RESULT = ROOT / 'main/03-differential-compare/result'
FIGURE = ROOT / 'main/03-differential-compare/figure'
FASTA = ROOT / 'main/02-align-quantify/data/reference/ncrna_homo.fa'
BASES = np.array(list('ACGT'))
COLORS = {'A': '#449945', 'C': '#1f70a9', 'G': '#ea7827', 'T': '#c22f2f'}


def contexts(keys, fasta):
    rows = []
    lengths = dict(zip(fasta.references, fasta.lengths))
    for key in sorted(keys):
        transcript, position = key.rsplit('_', 1)
        pos = int(position)
        if transcript not in lengths:
            raise ValueError(f'Transcript missing from fixed reference: {transcript}')
        if pos < 1 or pos > lengths[transcript]:
            raise ValueError(f'Invalid transcript coordinate: {key}')
        if pos <= 5 or pos + 5 > lengths[transcript]:
            continue
        sequence = fasta.fetch(transcript, pos - 6, pos + 5).upper()
        if len(sequence) == 11 and set(sequence) <= set('ACGT'):
            rows.append((key, transcript, pos, sequence))
    return pd.DataFrame(rows, columns=['chr_pos', 'transcript_id', 'pos', 'sequence_context'])


def sequence_matrix(frame):
    return np.array([list(x) for x in frame.sequence_context], dtype='U1')


def analyse(stage, hit_keys, rng, resamples):
    hit_flag = stage.chr_pos.isin(hit_keys).to_numpy()
    nucleotide = sequence_matrix(stage)
    gc = np.isin(nucleotide, ['G', 'C']).astype(float)
    strata = []
    for pos in sorted(stage.loc[hit_flag, 'pos'].unique()):
        all_idx = np.flatnonzero(stage.pos.to_numpy() == pos)
        hit = all_idx[hit_flag[all_idx]]
        nonhit = all_idx[~hit_flag[all_idx]]
        if len(nonhit):
            strata.append((int(pos), hit, nonhit, all_idx))
    if not strata:
        raise ValueError('No eligible position-matched non-hit background')
    n_hits = sum(len(s[1]) for s in strata)
    kept = np.concatenate([s[1] for s in strata])
    weights = np.array([len(s[1]) / n_hits for s in strata])
    hit_gc = gc[kept].mean(axis=0)
    bg_gc = sum(w * gc[s[2]].mean(axis=0) for w, s in zip(weights, strata))
    observed = hit_gc - bg_gc
    boot = np.zeros((resamples, 11))
    perm = np.zeros((resamples, 11))
    for b in range(resamples):
        for w, (_, hit, nonhit, _) in zip(weights, strata):
            chosen = rng.choice(nonhit, len(hit), replace=len(nonhit) < len(hit))
            boot[b] += w * gc[chosen].mean(axis=0)
    boot = hit_gc - boot
    for b in range(resamples):
        for w, (_, hit, _, all_idx) in zip(weights, strata):
            chosen = rng.choice(all_idx, len(hit), replace=False)
            remaining = np.setdiff1d(all_idx, chosen, assume_unique=True)
            perm[b] += w * (gc[chosen].mean(axis=0) - gc[remaining].mean(axis=0))
    null_mean = perm.mean(axis=0)
    p = (1 + (np.abs(perm - null_mean) >= np.abs(observed - null_mean)).sum(axis=0)) / (resamples + 1)
    table = pd.DataFrame(dict(position=np.arange(-5, 6), hit_gc=hit_gc, matched_background_gc=bg_gc,
                              delta_gc=observed, ci_low=np.quantile(boot, .025, axis=0),
                              ci_high=np.quantile(boot, .975, axis=0), permutation_p=p,
                              permutation_q=false_discovery_control(p), null_mean=null_mean))
    # Complementary author logo: one position-matched random background draw.
    chosen_bg = np.concatenate([rng.choice(nonhit, len(hit), replace=len(nonhit) < len(hit))
                                for _, hit, nonhit, _ in strata])
    motif = []
    for j, position in enumerate(range(-5, 6)):
        for base in BASES:
            h = (nucleotide[kept, j] == base).mean()
            b = (nucleotide[chosen_bg, j] == base).mean()
            motif.append(dict(position=position, base=base, hit_frequency=h, background_frequency=b,
                              log2_enrichment=np.log2((h + 1e-6) / (b + 1e-6))))
    details = dict(tested_union=len(stage), valid_context_hits=int(hit_flag.sum()),
                   hits_used=n_hits, hits_without_position_background=int(hit_flag.sum()) - n_hits,
                   position_strata=len(strata), bootstrap=resamples, permutations=resamples,
                   seed=42, rng='numpy.default_rng/PCG64', context_length=11,
                   matching='exact transcript numeric position, window=0',
                   significant_positions=table.loc[table.permutation_q < .05, 'position'].tolist())
    stage = stage.copy()
    stage['is_hit'] = hit_flag
    stage['used_hit'] = False
    stage.loc[kept, 'used_hit'] = True
    return table, pd.DataFrame(motif), details, stage


def plot_logo(ax, motif):
    font = FontProperties(family='DejaVu Sans', weight='bold')
    extrema = [0.]
    for position, frame in motif.groupby('position'):
        for positive in [True, False]:
            selected = frame.loc[(frame.log2_enrichment > 0) == positive].sort_values('log2_enrichment', key=abs)
            offset = 0.
            for row in selected.itertuples():
                height = abs(row.log2_enrichment)
                if height < 1e-10:
                    continue
                letter = TextPath((0, 0), 'U' if row.base == 'T' else row.base, size=1, prop=font)
                bounds = letter.get_extents()
                bottom = offset if positive else offset - height
                transform = Affine2D().translate(-bounds.x0, -bounds.y0).scale(.85 / bounds.width, height / bounds.height).translate(position - .425, bottom)
                ax.add_patch(PathPatch(letter, transform=transform + ax.transData, color=COLORS[row.base], lw=0))
                offset += height if positive else -height
            extrema.append(offset)
    ax.axhline(0, color='gray', lw=.7)
    ax.set(xlim=(-5.6, 5.6), ylim=(min(extrema) * 1.1 - .1, max(extrema) * 1.1 + .1),
           xlabel='Position relative to hit', ylabel='Log2 enrichment', xticks=range(-5, 6))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', choices=['author', 'raw'], required=True)
    parser.add_argument('--resamples', type=int, default=500)
    args = parser.parse_args()
    if args.resamples < 1:
        parser.error('--resamples must be positive')
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    out = RESULT / f'{args.source}-sequence-context'
    out.mkdir(parents=True, exist_ok=True)
    FIGURE.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    summaries, tables = [], []
    with pysam.FastaFile(str(FASTA)) as fasta:
        for sg in ['hematopoietic', 'non-hematopoietic']:
            all_keys, hits = set(), set()
            for test in ['total', 'sgidshare']:
                frame = pd.read_csv(RESULT / f'{args.source}-variants' / f'{sg}.{test}.all.csv')
                if frame.chr_pos.duplicated().any():
                    raise ValueError(f'Duplicate site key: {sg}/{test}')
                all_keys.update(frame.chr_pos)
                hits.update(frame.loc[frame.hit, 'chr_pos'])
            stage = contexts(all_keys, fasta)
            table, motif, details, annotated = analyse(stage, hits, rng, args.resamples)
            details.update(super_group=sg, tested_union_before_context_filter=len(all_keys), hits_before_context_filter=len(hits))
            summaries.append(details)
            table['super_group'] = sg
            tables.append(table)
            table.to_csv(out / f'{sg}.delta-gc.csv', index=False)
            motif.to_csv(out / f'{sg}.motif-logodds.csv', index=False)
            annotated.to_csv(out / f'{sg}.site-context.csv.gz', index=False)
            logging.info('%s %s', sg, json.dumps(details))
            fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
            color = '#83639f' if sg == 'hematopoietic' else '#ea7827'
            axes[0].plot(table.position, table.delta_gc, color=color)
            axes[0].fill_between(table.position, table.ci_low, table.ci_high, color=color, alpha=.2)
            significant = table.permutation_q < .05
            axes[0].scatter(table.loc[significant, 'position'], table.loc[significant, 'delta_gc'], color=color, s=32)
            axes[0].axhline(0, color='gray', ls='--', lw=.7)
            axes[0].set(xlabel='Position relative to hit', ylabel='Delta-GC (hit - background)', xticks=range(-5, 6))
            plot_logo(axes[1], motif)
            fig.suptitle(f'{args.source}: {sg}; exact position-matched background')
            for extension in ['pdf', 'png']:
                fig.savefig(FIGURE / f'{args.source}.{sg}.sequence-context.{extension}', dpi=180)
            plt.close(fig)
    pd.concat(tables).to_csv(out / 'delta-gc.csv', index=False)
    (out / 'summary.json').write_text(json.dumps(summaries, indent=2) + '\n')


if __name__ == '__main__':
    main()
