#!/usr/bin/env python3
# Purpose: Count weighted BLAST hits and audit independent estimates against GEO tables
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import collections
import concurrent.futures
import multiprocessing
import os
import csv
import gzip
import json
import logging
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[1]
AUTHOR = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25-AnalChem-O‑Glycosylated -TnORNA/GSE277697/processed')
SAMPLES = [('SRR30750800', 'GSM8527817', 'CA-O'), ('SRR30750799', 'GSM8527818', 'PCA-O')]


def read_author(sample, label, kind):
    path = AUTHOR / f'{sample}_{label}-{kind}.csv.gz'
    with gzip.open(path, 'rt', encoding='utf-8-sig') as handle:
        records = {}
        for row in csv.DictReader(handle):
            name = row[{'miRNA': 'Gene', 'snoRNA': 'snoRNA_ID', 'tRNA': 'tRNA_ID'}[kind]]
            if name in records:
                raise ValueError(f'Duplicate author ID: {path}, {name}')
            records[name] = dict(count=float(row['Counts']), tpm=float(row['TPM']),
                                 length=int(row['Length' if kind == 'miRNA' else 'length']))
        return records


_COUNT_METADATA = None
_COUNT_WEIGHTS = None


def count_chunk(path):
    all_hits = collections.Counter()
    best = collections.Counter()
    fraction = collections.Counter()
    diagnostics = collections.Counter()
    current = None
    hits = {}
    subjects = set()

    def commit():
        if not hits:
            return
        abundance = _COUNT_WEIGHTS[current]
        diagnostics['queries_with_hits'] += 1
        diagnostics['reads_with_hits'] += abundance
        if len(subjects) >= 500:
            diagnostics['queries_reaching_default_500_subject_cap'] += 1
            diagnostics['reads_reaching_default_500_subject_cap'] += abundance
        maximum = max(hits.values())
        winners = [key for key, score in hits.items() if abs(score - maximum) < 1e-6]
        for key in hits:
            all_hits[key] += abundance
        for key in winners:
            best[key] += abundance
            fraction[key] += abundance / len(winners)

    with gzip.open(path, 'rt') as handle:
        for row in csv.reader(handle):
            if len(row) != 15:
                raise ValueError(f'Unexpected BLAST schema: {row}')
            if row[0] != current:
                commit()
                current = row[0]
                hits = {}
                subjects = set()
            sid = row[1]
            item = _COUNT_METADATA[sid]
            key = (item['rna_class'], item['canonical_id'])
            hits[key] = max(hits.get(key, -math.inf), float(row[-1]))
            subjects.add(sid)
            diagnostics['hsp_rows'] += 1
    commit()
    return all_hits, best, fraction, diagnostics


def count_blast(run_id, branch, metadata):
    global _COUNT_METADATA, _COUNT_WEIGHTS
    prefix = run_id + ('.adapter' if branch == 'adapter' else '')
    directory = ROOT / 'data/blast' / prefix
    chunk_names = json.loads((directory / 'chunks.json').read_text())
    if not all((directory / name).with_suffix('.done.json').exists() for name in chunk_names):
        raise ValueError(f'Incomplete BLAST chunks: {directory}')
    cache = ROOT / f'result/{prefix}.count-cache.json.gz'
    if cache.exists():
        with gzip.open(cache,'rt') as handle:
            cached=json.load(handle)
        return tuple(collections.Counter({(kind,name):value for kind,name,value in rows}) for rows in cached)
    weights = {}
    with (ROOT / 'data' / f'{prefix}.weights.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            weights[row['query_id']] = int(row['count'])
    _COUNT_METADATA=metadata
    _COUNT_WEIGHTS=weights
    paths=[(directory/name).with_suffix('.csv.gz') for name in chunk_names]
    counters=[collections.Counter() for _ in range(4)]
    workers=min(int(os.environ.get('COUNT_WORKERS','8')),len(paths))
    if workers == 1:
        parts=map(count_chunk,paths)
        for part in parts:
            for target,source in zip(counters,part):
                target.update(source)
    else:
        # Linux fork shares the immutable reference and abundance maps across chunks.
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers,
                mp_context=multiprocessing.get_context('fork')) as pool:
            for i,part in enumerate(pool.map(count_chunk,paths),1):
                for target,source in zip(counters,part):
                    target.update(source)
                if i % 10 == 0:
                    logging.info('%s counted %d/%d chunks',prefix,i,len(paths))
    all_hits,best,fraction,diagnostics=counters
    (ROOT / f'result/{prefix}.blast-diagnostics.json').write_text(json.dumps(diagnostics, indent=2) + '\n')
    with gzip.open(cache,'wt') as out:
        json.dump([[[kind,name,value] for (kind,name),value in counter.items()]
                   for counter in [all_hits,best,fraction]],out)
    _COUNT_WEIGHTS=None
    _COUNT_METADATA=None
    return all_hits,best,fraction


def count_mirdeep(run_id, branch):
    path = ROOT / f'result/mirdeep/{branch}/{run_id}/miRNAs_expressed_all_samples_reproduce.csv'
    maximum = {}
    summed = collections.Counter()
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            name = row['#miRNA'].removeprefix('hsa-')
            count = float(row['read_count'])
            maximum[name] = max(maximum.get(name, 0), count)
            summed[name] += count
    return maximum, summed


def correlation(x, y, method):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float('nan')
    return float(method(x, y).statistic)


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    with (ROOT / 'reference/ncrna-metadata.tsv').open() as handle:
        metadata = {row['subject_id']: row for row in csv.DictReader(handle, delimiter='\t')}
    lengths = {(row['rna_class'], row['canonical_id']): int(row['length']) for row in metadata.values()}
    universe = collections.defaultdict(set)
    for row in metadata.values():
        universe[row['rna_class']].add(row['canonical_id'])
    with (ROOT / 'reference/hsa-mature.fa').open() as handle:
        header = None
        for line in handle:
            if line.startswith('>'):
                header = line[1:].strip().removeprefix('hsa-')
                universe['miRNA'].add(header)
            else:
                lengths['miRNA', header] = len(line.strip())
    summaries = []
    plotting = []
    for branch in ['literal', 'adapter']:
        for run_id, sample, label in SAMPLES:
            logging.info('Counting %s %s', branch, run_id)
            all_hits, best, fractional = count_blast(run_id, branch, metadata)
            mirna, mirna_sum = count_mirdeep(run_id, branch)
            for kind in ['miRNA', 'snoRNA', 'tRNA']:
                author = read_author(sample, label, kind)
                if kind == 'miRNA':
                    observed = {name: value for name, value in mirna.items() if value > 0}
                else:
                    observed = {name: value for (typ, name), value in all_hits.items() if typ == kind and value > 0}
                # Compare Ensembl transcript versions by stable ID, retaining both source IDs.
                by_stable = collections.defaultdict(list)
                for name in universe[kind]:
                    if name.startswith('ENST'):
                        by_stable[name.split('.')[0]].append(name)
                rename = {}
                for name in author:
                    if name not in universe[kind] and name.startswith('ENST'):
                        candidates = by_stable[name.split('.')[0]]
                        if len(candidates) == 1:
                            rename[candidates[0]] = name
                        elif len(candidates) > 1:
                            raise ValueError(f'Ambiguous transcript mapping for {name}: {candidates}')
                original_name = {rename.get(name, name): name for name in universe[kind]}
                observed = {rename.get(name, name): value for name, value in observed.items()}
                compared_universe = {rename.get(name,name) for name in universe[kind]}
                get_length = lambda name: lengths[kind, original_name.get(name,name)]
                common = set(author) & set(observed)
                ids = sorted(author)
                original = np.array([author[name]['count'] for name in ids])
                estimated = np.array([observed.get(name, 0) for name in ids])
                relative = np.abs(estimated - original) / original
                rpk_total = sum(count / get_length(name) for name, count in observed.items())
                count_total = sum(observed.values())
                author_tpm = np.array([author[name]['tpm'] for name in ids])
                reproduced_tpm = np.array([observed.get(name,0)/get_length(name)/rpk_total*1e6
                                           if observed.get(name,0) else 0 for name in ids])
                top = lambda d: set(sorted(d, key=d.get, reverse=True)[:20])
                metrics = dict(branch=branch, run=run_id, sample=sample, rna_class=kind,
                               author_ids=len(author), exact_reference_author_ids=len(set(author) & universe[kind]),
                               reference_author_ids=len(set(author) & compared_universe),
                               detected_ids=len(observed), overlap_ids=len(common),
                               recall=len(common)/len(author), precision=len(common)/len(observed) if observed else 0,
                               jaccard=len(common)/len(set(author)|set(observed)),
                               spearman=correlation(original, estimated, spearmanr),
                               pearson_log1p=correlation(np.log1p(original), np.log1p(estimated), pearsonr),
                               fraction_counts_exact=float(np.mean(original == estimated)),
                               fraction_counts_within_5pct=float(np.mean(relative <= 0.05)),
                               fraction_tpm_within_5pct=float(np.mean(np.abs(reproduced_tpm-author_tpm)/author_tpm<=0.05)),
                               median_count_ratio_shared=float(np.median([observed[n]/author[n]['count'] for n in common])) if common else float('nan'),
                               author_count_sum=float(sum(original)), reproduced_count_sum=float(count_total),
                               author_tpm_sum=sum(r['tpm'] for r in author.values()),
                               reproduced_tpm_sum=1e6 if rpk_total else 0,
                               top20_overlap=len(top({n:r['count'] for n,r in author.items()}) & top(observed)))
                metrics['numerical_acceptance'] = 'PASS' if metrics['recall'] >= 0.9 and metrics['spearman'] >= 0.9 and metrics['fraction_counts_within_5pct'] >= 0.9 else 'FAIL'
                summaries.append(metrics)
                output = ROOT / f'result/{run_id}.{branch}.{kind}.comparison.tsv'
                with output.open('w') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(['rna_id','reference_rna_id','id_match_mode','author_present','reference_present','author_count','reproduced_count','best_tie_full_count','best_tie_fractional_count','mirdeep_precursor_sum','author_tpm','reproduced_class_tpm','reproduced_class_cpm','reproduced_class_rpkm','length'])
                    for name in sorted(set(author)|set(observed)):
                        a = author.get(name)
                        ref_name = original_name.get(name,name)
                        length = lengths.get((kind,ref_name), a['length'] if a else None)
                        count = observed.get(name,0)
                        mode = 'exact' if name in universe[kind] else ('ensembl_stable_id' if name in compared_universe else 'absent')
                        writer.writerow([name,ref_name if name in compared_universe else 'NA',mode,int(a is not None),int(name in compared_universe), a['count'] if a else 'NA',count,
                                         best.get((kind,ref_name),0) if kind != 'miRNA' else 'NA',
                                         fractional.get((kind,ref_name),0) if kind != 'miRNA' else 'NA',
                                         mirna_sum.get(name,0) if kind == 'miRNA' else 'NA',
                                         a['tpm'] if a else 'NA',count/length/rpk_total*1e6 if count and rpk_total else 0,
                                         count/count_total*1e6 if count_total else 0,
                                         count/length/count_total*1e9 if count_total else 0,length])
                if branch == 'adapter':
                    plotting.append((label,kind,original,estimated,metrics))
    with (ROOT / 'result/acceptance-metrics.tsv').open('w') as handle:
        writer = csv.DictWriter(handle,fieldnames=list(summaries[0]),delimiter='\t')
        writer.writeheader();writer.writerows(summaries)
    (ROOT / 'result/acceptance-metrics.json').write_text(json.dumps(summaries,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,3,figsize=(12,7),constrained_layout=True)
    for ax,(label,kind,x,y,m) in zip(axes.flat,plotting):
        ax.scatter(np.log10(1+x),np.log10(1+y),s=6,alpha=.4,color={'miRNA':'#83639f','snoRNA':'#ea7827','tRNA':'#1f70a9'}[kind])
        limit=max(np.max(np.log10(1+x)),np.max(np.log10(1+y)))
        ax.plot([0,limit],[0,limit],color='grey',linewidth=.7)
        ax.set_title(f'{label} {kind}: recall={m["recall"]:.1%}, rho={m["spearman"]:.3f}')
        ax.set_xlabel('Author log10(Counts + 1)');ax.set_ylabel('Reproduced log10(Counts + 1)')
    fig.savefig(ROOT/'result/count-concordance.png',dpi=180)
    fig.savefig(ROOT/'result/count-concordance.pdf')
    plt.close(fig)


if __name__ == '__main__':
    main()
