#!/usr/bin/env python3
# Purpose: Extract original XLSX baselines and assemble fresh count matrices
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import argparse
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT.parents[1] / 'rawdata/newdata-ER-RNA/23-AcsBiochem-MERR-HRP-seq'
OUT = ROOT / 'main/03-differential-compare/result'

def author_tables():
    for species, name in [('human', 'HEK293T'), ('rat', 'CorticalNeuron')]:
        path = SOURCE / 'GSE227266/processed' / f'GSE227266_allcounts_{name}.xlsx'
        sheet = load_workbook(path, read_only=True, data_only=True).worksheets[0]
        rows = iter(sheet.values)
        header = list(next(rows)); header[0] = 'GeneID'
        counts = pd.DataFrame(rows, columns=header).set_index('GeneID')
        assert counts.index.is_unique and not counts.isna().any().any()
        counts.astype('int64').to_csv(OUT / (species + '.author-counts.tsv'), sep=chr(9))
        suffix = '002' if species == 'human' else '003'
        book = load_workbook(SOURCE / 'supplementary' / f'bi3c00142_si_{suffix}.xlsx', read_only=True, data_only=True)
        sheet = book.worksheets[0]
        data = list(sheet.values)[2 if species == 'human' else 1:]
        columns = ['GeneID', 'GeneName', 'GeneType', 'Transcript_length_bp']
        columns += ['total_log2FC', 'total_padj', 'author_enrich_total', 'author_ncrna_total', 'author_deplete_total', 'small_log2FC', 'small_pvalue', 'author_enrich_small', 'author_ncrna_small'] if species == 'human' else ['small_log2FC', 'small_pvalue', 'author_enrich_small', 'author_ncrna_small']
        table = pd.DataFrame(data, columns=columns).dropna(subset=['GeneID'])
        assert table.GeneID.is_unique
        table.to_csv(OUT / (species + '.author-statistics.tsv'), sep=chr(9), index=False)
        print(species, counts.shape, table.shape, table[['author_enrich_small','author_ncrna_small']].apply(pd.to_numeric).sum().to_dict(), flush=True)
        sheet = book.worksheets[3 if species == 'human' else 1]
        selected = []
        for row in sheet.iter_rows(min_row=3):
            cell = row[0]
            fill = cell.fill.fgColor
            color = fill.rgb if fill.type == 'rgb' else str(fill.indexed) if fill.type == 'indexed' else str(fill.theme)
            selected.append({'GeneName': cell.value, 'GeneType': row[1].value, 'log2FC': row[2].value, 'pvalue': row[3].value, 'fill_type': fill.type, 'fill_color': color})
        pd.DataFrame(selected).to_csv(OUT / (species + '.author-curated-sheet.tsv'), sep=chr(9), index=False)

def fresh_tables():
    samples = pd.read_csv(ROOT / 'main/config/samples.tsv', sep=chr(9))
    for species in ['human', 'rat']:
        selected = samples[samples.species.eq('Homo sapiens' if species == 'human' else 'Rattus norvegicus')]
        pieces = []
        for s in selected.itertuples():
            frame = pd.read_csv(ROOT / 'main/02-align-count/result' / (s.run + '.counts.tsv'), sep=chr(9), header=None, names=['GeneID', s.count_column], index_col=0)
            assert frame.index.is_unique
            pieces.append(frame[~frame.index.str.startswith('__')])
        counts = pd.concat(pieces, axis=1, join='outer')
        assert not counts.isna().any().any()
        counts.astype('int64').to_csv(OUT / (species + '.fresh-counts.tsv'), sep=chr(9))
        print(species, counts.shape, flush=True)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['author', 'fresh'])
    args = parser.parse_args()
    author_tables() if args.mode == 'author' else fresh_tables()

if __name__ == '__main__':
    main()
