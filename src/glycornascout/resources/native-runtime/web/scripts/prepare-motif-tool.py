#!/usr/bin/env python3
# Purpose: Freeze multispecies RBP libraries and the completed unified Cell21 Motif example
# Created: 2026-11-21
# Creator: Quasimodo
# Last modified: 2026-11-24
"""Build ignored runtime resources from the project's read-only motif experiment."""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.motif_analysis import (PARAMETERS, base_profile, digest, fasta_write, parse_ame,
                                       parse_fasta, parse_streme, prepare_windows, read_tsv,
                                       save_json, summarize_fimo, write_tsv)


def annotate_example(example: Path, annotation: Path) -> None:
    """Join the frozen example's sites to matching GRCh38 Cell21 BED12 annotations."""
    sites = read_tsv(example / 'sites.tsv')
    ids = {site['rna_id'] for site in sites}
    annotations = defaultdict(list)
    with annotation.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            rna_id = row['primary_rna_id']
            if row['genome_compatible'] != 'True' or rna_id not in ids:
                continue
            key = (rna_id, row['chrom'], row['strand'])
            start = int(row['start'])
            sizes = [int(part) for part in row['block_sizes'].rstrip(',').split(',')]
            offsets = [int(part) for part in row['block_starts'].rstrip(',').split(',')]
            blocks = [(start + offset, start + offset + size)
                      for offset, size in zip(offsets, sizes, strict=True)]
            annotations[key].append((row, blocks))
    locations = []
    for site in sites:
        if site['label'] != 'positive' or site['assembly'] != 'GRCh38':
            continue
        key = (site['rna_id'], site['chrom'], site['strand'])
        site_start, site_end = int(site['start0']), int(site['end0'])
        matches = set()
        for row, blocks in annotations[key]:
            strand = row['strand']
            transcript_blocks = blocks if strand == '+' else reversed(blocks)
            preceding_bases = 0
            for start, end in transcript_blocks:
                if start <= site_start < site_end <= end:
                    within_block = site_start - start + 1 if strand == '+' else end - site_start
                    matches.add((int(row['start']), int(row['end']),
                                 preceding_bases + within_block, row['rna_name']))
                    break
                preceding_bases += end - start
        for start, end, position, name in sorted(matches):
            locations.append(dict(site_id=site['site_id'], rna_start0=start, rna_end0=end,
                                  rna_position=position, rna_name=name))
    temporary = example / '.rna-locations.tsv.tmp'
    write_tsv(temporary, locations, ['site_id', 'rna_start0', 'rna_end0', 'rna_position', 'rna_name'])
    temporary.replace(example / 'rna-locations.tsv')
    print(json.dumps(dict(annotation=str(annotation), annotation_sha256=digest(annotation),
                          sites=len({row['site_id'] for row in locations}), locations=len(locations))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    project = Path(__file__).resolve().parents[3]
    parser.add_argument('--source', type=Path, default=project / 'test/tool-motif-analysis')
    parser.add_argument('--output', type=Path, default=project / 'main/webserver/runtime/motif-resources')
    parser.add_argument('--example-annotation', type=Path,
                        help='GRCh38 unified Cell21 annotation-metadata.tsv used by the motif example')
    parser.add_argument('--annotate-example-only', action='store_true',
                        help='Add RNA genome intervals to an existing frozen example')
    args = parser.parse_args()
    if args.annotate_example_only:
        if args.example_annotation is None:
            parser.error('--annotate-example-only requires --example-annotation')
        annotate_example(args.output.resolve() / 'example', args.example_annotation.resolve())
        return
    source, output = args.source.resolve(), args.output.resolve()
    if (output / 'catalog.json').exists():
        raise SystemExit('Output already has a catalog. Use a separate --output for a new snapshot.')
    cisbp = source / 'reference/rbp-motifs/CISBP-RNA_2.00'
    species_rows = defaultdict(lambda: defaultdict(list))
    # The primary CISBP table assigns one selected motif per RBP and preserves
    # the same 599-motif human family used by the completed experiment.
    with (cisbp / 'RBP_Information.txt').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            path = cisbp / 'pwms' / f"{row['Motif_ID']}.txt"
            if row['RBP_Status'] in {'D', 'I'} and path.is_file() and path.stat().st_size:
                species_rows[row['RBP_Species']][row['Motif_ID']].append(row)
    (output / 'libraries').mkdir(parents=True, exist_ok=True)
    matrix_cache = {}
    species = []
    used_ids = set()
    for organism, by_motif in sorted(species_rows.items()):
        ident = re.sub('[^A-Za-z0-9_]+', '_', organism)
        if ident in used_ids:
            raise ValueError('Species key collision: ' + organism)
        used_ids.add(ident)
        motifs = {}
        meme = ['MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n']
        for motif_id, rows in sorted(by_motif.items()):
            if motif_id not in matrix_cache:
                matrix = [[float(row[base]) for base in 'ACGU']
                          for row in read_tsv(cisbp / 'pwms' / f'{motif_id}.txt')]
                if not matrix or any(len(row) != 4 or abs(sum(row) - 1) > 0.02 or min(row) < 0 for row in matrix):
                    raise ValueError('Invalid probability matrix: ' + motif_id)
                matrix_cache[motif_id] = matrix
            matrix = matrix_cache[motif_id]
            tool_id = motif_id.replace('.', '_')
            motifs[tool_id] = dict(source_id=motif_id, rbp=' | '.join(sorted({r['RBP_Name'] for r in rows})),
                                   evidence=sorted({r['RBP_Status'] for r in rows}),
                                   source_types=sorted({r['MSource_Type'] for r in rows}), matrix=matrix)
            meme.append(f'MOTIF {tool_id}\nletter-probability matrix: alength= 4 w= {len(matrix)}\n' +
                        '\n'.join(' '.join(f'{value:.8g}' for value in row) for row in matrix) + '\n')
        path = output / 'libraries' / ident
        path.with_suffix('.meme').write_text('\n'.join(meme), encoding='utf-8')
        save_json(path.with_suffix('.json'), motifs)
        direct = {mid for mid, rows in by_motif.items() if any(row['RBP_Status'] == 'D' for row in rows)}
        species.append(dict(value=ident, label=organism.replace('_', ' '), motif_count=len(motifs),
                            direct_motif_count=len(direct), inferred_motif_count=len(motifs) - len(direct)))
    example = output / 'example'
    example.mkdir(exist_ok=True)
    rows = read_tsv(source / 'result/windows/reference-unified.windows.tsv')
    rows = [row for row in rows if row['label'] in {'glycoRNA-only', 'input-only'}]
    site_rows, fasta = [], []
    for row in rows:
        ident = row['record_id']
        fasta.append((ident, row['sequence']))
        site_rows.append(dict(site_id=ident, sequence_id=ident, position=26,
                              label='positive' if row['label'] == 'glycoRNA-only' else 'control',
                              rna_id=row['rna_id'], rna_type=row['rna_type'], assembly='GRCh38',
                              chrom=row['chrom'], start0=row['start'], end0=row['end'], strand=row['strand'],
                              source_site_id=row['source_site_id']))
    fasta_write(example / 'sequences.fasta', fasta)
    write_tsv(example / 'sites.tsv', site_rows)
    if args.example_annotation is not None:
        annotate_example(example, args.example_annotation.resolve())
    _, summary = prepare_windows((example / 'sequences.fasta').read_text(), (example / 'sites.tsv').read_text())
    windows = source / 'result/windows'
    positives = list(parse_fasta((windows / 'reference-unified.positive.dedup90.fasta').read_text()).values())
    controls = list(parse_fasta((windows / 'reference-unified.negative.dedup90.fasta').read_text()).values())
    summary.update(positive_analyzed=len(positives), control_analyzed=len(controls))
    known = source / 'result/motif/known-rbp-ame'
    motifs = json.loads((output / 'libraries/Homo_sapiens.json').read_text())
    id_map = {}
    for label, source_label in [('positive', 'positive'), ('control', 'negative')]:
        for row in read_tsv(known / f'tool-fasta/reference-unified.{source_label}.dedup90.meme-safe.tsv'):
            id_map[f"{label}:{row['tool_sequence_id']}"] = dict(site_id=row['original_header'].split('|')[0])
    fimo, hits, total = summarize_fimo(known / 'fimo-cisbp-human-reference-unified-positive/fimo.tsv',
                                      known / 'fimo-cisbp-human-reference-unified-negative/fimo.tsv',
                                      motifs, len(positives), len(controls), id_map)
    result = dict(schema_version=1, cached=True, methods=['ame', 'fimo', 'streme'], species='Homo_sapiens',
                  example_name='21-Cell-GSE136967 · Unified reference · GRCh38',
                  library=dict(name='CISBP-RNA', release='2.00', motif_count=len(motifs), evidence='Direct (D) and inferred (I) RBP associations'),
                  parameters={**PARAMETERS, 'dedup_parameters':'-c 0.90 -n 8 -G 1 -g 1 -d 0 -M 0 -T 2'},
                  summary=summary, base_profile=base_profile(positives, controls),
                  ame=parse_ame(known / 'ame-cisbp-human-reference-unified/ame.tsv', motifs), fimo=fimo,
                  streme=parse_streme(source / 'result/motif/streme-reference-unified/streme.xml'),
                  hits=hits, hit_total=total, motifs=motifs,
                  provenance=dict(source=str(source.relative_to(project)),
                                  source_summary_sha256=digest(known / 'known-rbp-ame-summary.json'),
                                  software={'ame': '5.5.8', 'fimo': '5.5.8', 'streme': '5.5.8', 'cd-hit-est': '4.8.1'},
                                  input_sha256={name: digest(example / name) for name in ('sequences.fasta', 'sites.tsv')},
                                  library_sha256=digest(output / 'libraries/Homo_sapiens.meme')))
    save_json(example / 'result.json', result)
    for method in result['methods']:
        data = [{k: v for k, v in row.items() if k not in {'positions', 'matrix'}} for row in result[method]]
        write_tsv(example / f'{method}-summary.tsv', data)
    raw = {'ame.tsv': known / 'ame-cisbp-human-reference-unified/ame.tsv',
           'fimo-positive.tsv': known / 'fimo-cisbp-human-reference-unified-positive/fimo.tsv',
           'fimo-control.tsv': known / 'fimo-cisbp-human-reference-unified-negative/fimo.tsv',
           'streme.xml': source / 'result/motif/streme-reference-unified/streme.xml',
           'streme-sites.tsv': source / 'result/motif/streme-reference-unified/sites.tsv',
           'streme.txt': source / 'result/motif/streme-reference-unified/streme.txt'}
    for name, path in raw.items():
        shutil.copyfile(path, example / name)
    for label, source_label in [('positive', 'positive'), ('control', 'negative')]:
        shutil.copyfile(known / f'tool-fasta/reference-unified.{source_label}.dedup90.meme-safe.fasta',
                        example / f'{label}.dedup.fasta')
        for kind in ['tsv', 'removed.tsv']:
            shutil.copyfile(windows / f'reference-unified.{source_label}.dedup90.{kind}',
                            example / f'{label}.clusters.{kind}')
    result['provenance']['source_sha256'] = {str(path.relative_to(project)): digest(path) for path in
                                           [source / 'result/windows/reference-unified.windows.tsv', *raw.values()]}
    save_json(example / 'result.json', result)
    write_tsv(example / 'fimo-sequence-map.tsv', [dict(group=key.split(':')[0], sequence_id=key.split(':')[1], **value)
                                               for key, value in id_map.items()])
    catalog = dict(schema_version=1, library='CISBP-RNA', release='2.00',
                   source_url='https://cisbp-rna.ccbr.utoronto.ca/',
                   source_table='RBP_Information.txt', source_sha256=digest(cisbp / 'RBP_Information.txt'),
                   species=species, example=dict(name=result['example_name'], species='Homo_sapiens', summary=summary,
                                                sha256=result['provenance']['input_sha256']),
                   parameters=PARAMETERS)
    save_json(output / 'catalog.json', catalog)
    print(json.dumps(dict(species=len(species), human_motifs=len(motifs), example=summary)))


if __name__ == '__main__':
    main()
