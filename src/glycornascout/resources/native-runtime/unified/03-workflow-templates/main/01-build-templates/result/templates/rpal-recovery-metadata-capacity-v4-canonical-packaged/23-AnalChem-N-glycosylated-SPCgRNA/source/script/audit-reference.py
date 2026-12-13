#!/usr/bin/env python3
# Purpose: Independently audit original RNA sequences against the downloaded reference
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
import collections
import csv
import gzip
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
AUTHOR=Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697/processed')


def stable(name):
    return name.split('.')[0] if name.startswith('ENST') else name


def main():
    records={}
    sequence_to_author=collections.defaultdict(set)
    stable_to_author=collections.defaultdict(set)
    for path in AUTHOR.glob('*csv.gz'):
        if 'miRNA' in path.name:
            continue
        kind='snoRNA' if 'snoRNA' in path.name else 'tRNA'
        with gzip.open(path,'rt',encoding='utf-8-sig') as handle:
            for row in csv.DictReader(handle):
                name=row[kind+'_ID'];seq=row['Sequence'].upper().replace('U','T')
                key=(kind,name)
                if key in records:
                    assert records[key]['sequence']==seq
                records[key]=dict(sequence=seq,exact_id=False,stable_id=False,same_id_sequence=False,
                                  sequence_anywhere=False,author_is_reference_prefix=False,
                                  author_length=len(seq),reference_length=None)
                sequence_to_author[seq].add(key)
                stable_to_author[stable(name)].add(key)
    selected={}
    with (ROOT/'reference/ncrna-metadata.tsv').open() as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            candidates=stable_to_author.get(stable(row['canonical_id']),set())
            if candidates:
                selected[row['subject_id']]=row
            for key in candidates:
                if key[0] != row['rna_class']:
                    continue
                records[key]['stable_id']=True
                records[key]['exact_id'] |= key[1]==row['canonical_id']
    def process(sid,seq):
        for key in sequence_to_author.get(seq,set()):
            records[key]['sequence_anywhere']=True
        if sid in selected:
            row=selected[sid]
            for key in stable_to_author[stable(row['canonical_id'])]:
                if key[0]==row['rna_class']:
                    records[key]['same_id_sequence'] |= records[key]['sequence']==seq
                    records[key]['author_is_reference_prefix'] |= seq.startswith(records[key]['sequence'])
                    records[key]['reference_length']=len(seq)
    sid=None;seq=[]
    with (ROOT/'reference/ncrna.fa').open() as handle:
        for line in handle:
            if line.startswith('>'):
                if sid is not None:
                    process(sid,''.join(seq))
                sid=line[1:].strip();seq=[]
            else:
                seq.append(line.strip())
        if sid is not None:
            process(sid,''.join(seq))
    with (ROOT/'result/author-reference-sequence-audit.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t')
        fields=['exact_id','stable_id','same_id_sequence','sequence_anywhere','author_is_reference_prefix']
        writer.writerow(['rna_class','author_rna_id',*fields,'author_length','reference_length'])
        for (kind,name),row in sorted(records.items()):
            writer.writerow([kind,name,*[int(row[field]) for field in fields],row['author_length'],row['reference_length']])
    with (ROOT/'result/author-reference-coverage.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t');writer.writerow(['rna_class','author_union_ids',*fields])
        for kind in ['snoRNA','tRNA']:
            subset=[r for (k,n),r in records.items() if k==kind]
            writer.writerow([kind,len(subset),*[sum(r[f] for r in subset) for f in fields]])


if __name__=='__main__':
    main()
