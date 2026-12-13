#!/usr/bin/env python3
# Purpose: Build the RNA-level Motif example from the completed pMN WGA and Input comparison
# Created: 2026-12-10
# Creator: Quasimodo
# Last modified: 2026-12-10
"""Select length-matched RNA sequences and freeze their MEME Suite results."""
from __future__ import annotations

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.motif_analysis import METHODS, SEED, digest, fasta_write, read_tsv, run_analysis, save_json, write_tsv


def sequence_key(sequence):
    return sequence.upper().replace('U', 'T')


def match_sequences(positives, controls):
    """Select one distinct control per positive at the same sequence length."""
    rng = random.Random(SEED)
    positive_by_length, control_by_length = defaultdict(list), defaultdict(list)
    for sequence in sorted(positives):
        positive_by_length[len(sequence)].append(sequence)
    for sequence in sorted(controls):
        control_by_length[len(sequence)].append(sequence)
    for length, candidates in sorted(positive_by_length.items()):
        choices = control_by_length[length]
        rng.shuffle(candidates)
        rng.shuffle(choices)
        same_type = defaultdict(deque)
        for sequence in choices:
            same_type[controls[sequence]['rna_type']].append(sequence)
        matched_controls, remaining = set(), []
        for sequence in candidates:
            available = same_type[positives[sequence]['rna_type']]
            if available:
                matched = available.popleft()
                matched_controls.add(matched)
                yield sequence, matched
            else:
                remaining.append(sequence)
        yield from zip(remaining, (sequence for sequence in choices if sequence not in matched_controls))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--job', type=Path, required=True, help='Completed WGA profiling example job')
    parser.add_argument('--resources', type=Path, required=True, help='Installed Motif library directory')
    args = parser.parse_args()
    job, resources = args.job.resolve(), args.resources.resolve()
    target = resources / 'example-rna'
    if target.exists():
        parser.error('The RNA-level example already exists. Use a new resources directory to prepare another copy.')
    result = job / 'analysis/result'
    native = job / 'analysis/native/cohort'
    paths = dict(candidates=result / 'candidates.tsv', candidate_annotations=result / 'candidate-annotations.json',
                 counts=native / 'small-rna.counts.tsv', annotations=native / 'small-rna-annotations.tsv',
                 native_candidates=native / 'glycorna-candidates.tsv', samples=job / 'native-samples.tsv',
                 completion=native / 'complete.json')
    samples = read_tsv(paths['samples'])
    scope = {(row['sample'], row['run'], row['species'], row['cohort'], row['condition']) for row in samples}
    if len(samples) != 2 or scope != {('pMN_Input', 'SRR27034834', 'mouse', 'pMN', 'Input'),
                                      ('pMN_WGA', 'SRR27034830', 'mouse', 'pMN', 'WGA')}:
        raise ValueError('Use the completed mouse pMN WGA and Input pair.')
    if json.loads(paths['completion'].read_text())['status'] != 'completed':
        raise ValueError('The selected WGA comparison is incomplete.')
    annotation = json.loads(paths['candidate_annotations'].read_text())['candidates']
    positives, controls = {}, {}
    native_enriched = {sequence_key(row['sequence']) for row in read_tsv(paths['native_candidates'])
                       if row['enriched'] == 'True'}
    for row in read_tsv(paths['candidates']):
        sequence = sequence_key(row['sequence'])
        if (row['enriched_comparisons'] != 'pMN:pMN_WGA' or row['rna_type'] == 'Genome'
                or sequence not in native_enriched or sequence in positives):
            raise ValueError('The candidate table does not match the pMN WGA comparison.')
        metadata = annotation[row['candidate_id']]
        positives[sequence] = dict(rna_name=metadata.get('rna_name', ''),
                                   rna_id=next(iter(metadata['reference_ids']), ''), rna_type=row['rna_type'])
    control_annotations = {sequence_key(row['sequence']): row for row in read_tsv(paths['annotations'])
                           if row['RNAtype'] != 'Genome'}
    for row in read_tsv(paths['counts']):
        sequence = sequence_key(row['feature_id'])
        meta = control_annotations.get(sequence)
        if meta and float(row['pMN_Input']) > 0 and sequence not in native_enriched:
            controls[sequence] = dict(rna_name=meta['RNAname'], rna_id='', rna_type=meta['RNAtype'])
    pairs = list(match_sequences(positives, controls))
    if len(pairs) < 5:
        raise ValueError('At least five same-length WGA candidate and Input pairs are required.')

    with TemporaryDirectory(prefix='.rna-example-', dir=resources) as temporary:
        directory = Path(temporary)
        run = directory / 'result'
        run.mkdir()
        annotations, pairing = [], []
        for label, sequences, metadata in [('positive', [pair[0] for pair in pairs], positives),
                                            ('control', [pair[1] for pair in pairs], controls)]:
            identifiers = [f'{label}-{index:05d}' for index in range(1, len(sequences) + 1)]
            fasta_write(run / f'{label}.fasta', [(ident, seq.replace('T', 'U')) for ident, seq in zip(identifiers, sequences)])
            for ident, sequence in zip(identifiers, sequences):
                annotations.append(dict(label=label, sequence_id=ident, **metadata[sequence]))
        for index, (positive, control) in enumerate(pairs, 1):
            pairing.append(dict(positive_id=f'positive-{index:05d}', control_id=f'control-{index:05d}',
                                length_nt=len(positive), same_rna_type=positives[positive]['rna_type'] == controls[control]['rna_type']))
        write_tsv(run / 'annotations.tsv', annotations)
        write_tsv(run / 'length-matched-pairs.tsv', pairing)
        save_json(run / 'request.json', dict(mode='rna', species='Mus_musculus', methods=list(METHODS)))
        output = run_analysis(run, resources, lambda **update: print(update['stage'], flush=True))
        output.update(cached=True, example_name='WGA glycoRNA profiling · Mouse pMN')
        output['summary'].update(source_candidates=len(positives), eligible_controls=len(controls),
                                 matched_pairs=len(pairs), same_type_pairs=sum(row['same_rna_type'] for row in pairing))
        output['provenance']['example_source'] = dict(
            workflow='WGA-glycoRNA-profiling', source_job=str(job),
            comparison='pMN_WGA versus pMN_Input', runs=['SRR27034830', 'SRR27034834'],
            selection='One unique Input-detected non-candidate per positive, exact length; same RNA type first',
            sources={key: dict(path=str(path.relative_to(job)), sha256=digest(path)) for key, path in paths.items()})
        save_json(run / 'result.json', output)
        run.rename(target)
    print(json.dumps(dict(summary=output['summary'], motifs={m:len(output[m]) for m in METHODS})))


if __name__ == '__main__':
    main()
