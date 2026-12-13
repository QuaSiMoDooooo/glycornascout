#!/usr/bin/env python3
# Purpose: Restore original RNAcentral Ensembl contig labels without moving or dropping loci
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30

import csv
import gzip
import hashlib
from pathlib import Path


# RNAcentral mapping downloads Ensembl genomes, not NCBI assembly-report FASTAs.
# The local builder only renamed BED chromosome strings to report accessions.
# These exact resources have been independently compared with Ensembl FASTAs.
EVIDENCE = {
    'rat': dict(assembly='GRCr8', contig='MT', raw_contig='chrM', length=16300,
        sequence_sha256='346c1337edd7a502f78e7b7ad741dc968afc90ab6db94239d57e75c41c756f1d',
        bed='rattus_norvegicus.GRCr8.bed.gz',
        bed_sha256='9ee73cf6d8becee9498368df5f5735c2d02bb51271c02c26da6a74176b08733f',
        features_sha256='0ad1a77b7944d318c097b7ac1b1356ee302f89514b798625efcb21eb9717dcda',
        report_ids=['chrM', 'CM070413.1'], report_length=16315,
        url='https://ftp.ensembl.org/pub/release-116/fasta/rattus_norvegicus/dna/Rattus_norvegicus.GRCr8.dna.primary_assembly.MT.fa.gz'),
    'arabidopsis': dict(assembly='TAIR10', contig='Mt', raw_contig='chrMt', length=366924,
        sequence_sha256='fc38fe23e0059d17f7017cbc2b406b4afbbbfda33770179e07665778ab4a2d85',
        bed='arabidopsis_thaliana.TAIR10.bed.gz',
        bed_sha256='8f2348545a262c49a45d24bdb515eb5c44bb53f6b3f5a10eb34a9dafa3238da7',
        features_sha256='f27c764d78c77d3056fdbc33716a59073b32a8074871449d8e3c08b1d470b0b8',
        report_ids=['MT', 'BK010421.1', 'NC_037304.1'], report_length=367808,
        url='https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.chromosome.Mt.fa.gz'),
}
RNACENTRAL_COMMIT = '91b63b426a888e668e3efa5d21aadc2d599185e3'


def digest(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def indexed_sequence(path, contig):
    """Read a short source contig via existing FAI; never create/change an index."""
    with Path(str(path) + '.fai').open() as handle:
        entries = [row for row in csv.reader(handle, delimiter='\t') if row[0] == contig]
    if len(entries) != 1:
        raise ValueError('Missing/duplicate selected genome contig: ' + contig)
    _, length, offset, bases, width, *_ = entries[0]
    length, offset, bases, width = map(int, [length, offset, bases, width])
    with Path(path).open('rb') as handle:
        handle.seek(offset)
        raw = handle.read(((length - 1) // bases) * width + ((length - 1) % bases) + 1)
    sequence = raw.replace(b'\n', b'').replace(b'\r', b'').upper()
    if len(sequence) != length:
        raise ValueError('Genome FAI does not describe the selected sequence')
    return sequence


def verified_mitochondrial_alias(species, assets, fields, lengths):
    evidence = EVIDENCE.get(species)
    if evidence is None or int(fields[8]) != evidence['report_length']:
        raise ValueError('Unapproved genome assembly length mismatch: ' + fields[0])
    identifiers = [fields[i] for i in [0, 4, 6, 9] if fields[i] != 'na']
    if set(identifiers) != set(evidence['report_ids']) or fields[3] != 'Mitochondrion':
        raise ValueError('Mitochondrial report identifiers differ from audited evidence')
    target = evidence['contig']
    if lengths.get(target) != evidence['length']:
        raise ValueError('Selected Ensembl mitochondrial length differs from audited source')
    genome = Path(assets['genome_fai']).with_suffix('')
    sequence = indexed_sequence(genome, target)
    if hashlib.sha256(sequence).hexdigest() != evidence['sequence_sha256']:
        raise ValueError('Selected mitochondrial sequence differs from official Ensembl source')
    reference = Path(assets['features']).parents[4]
    raw = reference / 'main/01-download/data/raw/rnacentral-28.0' / evidence['bed']
    if digest(raw) != evidence['bed_sha256'] or digest(assets['features']) != evidence['features_sha256']:
        raise ValueError('RNAcentral BED or built feature source differs from audited evidence')
    metadata = Path(assets['features']).with_suffix('.tsv')
    source_keys = set()
    with gzip.open(raw, 'rt') as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if row[0] == evidence['raw_contig']:
                source_keys.add((row[3], row[1], row[2], row[5], 'snoRNA' if row[13] == 'scaRNA' else row[13]))
    matched = 0
    with metadata.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['chrom'] not in identifiers:
                continue
            key = (row['urs'], row['start'], row['end'], row['strand'], row['feature_class'])
            if key not in source_keys:
                raise ValueError('Built mitochondrial locus no longer matches original RNAcentral coordinates')
            if not 0 <= int(row['start']) < int(row['end']) <= len(sequence):
                raise ValueError('RNAcentral mitochondrial locus outside audited Ensembl sequence')
            matched += 1
    if not matched:
        raise ValueError('No original RNAcentral mitochondrial feature verified')
    return target, dict(evidence, raw_bed=str(raw), source_loci_verified=matched,
                       reason='restore_original_RNAcentral_Ensembl_label_not_NCBI_coordinate_liftover',
                       rnacentral_import_commit=RNACENTRAL_COMMIT)


def adapt(assets, species, destination):
    with Path(assets['genome_fai']).open() as handle:
        lengths = {row[0]: int(row[1]) for row in csv.reader(handle, delimiter='\t')}
    aliases = {}
    exceptions = []
    with Path(assets['assembly_report']).open() as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if len(fields) < 10 or fields[1] != 'assembled-molecule':
                continue
            identifiers = [fields[i] for i in [0, 4, 6, 9] if fields[i] != 'na']
            expanded = identifiers + [item.removeprefix('chr') for item in identifiers]
            if fields[0] in ['MT', 'chrM', 'mitochondrion_genome']:
                expanded += ['MT', 'Mito', 'mitochondrion_genome', 'Mt']
            if fields[0] == 'Pltd':
                expanded += ['Pt']
            targets = sorted(set(expanded).intersection(lengths))
            if len(targets) > 1:
                raise ValueError('Ambiguous genome aliases: ' + str(fields))
            if not targets:
                continue
            target = targets[0]
            if lengths[target] != int(fields[8]):
                target, evidence = verified_mitochondrial_alias(species, assets, fields, lengths)
                exceptions.append(evidence)
            for alias in identifiers:
                if alias in aliases and aliases[alias] != target:
                    raise ValueError('Conflicting genome alias: ' + alias)
                aliases[alias] = target
    count = 0
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(destination.name + '.partial')
    with Path(assets['features']).open() as source, partial.open('w') as output:
        for row in csv.reader(source, delimiter='\t'):
            target = aliases.get(row[0], row[0] if row[0] in lengths else None)
            if target is None or not 0 <= int(row[1]) < int(row[2]) <= lengths[target]:
                raise ValueError('EV feature is absent from or outside verified genome contig: ' + row[0])
            row[0] = target
            output.write('\t'.join(row) + '\n')
            count += 1
    partial.replace(destination)
    return dict(assembly_report=assets['assembly_report'], genome_fai=assets['genome_fai'],
                source_features=assets['features'], rows=count, aliases=aliases,
                coordinate_exceptions=exceptions, intervals_and_feature_ids_unchanged=True)
