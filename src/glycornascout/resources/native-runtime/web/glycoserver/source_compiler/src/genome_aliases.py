# Purpose: Resolve contig aliases only through the selected assembly's official NCBI sequence report
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""An alias joins one source sequence to one exact local genome contig."""
from __future__ import annotations


def assembly_aliases(path, genome_lengths, assembly_accession):
    with open(path, encoding='utf-8') as stream:
        lines = stream.readlines()
    declared = [line.split(':', 1)[1].strip() for line in lines if line.startswith('# GenBank assembly accession:')]
    if declared != [assembly_accession]:
        raise ValueError('NCBI assembly report accession differs from selected genome: ' + str(declared))
    candidates = {name: {name} for name in genome_lengths}
    # RNAcentral uses the UCSC ``chr`` namespace even when NCBI's UCSC
    # column is ``na``. This is a reversible contig-name transform, never
    # a sequence search or an assembly liftover; sequence verification follows.
    namespace={}
    for name in genome_lengths:
        namespace.setdefault(name.removeprefix('chr'),set()).add(name)
        for alias in {name.removeprefix('chr'),'chr'+name.removeprefix('chr')}:
            candidates.setdefault(alias,set()).add(name)
    for line in lines:
        if line.startswith('#') or not line.strip():
            continue
        values = line.rstrip('\r\n').split('\t')
        if len(values) < 10:
            raise ValueError('NCBI assembly report requires ten sequence columns')
        # RefSeq accession is an alias only when the report explicitly says its
        # sequence equals GenBank. A derived RefSeq may have different bases.
        indexes=(0,4,9,6) if values[5]=='=' else (0,4,9)
        aliases = {values[index] for index in indexes} - {'na', ''}
        found = aliases & set(genome_lengths)
        if not found:
            for alias in (values[0],values[9]):
                if alias!='na':found.update(namespace.get(alias.removeprefix('chr'),()))
        if len(found) > 1:
            raise ValueError('Assembly report maps one source sequence to multiple local contigs: ' + ','.join(sorted(found)))
        if not found:
            continue
        canonical = next(iter(found))
        if int(values[8]) != genome_lengths[canonical]:
            raise ValueError('Assembly report chromosome length differs from selected genome: ' + canonical)
        for alias in aliases:
            candidates.setdefault(alias, set()).add(canonical)
    ambiguous = [alias for alias, targets in candidates.items() if len(targets) != 1]
    if ambiguous:
        raise ValueError('Ambiguous assembly sequence aliases: ' + ','.join(sorted(ambiguous)[:5]))
    return {alias: next(iter(targets)) for alias, targets in candidates.items()}
