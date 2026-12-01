# rPAL-seq

## Source

Catch and release of sialoglycoRNAs enables sequencing-based profiling across
cellular and extracellular material. *bioRxiv* (2025). DOI:
`10.1101/2025.10.04.680438`. Dataset: `GSE308686`.

## Study object

SialoglycoRNA at transcript and family resolution, with a separate site branch.

## Library strategy

Catch-and-release capture with Input, IP and control libraries.

## Native analysis

UMI-aware mapping and deconvolution, long-rRNA normalization, paired DESeq2
contrasts and deterministic tie handling.

## Evidence unit

RNA or family enrichment under the source contrast.

## Select this workflow when

the experiment follows the rPAL capture design and the biosample group can be
kept within one native comparison.
