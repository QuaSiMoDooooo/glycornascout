# rPAL-seq

## Source

Catch and release of sialoglycoRNAs enables sequencing-based profiling across
cellular and extracellular material. *bioRxiv* (2025). DOI:
`10.1101/2025.10.04.680438`. Dataset: `GSE308686`.

## Study object

SialoglycoRNA at transcript and family resolution. GlycoRNAScout exposes rPAL-seq
on the RNA route. The native RT-stop branch is retained in the workflow outputs;
GlycoRNA RT-stop mapping is the public site-level identification workflow.

## Library strategy

Catch-and-release capture with Input, IP and control libraries.

## Native analysis

UMI-aware mapping and deconvolution, long-rRNA normalization, paired DESeq2
contrasts and deterministic tie handling.
Each group is processed independently. RNA contrasts use the complete Input,
IP and Control replicate sets. If the paired model cannot be fitted, the
comparison retains normalized descriptive effects with no significance values.

## Evidence unit

RNA or family enrichment under the source contrast.

## Select this workflow when

The experiment follows the rPAL capture design and each group supplies its own
matched Input, IP and Control libraries.
