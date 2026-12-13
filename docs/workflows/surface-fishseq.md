# Surface-FISHseq

## Source

Natural display of nuclear-encoded RNA on the cell surface and its impact on
cell interaction. *Genome Biology* (2020). Dataset: `GSE150237`.

## Study object

Cell-surface-associated RNA genes.

## Library strategy

Membrane purification, FACS with antisense probes, or psoralen crosslinking.

## Native analysis

STAR alignment, featureCounts and DESeq2 with source-specific EL4 and PBMC
contrasts.

## Evidence unit

Condition-level enrichment of a surface-associated RNA gene.

## Select this workflow when

the experiment measures cell-surface RNA through membrane, FACS or psoralen
capture and the comparison is defined within one compatible cohort.
