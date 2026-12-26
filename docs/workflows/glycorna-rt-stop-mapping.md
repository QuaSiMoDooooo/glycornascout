# GlycoRNA RT-stop mapping

Use GlycoRNA RT-stop mapping to compare single-base RT-stop signals between
input and enriched libraries. Prepare the FASTQ files and select a reference for
your species. Each reported site carries a strand and a reference coordinate.

## Source

Small RNAs are modified with N-glycans and displayed on the surface of living
cells. *Cell* (2021). Dataset: `GSE136967`.

## Study object

Single-base RT-stop signals associated with repeat, tRNA and genome mapping
branches.

## Library strategy

ManNAz metabolic labeling with Input and enriched libraries. Each technical
source run keeps its own record.

## Native analysis

The workflow performs cascade mapping, branch-specific RT-stop calling,
source-site aggregation, genomic projection and direct RNA annotation.

## Evidence unit

One source-site RT-stop coordinate with explicit branch, strand, reference
position, genomic projection and RNA annotation records.

## Select this workflow when

- the experiment supports RT-stop site resolution;
- Input and enriched conditions can be matched;
- the question concerns site coordinates and their RNA identity.
