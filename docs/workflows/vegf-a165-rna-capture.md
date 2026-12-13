# VEGF-A165 RNA capture

## Source

GlycoRNA complexed with heparan sulfate regulates VEGF-A signalling. *Nature*
(2025). PMID: `41606331`. Dataset: `GSE279647`.

## Study object

VEGFA165-bound RNA.

## Library strategy

VEGF-A immunoprecipitation, noVEGF control IP and matched Input.

## Native analysis

UMI deduplication, Bowtie2, deterministic tie resolution, centered
IP-control statistics and DESeq2 models.

## Evidence unit

Centered VEGF-IP enrichment against the matched negative and Input libraries.

## Design requirement

One cohort with at least two libraries per compared condition.
