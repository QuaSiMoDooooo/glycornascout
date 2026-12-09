# MERR HRP-seq

## Source

Enzyme-Mediated Proximity Labeling Identifies Small RNAs in the Endoplasmic
Reticulum Lumen. *Biochemistry* (2023). Dataset: `GSE227266`.

## Study object

Endoplasmic reticulum lumen RNA.

## Library strategy

HRP-mediated proximity labeling with negative controls and the source total
RNA affinity experiment.

## Native analysis

HISAT2, HTSeq and DESeq2. Small RNA and total RNA use their source-specific
statistical thresholds.

## Evidence unit

ER-proximity enrichment at gene or feature resolution.

## Select this workflow when

the experiment uses HRP-mediated proximity labeling and includes the required
negative and matched comparisons.
