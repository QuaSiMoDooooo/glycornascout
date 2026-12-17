# SCOOPS-seq

## Source

Cell-surface RNA forms ternary complex with RNA-binding proteins and heparan
sulfate to recruit immune receptors. *Molecular Cell* (2025). Dataset:
`PRJEB88260`.

## Study object

Heparan-sulfate-associated cell-surface RNA.

## Library strategy

Input and SCOOPS libraries in independent groups. The source study uses WT and
EXT2-KO groups with two matched replicates per condition; ordinary submissions
may use any group labels and any nonempty number of Input and SCOOPS libraries
per group.

## Native analysis

Kallisto quantification, median-of-ratios normalization estimated from all
included task libraries, and within-group SCOOPS-versus-Input enrichment
thresholds.

## Evidence unit

Within-group normalized SCOOPS enrichment over Input for a transcript
candidate.

## Design requirement

One or more independent groups. Every group must contain at least one Input
library and at least one SCOOPS library. Counts may differ across groups and
conditions, such as 1v1, 2v2, 3v3, 5v5 or 3v5. The original four-condition,
eight-library example remains reproducible through its frozen template roles.
