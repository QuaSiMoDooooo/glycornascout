# WGA glycoRNA profiling

## Source

Cell surface RNAs control neutrophil recruitment. *Cell* (2024). Dataset:
`GSE224128`.

## Study object

GlycoRNA exact-sequence candidates enriched relative to matched Input.

## Library strategy

Metabolic labeling with Bio, WGA or BioPNG capture and a same-source Input.

## Native analysis

Exact-sequence collapse, ncRNA and genome mapping, all-mapped-read RPM,
right-tail Fisher testing, within-comparison BH and representative source
annotation.

## Evidence unit

An exact RNA sequence with capture/Input counts, all mapped denominators, RPM
fold, p-value and FDR.

## Native gates

- total count strictly greater than `counts_per_library × N`;
- one Input per source cohort;
- one purified library per selected condition;
- FDR below the configured cutoff;
- RPM fold at least the configured minimum.

## Select this workflow when

the question is enrichment of an exact captured RNA sequence and matched Input
libraries are available.
