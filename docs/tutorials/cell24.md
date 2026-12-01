# Cell24 full FASTQ tutorial

## Inputs

- a reference ZIP or a prepared Cell24 reference;
- complete FASTQ files;
- one Input and one purified library per source cohort;
- a YAML design.

## Example

```bash
cp examples/rna-analysis.yml cell24.yml
glycornascout identify --config cell24.yml
```

## Expected checks

The native configuration records:

- actual independent library count `N`;
- strict prefilter `count > counts_per_library × N`;
- mapped-read denominators;
- matched capture/Input comparisons;
- right-tail Fisher tests;
- independent BH families;
- effective FDR and RPM fold thresholds.

## Acceptance

Development acceptance for Cell24 compares the candidate table, evidence table,
sample counts and native identification products with the frozen Web baseline.
