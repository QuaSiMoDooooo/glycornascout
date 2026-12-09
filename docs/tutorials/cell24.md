# WGA glycoRNA profiling full FASTQ tutorial

## Inputs

- a reference ZIP or a prepared WGA glycoRNA profiling reference;
- complete FASTQ files;
- one Input and one purified library per source cohort;
- a YAML design.

## Example

```bash
cp examples/rna-analysis.yml wga-glycorna.yml
glycornascout identify --config wga-glycorna.yml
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

Development acceptance for WGA glycoRNA profiling compares the candidate table, evidence table,
sample counts and native identification products with the frozen Web baseline.
