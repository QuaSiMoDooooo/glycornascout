# Cell21 full FASTQ tutorial

## Inputs

- Cell21 source-only reference ZIP or prepared reference;
- complete FASTQ files;
- at least two independent records for each Input and Enriched group;
- a YAML design.

## Example

```bash
cp examples/site-analysis.yml cell21.yml
glycornascout identify --config cell21.yml
```

## Expected output

Candidate rows preserve:

- source site ID;
- source branch and position;
- projected genomic locus and strand;
- projection count and source;
- RNA annotation interval and identity.

## Downstream motif analysis

Run motif analysis in the same command:

```bash
glycornascout identify \
  --config cell21.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame
```

The prepared positive/control windows are stored under
`analysis/motif/inputs/`; the tool result is stored under
`analysis/motif/run/` and `analysis/motif/motif-result.json`.

## Acceptance

Development acceptance compares candidate and evidence rows, source-site
counts, projections and annotations with the frozen Web baseline.
