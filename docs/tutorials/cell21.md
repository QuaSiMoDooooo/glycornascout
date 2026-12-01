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

Use the resulting site design with `--motif`.

## Acceptance

Development acceptance compares candidate and evidence rows, source-site
counts, projections and annotations with the frozen Web baseline.
