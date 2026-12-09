# Result-linked tools tutorial

## Inspect a result

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-name "RNA one" \
  --blast \
  --query query.fa \
  --out results/blast-rna-one
```

## Compare structures

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS0001BC57AD_10090 \
  --secondary-structure \
  --query reference-structure.fa \
  --out results/structure-rna-one
```

## Run site motifs

Prepare:

- `sequences.fa` with every site sequence;
- `sites.tsv` with site ID, label and oriented coordinates.

Then:

```bash
glycornascout tool \
  --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --out results/motifs
```
