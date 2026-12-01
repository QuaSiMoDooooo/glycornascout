# Tools

The tools consume a completed result or external FASTA files.

## Result selection

```bash
glycornascout tool \
  --result /data/results/cell24 \
  --rna-id URS0001BC57AD_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

`--rna-name` selects the same record by public name.

## BLAST

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --blast-task blastn-short \
  --evalue 10 \
  --out blast-result
```

Core parameters:

| Option | Default | Meaning |
| --- | --- | --- |
| `--blast-task` | `blastn-short` | Short or standard nucleotide search |
| `--evalue` | `10` | Maximum expected value |

The result includes HSP coordinates, identity, gaps, strand, query coverage,
aligned sequences and executable provenance.

## Secondary structure

```bash
glycornascout tool \
  --secondary-structure \
  --query query.fa \
  --target target.fa \
  --out structure-result
```

The tool predicts both structures, aligns them with RNAforester and writes
RNAdistance tree and string metrics.

## Motif analysis

```bash
glycornascout tool \
  --motif \
  --site-result results/cell21 \
  --cohort H9 \
  --motif-methods ame,fimo,streme \
  --out motif-result
```

The exporter reads the task's native `all-rtstop-sites.tsv`, separates
`site_enriched=True` and `False` within the selected cohort, and extracts
oriented 51-nt windows from the task reference. Large groups are sampled with a
fixed seed and recorded in `site-motif-summary.json`. Windows with fewer than
26 known bases are removed before native parsing.

Methods:

- AME enrichment;
- FIMO motif occurrences;
- STREME discovery.
