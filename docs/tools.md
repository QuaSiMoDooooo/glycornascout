# Tools

The tools consume a completed result or external FASTA files.

## Result selection

```bash
glycornascout tool \
  --result /data/results/wga-glycorna \
  --rna-id URS0001BC57AD_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

`--rna-name` also accepts the saved annotation name. Use `--group` to select
one group and a candidate ID when several fragments share the same RNA identity.
`--sequence-scope candidate` selects the exact WGA glycoRNA profiling fragment and is the default.
To compare the structure of the complete representative RNA, use
`--sequence-scope reference` with the result and annotated reference ID. The
complete sequence is resolved from the selected task reference.
For site results, use `--interval` with an RNA occurrence such as
`chr1:1000-1100(+)` when several annotated occurrences share an identifier.
Group selectors use the saved public group names, including for older results.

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
  --site-result results/rt-stop-mapping \
  --group H9 \
  --motif-methods ame,fimo,streme \
  --out motif-result
```

The exporter reads the task's native `all-rtstop-sites.tsv`, separates
`site_enriched=True` and `False` within the selected group, and extracts
oriented 51-nt windows from the task reference. Large groups are sampled with a
fixed seed and recorded in `site-motif-summary.json`. Windows with fewer than
26 known bases are removed before native parsing.
Grouped archives are supported, and `--cohort` remains an alias for `--group`.

Methods:

- AME enrichment;
- FIMO motif occurrences;
- STREME discovery.
