# Result-linked tools tutorial

## Search with the candidate fragment

BLAST defaults to `blastn-short`, E-value `10`, and the candidate sequence
when the target comes from a result. For WGA glycoRNA profiling, this is the
exact enriched fragment.

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS000062D1CA_10090 \
  --sequence-scope candidate \
  --blast \
  --query query.fa \
  --out results/blast-rna-one
```

## Compare full-length structures

`--sequence-scope reference` resolves the complete representative RNA from the
task-bound reference; the default is `candidate`, which selects the exact
candidate fragment. Provide the comparison sequence as a FASTA record in
`reference-structure.fa`. If the result has multiple matching candidates,
select a group or use the candidate ID from the exported candidate table.

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS000062D1CA_10090 \
  --secondary-structure \
  --sequence-scope reference \
  --query reference-structure.fa \
  --out results/structure-rna-one
```

## Run site motifs

Prepare:

- `sequences.fa` with unique IDs and sequences in 5′ to 3′ orientation.
- `sites.tsv` with `site_id`, `sequence_id`, `position`, and `label`. `position`
  is the 1-based center in the corresponding FASTA record. Supply at least five
  `positive` and five `control` sites, with at least 26 specified bases per
  centered 51-nt window.

Then:

AME and FIMO require a locally prepared CISBP-RNA 2.00 library. Obtain the
official Build 2.00 RBP info and PWMs from the
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page
and prepare the Human cache from the merged ZIP or its extracted directory:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

Use `--motif-methods streme` for STREME-only analysis, which runs without a
library. An explicit `--motif-resource-dir` takes priority over the prepared
cache. See [Tools](../tools.md) for cache paths, failure behavior and Python
API calls.

```bash
glycornascout tool \
  --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --motif-methods ame,fimo,streme \
  --out results/motifs
```

The command runs AME, FIMO, and STREME by default. To extract inputs from a
saved RT-stop result, use `--site-result` instead of the four explicit input
options and set `--group` when the result contains multiple groups. Extraction
defaults to 25 bases per side and up to 10,000 sites per label before filtering.

## Compare complete RNA sequences

RNA-level analysis reads one complete positive FASTA and one complete control
FASTA. Sequences are compared in their submitted 5′ to 3′ orientation. Exact
duplicates are removed within each group, leaving at least five distinct
sequences per group. The optional annotation TSV uses `label` and
`sequence_id`, with `rna_id`, `rna_name` and `rna_type` as optional columns.

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out results/rna-motifs
```

Site-level options such as `--workflow`, `--sites`, `--sequences`, `--flank`
and `--max-per-label` do not apply to RNA-level analysis.

## Plan before execution

Add `--dry-run` to validate a tool request without preparing inputs or starting
the runtime:

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out results/blast-plan \
  --dry-run
```

Only `config.json` and `effective.json` are written, under
`results/blast-plan/.plan` by default.

To execute the reviewed request, remove `--dry-run` and reuse the same `--out`
and `--plan-dir` values:

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out results/blast-plan
```

The planned directory is upgraded in place when `execute` is the only field
that changes. The query, target, workflow, species, tool mode, output paths,
and all other effective parameters must remain identical. If any material
field changes, the command fails closed and reports the differing JSON paths.
Use a new output directory for a different request.

A `planned` task can become executable in the same directory. A `bound` task
can be rerun only with the same contract and remains `bound`; native execution
already passes `--rerun-incomplete`. A `bound` or executable plan cannot be
downgraded to `--dry-run`, and one task cannot overwrite another task's plan.
