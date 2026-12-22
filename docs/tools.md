# Tools

The tools consume a completed result or external FASTA files.

To validate a tool request without discovering the runtime or starting a
subprocess, add `--dry-run`. The command writes only `config.json` and
`effective.json` under `<out>/.plan`, or under `--plan-dir`:

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out blast-result \
  --dry-run
```

## Result selection

```bash
glycornascout tool \
  --result /data/results/wga-glycorna \
  --rna-id URS000062D1CA_10090 \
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
The interval uses 0-based, half-open genomic coordinates and an explicit strand.
Use either a result selector or `--target` for BLAST and structure comparison.
For BLAST and structure comparison, `--sequence-scope` defaults to
`candidate`; pass `--sequence-scope reference` explicitly to use the complete
representative RNA.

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
| `--evalue` | `10` | Maximum expected value, from `1e-20` to `100` |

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

Motif analysis supports site-level windows and RNA-level complete sequences.
`--motif-mode site` is the default, so existing site-level commands keep their
behavior.

### Site-level motif analysis

```bash
glycornascout tool \
  --motif \
  --motif-mode site \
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
Native site `reference_position` values are 0-based. For human GlycoRNA RT-stop
mapping Repeat branched sites, member RNA IDs are resolved through `repeat_segments.tsv`
against the `Repeat_regions` container and checked against the recorded sequence
SHA-256 before the oriented window is extracted; `sites.tsv` records the center
as the 1-based `position` within the extracted window.
`--flank` defaults to 25 bases per side and `--max-per-label` to 10,000 sites
before filtering. Both options apply to extraction from a saved result. The
motif scoring stage still uses a fixed 51-nt window. The default methods are
`ame,fimo,streme`.
Grouped archives are supported, and `--cohort` remains an alias for `--group`.
Site-level analysis requires the bootstrap-provided `cd-hit-est` executable.
When `ame` is selected, the package also requires the MEME `fimo` executable
for the AME position-evidence stage, even if `fimo` is not listed in
`--motif-methods`. `doctor` reports both dependencies before a run starts.

For direct site-level input, provide `--workflow "GlycoRNA RT-stop mapping"`,
`--species`, `--sequences` and `--sites`. The workflow must resolve to the
site-level GlycoRNA RT-stop mapping route.

### RNA-level motif analysis

RNA-level analysis compares complete positive and control RNA FASTA files.
Exact duplicate sequences are removed within each group, and each group must
contain at least five distinct sequences after deduplication. The flags
`--workflow`, `--sites`, `--sequences` and `--site-result` do not apply in this
mode.

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out rna-motif-result
```

`--motif-annotations` is optional. Its TSV requires `label` and `sequence_id`
columns and accepts `rna_id`, `rna_name` and `rna_type`. The native result
records `mode: "rna"`, complete-sequence coordinates from 5′ to 3′, exact
deduplication statistics and motif positions along each positive RNA.

Methods:

- AME enrichment;
- FIMO motif occurrences;
- STREME discovery.
