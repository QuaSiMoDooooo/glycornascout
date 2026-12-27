# Tools

Use these tools for BLAST, RNA secondary-structure comparison, and motif
analysis from a completed result or external FASTA files. To run a new
identification or export a result, use the [CLI](cli.md) or
[Python API](python-api.md). Motif library preparation is included here
because AME and FIMO require a local CISBP-RNA library.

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
aligned sequences and the executable path and version.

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

## Motif library preparation

Prepare CISBP-RNA 2.00 motif data locally from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page.
Select Build `2.00`, obtain RBP info and PFMs, and keep either the merged ZIP
or its extracted directory. Then prepare one species library locally:

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--species` accepts `human`, `mouse`, `rat`, `zebrafish`, `fruit-fly`, `yeast`
or `arabidopsis`. The source must contain the official `RBP_Information.txt`
table and `pwms/` directory (or the equivalent members in the merged ZIP).
Empty PWM files are recorded as skipped entries while parsing continues. The
returned JSON reports metadata motif count, usable motif count, skipped empty
PWM count, source information and checksums for the source and prepared library.

Preparation runs locally and stores each library by its content checksum. The default cache follows
`GLYCORNASCOUT_HOME`, `$XDG_CACHE_HOME/glycornascout` or
`~/.cache/glycornascout`; `--cache-root` overrides the cache base. Preparation
writes to a temporary location under a per-species lock before replacing the
library, so invalid tables, malformed or unsafe files and failed writes
preserve an existing valid library. After this
local preparation, AME and FIMO reuse the library offline. Analysis reads an
explicit directory or the prepared cache.

For AME and FIMO, the library is selected in this order:

1. an explicit `--motif-resource-dir` (or API `resource_directory`);
2. the prepared CISBP-RNA cache for the selected species;
3. the optional local runtime resource directory.

If you pass an explicit directory, only that directory is used; an invalid
directory raises an error. STREME-only analysis runs without a library:

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-methods streme \
  --out rna-motif-streme
```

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
When `ame` is selected, analysis also requires the MEME `fimo` executable
for the AME position-evidence stage, even if `fimo` is not listed in
`--motif-methods`. `doctor` reports both dependencies before a run starts.
`doctor` also reports prepared motif libraries as an optional
`motif_resources` row; required environment rows determine the core doctor
exit status.

AME and FIMO require a valid CISBP-RNA library from the precedence order
above. If it is missing or invalid, the tool fails with an actionable
`ToolError` before creating the Motif output directory. STREME-only analysis
runs even with an empty cache and no `--motif-resource-dir`.

For direct site-level input, provide `--workflow "GlycoRNA RT-stop mapping"`,
`--species`, `--sequences` and `--sites`. The workflow must resolve to the
site-level GlycoRNA RT-stop mapping route.

### RNA-level motif analysis

RNA-level analysis compares complete positive and control RNA FASTA files.
Exact duplicate sequences are removed within each group, and each group must
contain at least five distinct sequences after deduplication. The flags
`--workflow`, `--sites`, `--sequences` and `--site-result` are rejected in
this mode.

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
