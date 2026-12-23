# CLI

```bash
glycornascout --help
glycornascout bootstrap --execute
glycornascout bootstrap --offline --execute
glycornascout doctor --json
glycornascout catalog --route site --json
glycornascout example --out quickstart-result
glycornascout export --result quickstart-result --kind candidates --out quickstart-candidates.tsv
glycornascout results migrate --result quickstart-result --dry-run
glycornascout identify --config analysis.yml
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config rt-stop-mapping.yml --mode site --motif --motif-cohort H9
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human --dry-run
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human --build --offline
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
glycornascout tool --result results/wga-glycorna --rna-id URS000062D1CA_10090 --blast --query query.fa --out blast-result
glycornascout tool --site-result results/rt-stop-mapping --group H9 --motif --out motif-result
glycornascout tool --motif --motif-mode rna --species human --positive-fasta positive.fa --control-fasta control.fa --motif-annotations annotations.tsv --out rna-motif-result
```

Run `glycornascout <command> --help` for the authoritative option list, current
defaults and constraints.

## Bootstrap

`bootstrap` prepares external native programs and R libraries in a dedicated
prefix. The default prefix is `~/.local/share/glycornascout`; override it with
the `--prefix` option or `GLYCORNASCOUT_TOOL_PREFIX`.

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
glycornascout bootstrap --execute
```

`--json` prints a reviewable plan. `--write-script` writes a shell script
without executing it. `--execute` runs the selected solver for the primary,
Salmon 1.10.0 and GlycoRNA RT-stop Bowtie2 environments and writes the result
to `bootstrap-receipt.json` in the hidden lifecycle directory beside the tool
prefix. The receipt is not placed inside the Conda environment root.

When all three environments are already complete:

```bash
glycornascout bootstrap --offline --execute
```

Offline reuse does not require a solver and does not update from the network.
An incomplete prefix fails instead of falling back to an unverified host
environment.

## Doctor

```bash
glycornascout doctor
glycornascout doctor --json
```

`doctor` checks:

- the configured Python interpreter;
- required Python imports;
- bundled or explicitly requested native runtime;
- tool prefix and bootstrap receipt;
- the reference selection inventory;
- every registered package or bootstrap tool, including executable permission
  and expected version.

Each JSON row contains `name`, `status`, `detail` and `remediation`. The process
exits with status 1 if any required row is not `ok`. The optional
`motif_resources` row reports whether CISBP-RNA libraries are prepared and sets
`required: false`; a missing or invalid optional library does not fail the
core environment check.

## Catalog

`catalog` requires no native runtime. JSON includes the stable `public_id`,
human-readable `display_name`, route, target and publication metadata. Use
either exact workflow value in `--workflow` or the YAML `workflow` field. Run
records use the public ID only.

## Example

`example` materializes the checksum-pinned public WGA result shipped in the
wheel. It requires no native tools or network access and fails closed unless
`--out` is new or empty.

```bash
glycornascout example --out quickstart-result
```

The materialized directory is a normal result job for `export`, Python API
result access and the documented public example.

## Identify

`identify` materializes a task contract before resolving the runtime. With
`--dry-run`, it writes only `config.json` and `effective.json`. The execution
phase validates inputs and creates the task-private native template before
starting the workflow.

For site-level workflows, `--motif` attaches AME/FIMO/STREME analysis. Control
methods with `--motif-methods`; extraction and filtering with
`--motif-cohort`, `--motif-flank`, `--motif-max-per-label`,
`--motif-reference-cache` and `--motif-resource-dir`.

AME and FIMO require an optional CISBP-RNA library. `--motif-resource-dir`
overrides a locally prepared library; without an explicit directory the
prepared cache is used. Preparation is local-only:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` accepts the official Build 2.00 merged ZIP or its extracted
directory. Supported species aliases are `human`, `mouse`, `rat`, `zebrafish`,
`fruit-fly`, `yeast` and `arabidopsis`. `--cache-root` overrides the cache
base; otherwise the prepared library lives below `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout` or `~/.cache/glycornascout`. A missing or
invalid library needed by AME/FIMO fails before the Motif output directory is
created. STREME-only analysis (`--motif-methods streme`) does not require a
library.

The same output directory can move from a dry-run plan to execution only when
all non-execution fields are identical. Any changed input or parameter is
reported as a contract difference and is not overwritten.

## Reference

`reference` is a pure planning command by default. It writes
`config.json` and `effective.json` under `<out>/plan`, or under `--plan-dir`.

Phases:

- `--write-template`: resolve and write the complete source plan without
  downloading payloads;
- `--download`: fetch, verify and cache every workflow source, including fixed
  method sources;
- `--build`: fetch or reuse required workflow and fixed method sources, then
  compile a task-ready reference ZIP;
- `--dry-run`: remain in planning mode; incompatible with the action flags;
- `--offline`: disable all species-resolution and source-network access; a
  missing fixed method source fails before compilation.

`--download` and `--build` are mutually exclusive. For offline execution,
provide `--spec`, or reuse the existing `<out>/auto-build.yml` together with its
verified source cache.

## Export

```bash
glycornascout export --result results/wga-glycorna --kind alignment --out alignment.tsv
```

`candidates`, `evidence`, `samples` and `alignment` write TSV.
`annotations`, `distribution` and `reproduction` write JSON. `native` writes a
native result archive. Existing output files are not overwritten.

With `--dry-run`, `export` writes only the plan JSON files and does not open the
result directory or discover a runtime.

## Results

`results migrate` validates an existing committed result and canonicalizes its
receipt paths to `path_schema: task-relative-v1`:

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
glycornascout results migrate --result /path/to/completed-task
```

The dry run reports the proposed receipt without writing it. A real migration
validates every sealed artifact first and preserves the prior receipt as
`.glycornascout-run.pre-relative-paths.json`. Missing files, changed bytes,
unknown candidate IDs, duplicate candidates and paths outside the task
directory stop before the public result is made readable. The command does not
rewrite scientific tables or move the task directory.

## Tool

Select exactly one:

- `--blast`
- `--secondary-structure`
- `--motif`

`--dry-run` validates only the selected input form and writes the plan files.
It does not prepare inputs, select a result FASTA, discover the runtime or start
a subprocess.

For `--motif`, `--motif-mode site` is the default. RNA-level analysis requires
`--motif-mode rna`, `--species`, `--positive-fasta` and `--control-fasta`.
`--motif-annotations` is optional. Site and RNA input forms are mutually
exclusive. `--motif-methods` defaults to `ame,fimo,streme`; pass `streme`
alone for library-free STREME discovery. AME/FIMO require a prepared library or
`--motif-resource-dir`.

For `--secondary-structure`, `--sequence-scope candidate` is the default and
uses the exact candidate sequence. Pass `--sequence-scope reference` to analyze
the complete representative RNA from the bound reference.
