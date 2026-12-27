# CLI

Use the CLI for shell scripts and reproducible command-line runs. Use the
[Python API](python-api.md) when integrating GlycoRNAScout into Python code.
For BLAST, RNA secondary structure, and motif analysis from a completed
result, see [Tools](tools.md).

Common commands:

```bash
glycornascout --help
glycornascout catalog --json
glycornascout example --out quickstart-result
glycornascout export --result quickstart-result --kind candidates --out quickstart-candidates.tsv
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config analysis.yml
```

Run `glycornascout <command> --help` for the authoritative option list, current
defaults and constraints. The sections below cover the remaining subcommands.

## Bootstrap

`bootstrap` prepares external native programs and R libraries in a dedicated
tool install directory (`prefix`). The default directory is
`~/.local/share/glycornascout`; override it with `--prefix` or
`GLYCORNASCOUT_TOOL_PREFIX`.

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
glycornascout bootstrap --execute
```

`--json` prints a reviewable plan. `--write-script` writes a shell script
without executing it. `--execute` uses conda, mamba, or micromamba to create the
primary, Salmon 1.10.0 and GlycoRNA RT-stop Bowtie2 environments. It records
the result in `bootstrap-receipt.json` in the install-state directory beside the
tools, outside the Conda environment. Keep this record for offline
reuse and recovery.

When all three environments are already complete:

```bash
glycornascout bootstrap --offline --execute
```

Offline reuse uses the existing verified environments without invoking conda,
mamba, or micromamba or accessing the network. Complete every required
environment with the normal bootstrap before retrying offline.

## Doctor

```bash
glycornascout doctor
glycornascout doctor --json
```

`doctor` checks:

- the configured Python interpreter;
- required Python imports;
- bundled or custom native runtime;
- tool install directory and bootstrap install record;
- the reference selection inventory;
- every registered package or bootstrap tool, including executable permission
  and expected version.

Each JSON row contains `name`, `status`, `detail` and `remediation`. The process
exits with status 1 if any required row is not `ok`. The optional
`motif_resources` row reports whether CISBP-RNA libraries are prepared and sets
`required: false`; required environment rows determine the core exit status.

## Catalog

`catalog` requires no native runtime. JSON includes the stable `public_id`,
human-readable `display_name`, route, target and publication metadata. Use
either exact workflow value in `--workflow` or the YAML `workflow` field. Run
records use the public ID only.

## Example

`example` unpacks the verified public WGA result shipped in the wheel. It uses
wheel files without native tools or network access and requires a new or empty
`--out` directory.

```bash
glycornascout example --out quickstart-result
```

The unpacked directory is a normal result directory for `export`, Python API
result access and the documented public example.

## Identify

`identify` writes the normalized configuration into the output directory before
resolving the runtime. With `--dry-run`, it writes only `config.json` and
`effective.json`. Execution validates inputs and prepares the workflow files
for this run before starting the analysis.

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
created. STREME-only analysis (`--motif-methods streme`) runs without a
library.

The same output directory can move from a dry run to execution only when all
other fields are identical. Any changed input or parameter is reported as a
configuration difference; existing files remain unchanged.

## Reference

By default, `reference` only writes a plan: `config.json` and `effective.json`
under `<out>/plan`, or under `--plan-dir`.

Phases:

- `--write-template`: resolve and write the complete source plan without
  downloading payloads;
- `--download`: fetch, verify and cache every workflow source, including fixed
  method sources;
- `--build`: fetch or reuse required workflow and fixed method sources, then
  build `public-reference.zip` ready for analysis;
- `--dry-run`: remain in planning mode; incompatible with the action flags;
- `--offline`: disable all species-resolution and source-network access; a
  missing fixed method source fails before the build starts.

`--download` and `--build` are mutually exclusive. For offline execution,
provide `--spec`, or reuse the existing `<out>/auto-build.yml` together with its
verified source cache.

## Export

```bash
glycornascout export --result results/wga-glycorna --kind alignment --out alignment.tsv
```

`candidates`, `evidence`, `samples` and `alignment` write TSV.
`annotations`, `distribution` and `reproduction` write JSON. `native` writes a
native result archive. Existing output files remain unchanged.

With `--dry-run`, `export` writes only the plan JSON files; result reads and
runtime discovery begin during execution.

## Results

`results migrate` validates a completed result and rewrites its run-record paths
to `path_schema: task-relative-v1`:

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
glycornascout results migrate --result /path/to/completed-task
```

The dry run reports the proposed run record without writing it. A real
migration checks every recorded result file first and preserves the prior run
record as `.glycornascout-run.pre-relative-paths.json`. Missing files, changed
bytes, unknown candidate IDs, duplicate candidates and paths outside the task
directory stop before the public result is made readable. Scientific tables
and the task directory remain unchanged.

## Tool

Select exactly one:

- `--blast`
- `--secondary-structure`
- `--motif`

`--dry-run` validates only the selected input form and writes the plan files.
Input preparation, result FASTA selection, runtime discovery, and subprocess
startup happen during execution.

See [Tools](tools.md) for result selection, input files, and output files.

For `--motif`, `--motif-mode site` is the default. RNA-level analysis requires
`--motif-mode rna`, `--species`, `--positive-fasta` and `--control-fasta`.
`--motif-annotations` is optional. Site and RNA input forms are mutually
exclusive. `--motif-methods` defaults to `ame,fimo,streme`; pass `streme`
alone for library-free STREME discovery. AME/FIMO require a prepared library or
`--motif-resource-dir`.

For `--secondary-structure`, `--sequence-scope candidate` is the default and
uses the exact candidate sequence. Pass `--sequence-scope reference` to analyze
the complete representative RNA from the bound reference.
