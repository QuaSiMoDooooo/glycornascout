# Troubleshooting

If an analysis cannot start, check the installed tools and resources:

```bash
glycornascout doctor --json
```

Exit status 1 means a required check failed. Fix the required item named in
that row. For motif analysis, also check `motif_resources` for the status of
the optional CISBP-RNA library.

## Bootstrap solver is missing

Symptom:

```text
No conda-compatible bootstrap solver was found
```

Install `micromamba`, `mamba`, or `conda`, or request one explicitly:

```bash
glycornascout bootstrap --solver micromamba --execute
```

A named solver must be executable on `PATH`.

## Bootstrap download failed

A failed run writes an `in_progress` or `failed` bootstrap record and keeps the
selected prefix available for recovery. Repeat:

```bash
glycornascout bootstrap --execute
```

The command updates the existing prefix and does not create a second
environment. After success, run `glycornascout doctor --json`.

## Offline bootstrap cannot reuse the prefix

Offline reuse requires the primary, Salmon 1.10.0, and Bowtie2 2.4.4
environments to have `conda-meta` records and a valid bootstrap record:

```bash
glycornascout bootstrap --offline --execute
```

If a package is missing, reconnect and run the normal bootstrap. Offline mode
does not substitute programs from the host environment.

The three prefixes are intentional. Salmon 1.10.0, MEME 5.5.8, and samtools
1.24 have incompatible ICU and zlib constraints in a single Conda solve. Keep
the dedicated Salmon prefix. Bootstrap and `doctor` resolve each executable
through the environment declared in the package's native-tool manifest.

## Native tool version mismatch

`doctor` reports the executable, expected version, and observed output. Do not
edit `native-tools/manifest.json` or patch an executable in place. Run
bootstrap into a fresh prefix:

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

Use the verified prefix for later analyses.

<a id="explicit-runtime-is-invalid"></a>

## Runtime check fails

`doctor` may report a missing or invalid bundled runtime. Check that the cache
location is writable and has enough space. An incomplete cache can be removed;
the next command recreates it from the wheel. Do not edit files inside a
completed cache.

The cache uses the first writable location among `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout`, and `~/.cache/glycornascout`. Set one of these
variables if the default location is not suitable.

## Offline reference planning fails

Offline planning cannot query Ensembl or another provider. Provide a complete
source YAML, or reuse the saved plan:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reference \
  --build \
  --offline
```

The command looks for `/path/to/reference/auto-build.yml`. If it is absent,
prepare a template once while online:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reference \
  --write-template auto-build.yml
```

Use `--spec /path/to/source.yml` for an explicit source file.

## Motif library is missing or invalid

Errors such as:

```text
Motif library is unavailable for Homo_sapiens
Prepared Motif library is invalid
Motif resource directory is invalid
```

mean that AME or FIMO was requested without a usable CISBP-RNA motif library.
CISBP-RNA data are not bundled with the package and are never downloaded
automatically. Download Build 2.00 RBP info and PWMs from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page,
then prepare the selected species from the merged ZIP or its extracted
directory:

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` must point to the official table and PWMs. Preparation is
content-addressed and atomic, so a failed or invalid source does not replace a
valid prepared library. Use `--cache-root` if the cache must live somewhere
other than the default under `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout`, or `~/.cache/glycornascout`.

An explicit `--motif-resource-dir` (or API `resource_directory`) overrides the
prepared cache. An invalid explicit directory fails instead of falling back.
Run `glycornascout doctor --json` to inspect the optional `motif_resources`
row. STREME-only analysis (`--motif-methods streme`) runs with an empty cache
and no explicit resource directory. A required-library error occurs before the
Motif output directory is created.

## Source cache has a different origin or checksum

Source caches are keyed by source ID, role, provider, URL, filename, and file
format. A same-named file from another provider is not reused. A checksum
change also fails.

Choose a clean output directory, or remove the specific failed cache only
after reading the error and confirming it is generated content. Do not delete
an input FASTQ or a completed successful result.

## A reference source download was interrupted

The downloader keeps incomplete `.part` bytes and `.part.json` diagnostics in
the persistent cache (`GLYCORNASCOUT_DOWNLOAD_CACHE`, or the default cache
under `GLYCORNASCOUT_HOME`, `XDG_CACHE_HOME`, or `~/.cache`). Run the same
`glycornascout reference` or `identify` command again with the same source
plan. It continues from the last verified checkpoint with bounded byte ranges
and `If-Range`. Verified complete files are reused even if an earlier output
transaction rolled back. `allow_network: false` accepts only complete verified
cache entries. Keep a valid `.part` file after an interrupted transfer.
Permanent HTTP errors, checksum mismatches, and local I/O errors are reported
separately and stop the build.

## Output directory contains a different plan

`Existing plan file differs from the requested contract` means the directory
was previously planned for another input, reference, workflow, or parameter
set. The command reports the differing JSON paths.

Use a new `output_dir`. Do not edit `config.json` or `effective.json` to bypass
the check.

## A run was interrupted

Inspect `.glycornascout-run-state.json`, `glycornascout-run.json`, and
`task-binding.json` first. If the state is `failed` or `staging` with
`recoverable: true`, run the original `glycornascout identify` or
`glycornascout tool` command again with the same output or plan directory.
Native execution invokes Snakemake with `--rerun-incomplete`. Do not edit
bound configuration, runtime, or record files to force a retry. Keep unrelated
user files.

If a committed `glycornascout-run.json` is absent, the result is not complete.
Use a new directory when the interrupted analysis cannot be safely resumed.

## A moved or damaged result cannot be opened

First verify the result without writing:

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

For a schema-2 record whose absolute paths still point at the old task root,
run the same command without `--dry-run` after moving the complete directory.
Schema-3 records already use task-relative paths.

Do not edit a result record or copy only selected result files. Public reads
stop if a candidate, evidence, annotation, section, or distribution artifact
is missing, changed, duplicated, outside the task directory, or joined to an
unknown public candidate ID.

## Report an issue

Include:

- package version from `python -m pip show glycornascout`;
- platform and Python version;
- the command or Python call;
- the failed `doctor` rows;
- the error text with credentials and private paths removed.

Open an issue at <https://github.com/QuaSiMoDooooo/glycornascout/issues>.
