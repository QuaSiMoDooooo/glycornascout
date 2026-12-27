# Troubleshooting

If an analysis cannot start, check the installed tools and resources:

```bash
glycornascout doctor --json
```

Exit status 1 means a required check failed. Fix the required item named in
that row. For motif analysis, also check `motif_resources` for the status of
the optional CISBP-RNA library.

<a id="bootstrap-solver"></a>
<a id="bootstrap-solver-is-missing"></a>

## Cannot find conda, mamba, or micromamba

Symptom:

```text
No conda-compatible bootstrap solver was found
```

Make `micromamba`, `mamba`, or `conda` executable on `PATH`, or pass the name
of an installed tool to `--solver`:

```bash
glycornascout bootstrap --solver micromamba --execute
```


## Bootstrap download failed

A failed run writes an `in_progress` or `failed` bootstrap install record and
keeps the existing tool install directory for recovery. Repeat:

```bash
glycornascout bootstrap --execute
```

The command updates the existing tool install directory in place. After success, run
`glycornascout doctor --json`.

<a id="offline-bootstrap-cannot-reuse-the-prefix"></a>

## Reuse the installed tools without network access

Offline reuse requires the primary, Salmon 1.10.0, and Bowtie2 2.4.4
environments to have `conda-meta` records and a valid bootstrap install record:

```bash
glycornascout bootstrap --offline --execute
```

If a package is missing, reconnect and run the normal bootstrap. Offline mode
uses only the verified environment.

Salmon 1.10.0, MEME 5.5.8, and samtools 1.24 have incompatible ICU and zlib
constraints in a single Conda solve. Keep the separate Salmon environment.
Bootstrap and `doctor` resolve each executable through the environment declared
in the package's native-tool manifest.

## Native tool version mismatch

`doctor` reports the executable, expected version, and observed output. Keep
`native-tools/manifest.json` and the installed executables unchanged. Run
bootstrap into a new tool install directory:

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

Use the verified tool install directory for later analyses.

<a id="explicit-runtime-is-invalid"></a>

## Runtime check fails

`doctor` may report a missing or invalid bundled runtime. Check that the cache
location is writable and has enough space. An incomplete cache can be removed;
the next command recreates it from the wheel. Keep completed cache files
unchanged.

The cache uses the first writable location among `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout`, and `~/.cache/glycornascout`. Set one of these
variables if the default location is not suitable.

## Offline reference planning fails

Offline planning uses a complete source YAML or saved plan. To create the plan,
run the command once online:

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
Obtain Build 2.00 RBP info and PWMs from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page,
then prepare the selected species from the merged ZIP or its extracted
directory:

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` must point to the official table and PWMs. Preparation checks
the source contents and writes to a temporary location before replacing the
library, so an invalid source or failed write preserves any existing valid
library. Use `--cache-root` if the cache must live somewhere
other than the default under `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout`, or `~/.cache/glycornascout`.

An explicit `--motif-resource-dir` (or API `resource_directory`) overrides the
prepared cache and is used exclusively; an invalid directory raises an error.
Run `glycornascout doctor --json` to inspect the optional `motif_resources`
row. STREME-only analysis (`--motif-methods streme`) runs with an empty cache
and no explicit resource directory. A required-library error occurs before the
Motif output directory is created.

## Source cache has a different origin or checksum

Source caches bind source ID, role, provider, URL, filename, file
format and checksum. A different origin or checksum requires a fresh verified
download.

Choose a clean output directory. Remove a specific failed cache only after
reading the error and confirming it is generated content; keep input FASTQ
files and completed successful results.

## A reference source download was interrupted

The downloader keeps incomplete `.part` bytes and `.part.json` diagnostics in
the persistent cache (`GLYCORNASCOUT_DOWNLOAD_CACHE`, or the default cache
under `GLYCORNASCOUT_HOME`, `XDG_CACHE_HOME`, or `~/.cache`). Run the same
`glycornascout reference` or `identify` command again with the same source
plan. It asks the server to continue only if the file is unchanged, then
downloads the next byte range from the last verified checkpoint. Verified
complete files are reused even if an earlier output transaction rolled back.
`allow_network: false` accepts only complete verified cache entries. Keep a
valid `.part` file after an interrupted transfer. Permanent HTTP errors,
checksum mismatches, and local I/O errors are reported separately and stop the
build.

## Output directory contains a different plan

`Existing plan file differs from the requested contract` means the directory
already contains a plan for a different configuration. The command reports the
differing configuration fields.

Use a new `output_dir`. The command validates `config.json` and `effective.json`
against the existing plan.

## A run was interrupted

Inspect `.glycornascout-run-state.json`, `glycornascout-run.json`, and
`task-binding.json` first. If the state is `failed` or `staging` with
`recoverable: true`, run the original `glycornascout identify` or
`glycornascout tool` command again with the same output or plan directory.
Native execution invokes Snakemake with `--rerun-incomplete`. Keep bound
configuration, runtime, record files, and unrelated user files unchanged.

A `glycornascout-run.json` with `status: committed` marks the result as
complete. Use a new directory when the interrupted analysis cannot be safely
resumed.

## A moved or damaged result cannot be opened

First verify the result without writing:

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

For a schema-2 record whose absolute paths still point at the old task root,
run the same command without `--dry-run` after moving the complete directory.
Schema-3 records already use task-relative paths.

Keep result records and all result files unchanged. Public reads check every
file listed in the run record and stop if a candidate, evidence, annotation,
section, or distribution file is missing, changed, duplicated, outside the task
directory, or joined to an unknown public candidate ID.

## Report an issue

Include:

- package version from `python -m pip show glycornascout`;
- platform and Python version;
- the command or Python call;
- the failed `doctor` rows;
- the error text with credentials and private paths removed.

Open an issue at <https://github.com/QuaSiMoDooooo/glycornascout/issues>.
