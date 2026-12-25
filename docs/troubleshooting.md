# Troubleshooting

Start with a machine-readable environment report:

```bash
glycornascout doctor --json
```

The command exits with status 1 if a required check fails. Fix the reported
required row rather than deleting arbitrary files from the runtime cache or
tool prefix. The optional `motif_resources` row reports CISBP-RNA library
state without failing the core check when absent or invalid.

## Bootstrap solver is missing

Symptom:

```text
No conda-compatible bootstrap solver was found
```

Install `micromamba`, `mamba` or `conda`, or request one explicitly:

```bash
glycornascout bootstrap --solver micromamba --execute
```

A named solver must be executable on `PATH`.

## Bootstrap download failed

A failed run writes an `in_progress` or `failed` bootstrap receipt and leaves
the selected prefix available for recovery. Repeat:

```bash
glycornascout bootstrap --execute
```

The command updates the existing prefix; it does not create a second environment.
After success, run `glycornascout doctor --json`.

## Offline bootstrap cannot reuse the prefix

Offline reuse requires the primary, Salmon 1.10.0 and Bowtie2 2.4.4
environments to have `conda-meta` records plus a valid bootstrap receipt:

```bash
glycornascout bootstrap --offline --execute
```

If a package is missing, reconnect and run the normal bootstrap. Offline mode
does not substitute programs from the host environment.

The three prefixes are intentional. Salmon 1.10.0, MEME 5.5.8 and samtools
1.24 have mutually incompatible ICU and zlib constraints in a single Conda
solve. Do not remove the dedicated Salmon prefix or merge it into the primary
environment. Bootstrap and `doctor` resolve each executable through the
environment declared in the package's native-tool manifest.

## Native tool version mismatch

`doctor` reports the executable, expected version and observed output. Do not
edit `native-tools/manifest.json` or patch an executable in place. Re-run
bootstrap into a fresh prefix:

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

Activate the verified prefix for subsequent analyses.

## Explicit runtime is invalid

An error such as:

```text
Explicit GlycoRNA native runtime is invalid
```

means `GLYCORNASCOUT_RUNTIME` or an explicit Python API path was supplied but
could not be validated. The package deliberately does not fall back.

For third-party use, unset both development variables:

```bash
unset GLYCORNASCOUT_RUNTIME
unset GLYCO_PIPELINE_ROOT
glycornascout doctor
```

Use an explicit runtime only when developing against a matching Web and
pipeline checkout.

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

Use `--spec /path/to/source.yml` for an explicit source contract.

## Motif library is missing or invalid

Errors such as:

```text
Motif library is unavailable for Homo_sapiens
Prepared Motif library is invalid
Motif resource directory is invalid
```

mean that AME or FIMO was requested without a usable CISBP-RNA motif library.
CISBP-RNA data are not bundled with the package and are never downloaded
automatically. Download Build 2.00 RBP info and PFMs from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page,
then prepare the selected species from the merged ZIP or its extracted
directory:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` must point to the official table and PWMs. Preparation is
content-addressed and atomic, so a failed or invalid source does not replace a
valid prepared library. Use `--cache-root` if the cache must live somewhere
other than the default under `GLYCORNASCOUT_HOME`,
`$XDG_CACHE_HOME/glycornascout` or `~/.cache/glycornascout`.

An explicit `--motif-resource-dir` (or API `resource_directory`) overrides the
prepared cache; an invalid explicit directory fails instead of falling back.
Run `glycornascout doctor --json` to inspect the optional `motif_resources`
row. For library-free STREME-only analysis, pass `--motif-methods streme`;
that path works with an empty cache and no explicit resource directory. A
required library error occurs before the Motif output directory is created.

## Source cache has a different origin or checksum

Source caches are keyed by source ID, role, provider, URL, filename and file
format. A same-named file from another provider is not reused. A checksum
change also fails.

Choose a clean output directory, or remove the specific failed cache only after
reading the error and confirming it is generated content. Do not delete an
input FASTQ or a completed successful result.

## A reference source download was interrupted

The downloader retains incomplete `.part` bytes and `.part.json` diagnostics in
the persistent cache (`GLYCORNASCOUT_DOWNLOAD_CACHE`, or the default cache under
`GLYCORNASCOUT_HOME`, `XDG_CACHE_HOME`, or `~/.cache`). Re-run the same
`glycornascout reference` or `identify` command with the same source plan. It
continues from the last verified checkpoint with bounded byte ranges and
`If-Range`; verified complete files are reused even if an earlier output
transaction rolled back. `allow_network: false` accepts only complete verified
cache entries. Do not delete a valid `.part` file merely because a transfer was
interrupted. Permanent HTTP errors, checksum mismatches and local I/O errors are
reported separately and stop the build.

## Output directory contains a different plan

`Existing plan file differs from the requested contract` means the directory
was previously planned for another input, reference, workflow or parameter set.
The package reports the differing JSON paths.

Use a new `output_dir`. Do not edit `config.json` or `effective.json` to bypass
the check.

## A run was interrupted

Inspect `.glycornascout-run-state.json`, `glycornascout-run.json`, and
`task-binding.json` first. If the state is `failed` or `staging` with
`recoverable: true`, run the original `glycornascout identify` or
`glycornascout tool` command again with the same output or plan directory.
Native execution invokes Snakemake with `--rerun-incomplete`. Do not edit bound
configuration, runtime, or receipt files to force a retry. Preserve unrelated
user files.

If a committed `glycornascout-run.json` is absent, the result must not be
treated as complete. Use a new directory when the interrupted contract cannot
be safely resumed.

## A moved or damaged result cannot be opened

First verify the receipt without writing:

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

For a schema-2 receipt whose absolute paths still point at the old task root,
run the same command without `--dry-run` after moving the complete directory.
Schema-3 receipts already use task-relative paths.

Do not edit a receipt or copy only selected result files. Public reads fail
closed if a candidate, evidence, annotation, sections or distribution artifact
is missing, changed, duplicated, outside the task directory or joined to an
unknown public candidate ID.

## A Pages deployment failed

Inspect the `github-pages` artifact and the GitHub Pages deployment job for the
same run. Re-run that same job after fixing the external failure; the workflow
removes an earlier artifact with the same name before uploading a replacement.
The development transaction strictly checks the rebuilt `dev` channel while
preserving the inherited stable channels. The stable transaction strictly
checks `0.1.1` and `latest`, removes retired numeric version channels such as
`0.1.0` from the public Pages tree and index, and preserves inherited `dev`
and Git history. If
the GitHub Release is already public, its job verifies and reuses the identical
release assets, then the documentation job can retry the single non-force Pages
push. Do not force-push `gh-pages`, replace existing release assets, or publish
a new release for a Pages-only retry.

## Documentation opens the wrong language

Use the in-page language switch or:

- English: `https://quasimodooooo.github.io/glycornascout/latest/`
- Chinese: `https://quasimodooooo.github.io/glycornascout/latest/zh/`

Development builds use `/dev/`; tagged releases use `/<version>/` and
`/latest/`.

## Report an issue

Include:

- package version from `python -m pip show glycornascout`;
- platform and Python version;
- the command or Python call;
- the failed `doctor` rows;
- the error text with credentials and private paths removed;
- whether a bundled or explicit development runtime was requested.

Open an issue at `https://github.com/QuaSiMoDooooo/glycornascout/issues`.
