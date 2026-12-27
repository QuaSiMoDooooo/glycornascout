# GlycoRNAScout

GlycoRNAScout analyzes glycoRNA, cell-surface RNA, and ER-RNA sequencing data
from FASTQ files through the CLI or Python API. Use General Pipeline for
RNA-level enrichment or abundance studies, or choose one of 12 published
workflows for its native experimental design and evidence model.

GlycoRNAScout runs on Linux x86-64 with glibc 2.39 or newer and Python 3.11
through 3.13. Install the `v0.1.1` wheel from GitHub Releases. The
[installation guide](installation.md) covers the download, optional checksum
verification, `bootstrap`, and `doctor`.

<a id="install-and-verify"></a>

## Start here

After installation, verify the wheel and read a packaged result without FASTQ
files, reference downloads, or native tools:

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

The export contains 39 candidates from the real WGA public result. The
[quick start](quickstart.md) then walks through workflow selection, reference
preparation, `analysis.yml`, `identify`, result export, and downstream tools.

<a id="explore-the-package"></a>
<a id="main-capabilities"></a>

## Workflows

- [General Pipeline](workflows/general-pipeline.md) supports RNA-level
  enrichment comparisons between `input` and `enriched` libraries and
  Input-only abundance detection. Its default preprocessing performs no
  trimming or UMI capture.
- The 12 literature workflows preserve the capture design, normalization, and
  statistical evidence of their source methods. See the
  [workflow selection guide](workflows/index.md).

`glycornascout catalog --json` reports each workflow's stable `public_id` and
human-readable `display_name`. The CLI `--workflow` option and the YAML
`workflow` field accept either exact value.

<a id="data-and-reproducibility"></a>

## References and results

Let GlycoRNAScout obtain and process the required source files with
`glycornascout reference --build` to create `public-reference.zip` for
`analysis.yml`, or use a compatible local `custom` root or bundle. Completed
runs provide candidate and evidence tables, QC, RNA annotations, an RNA
distribution, an HTML report, and native results. Use `glycornascout export` to
create stable TSV or JSON downloads.

## Tools

Run BLAST, RNA secondary-structure comparison, and site- or RNA-level motif
analysis from completed results. The [Tools guide](tools.md) covers input
selection and output files, including local preparation of the optional
CISBP-RNA 2.00 motif library. STREME-only analysis needs no motif library.

<a id="troubleshooting"></a>
<a id="documentation-channels"></a>

## Help

Use [Troubleshooting](troubleshooting.md) for bootstrap, runtime, download,
reference-validation, output-directory, and result-opening errors.

The public site keeps a `latest` channel for the current GitHub Release and a
`dev` channel for the latest documentation from the `main` branch. Each channel
has matching English and Chinese pages.
