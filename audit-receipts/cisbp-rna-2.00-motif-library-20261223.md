# CISBP-RNA 2.00 Motif library on-demand preparation receipt

Recorded: `2026-12-23T12:41:30+08:00`

Source commit: `92d13cc1cf0f43633ca2c545020f2635ced64f00`

## Result

The installed `glycornascout 0.1.1` candidate prepares a Human Motif library
from the verified local official CISBP-RNA Bulk-download ZIP without bundling
or downloading CISBP-RNA data. Preparation reports 639 Human metadata motif
IDs, 40 empty PWM files, and 599 nonempty valid motif matrices. The 599
`source_id` values exactly match the historical bundled Human library: 599 in
the intersection, 0 added, and 0 removed. All 599 records also match on RBP
name, direct/inferred status, source type, and matrix values; 554 are direct
and 45 inferred.

The official ZIP used for this run is read-only input:

```text
path:   /mnt/raid/wutian/project/GlycoRNA_webserver/test/tool-motif-analysis/reference/rbp-motifs/CISBP-RNA_entire_RBPinfo_PWMs.zip
bytes:  14268269
SHA256: e1e764401a5154a2353095af6869c7d5ff4a2e8cbf2dbf3b90d9009d2b41f25c
table:  7d351a25b67b85556e6a522b286cfca6d35ea5b9ea191fb13b2176933198475e
```

Prepared cache identity:

```text
release:          2.00
species:          Homo_sapiens
content SHA256:   5671bb87db2e44e96074b3c1f5f633bd77735946351ee21a184b5a07b9af701f
manifest SHA256:  77ff8ec8bfa2f477fa3efb94f6ad25e8479af732e40abe504eeb7dfecf6285e3
```

## Installed-wheel execution

The wheel was installed into an isolated copy of the declared environment.
Imports resolved from that copy's `site-packages`, with `PYTHONPATH` unset:

```text
tmp/cisbp-rna-011-preflight-20261223-1/venv/lib/python3.11/site-packages/glycornascout/__init__.py
```

The existing tool prefix supplied MEME/AME/FIMO/STREME 5.5.8. All runs used
the existing small fixture
`tests/fixtures/web-authority/motif-sequences.fa` and `motif-sites.tsv`.

| Run | Scope | Observed result |
| --- | --- | --- |
| `motif-library prepare --species human` | Official ZIP -> content-addressed cache | exit 0; 639/40/599 |
| `tool --motif --motif-methods ame,fimo` | site-level, prepared cache | exit 0; 4.04 s; max RSS 127064 KiB; 599 FIMO records |
| `tool --motif --motif-mode rna --motif-methods fimo` | RNA-level, prepared cache | exit 0; 2.86 s; max RSS 122652 KiB; 599 FIMO records |
| `tool --motif --motif-methods streme` | empty library cache | exit 0; 3.97 s; max RSS 117216 KiB; 5 STREME records; no library object |
| `tool --motif --motif-methods fimo --motif-resource-dir ...` | explicit legacy directory plus prepared cache | exit 0; explicit directory selected |
| missing cache, AME/FIMO requested | failure before analysis output | exit 1; actionable `motif-library prepare` guidance |
| wrong-species explicit directory | failure before analysis output | exit 1; reports `Homo_sapiens` vs requested `Mus_musculus` |
| corrupted prepared cache | failure before analysis output | exit 1; reports changed `libraries/Homo_sapiens.json` digest |

For the explicit-directory precedence run, the result records the historical
library catalog digest
`7d351a25b67b85556e6a522b286cfca6d35ea5b9ea191fb13b2176933198475e`,
whereas a prepared-cache run records the official ZIP digest
`e1e764401a5154a2353095af6869c7d5ff4a2e8cbf2dbf3b90d9009d2b41f25c`.
The explicit directory therefore took precedence over the prepared cache.

The initial absence assertion treated the complete `--out` tree as analysis
output. The observed behavior is that the public CLI writes its normal plan
at `<out>/.plan/config.json` and `<out>/.plan/effective.json` before asking
`MotifTool` to prepare analysis inputs. The rerun used an independent
`--plan-dir`; the plan files were present there and the analysis output
directory was absent. No scientific output was created for a rejected
library.

Corrupting a copy of the prepared cache did not modify the separate valid
cache. Re-running `motif-library prepare` on the corrupted copy replaced it
with a newly validated 599-motif library (`reused: false`).

## Doctor and distribution boundary

`glycornascout doctor --json` has 40 checks. With an empty cache,
`motif_resources` is `missing` with `required: false`; with the prepared cache
it is `ok` with `required: false` and `available=["human"]`. Both invocations
exited 1 only because the isolated validation environment intentionally has
no `bootstrap_receipt`; the optional Motif result did not alter the required
gate. In particular, a missing library is not reported as a core-runtime
closure failure, and STREME-only analysis succeeds without it.

The release distribution contract records CISBP-RNA as `external` with
`redistribution: forbidden`. The historical `blocked` review is retained.
Both staging and publish-mode checks passed for the frozen source, current
site, wheel, and sdist:

```text
checked 2 distribution components in publish mode; blocked=none;
external=cisbp-rna-2.00-motif-resources
```

The wheel and sdist include `THIRD_PARTY_NOTICES.md` and `LICENSE`; neither
contains `motif-resources.tar.gz`, `RBP_Information.txt`, a `pwms/` directory,
a packaged MEME library, or a packaged motif JSON library.

## User commands

Official download page: <https://cisbp-rna.ccbr.utoronto.ca/bulk.php>. Select
Build 2.00 and obtain the merged CISBP-RNA RBP info and PWM ZIP, or an
equivalent extracted directory containing `RBP_Information.txt` and `pwms/`.

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

Optional explicit cache location:

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip \
  --cache-root /path/to/cache
```

With a prepared library, normal AME/FIMO and site/RNA modes use the cache.
STREME-only does not require a library:

```bash
glycornascout tool --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --motif-methods streme \
  --out streme-result
```

Explicit resource directories retain precedence:

```bash
glycornascout tool --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --motif-methods ame,fimo \
  --motif-resource-dir /path/to/motif-resource-directory \
  --out motif-result
```

Python API:

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
receipt = client.prepare_motif_library("human", "/path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip")
```

## Validation and limits

- Targeted installed/source checks: 533 collected tests across the affected
  Motif, runtime, CLI/API, docs, contract, and release-workflow modules; run
  exited 0.
- `ruff check` and `ruff format --check`: passed (122 files).
- `mypy --strict src`: passed (37 source files).
- Strict MkDocs: 36 bilingual pages and 5,597 internal links verified;
  versioned `dev`, `0.1.1`, and `latest` routes verified in English and
  Chinese.
- No network download was needed; the official ZIP was already present
  locally.
- No FASTQ analysis, full species-library reconstruction, or production Web
  update was performed. Actual preparation was demonstrated for Human; the
  six other supported species are covered by the same parser and unit-level
  fixtures rather than separate full-library runs.
- No push, tag, GitHub Release/draft, Pages deployment, or PyPI/TestPyPI
  publication was performed.

Machine-readable companion:
`audit-receipts/cisbp-rna-2.00-motif-library-20261223.json`.
