# GlycoRNAScout Auto-build end-to-end evaluation

This project evaluates the installed `glycornascout` wheel through public
entry points on four workflows and species that require independent reference
preparation:

- human GlycoRNA RT-stop mapping with the GSE136967 H9 runs;
- canine General Pipeline abundance detection with `SRR3659971`;
- chicken General Pipeline abundance detection with `SRR10868942`;
- bat MERR HRP-seq missing-source recovery with NCBI RefSeq and a real
  `Eptesicus fuscus` technical read subset.

The evaluation follows the sequential stages under `main/`. Concise commands,
inputs, source identities, outcomes, resources and limitations are retained in
Git. Downloaded references, indexes, environments and full analysis outputs
live in the ignored `scratch` mapping to the dedicated tank directory created
for this task. The mapping and scratch tree are removed after the concise
receipts are committed.

See `docs/auto-build-e2e-evaluation-design.md` for the frozen scenarios,
source probes, acceptance rules and resource budget.

Stage 1 baseline records are under `main/01-baseline/`. Stage 2 auto-build
contract implementation and acceptance are under `main/02-auto-build-contract/`;
the accepted contract is summarized in
`main/02-auto-build-contract/result/stage2-summary.md`.

Stage 3 installed-wheel execution records are under
`main/03-end-to-end-execution/`. They cover complete dog and chicken General
Pipeline abundance runs from Ensembl Auto-build, the human H9 four-run
RT-stop run from the round's verified official source cache, and the bat
MERR HRP-seq missing-role recovery using NCBI RefSeq and a real paired
technical subset. The summary, result-consumption receipt, whole-reference
coordinate audit and bat source traceability receipt are stored in that
stage's `result/` directory. A supplemental AMOUR coordinate-handoff receipt
records the real chicken subset's `k=31` length incompatibility, the local
official-source receipt fix in `531f2dc`, and a deterministic synthetic
technical positive that verifies the installed-wheel `rna_coordinates`
annotation path. Large inputs, references, indexes, environments and
execution outputs remain in the ignored `scratch` mapping and are removed
after the concise receipts are committed.

Stage 4 HTTP recovery records are under `main/04-http-recovery/`. The first
installed-wheel cold start retained an Rfam partial file and strong ETag
before failing on reconnect timeouts. A second process resumed that transfer
from the confirmed offset and completed all 13 release-pinned sources with
matching byte counts and SHA-256 values. The final candidate wheel then reused
all 13 verified cache entries with `--download --offline` in 33.87 seconds and
compiled the Human reference offline in 19:02.03 with maximum RSS 1,844,140 KiB.
`result/http-recovery-summary.json` records the receipts, retry events, final
terminal attempt states, build hashes and whole-library comparison against the
accepted Human reference. `result/http-recovery-summary.md` summarizes the
same evidence without the large scratch artifacts.

## Stage 5 fixed method source verification

Stage 5 records are under `main/05-fixed-method-source/`. They document the
Human RT-stop fixed method-source contract after the independent server
reproduced `Fixed method source is unavailable: dfam-human-consensus`.
The code fix in `1e025b8` keeps the three small viral-filter FASTA files
bundled, downloads Dfam 4.0 only through an explicit `--download` or `--build`
step, and makes `--offline` fail before compilation and before any network
request when that verified cache entry is missing.

The installed candidate wheel reused all 13 official workflow sources
(`2,492,069,288` B, every checksum matched), fetched the 30,902,108-byte Dfam
file, and compiled the Human GRCh38.p14 reference offline. The whole-reference
audit matched all 16 role hashes and the accepted whole-library metrics. The
subsequent synthetic identify smoke staged the reference, built task-local
indexes and quantified all four samples, then stopped at
`Zero source RPM denominator: human/H9/Input/trna/+` because the first
synthetic tRNA reads were multi-mapping. A statically checked replacement
fixture was not executed to avoid another full index build; the smoke is
recorded as blocked by synthetic signal design, not as a package or Dfam build
failure. `result/human-dfam-method-source.md` and `.json` contain the full
commands, resource use, source identities and cleanup boundary.

## Independent server 0e1757c installed-wheel follow-up

An isolated environment on `biotree_tang_12` used the installed candidate wheel
`glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` from source commit `0e1757c`
with SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`.
Imports came from `install/runtime-venv-0e1757c` without `PYTHONPATH`, and every task
was run serially with four threads. The test root
`/home/data/t120455/tmp/glycornascout-test` and its failed evidence were retained.

- Human: reused the completed 13-source plus Dfam GRCh38.p14 Auto-build ZIP
  `runs/e-autobuild-human-dfam-offline-build-1e025b8-20261224T000730+0800/public-reference.zip`
  (SHA-256 `930dc99753da85cb166b06c72a20831fbed0526055c9e9fc149c9e24d1b43eef`) and ran
  one synthetic unique-tRNA identify smoke. Exit 0 / committed, wall `41:25.69`, max
  RSS `6,942,600 KiB`, 10 candidates (9 snRNA, 1 tRNA), 2 annotation identities with
  2/2 direct genomic locations, selected total 24, and five exports exit 0. This is
  synthetic binding and annotation evidence, not an H9 FASTQ rerun.
- Dog: Ensembl 116 `ROS_Cfam_1.0` (`GCA_014441545.1`) downloaded four verified sources
  (`777,146,252 B`), built offline in `1:06.18` (ZIP 213,274,687 B, SHA-256
  `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c`), and identified
  a 20,000-read `SRR3659971` subset in `10:58.23`: 444 candidates, 444/444 direct
  genomic locations, 12,596 read-basis EM groups converged in 15 iterations, and all
  five exports exit 0. Two retained failed attempts document the fresh-directory
  missing-cache rejection and the in-place `download` to `build` action mismatch; a
  fresh `--plan-dir` with the verified output directory succeeded.
- Chicken: Ensembl 116 `bGalGal1.mat.broiler.GRCg7b` (`GCA_016699485.1`) downloaded
  four verified sources (`386,264,923 B`), built offline in `0:48.94` (ZIP 304,768,348 B,
  SHA-256 `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52`), and
  identified a 20,000-read `SRR10868942` subset in `16:59.79`: 234 candidates, 234/234
  direct genomic locations, 14,155 read-basis EM groups converged in 12 iterations, and
  all five exports exit 0.
- Bat: the existing `independent-autobuild-bat-20261223` receipt in the same test root
  records the missing-role boundary for MERR HRP-seq and General Pipeline, and a single
  synthetic/manual five-role fixture (`SYNTHETIC-MANUAL-BAT-1`) with offline build exit
  0, committed identify with 2 candidates and 2/2 direct genomic locations, and corrected
  exports. It was produced with an earlier installed wheel (SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`) and was not rerun
  against `0e1757c`; it remains explicitly prior-wheel boundary evidence.
- Final resource record `2026-12-24T03:39:57+08:00`: test root `66,763,005,952 B`,
  quota `497,328,128,000 / 1,073,741,824,000 B` used (53.68% available), no task process,
  and `guard_breach` empty. The test root and failed evidence were retained.
- Receipts: `audit-receipts/independent-autobuild-human-identify-smoke-0e1757c-20261224.{json,md}`,
  `audit-receipts/independent-autobuild-dog-ensembl116-0e1757c-20261224.{json,md}`, and
  `audit-receipts/independent-autobuild-chicken-ensembl116-0e1757c-20261224.{json,md}`;
  mirrored under the stage result directories listed above. No push, tag, Release,
  PyPI/TestPyPI/Bioconda publication, Pages deployment, formal Web change, database
  change, production reference change, or repeat FASTQ run occurred.
- Human empty-cache cold start (`0e1757c` installed wheel): a fresh isolated HOME/XDG/reference directory with zero pre-existing files performed the normal `reference --workflow "GlycoRNA RT-stop mapping" --species human --download` entry and verified all 13 official sources (`2,492,069,288 B`, 0 mismatches), then completed `--build --offline` with 16 role hashes matching the prior audit. The build-phase `reused` Dfam status denotes same-run cache reuse: the Dfam file was born in the isolated HOME four seconds after download start, its SHA-256 matched the pinned value, and no Dfam data is present in the installed wheel. A fresh-method-cache probe captured the download-phase receipt (`downloaded`, 30,902,108 B, HTTP 206 resume after transport loss) before its build changed the record to `reused`. See `audit-receipts/independent-autobuild-human-empty-coldstart-0e1757c-20261224.{json,md}` and its mirror under `main/05-fixed-method-source/result/`; no FASTQ or identify rerun occurred.

## Real-data downstream binding follow-up

The retained independent-server final receipt
`audit-receipts/independent-real-data-full-reference-final-951fecf-20261224.{json,md}`
binds the exact Human, Dog and Chicken Auto-build reference ZIP SHA-256 values
above to real FASTQ downstream runs executed with wheel `951fecf`
(SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`).
It records 3,095 Human H9 candidates, 444 Dog and 234 Chicken General
abundance candidates with direct genomic annotations, all eight public export
verifications, and the current-wheel Eptesicus fuscus missing-source boundary.
No reference download/build or FASTQ was repeated for that binding check; the
earlier synthetic bat manual fixture remains technical evidence only.
