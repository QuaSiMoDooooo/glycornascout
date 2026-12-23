# Human Auto-build fixed method source (Dfam 4.0) receipt

**Receipt ID:** `independent-autobuild-human-dfam-1e025b8-20261224`
**Generated:** `2026-12-24T01:16:57+08:00`
**Server:** `biotree_tang_12` (`t120455`)
**Test root:** `/home/data/t120455/tmp/glycornascout-test`
**Code commit:** `1e025b8f4fa80e467d1e813d9d38a5d21c012491` (`fix(autobuild): cache fixed method sources explicitly`)
**Candidate wheel:** `tmp/human-dfam-fix-1e025b8-20261223T235706+0800/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
**Wheel SHA-256:** `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`
**Sdist SHA-256:** `342fd3ab1e9c7e7475814951e5dead10d2c896ee575e35965c69c76feefcbc29`

## Outcome

Human GlycoRNA RT-stop mapping's fixed method source `dfam-human-consensus` is now part of the explicit download/cache contract. The new wheel was installed in an isolated Python 3.12 environment and verified by the following checks:

| Check | Status | Result |
| --- | --- | --- |
| Old build failure retained | failed as expected | Exit 1 after 9:34.45; `Fixed method source is unavailable: dfam-human-consensus` |
| Offline missing method source | passed fail-closed | Exit 1 in 0.88 s with `ReferenceError`; no network reached |
| Dfam 4.0 explicit download | passed | Exit 0 in 4:07.39; 30,902,108 B; SHA matched |
| Human offline compilation | passed | Exit 0 in 15:27.30; 16 roles; 2,492,069,288 B of 13 sources reused |
| Whole-reference audit | passed | 16/16 role hashes equal to historical baseline; whole-library metrics equal |
| Human identify smoke | blocked at synthetic cohort statistic | Reference staged and all four synthetic samples quantified; trna unique count zero caused `Zero source RPM denominator` |
| Changed-fixture retry in same bound directory | rejected as designed | Exit 1 in 0.36 s by lifecycle input guard; original failed evidence not overwritten |

The old build failed because `compile_sources.py::stage_method_sources()` treated the Dfam fixed source as implicitly downloadable even under `--offline`. The package now leaves the three small viral filter FASTAs bundled, fetches Dfam 4.0 only through explicit `--download` or `--build`, and reuses a verified persistent cache entry. `--offline` raises `ReferenceError` before compilation and before any network access when the cache is absent.

## Dfam source and offline compile

- Source: `https://dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz`
- Bytes: `30,902,108`
- ETag: `"6a18b137-1d7875c"`
- SHA-256: `d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`
- Cache: `/home/data/t120455/tmp/glycornascout-test/cache/xdg/glycornascout/runtime/method-reference-sources/dfam-human-consensus/Dfam-curated_only-1.embl.gz`
- Download run: `/home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-dfam-download-1e025b8-20261224T000221+0800` (exit 0; 4:07.39; max RSS 66,676 KiB; 13 official sources all `reused-partial`, total 2,492,069,288 B, zero checksum mismatches).
- Missing-offline run: `/home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-offline-missing-dfam-1e025b8-20261224T000104+0800` (exit 1; 0:00.88; max RSS 61,248 KiB; unreachable proxy `127.0.0.1:9`; error: `Required fixed method source is not cached for offline use: dfam-human-consensus ... Run an online reference --download step ...`).
- Offline build: `/home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-dfam-offline-build-1e025b8-20261224T000730+0800` (exit 0; 15:27.30; 841.99 s user, 79.02 s system; max RSS 1,857,384 KiB; target proxy `127.0.0.1:9`; 13 sources all `reused-partial`; Dfam `reused`; three viral filters `bundled`).

Reference output:

- Public ZIP: `public-reference.zip` (3,362,238,661 B), SHA-256 `930dc99753da85cb166b06c72a20831fbed0526055c9e9fc149c9e24d1b43eef`
- Native ZIP: SHA-256 `23b0a885df360dcf236d55b7c02198ac7ec30d81bf1c21cbf331d0164bcab3a1`
- Source-download receipt: SHA-256 `73d2570cb34ce07ec39ce5096aefba897eff8b7706467a90c9f9c8f5b3c3a429`
- Audit file: `/home/data/t120455/tmp/glycornascout-test/logs/human-dfam-reference-audit.json`

The current public ZIP archive digest is a new build identity. The historical HTTP cold-start ZIP had a different archive digest; equivalence is established by the 16 role hashes, manifest identity, whole-library metrics and Repeat/tRNA checks.

## Whole-reference audit

- Assembly: `GRCh38.p14`; `reference_revision=paperlike-unified-sources-v3`; `reference_schema=cell21-paperlike-repeat-trna-v1`.
- 16 reference roles; `role_hashes_equal_to_historical_baseline=true`; `differing_roles_vs_historical_baseline=[]`; `whole_library_metrics_equal=true`.
- Catalog 8,451 rows (8,451 unique IDs); metadata 8,826 rows; loci 587 rows; valid genomic locus rows 574; valid genomic metadata rows 8,826.
- Catalog entries without a valid genomic occurrence: 536, all with a recorded reason (0 without reason); catalog entries without metadata/locus: 527, all with a reason; loci without valid genomic or reason: 0.
- Repeat: container 16,429 nt, SHA-256 `02f4bbe1026d294cbed9f89f726653b41ea311c53d7452051d8d3dffe5f765a0`; 19 ordered members; source total 16,036 nt; spacer total 393 nt (6 spacers of 20 nt, 13 of 21 nt); all checks passed.
- tRNA: 354 rows and 354 FASTA records; 354 unique sequences; CCA added for 285; no CCA addition for 69; all checks passed.

## Human identify smoke and blocker

The installed-wheel task used `reference.mode: custom` with the just-built `public-reference.zip`, four tiny synthetic FASTQ files, `threads: 4`, no `PYTHONPATH`, and `GLYCORNASCOUT_TOOL_PREFIX=/home/data/t120455/tmp/glycornascout-test/tools`.

- First invocation `/runs/e-autobuild-human-identify-smoke-1e025b8` exited 1 in 4.72 s (max RSS 171,632 KiB) because the invocation omitted `GLYCORNASCOUT_TOOL_PREFIX`; error: `Native tool 'kallisto' is missing ... Run glycornascout bootstrap --execute.` This was an invocation-environment error, not a package defect.
- With the tool prefix set, `/runs/e-autobuild-human-identify-smoke-with-tools-1e025b8` staged the custom reference, built 7.4 GB of task-local Bowtie2 indexes, and quantified all four synthetic samples. It then exited 1 after 31:52.12 (max RSS 6,956,328 KiB) in `cohort-analysis.py -> cell21-analysis.py:355` with `ValueError: Zero source RPM denominator: human/H9/Input/trna/+`. `effective.json` was `status=bound`; `task-binding.json` was `task_configuration_bound_not_scientific_execution_accepted`; `reference-build.json` and `trna.bowtie2.log` remain in the run directory.
- The synthetic tRNA reads did not produce unique assignments: `trna.signal.json` recorded 22 aligned-multiple reads and 0 unique alignments. Under Bowtie2 2.5.5 default end-to-end scoring, the designed 60 nt windows received `XS` tags from close tRNA homologs. This is a synthetic fixture signal limitation, not a failure of Dfam download, reference staging, indexing or quantification.
- A statically validated replacement fixture was prepared against `TRNA_036424b4397a2b9d6ab6f78239e3fed69bd3a054753f71e7c0ad75090d01995c` (`URS0000703691_9606`, 73 nt, Human direct genomic annotation `chr2:84858751-84858824(+)`). Windows `[1:b]` (`b=68..72`, plus) and reverse complements of `[a:71]` (`a=1..5`, minus) were confirmed unique under the installed Bowtie2 2.5.5 with no `XS` tags, MAPQ 42 and flags 0/16. The corrected fixture is preserved at `/home/data/t120455/tmp/glycornascout-test/fixtures/e-autobuild-human-smoke-dfam-1e025b8-attempt2-unique-trna` but **not executed**.
- Reusing the same bound output directory with changed FASTQ contents was deliberately rejected by the package in 0.36 s (max RSS 45,096 KiB): `Existing analysis lifecycle inputs differ from the requested task; choose a new output directory`. `verify_bound_task` passed beforehand. The original fixture was restored byte-for-byte with matching size and `mtime_ns`; the old run state was not overwritten. A new output directory would rebuild the 7.4 GB task-local indexes, so per the instruction the smoke is recorded as blocked rather than restarted.

## Resource usage

From `/home/data/t120455/tmp/glycornascout-test/logs/resource-usage.tsv`, final entry `2026-12-24T01:16:57+08:00 human-dfam-followup-finished`:

- Test root: **46 GiB** (`49,201,012,736` bytes).
- Quota: `479,735,517,184 / 1,073,741,824,000` bytes used; `594,006,306,816` bytes (55.32%) available; growth `18,309,402,624` bytes (~17.1 GiB), within the 20 GiB soft target.
- No test task process was running; `guard_breach` is empty.

## Test root directory cleanup

- Historical wrong path `/home/data/t120455/tmp/glycorna-test`: **ABSENT**; it is not the correct root and was not recreated. It had already been removed in an earlier authorized cleanup, not in this follow-up.
- Correct root `/home/data/t120455/tmp/glycornascout-test`: **exists**, real path resolves to itself; **not deleted**.
- **This follow-up: 未删除，避免误删证据**. No current Human build directory, failed attempt directory, passed scenario directory, official source cache or receipt was deleted.
- Retained evidence: Human offline build 27G; Human identify smoke 7.4G; attempt-1 fixture backup 20K; correctly designed attempt-2 fixture 32K.
- Candidate for later user-confirmed cleanup only: `tmp/trna_probe_20261224` (604K static Bowtie2 probe scratch); left untouched for now.

## Scope and confirmations

No real H9 FASTQ or previously passed FASTQ scenario was rerun. No official Human source was re-downloaded (all 13 were reused from the verified cache). No push, tag, GitHub Release, PyPI/TestPyPI/Bioconda publication, Pages deployment, formal Web/MongoDB change, production reference change or original FASTQ modification occurred.

## Receipt locations

- Package evaluation receipt: `test/auto-build-end-to-end/main/05-fixed-method-source/result/human-dfam-method-source.json` and `.md`.
- Independent-server mirror: `/home/data/t120455/tmp/glycornascout-test/receipts/independent-autobuild-human-dfam-1e025b8-20261224.json` and `.md`.
