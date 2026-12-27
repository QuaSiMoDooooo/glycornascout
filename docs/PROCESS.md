# Process Log

This log records completed release-readiness work on the standalone package.
Each entry names the observed source state, the verification scope and the
remaining boundary.

## 2026-12-21T00:28:59+08:00

- Package worktree: `tmp/glycornascout-web-sync-stage2-20261217`, branch
  `codex/glycornascout-web-sync-stage2-20261217`, base commit `64e3e31`.
- Read-only Web reference: commit `beb0b43d` with the reviewed worktree patch
  and source hashes recorded in
  `contracts/web-authority/2026-12-20/beb0b43d/contract.json`. The preceding
  `2026-12-13/f1a17d4e` authority and receipt remain unchanged.
- Authority work adds the independent General Pipeline public contract, the
  shared `exclusive_max` parameter bound for `em_tolerance`, and explicit
  receipt and authority path arguments across the export and verification
  commands. The 12 native template adapter contracts and 84 core reference
  plans remain a separate layer.
- The saved WGA glycoRNA profiling, GlycoRNA RT-stop mapping and Motif
  cross-runtime receipts remain the representative equivalence evidence. They
  begin at sealed native counts, native site-count matrices and a complete
  Motif tool execution respectively; they are not full FASTQ reruns.
- Final installed-wheel verification covers General Pipeline enrichment,
  paired-end abundance and the explicit `rpal-compatible` preset with real
  Cutadapt and `cutadapt-em-v2` execution. Human GlycoRNA RT-stop mapping was
  checked against the packaged adapters and prepared Repeat and tRNA resources
  with small exact probes. Fixed-input General replay reproduces the saved
  22-candidate and 29-candidate sets, the 19-candidate intersection and the
  saved 30-iteration versus converged EM comparison.
- Local build output excludes `.orig`, `.part`, `.tmp`, `__pycache__` and
  bytecode artifacts from both wheel and sdist. Gate results and artifact
  identities are recorded in `audit-receipts/web-sync-stage-acceptance.md`.
- Remaining boundaries: no full FASTQ cohort was rerun, no complete reference
  library was rebuilt, and production Web activation is not claimed. This
  work only changed the standalone package worktree; Web code, reference
  assets, MongoDB, production results and publication records were not
  modified. No push, release tag or PyPI upload was performed.

## 2026-12-21T10:37:08+08:00

- Release baseline: package worktree
  `tmp/glycornascout-web-sync-stage2-20261217`, branch
  `codex/glycornascout-web-sync-stage2-20261217`, starting commit
  `fefa148ef9563c6efd64f6d0d55f2fd619f8201e`. Remote `origin/main` was
  `e3525a4299f0a8b51ed04d34550509dd81420473`, an ancestor of the local
  release range, so the push was a normal fast-forward without rewriting
  history.
- `.github/workflows/wheel-gate.yml` now checks the installed package through
  the catalog single source of truth: 13 public workflows including
  `General Pipeline`, 12 native template adapters, and
  `12 x 7 = 84` literature-workflow/core-species reference combinations.
  `tests/test_release_workflows.py` executes the extracted workflow smoke
  logic and rejects a stale 12-workflow catalog.
- Targeted verification passed: `ruff check` and `ruff format --check` on
  `tests/test_release_workflows.py`; `pytest --no-cov
  tests/test_release_workflows.py` (`31 passed in 2.38s`); extracted
  installed-wheel smoke
  (`wheel=0.1.0 runtime=bundled workflows=13 native_adapters=12
  reference_combinations=84`); `mkdocs build --strict`;
  `verify-docs-i18n.py` (36 English and Chinese pages, 5392 internal links);
  `verify-versioned-docs.py` (`dev`, `0.1.0`, `latest`, English and Chinese);
  `git diff --check` and candidate-file hygiene audit.
- Release commit `a7bce90f5375cf823dca8e892118fb9ecf8f2d6f`
  (`fix(release): align wheel gate with public workflow catalog`) was pushed
  to `QuaSiMoDooooo/glycornascout` `main`. GitHub Actions completed
  successfully: Documentation run `50714504000` and CI run `50714504026`
  (including Python 3.11/3.12/3.13 tests, lint/type/docs, distribution build
  and release-candidate gates).
- GitHub Pages published the `dev` update through the existing transaction:
  `gh-pages` commit `1a922a23642bac9f10cb678288ae3097c38a7a0f`, containing
  deploy commit `30dab00cc849267f70c703baa8db6461550524f0`. `versions.json`
  keeps `dev` and `0.1.0` with alias `latest`; the General Pipeline page is
  available under `dev` at
  `https://quasimodooooo.github.io/glycornascout/dev/workflows/general-pipeline/`
  and
  `https://quasimodooooo.github.io/glycornascout/dev/zh/workflows/general-pipeline/`.
  The existing `0.1.0`/`latest` pages remain the prior release documentation
  and are not presented as this unreleased `dev` content.
- Real Chrome checks covered both pages at desktop size and a 390 px narrow
  viewport. The language menu switched in both directions, the narrow
  navigation drawer exposed the workflow list, and each page had 42
  same-origin links/assets with zero HTTP failures and no console errors or
  warnings. The rendered text covered RNA-level enrichment and abundance,
  SE/PE and concordant pairs, default no-UMI/no-trimming, explicit
  `rpal-compatible` two-pass Cutadapt and R1 5' 12-nt UMI, custom Cutadapt,
  `cutadapt-em-v2`, EM bounds, and QC/result outputs.
- Scope confirmation: this release updated only package source, tests,
  documentation and Pages deployment. No PyPI/TestPyPI upload, release tag,
  formal Web code/configuration change or Web restart was performed. The
  eight pre-existing `.orig` backups remain untracked and unmodified.

## 2026-12-21T17:33:40+08:00

- Real-world end-to-end result consumption found that
  `ResultRepository.export_artifact("native", ...)` searched only
  `analysis/public/native-results.tar.gz`. Schema-3 committed results store
  the archive at `analysis/result/native-results.tar.gz`, so the documented
  `native` export failed for completed General Pipeline results.
- `results.py` now falls back to the task-local
  `analysis/result/native-results.tar.gz` when a validated public receipt has
  no public archive. The existing public projection still sanitizes member
  names and values before writing the exported archive.
- Added a schema-3 regression in `tests/test_results.py` that exports the
  task-local archive and checks internal workflow aliases are projected to
  the public `General Pipeline` label.
- Verification: `pytest --no-cov -q tests/test_results.py` (`30 passed`),
  `mypy --strict src` (`Success: no issues found in 35 source files`), Ruff
  check/format on the two changed files, and `git diff --check`.
- Scope: this is an export-path fix only; no scientific execution or
  preprocessing code changed, so completed FASTQ runs are not repeated.

## 2026-12-21T17:57:15+08:00

- Real-world end-to-end scenario C exposed a public reference-build contract
  gap: `reference --build` for human `GlycoRNA RT-stop mapping` created the
  ordinary unified source reference (`repeat_fasta.fa` 33,311,721 bytes,
  35,220 short repeat sequences, and no `repeat_segments`/`trna_sequences`).
  It therefore omitted the fixed 19-class Repeat panel with 393 nt spacers and
  the 354-member post-CCA tRNA method resource contract.
- `AutoBuildManager._compile_core_sources()` now routes human RT-stop core
  source builds through `_core_source_design()`, selecting the fixed human
  RT-stop method revision and schema.
  Non-human species and other workflows remain unchanged. The compiler rejects
  missing or changed packaged method resources before producing a public ZIP.
- Added a `tests/test_autobuild.py` regression covering human and mouse design
  selection and public manifest preservation. The bilingual reference
  documentation now states the human method contract and its method files.
- Verification: `pytest --no-cov -q tests/test_autobuild.py
  tests/test_source_lock.py tests/test_uploaded_task_contracts.py` plus the
  unified upload contract suite passed; targeted autobuild tests passed;
  `mypy --strict src/glycornascout/autobuild.py` passed; Ruff check/format
  passed; `git diff --check` passed.
- The aborted scenario C ordinary-unified attempt and its reference build
  directory were retained in the scratch tree; the correct method reference
  must be rebuilt before restarting the eight-run execution.

## 2026-12-21T21:40:03+08:00

- Scenario C exposed two package-side task-binding defects. The sealed task
  writer omitted the fixed `cell21_rtstop_filters` mapping for the human
  `cell21-paperlike-repeat-trna-v1` reference, so quantification defaulted to
  the correct `unique` tRNA filter while cohort analysis expected `30`.
  `uploaded_task.py` now writes the fixed Repeat MAPQ 30, tRNA unique, genome
  MAPQ 30 mapping and rejects non-30 paperlike MAPQ values.
- A retry on an already `bound` literature task called `stage_template`
  again against an existing task directory. `materialize_native_template()`
  now verifies the bound task first, reuses its immutable `config.yaml`, and
  rejects a changed public design instead of restaging.
- Added regressions for the Cell21 filter contract, nonstandard MAPQ
  rejection, verified bound-task reuse and changed-design rejection.
- Verification: targeted `pytest --no-cov` suite (124 passed),
  `mypy --strict` on both changed modules, Ruff check/format on the four
  changed files and `git diff --check` passed.
- The completed HeLa quantification files from the failed attempt remain in
  the isolated evaluation tree; no upstream quantification result was removed.


## 2026-12-21T21:53:28+08:00

- Resuming the bound scenario C task exposed a derived-config gap left by the
  earlier failed attempt: the root task contract predates the fixed
  `cell21_rtstop_filters` write and remains immutable, so `group_runtime`
  must apply the fixed Repeat MAPQ 30, tRNA unique and genome MAPQ 30 mapping
  when deriving group configurations from the declared
  `cell21-paperlike-repeat-trna-v1` reference schema.
- Existing group-level `effective.json` files are backfilled only when the
  filter mapping is absent, and their timestamps are preserved so Snakemake
  reuses already completed sample quantification and runs only the missing
  cohort and group stages. Conflicting explicit filter values fail closed.
- Added a focused regression covering derived group configuration, effective
  parameter backfill, retained mtime and fixed-filter values.
- Verification: `tests/test_web_sync_shared_contracts.py` passed;
  `ruff check` and `ruff format --check` passed for the test file;
  `git diff --check` passed. Existing lint findings in the synchronized
  runtime module remain unchanged.


## 2026-12-21T21:58:09+08:00

- Reusing a verified custom-reference bound task exposed a reference
  manifest identity mismatch: the extracted `web-reference.json` keeps the
  public `workflow_id`, while the saved profile and bundle inspection use the
  native `pipeline_id`. The new bound-task verification compared them
  verbatim and rejected valid tasks. `template_adapter.py` now normalizes the
  public workflow identity through the package workflow registry before the
  exact profile comparison, while still rejecting unregistered or conflicting
  identities and payload changes.
- Added a regression covering acceptance of a registered public reference
  `workflow_id` and rejection of an unregistered workflow identity.
- Verification: `tests/test_template_adapter_contracts.py` and
  `tests/test_web_sync_shared_contracts.py` passed (26 tests),
  `mypy --strict src/glycornascout/template_adapter.py` passed, Ruff check and
  format check passed for both modified files, and `git diff --check` passed.


## 2026-12-21T22:10:12+08:00

- Tightened the legacy Cell21 group recovery after reviewing the first resume
  attempt. The previous change wrote `cell21_rtstop_filters` into derived
  `config.yaml`, which changes the Snakemake `effective_configuration`
  parameter snapshot and can invalidate the four already completed HeLa
  quantification jobs. The process was stopped during public-entry FASTQ
  validation, before any scientific command restarted.
- For a task that already has a group-level `effective.json`, `group_runtime`
  now preserves the derived `config.yaml` snapshot and backfills only the
  effective parameter object, restoring the original file timestamp so the
  cohort rule can consume the fixed Repeat MAPQ 30, tRNA unique and genome
  MAPQ 30 contract without rerunning completed samples. New tasks still receive
  the fixed mapping before their first effective configuration is materialized;
  conflicting explicit values fail closed.
- Updated the focused regression to assert both legacy-snapshot preservation
  with effective backfill and first-materialization filter insertion.
- Verification: seven tests in `tests/test_web_sync_shared_contracts.py`
  passed, `git diff --check` passed and `py_compile` passed. Existing mypy
  findings in the synchronized runtime module are unchanged.


## 2026-12-21T22:55:26+08:00

- A completed Cell21 custom reference could not be reused when a bound task
  resumed after a later cohort failure: `build_reference()` rejected any
  existing `built/` directory even when the build report, source hashes,
  Bowtie2 identity and resolver bundle still matched. The public resume now
  validates the completed build against the selected manifest, source
  checksums, software hashes, every index component, library integrity and
  `bundle.json`, then returns the stored build report. Missing or changed
  identity continues to fail closed.
- The bundled native-runtime manifest was also synchronized with the changed
  `group_runtime.py` and `unified_cell21_uploads.py`. Without this inventory
  update, an installed wheel reused a previous materialized runtime cache and
  silently loaded stale runtime modules.
- Verification: thirteen focused tests passed, including a synthetic
  completed-build reuse/tamper regression and the manifest-to-file inventory
  check. On the real preserved 6.3 GiB reference, `build_reference()` reused
  the completed build in 2.65 seconds with no file changes; `py_compile` and
  `git diff --check` passed.


## 2026-12-22T01:44:26+08:00

- The real WGA Cell24 evaluation exposed a public-boundary rejection of an
  official source-only `mouse.zip`: its `web-reference.json` declares the
  registered internal identity for `WGA-glycoRNA-profiling`, while execution
  was routed through `native_reference_bundle()`, which only allows a public
  `workflow_id`.
- Added `source_reference_bundle()` for user-supplied source-only ZIP inputs.
  It accepts a matching public `workflow_id` or the exact registered native
  `pipeline_id` for the selected workflow, rejects missing or mismatched
  identities, and leaves the original archive unchanged. Execution now uses
  this boundary before native staging; `native_reference_bundle()` remains
  strict for public task-runtime bundles.
- Added helper acceptance/rejection tests and engine parameterization for both
  manifest forms. Focused pytest for runtime, engine runtime contract, public
  contract sanitization and public manifest runtime passed (108 tests); Ruff
  check/format, mypy strict on the two changed source modules and
  `git diff --check` passed.

## 2026-12-22T06:11:46+08:00

- Completed the real-world end-to-end evaluation with installed
  `glycornascout 0.1.0` wheels in an isolated Python 3.12.3 venv, outside
  the source tree and with `PYTHONPATH` unset.
- Full raw FASTQ runs completed for General Pipeline four-library Mouse
  enrichment (29 candidates, final wheel from `55fa1c3`, wall 59:30.42, max
  RSS 1,111,660 KiB), human GlycoRNA RT-stop mapping eight runs (23,373
  candidates, final resumed run from `90a4a0a`, wall 2:39:49, max RSS
  6,262,208 KiB), WGA-glycoRNA-profiling two-library Mouse compatibility
  (2,779 public candidates after Genome exclusion, wheel from `7dfa08e`,
  wall 3:21:37, max RSS 16,088,024 KiB), and paired-end poly(A) mock General
  Pipeline abundance validation (3,606 candidates, wheel from `7dfa08e`, wall
  35:43.12, max RSS 501,752 KiB).
- Evaluation fixes were committed as `9bbd9bb` (lexical report paths),
  `55fa1c3` (General alignment thread propagation), `4baed18` (native archive
  export for schema-3 committed tasks), `7130b38` (human RT-stop method
  contract in auto-build), `b474234`, `191748f`, `1bfa2f4`, `fc0e78f`
  (Cell21 filters and bound-task recovery), `90a4a0a` (verified Cell21 build
  reuse), `7dfa08e` (registered source-only bundle identity) and `4c2d99e`
  (Repeat member site windows with segment SHA-256 validation and 0-based
  reference coordinates). The first scenario A wheel `61b8d6e` established
  the native tool binding used at evaluation start.
- Reopening the four committed outputs in a fresh process (wheel from
  `7dfa08e`, cwd `/tmp`, import from site-packages) exported all four public
  tables byte-identically and all annotations, distribution, reproduction and
  native artifacts successfully. Receipt:
  `test/real-world-end-to-end/main/06-result-consumption/result/result-consumption-summary.json`.
- Motif site analysis on the committed H9 RT-stop output first failed before
  external tool execution with `Task reference FASTA lacks 16 requested
  record(s)`. Commit `4c2d99e` resolved repeat member IDs through
  `repeat_segments.tsv` and validated source segment SHA-256 values. The
  rebuilt wheel (SHA-256
  `2fbcd299bc94dab2f9301463709b73c36afef435e8b2239c9eaa7c7277b03c08`) was
  installed and one retry succeeded: exit 0, wall 1:06.13, max RSS
  126,832 KiB, 1,000 51-nt windows (500 positive/500 control), 0 padded, 89
  ambiguous, 431/469 analyzed, AME 0, FIMO 599, STREME 4 and 5,403 total
  hits. This reused committed scenario C output and did not rerun FASTQ.
- Five isolated failure-boundary checks passed in 5.23 seconds (max RSS
  96,288 KiB): missing paired mate, changed input or reference plan reuse,
  committed-directory reuse and missing-tool diagnostics. The harness now
  distinguishes reference staging TSVs from public result tables and matches
  the current committed-lifecycle error text.
- Final targeted checks: `pytest --no-cov -q tests/test_site_evidence.py
  tests/test_docs_cli_parity.py` passed 314 tests; `mypy --strict
  src/glycornascout/site_evidence.py` succeeded; Ruff check and format check
  passed for both evaluation scripts. A lowercase internal workflow key in
  two earlier process entries was replaced with the public workflow name to
  satisfy the public documentation sanitization gate.
- Scratch cleanup was executed after confirming no active task process, open
  file descriptor or working directory referenced the temporary tree. The
  ignored project mapping was unlinked and the unique scratch directory
  `/mnt/tank/wutian/project/glycornascout-real-world-e2e-20261221T1246+0800`
  (122 GiB allocated; 246,062,907,311 apparent bytes) was removed with
  `rm -rf --one-file-system`. The path, logical path and mapping link are
  absent; tank available bytes increased from 38,774,077,390,848 to
  39,102,662,168,576 (128,584,777,728 bytes freed). Original FASTQ and
  source reference files remained present.
- No push, release tag, PyPI/TestPyPI upload, Pages deployment, formal Web
  modification or MongoDB change was performed.

## 2026-12-22T11:20:00+08:00 — Auto-build and non-core species evaluation baseline

- Started the Auto-build end-to-end evaluation at package commit
  `d4e6c7ddfbbf1f8be357793f936eecac750fddc0` in the clean isolated worktree
  `tmp/glycornascout-web-sync-stage2-20261217`.
- Created the task-specific scratch tree
  `/mnt/tank/wutian/project/glycornascout-autobuild-e2e-20261222T1112+0800`
  with the ignored project mapping
  `test/auto-build-end-to-end/scratch`. The tank filesystem reported
  38,902,662,430,720 bytes available before execution.
- Froze four scenarios under `test/auto-build-end-to-end/`: human H9 RT-stop
  (`SRR10075168`-`SRR10075171`), dog General abundance (`SRR3659971`),
  chicken General abundance (`SRR10868942`) and bat MERR HRP-seq manual
  recovery with a real `SRR36489423` technical subset.
- Probed all frozen Ensembl release 116, NCBI RefSeq and ENA URLs. Every
  payload returned HTTP 200. Ensembl metadata resolved dog assembly
  `ROS_Cfam_1.0` and chicken assembly `bGalGal1.mat.broiler.GRCg7b`;
  Ensembl returned HTTP 400 for `eptesicus_fuscus`, confirming the documented
  manual RefSeq route `GCF_027574615.1` / `DD_ASM_mEF_20220401`.
- Confirmed the implementation gaps to be handled in stage 2: General rejects
  non-core species before planning, bundled General validation is core-only,
  Ensembl Auto-build excludes General and omits `rna_coordinates.tsv` for
  AMOUR/SCOOPS, and General runtime receipts overwrite custom reference
  identity with rPAL core constants. No production Web or original data was
  modified.

## 2026-12-22T11:50:00+08:00 — Auto-build stage 2 contract acceptance

- Implemented non-core General auto-build and custom reference handling while
  keeping prepared mode restricted to the seven registered core species.
- Ensembl AMOUR and SCOOPS-seq source-only bundles now retain
  `rna_coordinates.tsv`; General Ensembl builds emit validated transcripts,
  transcript-family, RNA metadata, RNA coordinates and RNA catalog roles.
- Propagated selected reference identity and assembly into General templates,
  configurations and receipts. Added distinct domain errors for species
  resolution, missing roles, assembly conflict and provider unavailability;
  HTTP 429/5xx source checks remain retryable provider failures.
- Missing General roles now write an editable `auto-build.yml` template and
  fail before indexing or FASTQ analysis with a `MissingReferenceRolesError`
  naming the workflow, species, roles and `--spec` recovery action.
- Stage-2 targeted tests passed: 196 passed in 6.45s. `git diff --check` and
  `py_compile` passed; Ruff and mypy were unavailable in the task environment.
  Official downloads, isolated wheel execution and complete FASTQ runs remain
  stage-3 work. No production Web, original FASTQ or external reference was
  modified.

## 2026-12-22T18:53:42+08:00 — Auto-build stage 3 installed-wheel execution

- Built the frozen stage-3 candidate wheel from commit `a5972ec`:
  `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256
  `90810dedc26f94815853aa676e159c4f516f4f08db7127233643d70d15d89dc6`.
  Installed it in `scratch/venv-runtime` (Python 3.11.16), ran from `/tmp`
  with `PYTHONPATH` unset, and confirmed imports came from site-packages.
- Dog General Pipeline Auto-build from Ensembl release 116 (`ROS_Cfam_1.0`,
  `GCA_014441545.1`) completed the full `SRR3659971` library: exit 0, wall
  12:02.96, CPU 142%, max RSS 726,640 KiB; 11,656 candidates across 14 RNA
  types, all with direct genomic locations, and 55,335/55,335 catalog IDs
  matched to unique coordinates.
- Chicken General Pipeline Auto-build from Ensembl release 116
  (`bGalGal1.mat.broiler.GRCg7b`, `GCA_016699485.1`) completed the full
  `SRR10868942` library: exit 0, wall 17:10.91, CPU 114%, max RSS 850,008 KiB;
  2,642 candidates across 14 RNA types, all with direct genomic locations, and
  72,689/72,689 catalog IDs matched to unique coordinates.
- Human RT-stop first built-in HTTP cold-start attempt failed during the
  RNAcentral sequences download after five attempts
  (`peer closed connection without sending complete message body`) before
  compilation, indexing or FASTQ analysis; partial download was rolled back.
  The successful `human-full-retry-1` task used the same round's 13 verified
  official files through an explicit local-source YAML with
  `allow_network: false`. The normal `identify` entry validated, compiled,
  bound and completed the H9 four-run RT-stop analysis: exit 0, wall 2:53:19,
  CPU 324%, max RSS 6,538,900 KiB; 11,927 candidates across 10 RNA types,
  2,068,734 selected RT-stop reads, and 564/564 candidate annotation records
  with genomic locations. Whole-reference audit found 8,451 catalog IDs;
  all 536 records without a direct genomic occurrence had explicit reasons
  (0 without reason), and Repeat/tRNA identities retained the 393 nt spacer
  and post-CCA tRNA contract. Built-in HTTP cold-start success remains
  unclaimed.
- Bat MERR HRP-seq first returned Ensembl HTTP 400 and an actionable
  `MissingReferenceRolesError` with an editable `auto-build.yml` template.
  Manual same-assembly NCBI RefSeq `GCF_027574615.1` genome and GTF inputs
  completed the normal `identify` recovery path with two real 20,000-pair
  technical subsets: exit 0, wall 10:50.78, CPU 463%, max RSS 4,906,240 KiB;
  48 genome sequences, 30,977 GTF gene IDs, 0 GTF/genome sequence mismatches.
  Both libraries mapped and assigned successfully (19,506/14,710 and
  19,361/14,447 pairs); the saved count matrix has 7,314 non-zero genes. The
  two-library one-replicate-per-condition design produces descriptive effects
  without P/FDR, so public candidates are 0 by design. All 7,314 non-zero
  feature IDs resolved to unique GTF gene IDs, names, strands and 0-based
  half-open coordinates.
- Reopened all four tasks in a fresh installed-wheel Python process from
  `/tmp` with `PYTHONPATH` unset: all exported `candidates`, `evidence`,
  `samples` and `alignment` tables matched sealed files byte-for-byte, and
  annotations, distribution and reproduction exports succeeded. Whole-library
  coordinate audit and Bat source traceability receipts are stored under
  `test/auto-build-end-to-end/main/03-end-to-end-execution/result/`.
- Stage-3 evidence explicitly separates complete real FASTQ executions (dog,
  chicken, human H9), a real paired technical subset (bat), independent
  reference builds, and result reopening. No production Web, MongoDB,
  production reference, original FASTQ or external source was modified; no
  push, release tag, PyPI upload or Pages deployment was performed.

## 2026-12-22T19:06:00+08:00 — Auto-build stage 4 bilingual help and examples

- Updated `README.md` and the bilingual
  `docs/reference-auto-build.md` / `docs/reference-auto-build.zh.md` guides
  with the 13-public-workflow versus 12-native-template/84-core-combination
  boundary, validated reference paths, non-core Ensembl roles including
  AMOUR/SCOOPS-seq `rna_coordinates`, human official-source Auto-build,
  dog/chicken General examples, bat missing-role RefSeq recovery and
  source-only ZIP reuse.
- Added `examples/source-only-reference-zip.yml` and aligned the documented
  CLI and YAML examples with the installed CLI and configuration models. The
  documentation parity fixture now materializes the documented auto-build
  `spec_file` placeholder before validating full analysis configurations.
- Validation: `mkdocs build --strict` passed for 36 pages;
  `scripts/verify-docs-i18n.py` passed for 5,410 internal links;
  `tests/test_docs_cli_parity.py` passed 332 tests;
  `tests/test_ensembl_autobuild.py` passed 32 tests; `git diff --check` and
  Git candidate audit passed. No production Web, MongoDB, original FASTQ or
  external reference was modified; no push, release tag, PyPI upload or Pages
  deployment was performed.

## 2026-12-22T19:26:24+08:00 — Chicken AMOUR coordinate handoff and cleanup

- Fixed local official source receipt generation for Ensembl builds in
  `531f2dc` (`ensembl_autobuild.py` now retains local official genome, GTF,
  cDNA and ncRNA inputs in `source_specs` and `source-receipts`). Built and
  installed the follow-up wheel
  `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256
  `a167df0172469017737f9d685deb8975ab78a2d94be9f074cbd079cd7bfc0c1d`,
  into `scratch/venv-runtime`; a fresh process from `/tmp` with `PYTHONPATH`
  unset imported `glycornascout` from that environment's site-packages.
- The real 20,000-read `SRR10868942` subset did not complete AMOUR
  quantification: all reads are 20-30 nt (19,187 at 30 nt), Clumpify retained
  2,365 reads, and the preserved Kallisto `k=31` contract pseudoaligned 0
  reads. The failed run exited 1 after 4:50.86, 114% CPU and 1,410,404 KiB
  max RSS. The prior attempt failed before execution because local official
  files were omitted from Ensembl receipts (fixed in `531f2dc`), and one
  retry omitted the isolated tool prefix and correctly reported missing
  `salmon`. No AMOUR default, k-mer length or statistical threshold was
  changed.
- The deterministic technical positive derived from annotated chicken
  transcript `ENSGALT00010000007.1` (`ND1-201`, 975 nt) used 120 unique 50-nt
  reads (FASTQ SHA-256
  `950322ce79aaa276b9ca026f955fb2503ec5641bacc01d45abf0ef5e0338bc27`). It
  completed through normal `identify` with exit 0, wall 5:00.59, 118% CPU and
  1,401,304 KiB max RSS. Kallisto 0.51.1 processed 120 reads, pseudoaligned
  117 and reported 117 unique reads; the target transcript had count 117.0
  and TPM 1,000,000.0. `Candidate-000001` resolved to `MT:2823-3798(+)`
  (assembly `bGalGal1.mat.broiler.GRCg7b`, 0-based half-open) with
  `rna_coordinates` as the annotation source; whole-library integrity passed
  for 72,689/72,689 reference units. The result was reopened in a fresh
  installed-wheel process from `/tmp` with `PYTHONPATH` unset; all four table
  exports matched sealed bytes and annotation, distribution and reproduction
  exports succeeded.
- Retained the failed-attempt and positive-run configurations, the synthetic
  fixture generator, the coordinate-handoff receipt
  (`chicken-amour-coordinate-handoff.json`), and updated the stage-3
  summary/progress and project README. Targeted validation:
  `PYTHONPATH=src .../python -m pytest -q --no-cov tests/test_ensembl_autobuild.py`
  passed 32 tests; `py_compile`, `git diff --check` and the Git candidate
  audit passed.
- After verifying no task process or open file referenced the scratch tree,
  confirmed the real path
  `/mnt/tank/wutian/project/glycornascout-autobuild-e2e-20261222T1112+0800`
  and logical path
  `/mnt/raid/wutian/mytank/project/glycornascout-autobuild-e2e-20261222T1112+0800`
  resolved identically, the ignored project mapping pointed to that logical
  path, and the directory occupied 46 GiB. Unlinked the mapping, removed the
  verified directory with `rm -rf --one-file-system --` (exit 0), and
  confirmed the real path, logical path and mapping no longer exist. Tank
  available space increased from 38,790,703,349,760 to
  38,811,292,794,880 bytes (about 19.2 GiB reclaimed). Original FASTQ,
  external references and unrelated processes were untouched. No production
  Web, MongoDB, reference registration or production result was modified; no
  push, release tag, PyPI/TestPyPI upload or Pages deployment was performed.

## 2026-12-22T20:01:21+08:00 — Clarify Human Auto-build cold-start and recovery evidence

- Updated `docs/reference-auto-build.md` and
  `docs/reference-auto-build.zh.md` to distinguish the evaluated built-in
  HTTP cold-start attempt from the successful local-source recovery run for
  human GlycoRNA RT-stop mapping.
- Both pages now state that the built-in HTTP cold-start attempt stopped
  during the RNAcentral sequences download after five consecutive connection
  failures (`peer closed connection without sending complete message body`),
  before reference compilation, indexing or FASTQ analysis, so uninterrupted
  HTTP cold-start success is not claimed.
- Both pages document the recovery path using the 13 verified official files
  from the same release-pinned sources through an explicit local-source YAML
  with `allow_network: false`; the normal `identify` entry validated and
  compiled the reference, completed all four H9 runs, and produced 11,927
  public RT-stop site candidates across 10 RNA types.
- Validation: `mkdocs build --strict` passed; `scripts/verify-docs-i18n.py`
  verified 36 bilingual pages and 5,410 internal links;
  `scripts/verify-versioned-docs.py` verified dev, 0.1.0 and latest routes in
  English and Chinese; documentation contract tests passed; `git diff --check`
  passed. No FASTQ analysis was rerun and no production Web, MongoDB, reference
  asset or release tag was modified.

## 2026-12-22T20:06:15+08:00 — Fix Documentation Pages name gate

- GitHub Actions Documentation #26 failed in
  `Verify bilingual output and public workflow names` because the generated
  `site/PROCESS/index.html` contains historical internal names retained in the
  append-only process log. The public display-name checker was scanning that
  historical log and its search-index body as if they were current workflow
  labels.
- Scoped the rendered-name exception to the root `PROCESS` page body and its
  English/Chinese search text; search titles, navigation, and every other
  rendered page remain checked. Replaced the two remaining old workflow labels
  in `docs/tools.md` and `docs/tools.zh.md` with `GlycoRNA RT-stop mapping`.
- Reproduced with Actions-equivalent `GITHUB_PAGES=true` and `DOCS_*`
  variables: `mkdocs build --strict` passed;
  `scripts/verify-docs-i18n.py` verified 36 bilingual pages and 5,515 internal
  links; `scripts/verify-versioned-docs.py` verified dev, 0.1.0, latest and
  English/Chinese routes; documentation contract tests, Ruff check/format and
  `git diff --check` passed. No FASTQ analysis was rerun and no production Web,
  MongoDB, reference asset or release tag was modified.

## 2026-12-22T20:16:50+08:00 — Lock Auto-build native adaptations and clarify local recovery sources

- CI #26/#27 exposed three follow-up gates after the Auto-build migration:
  the checked-in Web contract snapshot did not record the package-only
  changes to bundled `general_pipeline.py` and `general_reference.py`,
  `ruff check .` reported 17 findings across the Auto-build scripts and tests,
  and Mypy rejected `write_table()` receiving `list[dict[str, str]]` where
  `list[dict[str, object]]` was declared.
- Added a hash-locked `autobuild-general-reference-support` declaration in
  the package snapshot and authority comparison path. It pins both the
  unchanged Web baseline hashes and the reviewed package hashes for the two
  General native files, rejects undeclared or tampered native differences,
  and leaves the historical `2026-12-20/beb0b43d` authority receipt unchanged.
  Updated the snapshot exporter and future authority exporter accordingly;
  commit `d8a7b50` (`fix(contracts): lock autobuild native source adaptations`).
- Formatted the affected package and evaluation scripts and widened
  `write_table()` to accept `Sequence[Mapping[str, object]]`; commit
  `61542a5` (`style(ci): satisfy Ruff and mypy gates`).
- Corrected the Human recovery wording in both
  `docs/reference-auto-build.md` and `docs/reference-auto-build.zh.md` to match
  the verified run: the explicit source YAML uses `sources[].provider: local`
  and `sources[].local_source: /path/to/downloaded/file` for the 13 verified
  files with `allow_network: false`; official URLs are provenance records and
  are download inputs only with network access or a validated cache.
- Validation: full `pytest` passed `1103` tests with `78.17%` total coverage
  in `52.97s`; the focused authority/snapshot/Auto-build/docs tests passed
  `400` tests; documentation contract and release-workflow tests passed `63`
  tests; `ruff check .` and `ruff format --check .` passed; Mypy reported no
  issues in 35 source files; `mkdocs build --strict` passed; bilingual
  verification covered 36 pages and 5,515 internal links; versioned docs
  verified dev, 0.1.0 and latest in English and Chinese; snapshot, authority
  and cross-runtime receipt checks passed; `git diff --check` and the Git
  candidate audit passed. No FASTQ analysis was rerun and no production Web,
  MongoDB, reference asset, release tag or PyPI/TestPyPI publication was
  modified.

## 2026-12-22T23:06:05+08:00 — Complete resumable Human HTTP cold-start recovery

- Added `src/glycornascout/http_download.py` and connected
  `src/glycornascout/autobuild.py` to a persistent, process-locked source cache.
  Incomplete transfers use single-connection finite ranges up to 64 MiB,
  16 MiB checkpoints, strong-ETag `If-Range`, bounded backoff and
  `Retry-After`, protocol validation, final byte-count and SHA-256 checks, and
  atomic publication. Complete pinned files reuse offline without an ETag;
  incomplete checkpoints still require a strong ETag. Terminal attempt fields
  are written before the verified cache state is saved. Implementation commit:
  `c1756e5` (`fix(autobuild): resume HTTP source downloads across transactions`).
- The first installed-wheel cold start with an empty cache exited 1 after
  `1:08:46` and maximum RSS `84,064 KiB`. Eight of 13 sources completed; Rfam
  retained `5,559,683 / 324,064,825` bytes and its strong ETag before reconnect
  TLS handshake timeouts. A second process in the same output directory
  resumed Rfam from the confirmed offset and exited 0 after `20:10.19`;
  all 13 sources totalled `2,492,069,288` bytes with pinned SHA-256 matches.
  Seven of the eight previously verified sources reused their checkpoints
  without network transfer; the 80,454-byte NCBI assembly report had no ETag.
  The previous candidate wheel recorded `last_outcome=pending` in that
  historical receipt because it saved state before terminal fields; the
  historical receipt was retained unchanged and the final wheel records
  `success` with `completed_offset`.
- The final isolated wheel had SHA-256
  `26dfe1a9f461e7f0f1acfa85b2a500e3af741248ba3dd48b3b4e6230398d259f` and
  imported from `site-packages/glycornascout/__init__.py` with `PYTHONPATH`
  unset. With the task `source/` tree removed, `--download --offline` reused all
  13 verified sources in `0:33.87` with maximum RSS `73,520 KiB`; every source
  reported `reused-partial`, every final attempt was `success`, and all cache
  states were `verified`.
- `reference --build --offline` compiled the Human reference from that cache
  with exit 0 in `19:02.03` and maximum RSS `1,844,140 KiB`.
  `public-reference.zip` is `3,362,238,661` bytes with SHA-256
  `e4e79c2ec8f821670f7a41fce6adaacb339752eb99183288566144bbe59aca26`;
  build, download and lock receipts agree. Whole-library Human metrics and all
  16 reference role hashes match the accepted baseline: 8,451 catalog IDs,
  587 loci, 8,826 metadata rows, 536 catalog records without a valid genomic
  occurrence and all with reasons, 19 ordered Repeat representatives with
  393 nt total spacer, and 354 unique tRNA records (285 CCA additions, 69
  unchanged). The independent build directory was required because reusing
  the download plan directory as a build was rejected in `2.00` seconds for
  `action=download -> build`, as designed.
- Validation: `tests/test_autobuild.py` plus
  `tests/test_autobuild_download_recovery.py` passed `57` tests (`14` recovery
  cases); bilingual documentation contract tests passed `374`; final MkDocs
  strict output passed with 36 pages and 5,533 internal links; `mypy --strict src`
  reported no issues in 36 files; Ruff check passed and format reported 118
  files; `twine check` passed for the wheel and sdist. Concise receipt:
  `test/auto-build-end-to-end/main/04-http-recovery/result/http-recovery-summary.json`
  and `http-recovery-summary.md`.
- The dedicated scratch
  `/mnt/raid/wutian/mytank/project/glycornascout-http-coldstart-20261222T210234+0800`
  resolved to
  `/mnt/tank/wutian/project/glycornascout-http-coldstart-20261222T210234+0800`.
  After verifying ownership, exact path, no open files or active working
  directories, and only task-owned links, it was removed with
  `rm -rf --one-file-system` (exit 0). Apparent size was `29,138,509,283` bytes
  (`15G` on disk); both logical and real paths are absent. Original inputs,
  external references and other directories were not modified.
- No FASTQ analysis was rerun. No production Web, MongoDB, reference
  registration, source data, release tag, PyPI/TestPyPI publication or Pages
  deployment was modified.


## 2026-12-22T23:33:38+08:00 — Clarify installed-wheel Human HTTP recovery evidence

- Refined `docs/reference-auto-build.md` and `docs/reference-auto-build.zh.md`
  so the Human Auto-build evidence distinguishes the earlier stage-3
  RNAcentral cold-start failure, the successful prior H9 four-run FASTQ run
  using a local-source YAML, the cross-process HTTP cold-start recovery, and
  the final wheel's offline reuse/build verification.
- Both pages now record the evaluated details: an empty source cache with no
  prepared reference or local-source YAML; automatic human RNAcentral FASTA
  resume with bounded ranges and pinned-digest verification; the first process
  exiting 1 after `1:08:46` with 8 of 13 sources validated and Rfam retaining
  `5,559,683 / 324,064,825` bytes plus a strong ETag; a second process reusing
  7 of 8 prior sources without network transfer while re-fetching the
  `80,454`-byte NCBI assembly report that had no ETag; all 13 sources completing
  at `2,492,069,288` bytes with matching pinned SHA-256 values; and the final
  wheel reusing all 13 sources with `--download --offline` before compiling
  GRCh38.p14 with `--build --offline` in `19:02.03`, with all 16
  reference-role digests matching the accepted Human baseline.
- Validation: `mkdocs build --strict` passed; `scripts/verify-docs-i18n.py`
  verified 36 bilingual pages and 5,541 internal links;
  `scripts/verify-versioned-docs.py` verified dev, 0.1.0 and latest routes in
  English and Chinese; the three documentation contract test files passed 374
  tests with `--no-cov` (the targeted selection does not exercise enough code
  to meet the repository's global 75% coverage threshold); `git diff --check`
  passed. No scientific code changed, no source was downloaded again, no FASTQ
  was rerun, and no production Web, MongoDB, reference asset or release tag was
  modified.


## 2026-12-23T11:37:30+08:00 — Prepare GitHub Release distribution and audit first-release blockers

- Replaced the tag-triggered PyPI publication path with a four-job GitHub
  Release workflow (`build` -> `release-gate` -> `publish-release` ->
  `docs-release`). `publish-release` owns GitHub Release writes and has
  `contents: write`, while `docs-release` also has `contents: write` for
  pushing the Mike data branch plus `pages: write` and `id-token: write`;
  `publish-release` stages missing draft assets, verifies every uploaded asset
  by download and
  SHA-256 before publishing, reuses an already public release only on exact
  hash match, and never uses `--clobber`. The helper itself executes the
  distribution contract in publish mode before any `git` or `gh` call.
- Removed the former PyPI upload job, OIDC permission, and release-branch
  Pages distribution scripts. Pages now validates the rebuilt channel
  selectively so `dev` preserves inherited `0.1.0` and `latest`, while stable
  preserves inherited `dev`; all channels keep English and Chinese install
  pages.
- Recorded third-party evidence in `THIRD_PARTY_NOTICES.md` and
  `contracts/release-distribution.json`. `wga-collapse-fastq` is approved;
  the CISBP-RNA 2.00 motif archive is blocked pending a redistribution
  decision. `check-release-distribution.py --mode staging` exited 0 with the
  blocker recorded; `--mode publish` exited 1 as designed.
- Local commits: `e03b01407ade02ad27b073c42fb2021ebbf3320f` (release workflow,
  scripts, contracts, tests, and bilingual public docs) and
  `734aca9a823771a0114c026bd9584c9d47c261c6` (accept build-normalized
  `Requires-Python` metadata and add the regression).
- Built the candidate once from exact clean commit `734aca9a823771a0114c026bd9584c9d47c261c6`.
  The wheel is 12,375,399 bytes, SHA-256
  `7c67a5bb7fdad2965fe9a5cb4584d34760b6e77ae36f9752d2ca3e6310b12087`;
  the sdist is 23,421,010 bytes, SHA-256
  `301d0e2bf4c07be8a9921335fe8a0e44034fdd56ff923aa4a54ca484a2d3457e`.
  Both passed `twine check`; the receipt is in ignored
  `tmp/github-release-preflight-734aca9-20261223T1140+0800/`.
- Fresh-venv wheel smoke imported from `site-packages` without `PYTHONPATH`,
  exposed `THIRD_PARTY_NOTICES.md`, returned 13 public catalog workflows with
  `General Pipeline`, and produced the expected `doctor` exit 1 with five
  missing external-tool rows and remediation text in an empty tool prefix.
- Validation: Ruff and format passed; `mypy --strict src` passed for 36 files;
  `tests/test_release_workflows.py` passed 34 tests; strict MkDocs built 36
  bilingual pages and 5,567 internal links; versioned `dev`/`0.1.0`/`latest`
  routes passed.
- Read-only remote check: `main` remains
  `7a27d86cd255926bd6ce8ae6ccd9da8493261214`, and remote `v0.1.0` is absent.
  The historical local annotated tag `v0.1.0` resolves to old commit
  `1447525eb9f41a528f4aa2060ecca3be20557af8`; it was preserved and not pushed.
  Release publication remains blocked by the CISBP-RNA decision and by the
  required explicit choice for the version/tag conflict.
- Concise first-release assessment:
  `audit-receipts/github-release-preflight-20261223.md` and `.json`.
  No push, tag creation, GitHub Release, Pages deployment, PyPI/TestPyPI
  upload, production Web update, FASTQ rerun, or reference change occurred.


## 2026-12-23T12:41:30+08:00 — Prepare CISBP-RNA Motif libraries on demand for 0.1.1

- Removed the bundled CISBP-RNA 2.00 archive from the package runtime and
  added explicit local preparation through `glycornascout motif-library
  prepare`, the Python API `prepare_motif_library`, and the content-addressed
  cache under `motif-libraries/CISBP-RNA/2.00/<species>/<content-sha256>`.
  Preparation accepts the official merged Bulk-download ZIP or an extracted
  `RBP_Information.txt` plus `pwms/` directory, validates species, release,
  direct/inferred evidence, nonempty matrix rows, and motif IDs, and
  atomically publishes a validated library without overwriting a separate
  valid cache.
- AME/FIMO require a prepared or explicit library and fail before analysis
  output with actionable guidance; STREME-only works with an empty cache and
  no library. Explicit `--motif-resource-dir` / `resource_directory` takes
  precedence over the prepared cache. `doctor` reports the library as
  optional (`required: false`) while preserving core runtime exit semantics.
- The recorded official ZIP has SHA-256
  `e1e764401a5154a2353095af6869c7d5ff4a2e8cbf2dbf3b90d9009d2b41f25c`
  and table digest
  `7d351a25b67b85556e6a522b286cfca6d35ea5b9ea191fb13b2176933198475e`.
  Human preparation reports 639 metadata IDs, 40 empty PWM files, and 599
  valid motifs; all 599 source IDs, D/I labels, RBP names, source types, and
  matrices match the historical bundled Human library (intersection 599,
  additions 0, removals 0, direct 554, inferred 45).
- Installed isolated-wheel validation ran AME/FIMO on the small site fixture
  (exit 0, 599 FIMO records), RNA-level FIMO (exit 0, 599 records), and
  STREME-only from an empty cache (exit 0, 5 records). Explicit legacy
  resource precedence, missing-library guidance, wrong-species rejection,
  corrupted-cache rejection, and repair without changing a separate valid
  cache were verified. The first absence assertion treated the normal
  `.plan` as analysis output; rerunning with a separate `--plan-dir`
  confirmed only plan files are written before the missing-library failure.
- The 0.1.1 distribution contract marks `wga-collapse-fastq` approved and
  `cisbp-rna-2.00-motif-resources` external with redistribution forbidden,
  preserving the historical blocked review. Staging and publish-mode gates
  passed on the frozen source, wheel, sdist, and strict-built site
  (`checked 2 distribution components; blocked=none; external=cisbp-rna-2.00-motif-resources`).
- Frozen source commit `92d13cc1cf0f43633ca2c545020f2635ced64f00` produced
  one build chain from `git archive` -> sdist -> unpacked sdist -> wheel:
  wheel `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
  (5,866,475 bytes; SHA-256
  `9933f5ddf28422d9a15522b4c9b9c86e5461e69cb3fd99727e87c395af9dde26`) and
  sdist `glycornascout-0.1.1.tar.gz` (16,926,705 bytes; SHA-256
  `4817fbe2f882e61548da6680b60d938466d8cf481692763b80ec260739c5395a`);
  `twine check` and the artifact receipt passed. The isolated wheel imported
  from `site-packages`, exposed 13 public workflows including General
  Pipeline, 12 native template workflows, and 7 core species (84 pairs).
- Validation: targeted affected suite 533 tests passed; Ruff check and format
  passed; `mypy --strict src` passed (37 files); strict MkDocs passed; 36
  bilingual pages and 5,597 links verified; versioned docs verified `dev`,
  `0.1.1`, and `latest`; `git diff --check` passed.
- Local annotated tag `v0.1.0` remains unchanged
  (`fa5cadfd167745e3a4db9d6a49597c61694f4af7`, peeled commit
  `1447525eb9f41a528f4aa2060ecca3be20557af8`); no `v0.1.1` tag exists.
  No push, tag creation, GitHub Release/draft, Pages deployment,
  PyPI/TestPyPI upload, formal Web change, CISBP-RNA download, FASTQ rerun,
  or reference change occurred.
- Receipts: `audit-receipts/cisbp-rna-2.00-motif-library-20261223.md` and
  `.json`; `audit-receipts/github-release-preflight-0.1.1-20261223.md` and
  `.json`.


## 2026-12-23T13:10:43+08:00 — Restrict package distribution to GitHub Releases

- Set GitHub Releases as the only package distribution channel and removed
  the legacy Bioconda recipe `recipes/meta.yaml`, its
  `scripts/update-conda-recipe.py` helper, and the helper test. Public
  installation pages no longer present Bioconda as a package option. English
  and Chinese release documentation now state that PyPI, TestPyPI, and
  Bioconda are excluded.
- Audited all four workflows and the reusable `wheel-gate.yml` call chain. No
  workflow has a PyPI/TestPyPI upload action or Bioconda build path.
  `publish-release` has job-scoped `contents: write` for GitHub Release assets;
  `docs-release` keeps separate Pages permissions and `id-token: write` only
  for the Pages deployment transaction. Tests also require the removed recipe
  and helper to remain absent.
- Validation: affected release, Pages, documentation, metadata, and
  distribution tests passed (108 tests, exit 0); Ruff check and format passed;
  `check-release-metadata.py` passed; `mkdocs build --strict` passed with 36
  bilingual pages and 5,597 internal links; versioned documentation passed for
  `dev`, `0.1.1`, and `latest`; distribution checks passed in staging and
  publish modes; `git diff --check` passed.
- Release source commit
  `8030210c49c3f453c7c7b8074c7d023e5e9d61f6` was frozen before building.
  One clean `git archive` -> sdist -> unpacked-sdist -> wheel chain produced
  `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (5,866,475 bytes;
  SHA-256 `9933f5ddf28422d9a15522b4c9b9c86e5461e69cb3fd99727e87c395af9dde26`)
  and `glycornascout-0.1.1.tar.gz` (16,927,155 bytes; SHA-256
  `42e5ff51d3269a4098680ca9f8af746d743860843f804d2c78c947d29552abcc`).
  `twine check` passed; the wheel digest is unchanged because the changed
  release files do not enter the wheel. The sdist contains neither the
  removed recipe nor helper.
- A fresh virtual environment inheriting the existing Conda packages installed
  the rebuilt wheel with `--no-index --no-deps` and imported it from
  `site-packages` outside the source tree. It reported version `0.1.1`,
  bundled runtime, 13 public workflows including General Pipeline, 12 native
  template workflows across 7 core species (84 pairs), and no CISBP-RNA
  payload. The installed CLI help exited 0.
- Historical local annotated tag `v0.1.0` remains unchanged
  (`fa5cadfd167745e3a4db9d6a49597c61694f4af7`, peeled commit
  `1447525eb9f41a528f4aa2060ecca3be20557af8`); no `v0.1.1` tag exists.
  Read-only GitHub checks found remote `main` at
  `7a27d86cd255926bd6ce8ae6ccd9da8493261214`, `gh-pages` at
  `b0e1e0fd7306842599bde4c020f0149f9a3610de`, no remote `v0.1*` tag, and no
  published release. No push, tag, release/draft, Pages deployment, PyPI,
  TestPyPI, Bioconda build, formal Web change, reference change, or FASTQ run
  occurred.
- Preflight receipt:
  `audit-receipts/github-release-preflight-0.1.1-github-only-20261223.md`
  and `.json`.


## 2026-12-23T13:34:28+08:00 - Push GitHub-only commits and verify CI and Pages

- Pushed `aa332fb60f63164810cc8b2b5b5f0fe1c7603463` and
  `46e87d21e69654dd75e7004e048ec1938c1c4edd` to `origin/main` using ordinary
  non-force `git push origin HEAD:main`; the remote baseline was
  `7a27d86cd255926bd6ce8ae6ccd9da8493261214` and no remote divergence
  occurred. No tag was pushed; local annotated tag `v0.1.0`
  (`fa5cadfd167745e3a4db9d6a49597c61694f4af7`, peeled commit
  `1447525eb9f41a528f4aa2060ecca3be20557af8`) remains unchanged.
- CI #31 (run `51255292741`) passed for `aa332fb`. Documentation #31 (run
  `51255292838`) failed at `Enforce third-party distribution decisions on
  Pages output` because the new gate rejected 18 inherited historical
  0.1.0 Pages release archives. The dev commit `cae1de4` was created in step
  11, while Pages deployment was skipped.
- Commit `46e87d2` pinned those 18 pre-existing files by exact path and SHA-256
  in `contracts/release-distribution.json`. The gate carries them forward only
  during documentation-site scans when bytes still match; changed, extra, or
  relocated archives and all source, resource, and distribution scans remain
  rejected. The external CISBP-RNA component remains redistribution-forbidden.
- Local validation: `tests/test_release_workflows.py` passed 52 tests with
  `--no-cov`; Ruff lint and format checks passed; export of actual
  `gh-pages` `cae1de4` passed both staging and publish distribution modes;
  `git diff --check` and git-hygiene candidate audit passed.
- CI #32 (run `51256482695`) and Documentation #32 (run `51256482719`)
  completed successfully for `46e87d2`. Documentation deployed verified
  `gh-pages` `cae1de480a263be09b25086f976ec5660b220653`; `versions.json` still
  lists `dev` and `0.1.0` with alias `latest`.
- Live HTTP checks returned 200 for the English and Chinese `dev/installation`
  pages and for the inherited `0.1.0` and `latest` installation pages; every
  response matched its `gh-pages` blob. Both `dev` pages contain GitHub
  Releases and 0.1.1 guidance and contain no retired archive links. Stable pages
  remain the historical 0.1.0 content.
- Read-only publication checks found no GitHub Release or draft, no remote
  `v0.1*` tag, and HTTP 404 for the PyPI, TestPyPI, and Bioconda project
  endpoints. Only CI and Documentation ran for the pushed SHAs. No PyPI,
  TestPyPI, or Bioconda publication, tag push, formal Web change, database
  change, reference change, FASTQ run, or download occurred.
- Receipts: `audit-receipts/github-only-main-push-ci-pages-20261223T1334+0800.md` and
  `audit-receipts/github-only-main-push-ci-pages-20261223T1334+0800.json`.

## 2026-12-23T13:44:01+08:00 - Verify receipt push, CI #33, and Pages deployment

- Pushed the documentation receipt commit
  `72247af8e418fe64b2f677089d57f9a01d84924b` with the ordinary non-force
  command `git push origin HEAD:main`; the remote advanced fast-forward from
  `46e87d21e69654dd75e7004e048ec1938c1c4edd` without divergence.
- CI #33 (run `51258008409`) completed successfully for all jobs: lint, typing,
  documentation checks, Python 3.11-3.13 tests, distribution build, and all
  three wheel release-candidate gates. Documentation #33 (run `51258008313`)
  also completed successfully.
- Documentation #33 deployed `gh-pages`
  `71292ab6e9d4bcd06e2b653dbb8263697907133f`. Its `versions.json` still
  contains `dev` plus the historical `0.1.0` channel with alias `latest`.
- Live HTTP checks returned 200 for both `dev` installation pages; these pages
  contain GitHub Releases and 0.1.1 guidance and no retired archive links. The
  inherited `0.1.0` and `latest` pages remain the historical release content.
- Read-only checks found no GitHub Release or draft and no remote `v0.1*` tag.
  The PyPI, TestPyPI, and Bioconda package endpoints returned HTTP 404. The
  local annotated `v0.1.0` tag remains unchanged and was not pushed.
- Local validation: strict MkDocs build, bilingual/versioned documentation
  checks, staging distribution gate, `git diff --check`, and git-hygiene
  candidate audit passed. The raw MkDocs `site/` is not a versioned Pages
  artifact and has no `versions.json`; the complete Pages transaction gate
  passed inside Documentation #33.
- Receipt pair:
  `audit-receipts/github-only-main-push-ci-pages-final-20261223T1344+0800.md`
  and `audit-receipts/github-only-main-push-ci-pages-final-20261223T1344+0800.json`.

## 2026-12-23T15:43:19+08:00 - Fix custom reference root boundary after independent-server stage B

- The independent end-to-end evaluation on `biotree_tang_12` exposed a
  reference-input contract defect: the documentation already prohibited
  `built/` indexes, `validated-reference.json`, download intermediates, and
  extra files in a `custom.root`, but the implementation accepted polluted
  directories and did not apply the same manifest-inventory boundary to ZIP
  bundles.
- Commit `fef34dfbbfb414532a8f68f4d5e4f4ec6866c2a1` adds shared directory and
  archive pollution checks, exact manifest-inventory checks for explicit file
  lists, root revalidation before archiving, and physical path-disjoint checks
  before the execution lock. The documented source-only contract was preserved.
- Focused package validation passed: 47 tests in
  `tests/test_config_engine_parity_and_dryrun.py`, Ruff lint and format, strict
  mypy for the changed modules, `git diff --check`, and the Git candidate audit.
- The wheel rebuilt from that commit
  (`115b06a461164d10aef7090924207c920e0a16dab2a65b7d1c4af94d0593164a`) was
  installed into a fresh isolated environment and imported from `site-packages`.
  Only stage B reference-contract checks were rerun: 13/13 passed, including the
  valid source-only root and equivalent ZIP safety cases. No bootstrap, download,
  FASTQ run, formal Web change, database change, or reference change occurred.
- Receipt:
  `audit-receipts/independent-server-e2e-custom-root-20261223.md`; independent
  server receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-b-reference-contract.json`.

## 2026-12-23T16:52:40+08:00 - Fix Cell24 source annotations after independent-server C2

- The independent server `biotree_tang_12` exposed a Cell24/Cell2 annotation
  gap after the synthetic fixture's metadata column was corrected to the
  unified `RNAname` contract. The corrected run (`runs/c2-cell24/full-r2`) was
  committed with one rRNA candidate `TX1`, Input 1 and WGA 100, but
  `candidate-annotations.json` had empty `reference_ids` and
  `annotation_status=unavailable`.
- Root cause: single-group Cell24 candidate and native cohort annotation tables
  have no `group_id`; the frozen Web helper grouped them under `Unassigned`
  while design samples use group `Syn`, so the representative metadata row was
  never selected.
- Commit `5ff96de` adds package-owned `result_annotation_compat.py`, invoked
  from `engine.py` before result-section publication, to derive the local group
  scope from native cohort fields and call the frozen helper without modifying
  Web authority files. Unknown or missing group evidence fails closed and
  lower-level exceptions are translated to `WorkflowError`.
- Focused package validation passed: `tests/test_result_annotation_compat.py`
  (2 passed), combined targeted tests (23 passed), Ruff lint/format, strict mypy
  for changed modules, `git diff --check`, and Git candidate audit.
- A wheel built from `5ff96de` (SHA-256
  `53cae17cbecdd5a71f7495718c3a3d34db13024ea36d048ef28e55ee11419281`)
  was installed into `runtime-venv-5ff96de` and imported from `site-packages`.
  One installed-wheel retry (`full-5ff96de-r2`) completed with exit 0 in
  15.59 s, 362% CPU, maximum RSS 163,860 KiB, `threads=4`. `evidence.tsv` is
  byte-identical to the pre-fix run; annotation now reports
  `reference_ids=["TX1"]`, `chr1:0-80(+)`, `annotation_status=available`, and
  `location_status=available`.
- The failed original fixture (`full`), the pre-fix missing-annotation run
  (`full-r2`), and an environment-only missing-tool-prefix attempt
  (`full-5ff96de`) were retained. The successful rerun used the task-local
  `GLYCORNASCOUT_TOOL_PREFIX` after doctor reported 39 `ok` checks and only the
  optional CISBP-RNA library missing.
- Receipts:
  `audit-receipts/independent-server-e2e-cell24-annotations-20261223.md` and
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c2-cell24-annotation-compat.json`.
  No formal Web, database, reference, original FASTQ, remote branch, tag,
  Release, registry, or Pages deployment was modified.

## 2026-12-23T17:44:08+08:00 - Bundle cpup for standalone rPAL-seq workflows

- Independent-server C3 exposed a package distribution defect: the isolated
  wheel did not carry `cpup`, the MIT-licensed samtools-mpileup converter
  required by the rPAL-seq template, and failed before analysis with a missing
  runtime executable.
- Commit `311dd8e67cce7d125be757a3affc750ba44f5aab` packages the verified
  Linux x86-64 binary, `cpup.cpp`, `Makefile`, `README.md`, and MIT `LICENSE`;
  adds manifest/runtime materialization and verification; validates package
  tool inventory in the distribution gate; and updates third-party notices and
  release documentation. The binary SHA-256 is
  `6011886caf36559b5f131cc27d01c41d02cdea0df338c2f135b73cbd7513aff7`.
- Focused package validation passed: 30 targeted tests, 79 contract/docs/release
  tests, Ruff lint and format, strict mypy for the changed modules, the staging
  distribution gate, bilingual documentation checks, `git diff --check`, and
  the Git candidate audit.
- A source archive from `311dd8e` produced sdist SHA-256
  `7138dde244c3b374a2f48e245bb70d5e10660347eb2f75e644a8d93dd4bb67a5`
  and wheel SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`.
  In a fresh Python 3.12.3/glibc 2.39 venv outside the source tree, import came
  from `site-packages`, version `0.1.1`, and the catalog exposed 13 workflows.
  The wheel carries all five `cpup` members and no CISBP-RNA or legacy motif
  archive.
- The single installed-wheel C3 rerun with `threads: 4` materialized `cpup`,
  passed its runtime probe, and quantified all six synthetic samples, but then
  stopped in `rpal-enrichment.R`: the synthetic reference contains only two
  rRNA features, so removing long-rRNA normalization leaves zero non-rRNA
  target transcripts for DESeq2. This is a fixture-design boundary, not a
  remaining packaging failure; it was not retried under the one-run limit.
- Receipts:
  `audit-receipts/independent-server-e2e-rpal-cpup-20261223.md` and
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c3-rpal-cpup.json`.
  No official reference, original FASTQ, formal Web, database, Git remote, tag,
  Release, package registry, or Pages deployment was modified.

## 2026-12-23T18:22:21+0800 - Close independent-server end-to-end evaluation

- Continued the independent-server (`biotree_tang_12`) package evaluation under
  `/home/data/t120455/tmp/glycornascout-test` with the installed `0.1.1` wheel (SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`). No package
  source changed in this checkpoint; only receipts and this record were added.
- Reused confirmed installed-wheel results without re-running FASTQ: Cell21 site-level
  (`runs/c1-cell21/full-v4`, 1 candidate), WGA RNA-level
  (`runs/c2-cell24/full-5ff96de-r2`, 1 candidate), General SE enrichment (1 candidate),
  General PE abundance (2 candidates), General rpal-compatible preset (0 candidates,
  real outcome), General rpal-compatible unique branch (1 candidate), BLAST/blastn-short
  (2/8 HSP), secondary structure, and STREME-only motif without CISBP-RNA.
- rPAL-seq: retained `nonrrna-v2` (`transcript_family.csv` missing required
  `biotype`) and `nonrrna-v3` (`rna_coordinates.tsv` missing complete typed sidecar
  columns) as fixture contract failures. A new contract-complete v4 fixture (2 rRNA + 12
  lncRNA, typed sidecars, six UMI samples) ran once through the public `identify` entry
  with the `311dd8e` wheel: exit 0, 0:26.34, 339% CPU, 726,004 KiB maximum RSS,
  `threads: 4`, `committed`, 9 lncRNA candidates, 9/9 genomic annotations,
  distribution lncRNA=9, selected total 2,345.
- Auto-build minimum checks: Human RT-stop reference plan dry-run (exit 0, plan files
  only), General `prepared-role` offline build from five local synthetic role sources
  (`allow_network: false`, reference ZIP 3,510 B SHA-256
  `876d950b3406da0c8fc4f46368a9fcb32f0d4aaae0b9c69d78fb2eccce152d15`), and a General
  identify smoke consuming that ZIP (exit 0, 3.16 s, 532% CPU, 155,944 KiB, 1 candidate
  `TX1` annotated `chr1:1200-1280(+)`, GRCm39). Bat missing-source boundary dry-run
  retained; full cold-start evidence remains in
  `test/auto-build-end-to-end/main/03-end-to-end-execution/result/stage3-summary.md`.
- Installed contract smoke: import from `runtime-venv-311dd8e` site-packages, version
  `0.1.1`, 13 public workflows including General Pipeline, help commands exit 0;
  `doctor --json` 41 checks (39 ok; optional CISBP-RNA `missing`; pre-existing
  `bootstrap_receipt` invalid for the current native-tool manifest). No new bootstrap.
- Resources: test root 11,591,509,557 B; quota 442,673,893,376/1,073,741,824,000 B with
  631,067,930,624 B free (58.77%); no task process remained; wrong path
  `/home/data/t120455/tmp/glycorna-test` absent. Resource log:
  `/home/data/t120455/tmp/glycornascout-test/logs/resource-usage.tsv`.
- Receipts: `audit-receipts/independent-server-e2e-matrix-20261223.md` and `.json`,
  `independent-server-e2e-rpal-v4-20261223.md` and `.json`,
  `independent-server-e2e-autobuild-min-20261223.md` and `.json`,
  `independent-server-e2e-installed-contract-20261223.md` and `.json`, plus matching
  server copies under `/home/data/t120455/tmp/glycornascout-test/receipts/`.
- No package code changed; no push, tag, GitHub Release, PyPI/TestPyPI/Bioconda
  publication, Pages deployment, or formal Web, MongoDB, reference, or original FASTQ
  modification occurred.

## 2026-12-23T18:51:25+08:00 - Independent Auto-build source/throughput boundaries and manual recovery

- Continued the installed-wheel `0.1.1` evaluation on `biotree_tang_12` under
  `/home/data/t120455/tmp/glycornascout-test` with wheel SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d` and import from
  `install/runtime-venv-311dd8e/lib/python3.12/site-packages/glycornascout/__init__.py`.
  No package source code changed in this checkpoint.
- Human cold start: the installed wheel started from an empty source cache and
  reached only the first official Ensembl genome source. It retained a valid resumable
  `.part` file of 17,879,689 B with a 16,783,689 B checkpoint, strong ETag
  `"37d18890-64db15b4e0e65"`, expected length 936,478,864 B, and expected SHA-256
  `a9b98f01b34057693db124a8e276f7d62822c3380e538c386c98512e0f6211d1`. Endpoint throughput
  was about 21-32 KB/s; the first source alone implied roughly 8 hours, so the attempt
  was manually terminated after 9:07.10 with exit 143 (58,852 KiB peak RSS). This was
  a throughput boundary, not a protocol or checksum failure, and is not a completed cold
  start. The plan-only dry-run succeeded; no reference build, identify, annotation, export,
  or FASTQ analysis ran.
- Dog and Chicken: installed-wheel `reference --write-template` resolution passed for
  Ensembl release 116. Dog resolved `ROS_Cfam_1.0` (`GCA_014441545.1`) and Chicken resolved
  `bGalGal1.mat.broiler.GRCg7b` (`GCA_016699485.1`), each with 4 official source URLs.
  No matching installed-wheel usable source cache was present; download, build,
  integrity, identify, annotation and export were not run because of the measured
  Ensembl throughput, and are recorded as blocked rather than passed.
- Bat: the real missing-source boundary returned exit 1 with actionable errors
  `Auto-build still needs explicit URLs for: genome, gtf.` (MERR HRP-seq) and
  `Auto-build still needs explicit URLs for: transcripts, transcript_family, rna_metadata,
  rna_coordinates, rna_catalog.` (General Pipeline), and generated editable templates.
  A clearly labelled synthetic/manual five-role fixture (not an official bat reference)
  then completed `--build --offline`, identify (`status=committed`), reference audit
  (`passed`, 2/2 direct genomic annotations), and export. The two candidates
  (`Candidate-000001`, `Candidate-000002`) had counts 10.0 and 2.0 from 12 single-end
  reads, annotations `chrBatSynthetic1:1200-1280(+)` and
  `chrBatSynthetic1:1500-1580(+)`, selected total 12, and 12 no-UMI read groups.
  The first export invocation incorrectly passed `analysis/public` instead of the task
  root and was correctly rejected; corrected exports matched saved outputs by SHA-256.
- Installed contract: `catalog --json` returned 13 public workflows including
  `General Pipeline`; help commands exited 0. `doctor --json` returned 41 checks
  (39 `ok`, optional `motif_resources=missing`, pre-existing `bootstrap_receipt=invalid`;
  exit 1). The derived `contract-summary.json` was corrected from raw `doctor.stdout`
  while retaining `contract-summary.initial.json`. No bootstrap or FASTQ was rerun.
- Resource checks recorded no task processes; the test root was 12 GiB and quota
  remained about 58.77% free. The wrong path `/home/data/t120455/tmp/glycorna-test`
  remained absent.
- Receipts (server and `audit-receipts/`): `independent-autobuild-human-20261223`,
  `independent-autobuild-dog-chicken-20261223`, `independent-autobuild-bat-20261223`,
  and `independent-autobuild-installed-contract-20261223` (`.json` and `.md`).
- No push, tag, GitHub Release, PyPI/TestPyPI/Bioconda publication, Pages deployment,
  or formal Web, MongoDB, production reference, or original FASTQ modification occurred.

## 2026-12-23T22:53:54+08:00 - Human Auto-build proxy continuation stopped at ensembl.tsv

- Continued the installed-wheel Human Auto-build cold start on `biotree_tang_12`
  using the preserved source-download cache (17,879,689 B `.part`, 16,783,689 B checkpoint,
  strong ETag `"37d18890-64db15b4e0e65"`) and a per-command
  `http_proxy=https_proxy=http://127.0.0.1:17890`; no global proxy setting was changed.
  The proxy probe returned HTTP 206 for a 1 MiB Range at 312,779 bytes/s.
- A new output directory
  `runs/e-autobuild-human-proxy-download-20261223T185527+0800` was used. At intentional
  stop, 9 of 13 sources were verified (genome 936,478,864 B; GTF 145,778,890 B; RNAcentral
  sequences 703,029,348 B; RNAcentral BED 59,164,937 B; NCBI assembly report 80,454 B;
  miRBase mapping 5,372,560 B; GtRNAdb mapping 44,085,504 B; RefSeq mapping 6,759,313 B;
  Rfam mapping 324,064,825 B), totaling 2,224,814,695 B.
- `ensembl.tsv` reached attempt 8 with
  `_ssl.c:984: The handshake operation timed out` from offset 180,154,262 B. Attempt 9
  resumed with `If-Range` and HTTP 206, advancing the checkpoint to 196,937,881 B
  (207,817,881 B on disk of 252,931,314 B target) before the coordinator requested a stop.
  Metadata remained `status=downloading`; no `.part`, status, or checksum was manually edited.
  The three miRBase sources (`mature.fa`, `hairpin.fa`, `hsa.gff3`) were not started.
- The download ran 3:55:54 (18:55:27 to 22:51:23 +08:00), peak RSS 75,840 KiB, CPU 0%.
  It was terminated with SIGTERM (signal 15; exit equivalent 143). Five-minute progress
  records are in `logs/e-autobuild-human-proxy-monitor.tsv`. Because the download did not
  finish, no `--build --offline`, ZIP/manifest/integrity check, or Human identify smoke was
  run; no Dog/Chicken download was started after the stop instruction; no FASTQ was rerun.
- Resource final state: test root about 14 GiB; quota 445,116,342,272 /
  1,073,741,824,000 B used, 58.55% free; no task process remained.
- Receipts: `audit-receipts/independent-autobuild-human-proxy-20261223.json` and `.md`
  (also `/home/data/t120455/tmp/glycornascout-test/receipts/`). No package source code
  changed; no push, tag, Release, PyPI/TestPyPI/Bioconda, Pages, formal Web, database,
  production reference, or original FASTQ modification occurred.

## 2026-12-24T01:21:46+08:00 - Human Auto-build Dfam fixed method source

- Code commit `1e025b8f4fa80e467d1e813d9d38a5d21c012491` (`fix(autobuild): cache fixed method sources explicitly`) makes the Human Cell21 fixed Dfam source part of the explicit download/cache contract. The three small viral-filter FASTA files remain bundled. `--download` or `--build` fetches and verifies Dfam 4.0 into the persistent method-source cache; `--offline` raises `ReferenceError` before compilation and before any network access when it is absent. The receipt commit follows separately without changing that code identity.
- On `biotree_tang_12`, the installed wheel
  `tmp/human-dfam-fix-1e025b8-20261223T235706+0800/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
  (SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`)
  was verified from `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-1e025b8`
  without `PYTHONPATH`. The earlier failed build remains at
  `runs/e-autobuild-human-proxy-retry-build-20261223T230840+0800` with the
  original `Fixed method source is unavailable: dfam-human-consensus` error.
- The offline missing-cache probe (`runs/e-autobuild-human-offline-missing-dfam-1e025b8-20261224T000104+0800`)
  exited 1 in 0.88 s before network access. The explicit download
  (`runs/e-autobuild-human-dfam-download-1e025b8-20261224T000221+0800`) fetched
  `https://dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz`
  (30,902,108 B, ETag `"6a18b137-1d7875c"`, SHA-256
  `d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`) in
  4:07.39, with all 13 official workflow sources reused and verified.
- The offline build (`runs/e-autobuild-human-dfam-offline-build-1e025b8-20261224T000730+0800`)
  exited 0 in 15:27.30 with 13 sources reused (`2,492,069,288` B), Dfam reused,
  three filters bundled and target proxy `127.0.0.1:9`. It produced a
  3,362,238,661-byte public ZIP. `logs/human-dfam-reference-audit.json` confirms
  all 16 role hashes and whole-library metrics match the accepted Human baseline,
  with GRCh38.p14, 19 ordered Repeat members, 393 nt total spacer, 354 unique
  mature tRNA sequences and explicit reasons for every catalog entry without a
  valid direct genomic occurrence. The new archive digest is a rebuild identity;
  equivalence is recorded at role, manifest and whole-library level.
- The synthetic identify smoke with the correct tool prefix staged the built
  reference, built task-local indexes and quantified four samples, then stopped
  at `cell21-analysis.py:355` with
  `ValueError: Zero source RPM denominator: human/H9/Input/trna/+`. The first
  synthetic tRNA reads produced 22 multiple and 0 unique alignments under
  Bowtie2 2.5.5. This is a synthetic fixture signal limitation, not a Dfam,
  staging, indexing or package defect. A replacement read design was statically
  checked for unique Bowtie2 placement, but was not executed because a new
  output directory would rebuild the 7.4 GB task-local indexes. Reusing the
  bound directory after changing FASTQ contents was rejected by the package
  (`Existing analysis lifecycle inputs differ from the requested task`), and the
  original fixture and failed run state were preserved.
- Resource log final entry is `2026-12-24T01:16:57+08:00
  human-dfam-followup-finished`: test root 49,201,012,736 B (46 GiB), quota
  479,735,517,184 / 1,073,741,824,000 B used, 55.32% available, growth
  18,309,402,624 B; no task process remained and `guard_breach` was empty.
- Independent-server receipts are mirrored at
  `/home/data/t120455/tmp/glycornascout-test/receipts/independent-autobuild-human-dfam-1e025b8-20261224.{json,md}`.
  Package receipts are `audit-receipts/independent-autobuild-human-dfam-1e025b8-20261224.{json,md}`
  and `test/auto-build-end-to-end/main/05-fixed-method-source/result/human-dfam-method-source.{json,md}`.
- Test-root cleanup is recorded separately from this code change:
  `/home/data/t120455/tmp/glycorna-test` is absent; the correct root
  `/home/data/t120455/tmp/glycornascout-test` remains untouched. No evidence was
  deleted in this follow-up to avoid removing evidence. Human offline build
  (27 GiB), failed smoke (7.4 GiB), attempt-1 fixture backup (20 KiB) and
  attempt-2 static fixture (32 KiB) remain. `tmp/trna_probe_20261224` (604 KiB)
  is retained as a user-confirmation cleanup candidate and was not deleted.
- No real H9 FASTQ or previously passed FASTQ scenario was rerun; no official
  source was downloaded again. No push, tag, GitHub Release, PyPI/TestPyPI/Bioconda
  publication, Pages deployment, formal Web/MongoDB change, production reference
  change or original FASTQ modification occurred.
- Delivery checks after adding these records passed: `mkdocs build --strict`, and `verify-docs-i18n.py` verified 36 English/Chinese pages and 5,624 internal links after `dbac8d9` scoped historical `PROCESS` search titles out of the public workflow-name check. `pytest tests/test_docs_i18n.py -q --no-cov` passed 10 tests; Ruff check and format check passed for the two changed gate files. No scientific code changed after `1e025b8`.

## 2026-12-24T03:40:47+08:00 - Independent-server installed-wheel Auto-build reruns

- The installed candidate wheel at `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-0e1757c/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
  (SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`, source
  commit `0e1757c`) was run from `install/runtime-venv-0e1757c` with imports from
  `site-packages` and no `PYTHONPATH`. Tasks ran serially with four configured threads
  in the fixed test root `/home/data/t120455/tmp/glycornascout-test`; that root and its
  failed evidence were retained.
- Human: reused the completed GRCh38.p14 Auto-build reference ZIP
  `runs/e-autobuild-human-dfam-offline-build-1e025b8-20261224T000730+0800/public-reference.zip`
  (SHA-256 `930dc99753da85cb166b06c72a20831fbed0526055c9e9fc149c9e24d1b43eef`) and ran
  one synthetic unique-tRNA identify smoke. Exit 0, state `committed`, wall `41:25.69`,
  CPU 390%, max RSS `6,942,600 KiB`; 10 candidates (9 snRNA, 1 tRNA), 2 annotation
  identities, 2/2 with direct genomic locations, distribution selected total 24, all
  five public exports exit 0. This is synthetic reference-binding/annotation evidence,
  not H9 biological execution. It supersedes only the earlier blocked synthetic-smoke
  status; the H9 four-run result remains the separately retained official-source run.
- Dog: Ensembl release 116 `ROS_Cfam_1.0` (`GCA_014441545.1`) downloaded 4 verified
  sources totaling `777,146,252 B`; offline build exited 0 in `1:06.18`, max RSS
  `241,208 KiB`, producing a `213,274,687 B` ZIP (SHA-256
  `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c`, 55,335
  transcripts and 55,335 coordinate rows, audit `passed`). Identify on the 20,000-read
  subset of `SRR3659971` exited 0 / `committed` in `10:58.23`, max RSS `607,040 KiB`;
  444 candidates across 12 RNA types, 444/444 direct genomic locations, distribution
  selected total `12,314.750221`; 12,596 read-basis EM groups converged in 15 iterations
  with conservation error 0; all five public exports exited 0. Two retained failed
  attempts document the fresh-directory missing-cache failure and the in-place
  `download` to `build` action mismatch; a fresh `--plan-dir` with the verified output
  directory succeeded.
- Chicken: Ensembl release 116 `bGalGal1.mat.broiler.GRCg7b` (`GCA_016699485.1`)
  downloaded 4 verified sources totaling `386,264,923 B`; offline build exited 0 in
  `0:48.94`, max RSS `278,628 KiB`, producing a `304,768,348 B` ZIP (SHA-256
  `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52`, 72,689
  transcripts and 72,689 coordinate rows, audit `passed`). Identify on the 20,000-read
  subset of `SRR10868942` exited 0 / `committed` in `16:59.79`, max RSS `792,688 KiB`;
  234 candidates across 9 RNA types, 234/234 direct genomic locations, distribution
  selected total `14,052.729488`; 14,155 read-basis EM groups converged in 12 iterations
  with conservation error 0; all five public exports exited 0.
- Bat: the earlier independent-server boundary and manual synthetic smoke receipt
  `independent-autobuild-bat-20261223` remains the Bat evidence in this test root. It
  records the real missing-source errors (MERR HRP-seq: `genome`, `gtf`; General
  Pipeline: `transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates`,
  `rna_catalog`), an explicitly synthetic/manual five-role fixture with assembly
  `SYNTHETIC-MANUAL-BAT-1`, offline build exit 0, committed identify exit 0 with 2
  candidates and 2/2 direct genomic locations, and corrected exports. That evidence was
  produced with the earlier installed wheel SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`; it was not rerun
  against `0e1757c` in this follow-up and is not represented as a current-wheel run.
- Final resource log `2026-12-24T03:39:57+08:00` (`independent-autobuild-reruns-finished`):
  test root `66,763,005,952 B` (du `66,123,159,551 B`), quota used
  `497,328,128,000 / 1,073,741,824,000 B` (53.68% available), growth
  `35,902,013,440 B`, `task_proc_count=0`, `guard_breach` empty. The correct test root
  and failed evidence were not deleted; `/home/data/t120455/tmp/glycorna-test` remains
  absent.
- Receipts: `audit-receipts/independent-autobuild-human-identify-smoke-0e1757c-20261224.{json,md}`,
  `audit-receipts/independent-autobuild-dog-ensembl116-0e1757c-20261224.{json,md}`, and
  `audit-receipts/independent-autobuild-chicken-ensembl116-0e1757c-20261224.{json,md}`;
  mirrored under `test/auto-build-end-to-end/main/05-fixed-method-source/result/`
  (Human) and `main/03-end-to-end-execution/result/` (Dog and Chicken).
- No package source changed in this follow-up; no push, tag, GitHub Release,
  PyPI/TestPyPI/Bioconda publication, Pages deployment, formal Web/MongoDB change,
  production reference change, original FASTQ modification, or repeat FASTQ run occurred.
- `2026-12-24T05:36:34+08:00` - Installed-wheel Human Auto-build cold-start and Dfam provenance audit on `biotree_tang_12` (`t120455`, fixed test root `/home/data/t120455/tmp/glycornascout-test`; package HEAD `c6ca350`, installed wheel built from `0e1757c`, wheel SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`). The primary run began with no prior isolated state (`home_files_before=0`, `xdg_cache_files_before=0`, `reference_out_entries_before=0`, `existing_source_cache_seen=false`, no proxy); `reference --workflow "GlycoRNA RT-stop mapping" --species human --download` exited 0 in `1:01:58` (max RSS `77,316 KiB`) and verified all 13 workflow sources (`2,492,069,288 B`, `hash_mismatch_count=0`, all checkpoints `verified`), followed in the same output directory by `--build --offline` exit 0 in `15:35.75` (max RSS `1,853,244 KiB`). The build produced `public-reference.zip` (`3,362,238,661 B`, SHA-256 `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1`) with 16 manifest roles; all 16 role hashes equal the previously verified audit, which preserves the whole-library checks (catalog 8,451 rows, metadata 8,826 rows, loci 587 rows) along with the checked Repeat panel (19 ordered members, 16,036 member nt, 16,429 container nt, 393 spacer nt) and tRNA set (354 unique source IDs and post-CCA sequences, CCA added for 285). The final primary `source-download.json` reports `dfam-human-consensus` as `reused` only because the build phase reuses and rewrites the receipt for the file created earlier by this run's `--download`: the cache path is inside this run's isolated HOME, that file's birth is `2026-12-24 03:49:15.085683415 +0800` and final write is `03:51:26.909471949 +0800`, while the first Ensembl genome request began at `2026-12-23T19:51:26.951514+00:00` (`03:51:26.951514 +0800`, 42 ms later); its SHA-256 is the pinned `d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`. The installed wheel contains no Dfam data; its only method-reference content is the contract, helper, and three unrelated bundled Cell21 filter FASTAs. `autobuild.py::_download_sources` calls `_download_method_sources` before the 13-source loop, and `_method_source_cache_root()` resolves to the isolated `GLYCORNASCOUT_HOME` when configured. A supplemental probe started with an empty method-source cache, reused the primary run's already verified 13-source cache, and captured the download-phase receipt before build: Dfam was `downloaded` from `https://dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz`, with attempt 1 receiving `4,390,608 B` before transport failure and attempt 2 using HTTP 206 with `If-Range "6a18b137-1d7875c"` to finish `30,902,108 B` and match the pinned SHA-256; its subsequent build again reported `reused`, exited 0, and produced the 16-role ZIP (SHA-256 `e25c511f86644c386105c551e828f85d1b0cac0c34bbed6f83258a719edc446c`). Resources remained within limits: primary finish test root `95,436,300,288 B`, quota available `547,740,401,664 B` (51.01%), 0 task processes; probe finish test root `121,617,416,192 B`, quota available `521,559,285,760 B` (48.57%), 0 task processes. Receipts: `audit-receipts/independent-autobuild-human-empty-coldstart-0e1757c-20261224.{json,md}`, mirrored under `test/auto-build-end-to-end/main/05-fixed-method-source/result/`. No FASTQ, identify, General Pipeline, or advanced-tool run was repeated; the test root, failed/prior evidence, and caches were retained. No source code changed, and no push, tag, GitHub Release, PyPI/TestPyPI/Bioconda publication, Pages deployment, formal Web/MongoDB change, or production reference change occurred.
## 2026-12-24T15:41:00+08:00 - Independent-server full-release acceptance and scoped small-RNA result fixes

- On `biotree_tang_12`, test root `/home/data/t120455/tmp/glycornascout-test` was retained while the installed candidate wheel from source commit `951fecf5843588644b5786530a401bcc31b376fa` (SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`, environment `install/runtime-venv-951fecf-r2`) was audited from outside the source tree. The old stopped orchestration process PID 2875942 using the earlier `runtime-venv-0e1757c` was verified and terminated after confirming it was an orphaned queue; no analysis was running and no evidence was deleted. Only the low-load resource sampler remained.
- All 15 executed-variant rows covering the 13 public workflows were checked from retained artifacts. Results are `committed`: Cell21 mouse RT-stop 1 candidate (4 samples), WGA 1 (2 samples), rPAL 9 (6), General SE enrichment 1, PE Input abundance 2 and rPAL-compatible preset 1 (2 samples each), VEGF 76 (9), AMOUR 2034 (2), SCOOPS 35 (8), Surface 926 (6), SPCgRNA 1209 (2), TnORNA 1183 (2), MERR 1 (8), ONT 17 (4), and EV 18 (4). The first six and VEGF/AMOUR/SCOOPS/Surface results reuse the earlier installed wheel `0e1757c` (SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`) as recorded; no successful whole FASTQ workflow was repeated. All final SPCgRNA/TnORNA candidates have either direct genomic or RNA-reference coordinates (1207 + 2 and 1181 + 2, zero missing). MERR/ONT/EV used explicitly marked four-contig (`19`, `21`, `22`, `MT`) `technical_source_subset_fixture` GRCh38.p14 manifests; these are not full-human-reference results. MERR's initial invalid fixture root-layout rejection remains retained and only the corrected fixture was rerun once.
- Four focused package fixes were validated earlier on retained native results and retained failure directories: `0beeec8` isolates custom reference snapshots from native grouping, `6326b0f` joins scoped small-RNA candidates to native count keys, `e9324d0` resolves scoped source annotations without discarding cross-group evidence, and `951fecf` preserves quantitative identity in distributions. SPCgRNA and TnORNA final annotation/distribution/export rebuilds were re-derived without repeating FASTQ; MERR, ONT and EV were new serial entries on the final wheel. Rebuild evidence is `runs/full-release-acceptance-0e1757c/retests-951fecf-r1/annotation-rebuild-summary.json`, mirrored as `audit-receipts/independent-server-annotation-rebuild-951fecf-20261224.json`.
- A fresh Python process outside the package source, with empty `PYTHONPATH`, imported `glycornascout` from `runtime-venv-951fecf-r2/lib/python3.12/site-packages`, opened MERR/ONT/EV through `ResultRepository`, and exercised all eight public exports for each. All 24 exports passed; candidates/evidence/samples/alignment TSVs byte-matched the sealed public tables and annotation/distribution JSON matched semantically. Evidence is `runs/.../retests-951fecf-r2/public-consumption-verification-951fecf.json`, mirrored as `audit-receipts/independent-server-public-consumption-951fecf-20261224.json`. SPCgRNA/TnORNA also passed all eight public exports for both root and bundle variants in the rebuild receipt.
- Advanced tools retained their verified outcomes: `blastn-short` and standard `blastn` exited 0 (8 and 2 HSPs, 100% best identity), no-library site STREME exited 0 with 5 STREME motifs, local official CISBP-RNA ZIP preparation and site/RNA AME+FIMO exited 0 (2 AME / 599 FIMO / 102 combined hits in the tested fixtures; RNA also had 5 STREME motifs), and the single-sequence secondary-structure rerun exited 0 (3 conserved pairs, MFE -2.9 kcal/mol for both, aligned RNAdistance 0). The retained multi-target structure rejection was an input-contract failure (`Target FASTA must contain exactly one >header and sequence.`), not missing software. Human/Dog/Chicken/Bat Auto-build receipts remain those previously recorded under `audit-receipts/independent-autobuild-*`; no large source was re-downloaded or rebuilt in this follow-up.
- Resource enforcement: serial tasks, 4 configured threads, peak `/usr/bin/time -v` CPU observation 292% and peak RSS 41,683,088 KiB (Surface, about 39.75 GiB), below the 8-CPU per-task and 48-CPU / 200-GiB account ceilings. Final sample at `2026-12-24T15:38:43+08:00`: test root 223,764,856,832 B (about 208.4 GiB), quota about 610 GiB of 1000 GiB used (about 418.8 GB free), and zero active analysis processes.
- Full machine/human receipts: `audit-receipts/independent-server-full-release-acceptance-951fecf-20261224.json` and `.md`. No push, tag, GitHub Release, PyPI/TestPyPI/Bioconda publication, Pages deployment, formal Web/MongoDB change, production reference change, original FASTQ modification, or deletion of the test root/retained evidence occurred.

## 2026-12-24T19:50:00+08:00 - Real FASTQ plus complete-reference core stage receipts on biotree_tang_12

- Work continued in the fixed retained test root `/home/data/t120455/tmp/glycornascout-test`; the installed candidate wheel from source commit `951fecf5843588644b5786530a401bcc31b376fa` has SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40` and imports from `install/runtime-venv-951fecf-r2/lib/python3.12/site-packages`. The earlier Auto-build evidence was produced by wheel SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498` from commit `0e1757c`; the two wheel generations are recorded separately. No package source changed during this real-data follow-up; the frozen wheel already contains the four prior scoped small-RNA fixes `0beeec8`, `6326b0f`, `e9324d0`, and `951fecf`.
- Completed core runs, all from installed-wheel public `identify` entry points, exit `0` and `committed`: (1) Human H9 RT-stop mapping, four original-order 100,000-read FASTQ prefixes from `SRR10075168`-`SRR10075171`, full Auto-build GRCh38.p14 ZIP `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1`, 33:13.24 wall, 378% CPU, max RSS 6,930,680 KiB, 3,095 candidates/evidence rows, 948 unique source-site IDs, 197 RNA IDs, 197/197 direct genomic annotation, 4 QC rows, distribution 17,060 `rt_stop_reads`; (2) Dog General abundance on 20,000-read `SRR3659971` prefix, full Ensembl 116 ROS_Cfam_1.0 ZIP `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c`, 10:33.16 wall, 98% CPU, max RSS 603,696 KiB, 444/444 direct genomic candidates, distribution 12,314.750221 `estimated_molecules`; (3) Chicken General abundance on 20,000-read `SRR10868942` prefix, full Ensembl 116 bGalGal1.mat.broiler.GRCg7b ZIP `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52`, 16:29.04 wall, 99% CPU, max RSS 790,180 KiB, 234/234 direct genomic candidates, distribution 14,052.729488 `estimated_molecules`; (4) Human 293T rPAL-seq on 12 libraries assembled from 32 SRA run prefixes (100,000 reads per run; 3,000,000 reads total), full source ZIP `80913454b7486848c30c46115387fdd0d024ca87dc7fe1f3b1c4e86edab69cd7`, 6:52.31 wall, 141% CPU, max RSS 733,856 KiB, 10 candidates with 8 direct genomic, 2 RNA-reference-only and 0 missing locations, distribution 4,483.938518 `umi_em_expected_molecules`.
- Auto-build identity binding was checked file-by-file: current `task-binding.json` and config bundle paths for H9, Dog and Chicken resolve to the exact earlier Auto-build ZIP SHA-256 values above. The byte-identical earlier wheel `0e1757c` reference downloads/builds versus the current `951fecf` real downstream are therefore two separately identified generations, with no hidden re-download or replacement reference.
- Real-result advanced-tool checks all exited `0`: H9 self-FASTA and task-bound BLAST `blastn`/`blastn-short`, single-sequence secondary structure, and API runtime sequence read; H9 real site Motif with official CISBP-RNA 2.00 (200 positive and 200 threshold-filtered real control sites; AME 0 entries, FIMO 599 entries, STREME 5 motifs); rPAL real RNA-level Motif (10 real candidates versus 100 expressed non-candidate controls; AME 105 entries, FIMO 599, STREME 5, combined 1,255 hits, no significant motif). The rPAL Motif first attempt failed because the wrapper PATH omitted tool binaries; the failure log was retained and the retry with the installed tool prefix passed in 11.84 s / 124,308 KiB RSS.
- Current-wheel Eptesicus fuscus boundary probe exited `1` as expected for MERR (`genome`, `gtf` missing) and General (`transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates`, `rna_catalog` missing), generating editable `auto-build.yml` templates at SHA-256 `407009cd71d5ec57279c08d091e67e18f17c186f0c3f551d6e8e067b977f98a1` and `1b5d6862e3349df8fa5c8d264da8efbdf9ee06825d1ff5fc10b4726305f837d7`. No official bat source was downloaded or fabricated. The earlier manual 2-candidate case is synthetic/manual technical evidence only and is not counted as real complete-reference acceptance.
- Resource snapshot at `2026-12-24T19:48:55+08:00`: test root `259,455,463,531 B`, this run base `36,512,271,106 B`, quota `374G/1000G`; only WGA full-reference build and the low-load sampler were active, with no deletion of any prior outputs, caches or failure evidence. Stage machine/human receipt: `audit-receipts/independent-real-data-full-reference-stage-951fecf-20261224.{json,md}` (mirrored under `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/`). WGA completion and MERR/ONT/EV full-reference runs remain pending and are not claimed in this stage record. No push, tag, Release, PyPI/TestPyPI/Bioconda, Pages, formal Web/MongoDB, production reference or original-FASTQ modification occurred.

## 2026-12-24T23:36:00+08:00 - Real-data/full-reference final acceptance on biotree_tang_12

- Final installed-wheel acceptance used the retained test root `/home/data/t120455/tmp/glycornascout-test` and wheel `951fecf5843588644b5786530a401bcc31b376fa` (SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`, version `0.1.1`, environment `install/runtime-venv-951fecf-r2`). Imports came from `site-packages` outside the source tree with empty `PYTHONPATH`. All eight final scenarios used real public FASTQ prefixes and complete official-source reference ZIPs with verified SHA-256 values; no synthetic reads or subset references were counted in this final matrix.
- All eight runs exited `0` and were `committed`: Human H9 RT-stop mapping (`3095` candidates/evidence, `197/197` direct genomic RNA annotations, `948` unique source-site IDs, `17060 rt_stop_reads`, `33:13.24`, max RSS `6930680 KiB`); Dog General abundance (`444/444` direct genomic, `12314.750221 estimated_molecules`, `10:33.16`, `603696 KiB`); Chicken General abundance (`234/234` direct genomic, `14052.729488 estimated_molecules`, `16:29.04`, `790180 KiB`); Human 293T rPAL-seq (`10` candidates/evidence, `8` direct genomic and `2` RNA-reference-only, `4483.938518 umi_em_expected_molecules`, `6:52.31`, `733856 KiB`); Human MERR-HRP-seq (`committed`, `8` samples, `8` QC rows, `0` candidates under its native truth-flag selection rule, `1:20:35`, `6950708 KiB`); Human GalNAz-ONT (`23/23` direct genomic, `3075.942 estimated_reads`, `9:23.92`, `19770876 KiB`); Human Large-EV (`115/115` direct genomic, `21264 assigned_counts`, `50:52.77`, `6340048 KiB`); and Mouse WGA/Cell24 (`2` independent libraries pMN_Input/pMN_WGA, `61` candidates/evidence, `51` direct genomic plus `10` RNA-reference-only, `123402 weighted_reads`, `6:11:20`, max RSS `16748748 KiB`). The earlier stage line's rPAL total `3,000,000 reads` was an arithmetic slip; the verified 32 run files contain `3,200,000` records (`12` libraries, `100,000` reads per run), as recorded in the final receipt.
- Public consumption verification passed for all eight scenarios in fresh Python processes outside the source tree: all eight public export artifacts exist for each scenario; the seven receipts with per-export exit codes record `0` for all eight exports, while Chicken's existing installed-CLI exports were verified against sealed public outputs without per-export exit codes in that receipt. Candidate/evidence/sample/alignment TSVs are byte-identical to the sealed public tables and annotation/distribution/reproduction JSON are semantically identical. MERR (46 members), ONT (38), EV (25) and WGA (17) native archive comparisons record zero unexpected scientific differences after declared export sanitization; WGA scoped `RNAname` canonicalization covered 61 candidate, 270 annotation and 270 test rows. Dog/Chicken/H9/rPAL retain their documented sanitized native-archive differences with equal member paths and matching public tables.
- Auto-build identity was checked against the retained earlier-wheel receipts: Human empty-cache download/build (`13` sources, `2,492,069,288 B`, `16` matching role hashes, isolated Dfam download and HTTP 206 resume), Dog Ensembl 116 (`777,146,252 B`, ZIP `11fe4966...c7d03c`) and Chicken Ensembl 116 (`386,264,923 B`, ZIP `4ae8ee8c...ea2a52`) references were bound by exact ZIP SHA-256 to the current-wheel real FASTQ downstream runs. The current-wheel Eptesicus fuscus boundary returned explicit missing-role errors for MERR and General and generated editable templates; no real matching bat complete-reference manual recovery run was available, so the earlier synthetic manual case remains technical evidence only.
- Real-result advanced tools remained valid: H9 self-FASTA and task-bound BLAST (`blastn`, `blastn-short`), single-sequence secondary structure and runtime sequence API all exited `0`; H9 site Motif exited `0` (`200` real positive and `200` real control sites, AME `0`, FIMO `599`, STREME `5`); rPAL RNA-level Motif retry exited `0` (`10` real candidates versus `100` expressed non-candidate controls, AME `105`, FIMO `599`, STREME `5`, no significant motif). The rPAL first-attempt wrapper PATH failure remains retained and is not counted as a package failure.
- Resource and retention audit: serial execution with configured threads `2-4`; observed peak task CPU `378%` of one core and peak RSS `19,770,876 KiB`, below the per-task 8-CPU and account 48-CPU / 200-GiB limits. Final snapshot `2026-12-24T23:32:58+08:00`: quota `425G/1000G` used (`575G` available), test root `313,814,546,631 B`, run root `90,871,336,063 B`, no active science processes (only the low-load resource sampler remained). The test root, run root, failed attempts, caches and outputs were retained; no cleanup or deletion was performed.
- Final machine/human receipts: `audit-receipts/independent-real-data-full-reference-final-951fecf-20261224.{json,md}` (mirrored under `test/real-world-end-to-end/main/09-real-data-full-reference/result/`), with the independent-server copies under `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/`. No package source changed in this follow-up, no FASTQ was rerun, no reference was re-downloaded or rebuilt, and no push, tag, GitHub Release, Pages deployment, PyPI/TestPyPI/Bioconda publication, formal Web/MongoDB change, production reference change or original-FASTQ modification occurred.


## 2026-12-25T13:11:24+08:00 - GitHub-only 0.1.1 preflight static review and install-document corrections

- Baseline: branch `codex/glycornascout-web-sync-stage2-20261217` at HEAD `6a59a715159e2c039de75a635f739c9dd7004089`, clean before this review, is a linear descendant of `origin/main` `e062f40a158ba62ed46881719071f745b5a8efaa` (23 commits ahead, no divergence). The historical local annotated tag `v0.1.0` remains `fa5cadfd167745e3a4db9d6a49597c61694f4af7` and peels to `1447525eb9f41a528f4aa2060ecca3be20557af8`; it was not moved or pushed. Read-only GitHub baseline: remote `main` `e062f40a158ba62ed46881719071f745b5a8efaa`, `gh-pages` `5ae3aaf5e074f28e4dd408e195290195866804e3`, no GitHub Releases or remote `v0.1*` tags, and Pages versions `dev` plus `0.1.0`/`latest`.
- Source/artifact relation: `951fecf5843588644b5786530a401bcc31b376fa` is the verified runtime source for the retained real FASTQ work; its receipt-bound wheel has SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`. `0e1757c8da0e428d201d467885fb7933fb3ca733` is the earlier Auto-build wheel source (SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`); `0e1757c..951fecf` changes only `engine.py`, `result_annotation_compat.py`, `results.py` plus receipts/tests/docs, so its Auto-build download/build receipts are reusable only under their recorded source identity and exact reference ZIP hashes, not as a blanket claim for the later scoped-result fixes. `951fecf..HEAD` has no runtime, metadata, workflow, script or contract differences (only receipts and docs), and no wheel/sdist bound to `6a59a71` was found. An existing sdist under the independent-server path `install/dist-sdist-951fecf` has SHA-256 `7285ba42515e1d8a05ee99c8fe841dfbbc0a7194bd72e29cf4de21abbbda2f65` and was inspected read-only, but no separate receipt binding that sdist hash was found. Old `8030210` preflight artifacts (`9933f5...de26` wheel and `42e5ff...abcc` sdist) are not current-commit artifacts.
- Read-only artifact inspection confirmed version `0.1.1`, Python `<3.14,>=3.11`, and no CISBP-RNA, `motif-resources`, PWM, Bioconda recipe or recipe-helper members in the `951fecf` wheel (1,044 members), `951fecf` sdist (1,242 members), `0e1757c` wheel (1,044 members), or old `8030210` preflight wheel/sdist. No artifact was rebuilt or reinstalled.
- Static compatibility and distribution review found no confirmed public CLI/API/history-read break: the CLI/API expose catalog, identify, reference planning/build, example, export, results migration, bootstrap/doctor, BLAST, structure and Motif preparation/tools; legacy `cohort`, custom reference bundle/zip aliases, result schema 1/2/3 and compatibility markers remain readable. Motif remains site-level and RNA-level with explicit resource directory precedence, local content-addressed preparation and no-library STREME-only; AME/FIMO require an external prepared library and fail before analysis output when missing. The four workflows contain no PyPI/TestPyPI upload action or Bioconda build/upload path; `publish-release` owns GitHub Release writes, verifies draft assets before publication, reuses only matching public assets and never uses `--clobber`; `docs-release` uses a separate Pages transaction and reads the version from `pyproject.toml`. `wga-collapse-fastq` and `cpup` retain MIT/provenance notices; CISBP-RNA 2.00 remains external with redistribution forbidden and is rejected by the distribution gate.
- Documentation correction: `README.md`, `docs/index.md`, `docs/index.zh.md`, `docs/quickstart.md`, `docs/quickstart.zh.md`, `docs/installation.md` and `docs/installation.zh.md` now use conditional release wording so the published stable pages do not claim `v0.1.1` is unpublished after the Release exists. The English and Chinese installation commands now download the wheel, sdist and `SHA256SUMS` together before `sha256sum -c` and installation; the previous command verified a manifest that had not been downloaded and required an absent sdist.
- Static validation: `python3 scripts/check-release-metadata.py` exited 0 (`Release metadata is ready.`); `git diff --check` exited 0; the git-hygiene candidate audit exited 0 with no large-file, many-sibling or sensitive-name findings. Per task scope, no test suite, build, install, download, FASTQ run, reference rebuild or scientific recomputation was performed. No push, tag, GitHub Release/draft, Pages deployment, PyPI/TestPyPI/Bioconda publication, formal Web/MongoDB/reference modification, or remote asset change occurred. A future release still requires choosing one final commit, rebuilding and sealing artifacts from that exact commit, and obtaining separate authorization for remote publication.

## 2026-12-25T15:50:00+08:00 - Repair stable GitHub Pages deployment identity

- Baseline: branch `codex/glycornascout-web-sync-stage2-20261217` at `19bd7e24d3d215db6e266361413a5a1da710d702`, matching remote `main` and the annotated `v0.1.1` tag target. Remote `gh-pages` at `9f5f0354c89ae214448d1e0413a59a4d0bb0bcaf` already contained `versions.json` with `dev` plus `0.1.1`/`latest`, but public `https://quasimodooooo.github.io/glycornascout/versions.json` still returned the retired `dev` plus `0.1.0`/`latest` index, `/0.1.0/` remained HTTP 200 and `/0.1.1/` returned HTTP 404.
- Root cause: `actions/deploy-pages` associates a Pages deployment with `GITHUB_SHA`. The `v0.1.1` tag points at the same commit that had already been deployed from `main` for `dev`, so the later tag-triggered deployment reported success against that already-used deployment identity without replacing the public site.
- Release workflow repair: `publish.yml` no longer deploys Pages directly from the tag run. After the gated GitHub Release succeeds, `docs-release` advances a fast-forward `release/pages` commit whose tree is exactly the tagged release tree and dispatches `docs.yml` on that unique commit. Only `docs.yml` retains `pages: write`, `id-token: write` and the `github-pages` environment gate. Stable mode in `docs.yml` verifies the tag tree, downloads and validates the public GitHub Release assets with `scripts/publish-github-release.py --validate-only`, builds the stable Pages transaction, enforces the publish distribution gate and deploys through the existing Pages artifact flow.
- Public verification: `scripts/verify-public-pages.py` now compares no-cache public responses for `versions.json` and the exported bilingual channel pages byte-for-byte with `.pages-artifact`, failing the Documentation run if GitHub still serves older bytes. `scripts/dispatch-pages-release.py` dispatches and awaits the exact `release/pages` run and fails on a non-success conclusion.
- Targeted validation: `pytest -q -o addopts= tests/test_release_workflows.py tests/test_docs_i18n.py tests/test_docs_public_contract.py -k "not wheel_gate_smoke_executes_public_contract_against_installed_catalog"` exited 0 (`96 passed, 1 deselected`; the unchanged installed-wheel smoke is retained for release CI). Ruff check and format checks exited 0 for all six task-owned Python files; mypy exited 0 for all three task-owned release scripts. `mkdocs build --strict`, `verify-docs-i18n.py` (36 bilingual pages, 5,639 internal links), `verify-versioned-docs.py` (`dev`, `0.1.1`, `latest`), `check-release-metadata.py` and `check-release-distribution.py --mode staging --site site` all exited 0. `git diff --check` exited 0.
- Scope: no FASTQ analysis, reference download/rebuild, package version change, PyPI/TestPyPI/Bioconda publication, formal Web/MongoDB/reference modification, or tag/Release rewrite occurred. The tag remains `v0.1.1` -> `19bd7e24d3d215db6e266361413a5a1da710d702`.

### Deployment verification and CI contract follow-up

- After `ac673c7` was fast-forwarded to remote `main`, Documentation run `51750409571` completed `success` (including `Verify deployed Pages site matches exported artifact`) and advanced `gh-pages` to `c7a33b89df34d012bfab120a9c45b6b13d3906c9`. Public no-cache checks then returned `versions.json` with only `dev` and `0.1.1`/`latest`, HTTP 200 for `/0.1.1/` and `/latest/`, HTTP 404 for `/0.1.0/`, and HTTP 200 bilingual installation, General Pipeline and Auto-build pages; the bilingual installation pages contain `gh release download v0.1.1`, `glycornascout-0.1.1` assets and `SHA256SUMS`, with no `尚未发布`, `not yet published` or `0.1.0` download entry.
- CI run `51750409459` failed at `tests/test_source_lock.py::test_rpal_snapshot_archives_match_fixed_pages_root_urls` because the test still required `publish.yml` itself to invoke `scripts/prepare-pages-transaction.py`. The test now verifies the intended split contract: `docs.yml` contains both `--mode dev` and `--mode stable` calls to `scripts/prepare-pages-transaction.py`, while `publish.yml` invokes `scripts/dispatch-pages-release.py` with `--workflow docs.yml`; both continue to forbid the retired direct Pages-root asset publishers. The focused regression plus release/docs contract tests exited 0 (`97 passed, 1 deselected`), and Ruff check/format plus `git diff --check` exited 0.

## 2026-12-25T16:39:09+08:00 - Edit bilingual package documentation

- Revised navigation entry pages, workflow instructions, reference recovery, examples, and release guidance. Review details are in `audit-receipts/public-docs-editorial-review.md`.

## 2026-12-25T22:05:43+08:00 - Third-party public documentation review follow-up

- Baseline: branch `codex/glycornascout-web-sync-stage2-20261217` at HEAD `d09ab58b00d0726b113332bf4ee2fa1e0b2cc5e4`. The earlier `b0359d7`/`d09ab58` editorial pass remains recorded above and is not counted again as this follow-up's work.
- Updated the English and Chinese entry pages, installation page, quick start, workflow selection guide, General Pipeline page, parameters reference, CLI, Python API, Tools and Troubleshooting pages, plus the README and `scripts/render-contract-docs.py`. The pages now open with the task, platform requirements and next action; GitHub Release download and optional checksum verification live on the installation page; quick start verifies the wheel with `example` and `export` before the FASTQ path; workflow selection separates General Pipeline from the 12 literature workflows; sample fields and historical example roles are explained before the workflow tables; CLI, Python API and Tools cross-link by purpose; and Troubleshooting keeps operational recovery steps.
- Removed the Pages deployment and language-switch troubleshooting sections and the development-only `GLYCORNASCOUT_RUNTIME` / `GLYCO_PIPELINE_ROOT` guidance. Preserved operational boundaries for platform support, input pairing, reference mode, statistical units, download recovery, output conflicts and result migration. Compatibility anchors were kept for retained deep links; generated parameter pages retain `sample-roles` aliases, while removed troubleshooting topics do not claim replacement anchors.
- A first strict documentation run passed, then `scripts/verify-docs-i18n.py` rejected the old public workflow name `Cell24` in the quick start. Replaced it with `WGA glycoRNA profiling` in both languages. Also removed duplicate rendered IDs created by redundant raw anchors, then reran the affected gates.
- A final example review caught that the General Pipeline YAML still set `execute: false` before showing the plain `identify` command. Both language pages now use `execute: true` and state that `--dry-run` forces planning for the first command while the second command runs the analysis.
- Validation: `mkdocs build --strict` exit 0; `scripts/verify-docs-i18n.py` exit 0 (`36` pages and `5691` internal links); `scripts/verify-versioned-docs.py` exit 0 (`dev`, `0.1.1`, `latest`); `scripts/check-release-distribution.py --mode staging --site site` exit 0; `scripts/render-contract-docs.py` output matched `docs/parameters.md` byte-for-byte; `pytest -q -o addopts= tests/test_docs_i18n.py tests/test_docs_public_contract.py` exit 0 (`42 passed`); rendered anchor/example assertion exit 0; `git diff --check` exit 0; git-hygiene candidate audit exit 0.
- Human-readable review checklist and commands: `audit-receipts/public-docs-third-party-review-20261225.md`. No FASTQ, reference download, Auto-build, wheel gate, scientific execution, push, tag, GitHub Release, Pages deployment, PyPI/TestPyPI/Bioconda publication, formal Web/MongoDB/reference change or version-route change occurred.

## 2026-12-25T22:42:00+08:00 - Align documentation contract tests after public guide revision

- Pushed the three accepted documentation commits `b0359d7`, `d09ab58`, and `5da5161` to remote `main`; Documentation run `51800730848` (run 40, attempt 1) completed `success`, deployed `gh-pages` `e276206afbe082963f69d481b8c8e183aea1b002`, and the public site retained `dev` plus `0.1.1`/`latest`. Public dev checks returned HTTP 200 for bilingual installation and quick-start pages, confirmed the `v0.1.1`/`SHA256SUMS`/`bootstrap`/`doctor` guidance, and confirmed the General Pipeline `execute: true` examples.
- CI run `51800730880` (run 39, attempt 1) then failed on four documentation contract assertions: README no longer duplicates the wheel platform tag, README no longer duplicates the secondary-structure CLI example, and the parameters test treated new narrative headings as workflow names while still looking for the retired `Sample roles` heading. Updated only `tests/test_distribution.py`, `tests/test_docs_cli_parity.py`, and `tests/test_public_contract_sanitization.py` so the tests keep validating platform requirements, bilingual tool examples, all 12 workflow role tables, and the new historical-example-role headings without requiring removed README duplication.
- Targeted validation: `pytest -q -o addopts=` for those three tests exited 0 (`4 passed`). No FASTQ, reference download, Auto-build, wheel gate, package runtime, tag, GitHub Release, PyPI/TestPyPI/Bioconda, or formal Web/MongoDB/reference change occurred.

## 2026-12-25T22:46:03+08:00 - Complete CI formatting follow-up

- CI run `51801512135` (run 40, attempt 1) passed the Python 3.11, 3.12 and 3.13 test jobs on `5cf66ff`; its only remaining failure was `ruff format --check` for two quoted YAML lines in `scripts/render-contract-docs.py`. Applied Ruff's exact quote-only formatting change without changing generated output. Documentation run `51801512070` (run 41, attempt 1) had already completed `success`. No FASTQ, reference download, Auto-build, package runtime, tag, Release, PyPI/TestPyPI/Bioconda or formal Web/MongoDB/reference change occurred.

## 2026-12-25T23:15:00+08:00 - Third-party public documentation review follow-up (round 2)

- Baseline: local and remote `main` at `cf9233fc984b57657504989519c63873e4682ae1`; worktree clean before this pass. The existing deployed `dev` quick-start pages already contained the installed-wheel check, while `latest` remained the frozen `0.1.1` channel. Chinese sources use the `*.zh.md` suffix layout and generated `/zh/` routes; no `docs/zh/` source path is expected.
- Updated `README.md`, bilingual `index`, `quickstart`, `python-api`, `installation`, `troubleshooting`, `architecture`, and `workflows/index` pages. Quick start now starts explicitly from an installed wheel, merges the repeated installation opening, keeps every compatibility anchor, and explains that `reference --build` produces a source-only `public-reference.zip` for `reference.mode: custom` and `bundle:` while analysis prepares tool indices. Python API now leads with common tasks, includes one CLI-to-API table with CLI section links, and explains that `AnalysisResult.candidates` is a path while `repository.candidates()` returns rows. Installation states when to run `bootstrap` and `doctor` before moving environment composition into a collapsible note. Troubleshooting keeps the exact runtime error string and describes the conflict as a different configuration. Workflow selection links directly to sample fields, minimal YAML, and per-workflow parameters without duplicating YAML across 13 pages.
- Adopted the third-party review's user-first ordering, concept-before-terminology Auto-build wording, source-only versus prebuilt-index distinction, result-path clarification, configuration-focused conflict guidance, and practical workflow-to-parameters entry. Confirmed already present and therefore not rewritten: generated sample-field/minimal-YAML guidance, historical SRR role tables, release download/checksum steps, offline and interrupted-download recovery, and searchable troubleshooting errors. Not adopted: per-workflow YAML duplication, runtime error changes, scientific/parameter changes, stable-route changes, or re-running FASTQ/Auto-build/wheel gates. Internal review checklist: `audit-receipts/public-docs-third-party-review-20261225-r2.md`.
- Validation: `PYTHONPATH=src python -m mkdocs build --strict` exit 0; `PYTHONPATH=src python scripts/verify-docs-i18n.py --site site --docs docs` exit 0 (`36` bilingual pages and `5706` internal links); `PYTHONPATH=src python scripts/verify-versioned-docs.py --site site` exit 0 (`dev`, `0.1.1`, `latest`); `PYTHONPATH=src python -m pytest -q -o addopts= tests/test_docs_i18n.py tests/test_docs_public_contract.py tests/test_docs_cli_parity.py` exit 0 (`339 passed`); rendered-page assertions for bilingual anchors, API table, workflow links, installation details, and troubleshooting wording exit 0; `git diff --check` exit 0; git-hygiene candidate audit exit 0. No FASTQ, reference download, Auto-build, wheel gate, tag, Release, PyPI/TestPyPI/Bioconda, stable Pages, formal Web, database, or production reference change occurred.

## 2026-12-25T23:53:45+08:00 - Third-party public documentation review follow-up (round 3)

- Baseline: local and remote `main` at `2538c01001aad100a0149b05084139157e03378d`; worktree clean before this pass. The deployed Chinese homepage, bilingual Python API code examples, installed-wheel Quick start opening, and English Troubleshooting runtime-check wording were already present and were not rewritten again.
- Updated `README.md` to link directly to stable `latest` documentation for English and Chinese and to the newest `dev` documentation revisions for both languages. Updated the client introduction in `docs/python-api.md` and `docs/python-api.zh.md` to state only that the default client uses the wheel-bundled runtime, removing Web checkout, pipeline-path, and `RuntimePaths` development guidance from that introduction.
- Replaced the Quick start source-only explanation in both languages with the direct contract: the ZIP contains the reference inputs and annotations defined for the selected workflow, does not contain tool indices, and the analysis prepares the indices it needs. The recorded WGA resource case now refers to the workflow reference package rather than source-only jargon. The Chinese Quick start now says `流程和物种名` instead of `科学物种名`.
- Renamed the Chinese Installation collapsible note from `Bootstrap 环境` to `可选：查看工具环境组成`, keeping the environment composition details under a user-facing optional subsection. Confirmed the Chinese homepage already exposes `start`, `workflows`, `package`, `references-results`, `tools`, and `help`, and the Chinese Quick start already exposes `verify-installed-wheel`, `choose-workflow`, `prepare-reference`, `write-analysis-config`, `run-analysis`, `downstream-tools`, `full-tutorials`, `offline-reference`, and `6-dry-run`. Existing `_1` through `_11` and numbered legacy anchors remain; no duplicate semantic anchors were added and no site-wide anchor migration was performed.
- Validation: `PYTHONPATH=src /mnt/raid/wutian/project/GlycoRNA_webserver/python-package-dist/.venv/bin/python -m mkdocs build --strict` exit 0; `PYTHONPATH=src ... scripts/verify-docs-i18n.py --site site --docs docs` exit 0 (`36` bilingual pages and `5709` internal links); targeted rendered-HTML checks for README channel links, bilingual API client text and code blocks, bilingual Quick start wording and code blocks, Chinese Installation note, and Chinese homepage/Quick start semantic plus legacy anchors exit 0; `git diff --check` exit 0; git-hygiene candidate audit exit 0. No FASTQ, reference download, Auto-build, wheel gate, package runtime, tag, Release, PyPI/TestPyPI/Bioconda, stable-route, formal Web, database, or production-reference change occurred.

## 2026-12-26T09:35:01+08:00 - Remove maintenance pages from public documentation

- Public scope: `mkdocs.yml` now excludes both English and Chinese sources for Architecture, Testing, Process log, Release process, and Contributing through MkDocs native `exclude_docs`, and removes the `Development` / `开发` navigation group and translation entries. Maintenance sources remain tracked under `docs/`.
- Public guidance: removed the installation and Python API pointers to excluded maintenance pages. The installation page keeps its user troubleshooting link.
- Verification contracts: `scripts/verify-docs-i18n.py` now expects 31 public bilingual pages and rejects excluded page output, search-index locations, and sitemap entries while retaining internal-link and anchor checks. The dispatched stable Pages gate now requires the requested release tag to be an ancestor of the dispatch commit and restricts differences to an explicit docs-only presentation allowlist; release asset validation, installation-link checks, distribution gates, and the Mike/Pages transaction remain in place. Targeted documentation and workflow tests were updated.
- Validation: `PYTHONPATH=src .../python -m mkdocs build --strict` exit 0; `scripts/verify-docs-i18n.py --site site --docs docs` exit 0 (`31` bilingual pages and `4590` internal links); `scripts/verify-versioned-docs.py` exit 0 (`dev`, `0.1.1`, `latest`, English and Chinese); targeted `pytest` exit 0 (`12 passed`); affected Ruff check and format exit 0; `git diff --check` exit 0. Rendered EN/ZH navigation contains no `Development` / `开发`, and excluded page files, search locations, and sitemap entries are absent.
- Stable presentation overlay: an isolated worktree at the actual `v0.1.1` source commit `19bd7e24d3d215db6e266361413a5a1da710d702` applied only the approved docs-only public-scope, link, and Pages verification files. Its strict MkDocs build exited 0 and `verify-docs-i18n.py` exited 0 (`31` pages and `4547` internal links). No version tag, GitHub Release, version route, scientific code, FASTQ, reference data, package publication, formal Web service, database, or production reference was changed.

## 2026-12-26T10:06:04+08:00 - Remove development-preview wording from public Pages

- Baseline: main worktree clean at `5adb20eba64dc35eaa83a6a006c28bc670e9b3fc`, matching remote `main`; `release/pages` was `8afdc3980771081b29265ef65bd20d74c80bedbe`, `gh-pages` was `a760dbb23e6300e0bed09262dbd1ea8108dd26a5`, and annotated `v0.1.1` remained `6fd5c0958d3f5886799fcf2500b7af0149796ef3`.
- Public copy: the English and Chinese home pages now describe `dev` as the latest documentation from `main`; Tools describes the fallback as a local runtime resource directory; both full-FASTQ tutorials refer to GitHub Releases or source installation instructions. The `dev` channel, `/dev/` route, and stable `0.1.1`/`latest` mapping are unchanged.
- Stable presentation layer: the existing `release/pages` docs-only overlay removes the remaining `Development-only` installation rows and related internal-variable paragraph from the frozen `0.1.1` site, replaces development-runtime wording in API, Tools and Troubleshooting with local runtime wording, and updates the frozen home/tutorial pages without importing newer main-branch prose. Maintenance sources remain tracked in `docs/` and excluded from public output.
- Verification: `scripts/verify-docs-i18n.py` now rejects case-insensitive banned public phrases across built HTML visible text, the search index and `sitemap.xml`, and checks `<nav>` separately for `Development` or `开发` while allowing ordinary `development` wording in body text. New targeted tests cover visible text, search, sitemap and navigation. Main-tree validation: strict MkDocs build exit 0; bilingual check exit 0 (`31` pages, `4590` internal links); versioned check exit 0 (`dev`, `0.1.1`, `latest`, English and Chinese); targeted pytest exit 0 (`68 passed`); Ruff check/format exit 0. Stable-overlay validation: strict MkDocs build exit 0; bilingual check exit 0 (`31` pages, `4547` internal links); versioned check exit 0; distribution staging gate exit 0; all 19 overlay files relative to `v0.1.1` are within the approved docs-only allowlist. No version tag, GitHub Release, scientific code, FASTQ, reference data, package publication, formal Web service, database or production reference was changed.

## 2026-12-26T10:25:07+08:00 - Make top-level guide groups collapsible in documentation navigation

- Baseline: main worktree clean at `2a87efa858e9d2320e04ea65c9af7d88ae86260f`, remote `main` at the same commit, `release/pages` at `1d377cbb69121b8472f0df8cd1423ad766ce27a5`, and `gh-pages` at `caef2c0659b8764ba5a285aa44b7f5e0a249bd41`.
- Navigation change: removed only `navigation.sections` from `theme.features` in `mkdocs.yml`, retaining `navigation.indexes`, search, version selection and the existing English/Chinese `nav` hierarchy. Material now renders top-level groups such as Workflows, Examples and Tutorials with its native checkbox toggle and expandable arrow while keeping every workflow page under Workflows.
- Verification: main-tree and frozen `0.1.1` overlay strict MkDocs builds each exited 0; bilingual checks exited 0 (`31` pages and `4590` internal links on main, `4547` on the overlay); versioned checks exited 0 for `dev`, `0.1.1`, `latest`, English and Chinese; distribution staging gates exited 0. Built English and Chinese home pages were parsed to confirm the Workflows item contains the native `md-nav__toggle` checkbox, linked triangle-icon label and `aria-expanded="false"` control, with all 15 child targets present (selection guide, support matrix, General Pipeline and 12 literature workflows). No public text, scientific workflow, source maintenance document, tag, Release, `latest` target, package publication, formal Web service, database or production reference was changed.

## 2026-12-26T10:52:39+08:00 - Remove a defensive support-matrix sentence

- Baseline: remote `main` at `532d78ee911530d393427bb81fb858041d902e2a`, `release/pages` at `2a6729d351a3f7f1bee3a47d8003ce36b37643f1`, and annotated `v0.1.1` at `6fd5c0958d3f5886799fcf2500b7af0149796ef3` (commit `19bd7e24d3d215db6e266361413a5a1da710d702`). Both worktrees started clean.
- Public copy: removed the exact upstream-availability disclaimer from `docs/support-matrix.md` and its Chinese counterpart, `docs/support-matrix.zh.md`. The surrounding instructions for reading the selected assembly and source roles from `auto-build.yml`, generating templates and running `--download`/`--build` remain intact.
- Stable presentation layer: applied the same two documentation edits to the frozen `0.1.1` docs-only overlay and added `docs/support-matrix.md` and `docs/support-matrix.zh.md` to the approved overlay allowlist in `.github/workflows/docs.yml`. Release-asset validation, the exact release tag ancestry check, distribution gates and the Mike/Pages transaction are unchanged.
- Validation: strict MkDocs builds exited 0 in both worktrees; bilingual checks exited 0 (`31` pages and `4590` internal links on main, `31` pages and `4547` on the overlay); versioned checks exited 0 for `dev`, `0.1.1`, `latest`, English and Chinese; built HTML, `search/search_index.json` and `sitemap.xml` contain neither target sentence while retaining `auto-build.yml`, `--write-template` and `--build` guidance; overlay diff against `v0.1.1` contains 21 files, all within the approved allowlist; `git diff --check` and git-hygiene candidate audits exited 0. No tag, Release, stable route, scientific code, FASTQ, reference data, package publication, formal Web service, database or production reference was changed.

## 2026-12-26T11:19:57+08:00 - Remove defensive wording from public guides

- Baseline: main at `d1aff36fccabe0d4162547edf9b00b7fd3912106`, `release/pages` at `beab67f71e2af24d6623b2dc6464cab6ece8f231`, `gh-pages` at `eb1e74e65c5046cc9c4e993318a85a582be68b31`, and annotated `v0.1.1` at `6fd5c0958d3f5886799fcf2500b7af0149796ef3` (commit `19bd7e24d3d215db6e266361413a5a1da710d702`). Both worktrees started clean. This pass reviewed the public English and Chinese user pages and left excluded maintenance sources in the repository.
- Installation (`docs/installation.md`, `.zh.md`): replaced "does not require", "not publication targets", "not shipped", "does not execute" and "cannot silently mix" framing with direct statements of runtime independence, GitHub Releases as the installation channel, optional CISBP-RNA preparation, cache preservation, in-place bootstrap and version-compatible native modules. Kept platform, glibc, Python, solver, offline-reuse and cache-integrity requirements.
- Quick start (`docs/quickstart.md`, `.zh.md`): stated directly that the reference ZIP contains workflow inputs and annotations while analysis prepares indices, framed the recorded WGA run as a scale reference, defined `N` as independent libraries, and described `prepared`, dry-run, execution, conflict checks, STREME-only and offline cache behavior without defensive contrasts. Kept every command, version, numeric resource observation and compatibility anchor.
- CLI, Output layout and Python API (`docs/cli.md`, `docs/output-layout.md`, `docs/python-api.md`, `.zh.md`): replaced `fails closed`, `does not include`, `does not discover`, `never falls back`, `does not bundle` and `never falls back to host tools` with the concrete operation or required input. Kept the packaged-example scope, dry-run file set, offline `ReferenceError`, Motif precedence, planning files, migration checks and bootstrap requirements.
- Tools and Tutorials (`docs/tools.md`, `docs/tutorials/*.md`, `.zh.md`): removed `fails closed` / `fail-closed` shorthand and defensive "without a library" contrasts, stating the validation order, library-free STREME path, locked-directory conflict behavior and explicit resource selection directly. Kept all tool inputs, result-linked entry points, error conditions and dry-run rules.
- Input schema and Troubleshooting (`docs/input-schema.md`, `docs/troubleshooting.md`, `.zh.md`): rewrote `prepared`, custom `root`/`bundle`, `execute: false`, metadata and Motif-library paragraphs as direct contracts; replaced "not self-contained", "never downloads", "does not replace", "does not create a second environment", "does not substitute" and "do not edit" with the required action or resulting state. Kept malformed archive, input-pairing, offline, checksum, conflict, interruption and result-integrity checks. The stable `0.1.1` presentation layer also removes the residual developer-only explicit-runtime and Pages-deployment troubleshooting sections and describes `dev` as a channel rather than a development build.
- Reference auto-build (`docs/reference-auto-build.md`, `.zh.md`): stated the cache key, checksum-before-compilation rule, explicit Dfam requirement, lookup misses and Human cold-start scope directly; removed "not a second full download", "not a rerun", "never downloads" and "does not replace the compiler" contrasts. Kept the 13 official sources, `2,492,069,288` bytes, first/second-process recovery, `7/8` reuse, offline `19:02.03` build, `1,844,140 KiB` RSS and the separate `11,927`-candidate H9 FASTQ evidence.
- Workflow guidance (`docs/workflows/index.md`, `general-pipeline.md`, `glycorna-rt-stop-mapping.md`, `.zh.md`): replaced negative selection rules and "not only" contrasts with direct workflow-selection criteria, kept the technical-run and `N` definition, and stated legacy method modes as historical read modes. Scientific parameters, thresholds, coordinate rules and statistical definitions were not changed.
- Support matrix (`docs/support-matrix.md`, `.zh.md`): replaced "does not query", "rather than parsing a filename" and "are not published" with direct archive, recorded-identity and partial-file statements. Kept the source-role matrix and verification requirements.
- Public verification contract (`scripts/verify-docs-i18n.py`, `tests/test_docs_i18n.py`, `tests/test_docs_cli_parity.py`): retained the existing banned-phrase scan over rendered HTML, search index and sitemap, and updated two documentation assertions to the new direct wording without weakening their subject matter.
- Stable Pages allowlist (`.github/workflows/docs.yml` on main and `release/pages`): expanded the docs-only allowlist to the exact 41 paths in the stable overlay diff, including the newly rewritten public pages and verifier. Release-tag ancestry, release-asset validation, distribution gates and the Mike/Pages transaction are unchanged.
- Validation before commit: main strict MkDocs build exited 0; `verify-docs-i18n.py` exited 0 (`31` bilingual pages, `4590` internal links); `verify-versioned-docs.py` exited 0 (`dev`, `0.1.1`, `latest`, English and Chinese); `check-release-distribution.py --mode staging --site site` exited 0; targeted pytest exited 0 (`397 passed`). Stable overlay strict build exited 0; `verify-docs-i18n.py` exited 0 (`31` pages, `4535` internal links); versioned and staging checks exited 0; the 41 overlay files exactly matched the 41 approved allowlist entries. The built-site banned-phrase check covers visible HTML, `search/search_index.json` and `sitemap.xml`.
- Scope: no FASTQ, reference download, Auto-build, wheel gate, scientific execution, package version, tag, Release, `latest` target, PyPI/TestPyPI/Bioconda publication, formal Web service, database or production reference was changed.

## 2026-12-26T11:37:56+08:00 - Second-pass public defensive-writing review

- Baseline: main at `b89d380cc199c6cb23fb182e75db1224791930c7`, `release/pages` at `041825fc92323d4f507f7c7c7cf031b8831e0f3f`, `gh-pages` at `e1d09e0696319c28e49384ae0202c463d3b4a967`, and annotated `v0.1.1` at `6fd5c0958d3f5886799fcf2500b7af0149796ef3`. Both worktrees started clean. Reviewed the 31 public English and Chinese Pages sources, prioritizing the home page, quick start, workflow guides and tutorials; excluded maintenance sources were not changed.
- Classification principles: kept negative wording when it defines an operation, validation, recovery or result boundary. `without` describes packaged-example checks, dry-run behavior, offline reuse, STREME-only execution and result migration. `cannot` / `无法` identifies real failure and new-directory recovery conditions. `not` / `不得` / `禁止` / `只能` defines input validation, parameter exclusivity, required roles, status checks, historical-only modes and rejection rules. `no` states the default no-trimming/no-UMI contract or the absence of statistical fields. Phrases such as `不是……而是`, `并非……而是`, `不代表`, `不能据此` and `不会` were treated as defensive only when they replace a direct definition or repeat a limitation.
- Scan result: no public page contains `不是……而是`, `并非……而是`, `不代表`, `不能据此` or `不会`. The remaining 38 `without` lines and 22 Chinese boundary lines define command behavior, validation, offline recovery or statistical output; the 17 English error/condition lines identify real failure or prerequisite conditions. No public Pages source was rewritten because no new pure defensive sentence was found.
- Actual file changed: `docs/PROCESS.md` only (this review record). `README.md`, public `docs/*.md` / `*.zh.md`, the stable overlay, verification scripts, tests and workflows were unchanged.
- Validation after review: `mkdocs build --strict` exit 0; `verify-docs-i18n.py --site site --docs docs` exit 0 (`31` pages, `4590` internal links); `verify-versioned-docs.py --site site` exit 0 (`dev`, `0.1.1`, `latest`, English and Chinese); `check-release-distribution.py --mode staging --site site` exit 0 (`blocked=none`); targeted pytest exit 0 (`397 passed`). `git diff --check` and the git-hygiene candidate audit are run after this entry. No FASTQ, reference download, Auto-build, wheel gate, scientific execution, tag, Release, `latest` target, package publication, formal Web service, database or production reference was changed.

## 2026-12-26T17:48:20+08:00 - Publish Docker and GHCR usage in public documentation

- Baseline: package worktree at `bda9c7bf50ed66238d842ec5ef96f2e0e5780072`, matching remote `main`; local `release/pages` tree `041825fc92323d4f507f7c7c7cf031b8831e0f3f`; remote `gh-pages` at `e1d09e0696319c28e49384ae0202c463d3b4a967`; annotated `v0.1.1` at `6fd5c0958d3f5886799fcf2500b7af0149796ef3` (commit `19bd7e24d3d215db6e266361413a5a1da710d702`). The Docker documentation commit `37933c2` remained on the Docker branch; public `/dev/docker/`, `/dev/zh/docker/`, `/latest/docker/`, and `/latest/zh/docker/` returned 404, while `versions.json` exposed `dev` plus `0.1.1` with alias `latest`.
- Public guides: added `docs/docker.md` and `docs/docker.zh.md`, linked them from bilingual installation pages and README, and added the Docker navigation entry. They document GHCR pull and check commands, image tags and digest pinning, user `10001` and host UID/GID mounts, CPU/memory limits, reference `--download` and `--build --offline` producing `public-reference.zip`, local CISBP-RNA 2.00 preparation into `/cache`, `--motif-methods streme` with an empty cache, and container/wheel functional parity. Maintainer-only source-build and software-inventory sections from the Docker branch were left out of the public port.
- Stable presentation layer: committed `a2f28ec0ef11a9e93c69d7bb95d1cf994ee8b09c` on top of `release/pages`. It changes only `docs/docker.md`, `docs/docker.zh.md`, bilingual installation pages, `mkdocs.yml`, and the docs workflow allowlist. The diff against `v0.1.1` contains 43 files and exactly matches the 43 allowed overlay paths; no Dockerfile, `docker/` source, package code, or scientific configuration is included.
- Validation: strict MkDocs build exited 0; `check-release-distribution.py --mode staging --site site` exited 0; `verify-docs-i18n.py` exited 0 for both trees (`32` bilingual pages and `4777` internal links on main, `32` pages and `4716` links on the stable overlay); `verify-versioned-docs.py` verified `dev`, `0.1.1`, and `latest` in English and Chinese. Targeted documentation tests exited 0 (`342 passed`); rendered HTML checks confirmed pull, mount, Auto-build, CISBP-RNA, nav, and anchor content in both languages, and Docker pages appear in `search/search_index.json` and `sitemap.xml`. `git diff --check` and git-hygiene candidate audits exited 0.
- Scope: no FASTQ, reference download, Auto-build, wheel gate, Docker rebuild, tag, GitHub Release, `latest` target, package publication, formal Web service, database, or production reference was changed. Push and Pages deployment outcomes are recorded in the final delivery receipt.

## 2026-12-26T18:42:00+08:00 - Expand Docker guides and fix bilingual sitemap alternates

- Baseline: package worktree clean at `037c0f45a912bc75ff6e82a971a9ebac9f406f80`, matching remote `main`; remote `release/pages` at `a2f28ec0ef11a9e93c69d7bb95d1cf994ee8b09c`; remote `gh-pages` at `6060cc5e6882ee04566fa110073c49fe2a25bd08`; annotated `v0.1.1` at `6fd5c0958d3f5886799fcf2500b7af0149796ef3` (commit `19bd7e24d3d215db6e266361413a5a1da710d702`). The old local `v0.1.0` tag was left untouched.
- Docker guides: `docs/docker.md` and `docs/docker.zh.md` now use the same sequence in both languages. They give the host project layout, a minimal General Pipeline `abundance_detection` analysis with a mounted `public-reference.zip`, the container configuration that uses `/data`, `/work` and `/cache`, and one continuous `docker pull` then `docker run ... identify --config /work/analysis.yml` example. The Motif section now covers mounting the official CISBP-RNA ZIP, `motif-library prepare`, AME/FIMO calls on a completed result directory, and STREME-only with an empty cache. Image pinning uses `docker buildx imagetools inspect` and the actual `0.1.1`, `latest` and `sha-<commit>` tags. Repeated walkthroughs and self-referential comparison paragraphs were removed. No installation, Tools or Reference auto-build page needed a link change.
- Sitemap fix: Mike 2.2.0 appends a version to `site_url` without a final slash, so the packaged `mkdocs-static-i18n` 1.3.1 sitemap template concatenated paths as `/devzh/...` and `/devoutput-layout/...`. `overrides/sitemap.xml` now normalizes `site_url` once before emitting the English and Chinese alternates; `mkdocs.yml` selects `overrides` as the theme directory. Generated files remain untracked. `scripts/verify-docs-i18n.py` checks every sitemap entry's bilingual alternate paths, and `scripts/verify-versioned-docs.py` copies `overrides/` and checks the Mike `dev`, `0.1.1` and `latest` sitemaps. `tests/test_docs_i18n.py` adds the alternate-path regression. The docs workflow allowlist on main and `release/pages` includes `overrides/sitemap.xml` and `scripts/verify-versioned-docs.py`, with release ancestry, release asset validation, distribution gates and the Pages transaction unchanged.
- Validation: strict MkDocs build exit 0; `scripts/check-release-distribution.py --mode staging --site site` exit 0 (`blocked=none`); `scripts/verify-docs-i18n.py --site site --docs docs` exit 0 (`32` bilingual pages, `4771` internal links, `64` bilingual sitemap entries); `scripts/verify-versioned-docs.py` exit 0 (`dev`, `0.1.1`, `latest`, English and Chinese); targeted documentation and release-workflow pytest exited 0 (`346 passed` and `1 passed`); Ruff check and format exit 0. Rendered Docker pages in both languages contain the continuous pull/run example, custom bundle fields, Motif prepare/AME/FIMO/STREME commands and digest inspection; `search/search_index.json` contains both Docker pages and their section anchors. No FASTQ, reference download, Auto-build, Docker build or pull, wheel gate, tag, GitHub Release, PyPI/TestPyPI/Bioconda publication, stable-route, formal Web, database or production reference was changed.

## 2026-12-27T15:33:37+08:00 - Make public Python Package and Docker guides user-facing

- Baseline and scope: worktree started clean at `1023f0830440be139e27f974f5e64485cc1a6258` on `codex/glycornascout-web-sync-stage2-20261217`. Public English and Chinese pages in `mkdocs.yml` were reviewed in pairs. `architecture`, `testing`, `PROCESS`, `release`, and `contributing` remain excluded by `exclude_docs` and were not rewritten. README was aligned with the home page, installation, quick start, and Docker entry points.
- User-facing entry points: `README.md`, `installation`, `quickstart`, `docker`, `index`, `troubleshooting`, `cli`, `python-api`, and `identify` now describe what to install, verify, configure, run, and inspect. Installation names the optional release checksum files; bootstrap text describes what gets installed and keeps the real `bootstrap-receipt.json` filename. Quick start keeps every existing compatibility anchor while using action headings for checking the configuration and running the analysis. The API intro, commands, YAML, variables, and generated API entries are unchanged.
- Reference, inputs, results, and tutorials: `reference-auto-build`, `input-schema`, `output-layout`, `support-matrix`, `tools`, the service tutorials, WGA example, and workflow selection pages replace compiler, materialization, receipt, identity, and contract wording with the source files to download, the configuration to keep, the files produced, and the checks performed. Auto-build describes `public-reference.zip` as reference inputs and annotations for analysis; each workflow builds the indexes it needs. The generated `parameters` pages were checked and needed no change because their user-facing introductions, examples, and field tables were already direct; `scripts/render-contract-docs.py` is unchanged. Old troubleshooting, configuration-only, source-family, and private-workflow anchors remain available.
- Retained wording: exact error text such as `Existing plan file differs from the requested contract` and `No conda-compatible bootstrap solver was found`; command flags and field names such as `--workflow`, `--solver`, `GLYCORNASCOUT_TOOL_PREFIX`, and `scientific_name`; real filenames `bootstrap-receipt.json`, `release-receipt`, `source-download.json`, and `result-source-contract.json`; proper names General Pipeline, GlycoRNA_pipeline, source-only, and the Python variable `receipt`. Required platform, glibc, Python, reference, coordinate, statistical, recovery, and offline boundaries remain. Chinese prose uses workflow names and the word for analysis workflows instead of the legacy term for an assembly line; General Pipeline is not translated.
- Regression wording: `docs/output-layout.zh.md` initially kept a test-locked phrase containing `合同` for resuming a `bound` directory. After the wording scan, the phrase changed to `bound 目录可在配置相同时恢复`, matching the English rule. `tests/test_docs_cli_parity.py` retains the same four content assertions for `output-layout.zh.md` and changes only that expected phrase. No runtime, scientific, workflow, or release configuration was changed.
- Retained links: renamed headings keep compatibility anchors in `docs/quickstart.md`, `docs/troubleshooting.md` and the two English FASTQ tutorials. `docs/support-matrix.md` and its Chinese counterpart retain their source-family heading anchors. The heading and compatibility-id changes were compared against HTML built from `1023f08`; no old page anchor was lost.
- Validation: the final strict MkDocs build exited 0. `scripts/verify-docs-i18n.py --site site --docs docs` exited 0 with 32 bilingual pages, 4,771 internal links and 64 bilingual sitemap entries. `scripts/verify-versioned-docs.py --site site` exited 0 for dev, 0.1.1, latest, English and Chinese. Targeted docs, CLI parity and sanitization tests passed (381 passed after the final anchor update). `git diff --check` and the git-hygiene candidate audit exited 0 with 38 reviewed files and no blocking findings. No FASTQ, reference download, Auto-build, Docker build or pull, wheel gate, scientific execution, commit, push, Pages deployment, tag, Release, PyPI/TestPyPI/Bioconda publication, formal Web service, database, or production reference was changed.
