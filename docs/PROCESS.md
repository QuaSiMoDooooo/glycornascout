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
  registered internal `pipeline_id: cell24`, while execution was routed through
  `native_reference_bundle()`, which only allows a public `workflow_id`.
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
