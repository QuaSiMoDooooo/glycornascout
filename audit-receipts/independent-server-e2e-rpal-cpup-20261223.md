# Independent server end-to-end test: rPAL cpup distribution fix

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Fix commit: `311dd8e67cce7d125be757a3affc750ba44f5aab`

## Defect

On the isolated server, the first installed-wheel rPAL-seq C3 run
(`runs/c3-rpal/full-blocked`) exited 1 after validating the six synthetic
FASTQs with:

```text
rPAL-seq: [Errno 2] No such file or directory:
'/home/data/t120455/tmp/glycornascout-test/cache/xdg/glycornascout/native/4ee03dd044d6af154aa401b1f71c0748d4c5d08fa2f8e4c1aebfa723a4ebff1d/bin/rPAL-seq-cpup-source/cpup'
```

`cpup` is a required rPAL-seq dependency and was not included in the standalone
wheel. This was an installed-package distribution defect, not an unavailable
download or formal-Web dependency.

## Fix

Commit `311dd8e` adds the verified Linux x86-64 `cpup` executable, its C++
source, `Makefile`, upstream `README`, and full MIT `LICENSE` under
`src/glycornascout/resources/native-tools/cpup/`. It records the packaged tool
and SHA-256
`6011886caf36559b5f131cc27d01c41d02cdea0df338c2f135b73cbd7513aff7`
in `native-tools/manifest.json`, validates and materializes it through
`native_tools.py` and `runtime.py`, verifies the package tools in
`distribution.py`, and documents the third-party dependency in
`THIRD_PARTY_NOTICES.md`, `contracts/release-distribution.json`,
`docs/release.md`, and `docs/release.zh.md`.

The packaged binary is from `y9c/cpup` commit
`2b4e552d4a3d51c75d17c86ec4c1454ef93b1ebf`. The MIT notice is included, and
the binary dynamically uses host `libstdc++`, `libgcc_s`, `libc`, and `libm`;
those system libraries are not bundled.

## Focused package validation

- `tests/test_native_tools.py`, `tests/test_bootstrap.py`,
  `tests/test_runtime.py`, and `tests/test_distribution.py`: 30 passed.
- Shared contract, documentation, and release tests: 79 passed.
- `ruff check src tests scripts`: All checks passed.
- `ruff format --check` on changed Python files: passed.
- `mypy --strict` on the affected modules: passed.
- `scripts/check-release-distribution.py --mode staging`: checked 3
  distribution components; `blocked=none`, with CISBP-RNA 2.00 retained as
  external.
- `scripts/verify-docs-i18n.py`: 36 pages and 5,603 internal links passed.
- `git diff --check` and the Git candidate audit passed before commit
  `311dd8e`.

## Installed-wheel verification

From commit `311dd8e`, a source archive was exported, an isolated sdist built,
and the wheel built from that sdist:

- source archive: 17,229,525 B, SHA-256
  `cd2c62205385ce42af0191a64b478b56253994f9b7d0272ce4f618af9e70ace2`;
- sdist: 16,990,329 B, SHA-256
  `7138dde244c3b374a2f48e245bb70d5e10660347eb2f75e644a8d93dd4bb67a5`;
- wheel: 5,923,464 B, SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`.

Fresh venv `install/runtime-venv-311dd8e` used Python 3.12.3 on Linux
x86-64/glibc 2.39. With `PYTHONPATH` removed and from outside the source tree,
`glycornascout` imported from the venv's `site-packages/glycornascout/__init__.py`
at version `0.1.1`. The catalog contained 13 public workflows including General
Pipeline. The wheel contains all five `native-tools/cpup` members and no
CISBP-RNA motif data, legacy motif archive, or Bioconda recipe.

The installed C3 synthetic run used `threads: 4` and ran once after the fix:

- Exit code: 1
- Wall time: 19.26 s
- CPU: 392%
- Maximum RSS: 696,444 KiB
- `cpup` was materialized into
  `runs/c3-rpal/full-311dd8e/bin/rpal-cpup-source/cpup` and the runtime cache
  with the expected SHA-256; runtime preparation's empty-input probe returned
  the expected `chr\tpos\tref_base` header, and `--help` exited 0.
- All six synthetic samples produced `counts.tsv`, each reporting
  `TX1 = 1.0`.
- Cohort analysis then failed inside `rpal-enrichment.R` with
  `all samples have 0 counts for all genes` followed by
  `arguments imply differing number of rows: 0, 1`.

The synthetic reference bundle defines only two rRNA features, `TX1`
(`Synthetic_28S`, rRNA) and `TX2` (`Synthetic_18S`, rRNA). The native rPAL
statistical script removes long-rRNA normalization features before DESeq2, so
the post-normalization target matrix has zero rows. This is a fixture-design
limitation, not a remaining `cpup` packaging or runtime failure. Only one C3
run was authorized and performed after `311dd8e`; no retry or fixture redesign
was performed.

The reused tool prefix still has a bootstrap receipt created before the
native-tool manifest changed. `doctor` reported 39 `ok` checks, optional
CISBP-RNA `missing`, and that bootstrap receipt `invalid`; its
`native_tool:cpup` check was `ok`. No new bootstrap or download was started.

## Receipts and scope

- Server machine-readable result:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c3-rpal-cpup.json`
- Server human-readable result:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c3-rpal-cpup.md`
- A2 wheel contract:
  `/home/data/t120455/tmp/glycornascout-test/receipts/a2-wheel-contract.json`
- Resource log:
  `/home/data/t120455/tmp/glycornascout-test/logs/resource-usage.tsv`

The final test-root size was 11,548,646,558 B; `df` showed 81% of `/dev/sda`
used. No task processes remained at recording. No official reference or
original FASTQ was modified; no formal Web service, database, remote Git
branch, tag, Release, package registry, or Pages deployment was touched.
