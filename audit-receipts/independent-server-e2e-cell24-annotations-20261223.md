# Independent server end-to-end test: Cell24/Cell2 source annotations

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package fix commit: `5ff96de` (`fix(cell24): restore cohort source annotations`)
- Installed wheel SHA-256: `53cae17cbecdd5a71f7495718c3a3d34db13024ea36d048ef28e55ee11419281`

## Defect

The first C2 synthetic run failed with `WorkflowError: WGA glycoRNA profiling:
'RNAname'`. This was a fixture defect: the synthetic `ncrna_metadata.tsv` used
the old `RNAname` column name, while the current unified reference contract
requires `RNAname`. The corrected fixture ran to `committed`, but its
`candidate-annotations.json` still had empty `reference_ids` and
`annotation_status: unavailable`.

The package root cause was in the package-owned boundary around the frozen
`glycoserver.result_annotations.build_annotations()`. Single-group Cell24
`candidates.tsv` and native `small-rna-annotations.tsv` do not carry a
`group_id`; the frozen helper grouped rows under `Unassigned`, while design
samples use the real group `Syn`. Consequently no representative annotation
was selected even though `ncrna_metadata.tsv` contained `TX1`.

## Fix

`5ff96de` adds `result_annotation_compat.py` and invokes it from `engine.py`
before publishing result sections. The compatibility layer derives the group
scope from candidate/evidence native cohort fields, supplies the local
`group_id` to the frozen helper, validates unknown or missing groups
fail-closed, and converts lower-level I/O, CSV, value, key, type, and import
errors to `WorkflowError`. The frozen Web authority files were not modified.

Focused validation on the package worktree:

- `tests/test_result_annotation_compat.py`: 2 passed.
- `tests/test_result_annotation_compat.py`, `tests/test_engine.py`, and
  `tests/test_web_sync_shared_contracts.py`: 23 passed.
- Ruff lint and format check passed; strict mypy for the two changed modules
  passed; `git diff --check` and Git candidate audit passed.

## Installed-wheel verification

A new wheel was built from `5ff96de` and installed into an isolated venv. Import
resolved from:

`/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-5ff96de/lib/python3.12/site-packages/glycornascout/__init__.py`

The first public `identify` attempt to `full-5ff96de` stopped before analysis
because the copied venv did not inherit `GLYCORNASCOUT_TOOL_PREFIX`; it failed
with `TemplateCompatibilityError: Native tool 'kallisto' is missing`. That
directory and log are retained. With the already verified task-local tool
prefix explicitly set, `doctor` reported 39 `ok` checks and only the optional
CISBP-RNA library missing.

The single successful installed-wheel C2 retry used:

```bash
GLYCORNASCOUT_TOOL_PREFIX=/home/data/t120455/tmp/glycornascout-test/tools \
  /home/data/t120455/tmp/glycornascout-test/install/runtime-venv-5ff96de/bin/glycornascout \
  identify --config /home/data/t120455/tmp/glycornascout-test/fixtures/c-stage/cell24/cell24-synthetic-5ff96de-r2.yml
```

Result: exit 0, wall 15.59 s, 362% CPU, maximum RSS 163,860 KiB, `threads=4`,
status `committed`. The synthetic result contains one rRNA candidate `TX1`
(Input 1, WGA 100, fold 50.5, P 7.452182348527281e-22, FDR
1.490436469705459e-21). `evidence.tsv` is byte-identical to the pre-fix
`full-r2` run. Candidate annotation is now available with
`reference_ids=["TX1"]`, `genomic_intervals=["chr1:0-80(+)"]`,
`annotation_status="available"`, and `location_status="available"`.

## Retained evidence

- Failed original fixture: `runs/c2-cell24/full`.
- Successful pre-fix run with missing annotations: `runs/c2-cell24/full-r2`.
- Prefix-missing environment attempt: `runs/c2-cell24/full-5ff96de`.
- Successful installed-wheel retry: `runs/c2-cell24/full-5ff96de-r2`.
- Resource log: `logs/resource-usage.tsv` (rows
  `c2-cell24-5ff96de-r2-before` and `c2-cell24-5ff96de-r2-after`).
- Machine receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c2-cell24-annotation-compat.json`.

No formal Web service, database, reference asset, original FASTQ, remote branch,
tag, Release, or package registry was modified. No push or deployment occurred.
