# Independent server end-to-end test: custom reference root contract

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Defect fix commit: `fef34dfbbfb414532a8f68f4d5e4f4ec6866c2a1`

## Defect

Stage B of the independent end-to-end evaluation found that the documented
`custom.root` boundary was not enforced. The documentation already prohibited
`built/` indexes, `validated-reference.json`, download intermediates, and extra
files, but `ReferenceConfig` accepted such directories and the archive path only
checked basic ZIP safety. A polluted root or ZIP could therefore reach planning
and execution instead of being rejected before task creation.

## Fix

`fef34df` adds shared pollution checks and manifest-inventory checks for both
`custom.root` directories and `custom.bundle`/ZIP inputs in `config.py`. Explicit
manifest file lists must match the payload exactly. `engine.py` reuses the same
validator before archiving a root and checks physical path disjointness before
the execution lock. The documented source-only contract was not weakened.

## Verification

- Focused package checks for the fix:
  `tests/test_config_engine_parity_and_dryrun.py` 47 passed; Ruff lint and format
  checks passed; `mypy --strict` on the changed modules passed; `git diff --check`
  and the Git candidate audit passed.
- Independent server rebuild from `fef34df`:
  - source archive SHA-256:
    `120e15d95a8bee4be625d66d3e300260f74116fe345f8d38f30d2604a32155ab`
  - sdist SHA-256:
    `f1fc94daa2bcdef9b52c4710d4c13639266829013e42ec05717eb37d032a4071`
  - wheel SHA-256:
    `115b06a461164d10aef7090924207c920e0a16dab2a65b7d1c4af94d0593164a`
  - fresh environment: `install/runtime-venv-fef34df`; import resolved from
    `site-packages/glycornascout/__init__.py`, version `0.1.1`.
- Stage B reference-contract rerun: 13/13 checks passed. The valid source-only
  root dry-run succeeded. `validated-reference.json` pollution was rejected before
  task creation. ZIP traversal, symlink, duplicate, encrypted, missing-role,
  wrong-version, wrong-assembly, digest-mismatch, missing-payload, and missing
  prepared-runtime cases were all rejected with the expected domain errors and no
  index or run receipt.
- No bootstrap, download, FASTQ run, or unrelated stage was repeated for this
  checkpoint. Formal Web services, databases, references, tags, releases, and
  remote branches were not modified.

- Machine-readable server receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-b-reference-contract.json`
