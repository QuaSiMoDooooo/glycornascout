# Independent server end-to-end test: installed-wheel contract smoke

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package HEAD: `b6bacf7c231cb6a0b156f637013f631b531f0bf4`
- Wheel: `install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
  (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)
- Venv: `install/runtime-venv-311dd8e`

## Import identity

`glycornascout` imported from
`/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-311dd8e/lib/python3.12/site-packages/glycornascout/__init__.py`,
version `0.1.1`, with `PYTHONPATH` removed and the current directory outside the source
tree.

## Catalog and CLI help

- `catalog --json`: 13 public workflows, including `General Pipeline`:
  `GlycoRNA-RT-stop-mapping`, `Surface-FISHseq`, `MERR-HRP-seq`, `SPCgRNA-N-glycoRNA`,
  `WGA-glycoRNA-profiling`, `GalNAz-ONT-glycoRNA-profiling`, `rPAL-seq`,
  `TnORNA-Tn-type-O-glycoRNA`, `SCOOPS-seq`, `AMOUR`, `Large-EV-glycoRNA-profiling`,
  `VEGF-A165-RNA-capture`, `General Pipeline`.
- Help commands all exited 0: `identify` 7,589 B, `tool` 10,985 B, `reference` 2,485 B,
  `motif-library` 1,587 B.

## Doctor

`doctor --json` exited 1 with 41 checks: 39 `ok`, 1 `missing`, 1 `invalid`.

- `motif_resources`: `missing` (optional CISBP-RNA library not prepared under
  `.../cache/xdg/glycornascout/motif-libraries/CISBP-RNA/2.00`; `required: false`).
- `bootstrap_receipt`: `invalid` because the existing receipt predates the current
  native-tool manifest. This is a known pre-existing state; no new bootstrap was started.
- `native_tool:cpup`, `native_tool:wga_collapse` and all other runtime/tool checks: `ok`.

## Receipts

- Machine-readable server receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-installed-contract.json`
  (copied here as `audit-receipts/independent-server-e2e-installed-contract-20261223.json`).
- No formal Web, database, reference asset, original FASTQ, remote branch, tag, GitHub
  Release, package registry, or Pages deployment was modified. No push occurred.