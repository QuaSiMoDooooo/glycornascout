# Independent installed-wheel Auto-build contract smoke

- Recorded: `2026-12-23T18:50:46+08:00` on `biotree_tang_12`
- Status: **passed contract smoke with non-blocking doctor findings**
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Wheel: `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)
- Import: `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-311dd8e/lib/python3.12/site-packages/glycornascout/__init__.py` — from `site-packages`, no `PYTHONPATH`
- Catalog: 13 public workflows, including `General Pipeline`
- Help exit codes: `{'catalog': 0, 'doctor': 1, 'help-identify': 0, 'help-motif-library': 0, 'help-reference': 0, 'help-tool': 0, 'import': 0}`
- Doctor: 41 checks, exit 1 — 39 `ok`, 1 optional `motif_resources=missing`, 1 pre-existing `bootstrap_receipt=invalid`.

The derived `contract-summary.json` was regenerated from the preserved raw `doctor.stdout`; the initial mis-parsed summary is retained as `contract-summary.initial.json`. No source code changed, no bootstrap was re-run, and no FASTQ was executed.
