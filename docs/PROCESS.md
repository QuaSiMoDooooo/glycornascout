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
