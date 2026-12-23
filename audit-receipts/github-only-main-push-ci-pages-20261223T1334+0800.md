# GitHub-only 0.1.1 main push, CI, and Pages receipt

- Recorded: `2026-12-23T13:34:28+08:00`
- Repository: `QuaSiMoDooooo/glycornascout`
- Target branch: `main`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Release artifact source commit: `8030210c49c3f453c7c7b8074c7d023e5e9d61f6`

## Pushed commits

1. `aa332fb60f63164810cc8b2b5b5f0fe1c7603463` (`docs(release): record GitHub-only 0.1.1 preflight`)
   was pushed from remote baseline `7a27d86cd255926bd6ce8ae6ccd9da8493261214` using
   the non-force command `git push origin HEAD:main`.
2. `46e87d21e69654dd75e7004e048ec1938c1c4edd` (`fix(release): preserve pinned legacy Pages assets`)
   was pushed by the same non-force fast-forward command after Documentation #31 exposed
   an inherited-history compatibility defect.

No tag was pushed. The local annotated tag `v0.1.0`
(`fa5cadfd167745e3a4db9d6a49597c61694f4af7`, peeled to
`1447525eb9f41a528f4aa2060ecca3be20557af8`) remains unchanged.

## Workflow results

- CI #31, run `51255292741`, for `aa332fb`: **success**.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51255292741
- Documentation #31, run `51255292838`, for `aa332fb`: **failure** at
  `Enforce third-party distribution decisions on Pages output`. The new gate
  rejected the 18 inherited historical 0.1.0 Pages wheel and sdist
  archives. The dev transaction commit `cae1de4` had been created, but upload
  and GitHub Pages deployment were skipped.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51255292838
- CI #32, run `51256482695`, for `46e87d2`: **success**.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51256482695
- Documentation #32, run `51256482719`, for `46e87d2`: **success** through
  strict build, bilingual and versioned checks, distribution gate, upload,
  artifact visibility, and GitHub Pages deployment.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51256482719

## Publishing gate compatibility fix

Commit `46e87d2` changes:

- `contracts/release-distribution.json`
- `scripts/check-release-distribution.py`
- `tests/test_release_workflows.py`

The contract pins the 18 already-public historical 0.1.0 Pages archives by
exact legacy path and SHA-256. During documentation-site
scans, the gate may carry forward only those exact unchanged files. A changed
file at an allowed path, an extra archive, a relocated archive, or any CISBP
payload in the candidate source tree, package resources, distribution output,
or built site is still rejected. The historical archives were neither removed
nor reclassified as approved; `cisbp-rna-2.00-motif-resources` remains
`external` with redistribution forbidden.

Local validation for the fix:

- `pytest -q --no-cov tests/test_release_workflows.py`: 52 passed.
- `ruff check` and `ruff format --check` on the changed Python files: passed.
- Export of actual `gh-pages` commit `cae1de4` passed the distribution gate in
  both `staging` and `publish` modes.
- `git diff --check` passed; git-hygiene audit reported 3 candidates and no
  blocking finding.

## GitHub Pages state

Before the first push, the recorded `gh-pages` baseline was
`b0e1e0fd7306842599bde4c020f0149f9a3610de`. Current `gh-pages` is
`cae1de480a263be09b25086f976ec5660b220653` (subject: `Deployed aa332fb to dev
with MkDocs 1.6.1 and mike 2.2.0`). Run #32 successfully deployed that verified
tree through the standard Upload Pages artifact and Deploy GitHub Pages steps;
no manual Pages deploy was used.

`versions.json` remains:

- `dev`
- `0.1.0` with alias `latest`

Live route checks after deployment:

| Route | HTTP | Bytes | Matches gh-pages blob | Content status |
|---|---:|---:|---|---|
| `/dev/installation/` | 200 | 49,677 | yes | GitHub Releases and 0.1.1 present; no retired archive links |
| `/dev/zh/installation/` | 200 | 48,557 | yes | GitHub Releases and 0.1.1 present; no retired archive links |
| `/0.1.0/installation/` | 200 | 47,737 | yes | unchanged historical 0.1.0 page |
| `/latest/installation/` | 200 | 47,737 | yes | unchanged historical 0.1.0 page |

## Publication and scope checks

- GitHub Releases API returned `[]`; no published release or draft exists.
- Matching remote tag refs for `v0.1` returned `[]`; no remote `v0.1.0` or
  `v0.1.1` tag exists.
- The pushed SHAs triggered only CI and Documentation. No Publish workflow ran.
- PyPI, TestPyPI, and Bioconda project endpoints returned HTTP 404.
- No formal Web service, MongoDB, reference data, or raw scientific input was
  modified. No FASTQ analysis or reference download was run.
