# Third-party public documentation review follow-up

- Review date: 2026-12-25, Asia/Shanghai (`+08:00`).
- Package checkout: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`.
- Branch: `codex/glycornascout-web-sync-stage2-20261217`.
- Baseline commit: `d09ab58b00d0726b113332bf4ee2fa1e0b2cc5e4`.
- Previous editorial commits: `b0359d7081c64ebe2b9bd3053eae9217e3754098` and `d09ab58b00d0726b113332bf4ee2fa1e0b2cc5e4`. Their completed edits and review are not counted again as this follow-up's work.
- Scope: user-facing English and Chinese source documentation, `README.md`, the generated parameters source, one public documentation contract test, this internal receipt and `docs/PROCESS.md`. No runtime, scientific workflow, parameter default, version route, Release asset or formal Web content changed.
- Publication state: local only. Nothing was pushed, deployed, tagged, released or published during this review.

## Adopted changes

- `README.md`, `docs/index.md`, `docs/index.zh.md`: open with the analysis task, supported platform and Python range, then the first useful action. The detailed GitHub Release download and optional checksum commands stay on the installation page; the landing pages link there and to the bundled `example -> export` check.
- `docs/installation.md`, `docs/installation.zh.md`: one authoritative installation page. It retains Linux x86-64, glibc 2.39 or newer, Python 3.11 through 3.13, the wheel tag, GitHub Release download, optional checksum verification, `bootstrap`, `doctor`, offline reuse and runtime cache locations. It removes the developer-only `GLYCORNASCOUT_RUNTIME` and `GLYCO_PIPELINE_ROOT` guidance and condenses the former container and source-development sections into links under More help.
- `docs/quickstart.md`, `docs/quickstart.zh.md`: the first section verifies the installed wheel with `glycornascout example` and `export` without FASTQ, reference downloads or native tools; it makes no five-minute claim. The later short path covers workflow selection, Auto-build or a user reference, `analysis.yml`, `identify`, results and downstream tools, and links to the existing full tutorials. One verified mouse WGA resource case records the two pMN libraries, 432,359 annotation units, `threads: 8`, Bowtie2 at 4 threads, 3 h 21 min, 598% CPU and 16,088,024 KiB maximum RSS as an observed case rather than a universal requirement.
- `docs/workflows/index.md`, `docs/workflows/index.zh.md`: put General Pipeline first and explain its enrichment and abundance modes separately from the 12 literature workflows. The pages explain that `catalog --json` exposes stable `public_id` values and human-readable `display_name` values, either accepted by the CLI and YAML. They retain the 84 literature workflow/species combinations and the 91 combinations across the 13 public workflows.
- `docs/workflows/general-pipeline.md`, `docs/workflows/general-pipeline.zh.md`: the runnable YAML now uses `execute: true`. The text states that the first command with `--dry-run` forces planning even when YAML sets `execute: true`, while the second command without `--dry-run` runs the analysis. This matches `src/glycornascout/cli.py` lines 271-276.
- `scripts/render-contract-docs.py`, `docs/parameters.md`, `docs/parameters.zh.md`: lead with `sample_id`, `condition`, `group`, replication and paired-end fields, then a verified two-library WGA YAML example linked to workflow design. Workflow tables are labeled Historical example roles rather than prescribing a universal 2-4 sample count. The English generator keeps legacy `sample-roles` anchors for all 12 workflow sections.
- `docs/cli.md`, `docs/cli.zh.md`, `docs/python-api.md`, `docs/python-api.zh.md`, `docs/tools.md`, `docs/tools.zh.md`: clarify the division of labor among shell scripts, Python integration and result-linked tools, with short cross-links rather than a new generated API table. Existing `print(result.candidates)` / `print(result.evidence)` examples remain as already verified in the previous pass.
- `docs/troubleshooting.md`, `docs/troubleshooting.zh.md`: remove the Pages deployment, documentation language-switch and CI-facing material. Keep operational bootstrap solver, runtime, reference validation, interrupted download, output conflict, interrupted run and result migration recovery steps.
- `docs/input-schema.md`, `docs/input-schema.zh.md`: keep the schema and examples intact while adding semantic headings and legacy anchors for the field sections.
- `tests/test_docs_public_contract.py`: enforce that detailed Release download and checksum commands appear only on the installation pages, while README, home and quick start link to installation and do not repeat those commands or retired release wording.
- `docs/PROCESS.md`: append the time-zoned record for this follow-up.
- `audit-receipts/public-docs-third-party-review-20261225.md`: this internal checklist.

## Removed or merged content and retained boundaries

- Removed defensive self-descriptions, repeated provenance and checksum instructions, maintenance-only channel narration and repeated "not ..." disclaimers from user pages. Kept platform, Python, solver, reference-mode, pairing, statistical-unit, recovery and result-integrity boundaries beside the actions they govern.
- Did not perform a site-wide slug migration. Added semantic anchors where headings changed and preserved legacy anchors for retained deep links. Removed troubleshooting topics do not claim a replacement anchor; the former container and source-development installation sections point to More help.
- Did not add an automatic Python API reference generator, duplicate parameter tables, a universal sample-count rule, a five-minute installation promise or restored Pages/CI troubleshooting prose.
- The first bilingual gate after the edits failed on the obsolete public workflow name `Cell24` in `site/quickstart/index.html`. Both quick-start pages now use `WGA glycoRNA profiling`. A rendered-ID audit also found and removed redundant raw anchors that duplicated automatic heading IDs.

## Validation

All commands used the existing isolated documentation environment `tmp/cisbp-rna-011-preflight-20261223-1/venv` on the package checkout. `mkdocs build --strict` used the Documentation workflow values `GITHUB_PAGES=true`, `DOCS_REPO_URL=https://github.com/QuaSiModooooo/glycornascout`, `DOCS_REPO_NAME=QuaSiModooooo/glycornascout`, `DOCS_SITE_URL=https://quasimodooooo.github.io/glycornascout/` and an empty `DOCS_RELEASE_TAG`.

- `mkdocs build --strict`: exit 0; final build completed in 34.71 s. The Material end-of-life notice was informational.
- `python scripts/verify-docs-i18n.py`: exit 0; `Verified 36 English and Chinese documentation pages and 5691 internal links`.
- `python scripts/verify-versioned-docs.py`: exit 0; `verified versioned docs: dev, 0.1.1, latest, English and Chinese`.
- `python scripts/check-release-distribution.py --mode staging --site site`: exit 0; `checked 3 distribution components in staging mode; blocked=none; external=cisbp-rna-2.00-motif-resources`.
- `PYTHONPATH=src python scripts/render-contract-docs.py --output /tmp/glyco-parameters-check-final-20261225.md` followed by `cmp docs/parameters.md ...`: exit 0, byte-identical. `docs/parameters.md` SHA-256: `ad6cf95855d530a4b3e27114952c5d845851162bee8de3bba2900b4b578e1b39`.
- `python -m pytest -q -o addopts= tests/test_docs_i18n.py tests/test_docs_public_contract.py`: exit 0, `42 passed in 4.67s`.
- Rendered HTML anchor/example assertion: exit 0; 11 pages checked for legacy and semantic IDs, no duplicate IDs, quick-start commands and resource facts present, and both General Pipeline pages contain `execute: true` plus the dry-run/run distinction.
- `git diff --check`: exit 0 on the final working tree.
- `audit_git_candidates.py --repo ... --threshold-mib 10 --max-siblings 100`: exit 0; 25 Git candidates audited, no blocking findings above 10 MiB or 100 siblings.
- `src/glycornascout/cli.py` lines 271-276 were read to confirm that `--dry-run` copies the selected model with `execute: False`, while omitting it leaves the YAML's `execute` value unchanged.

No scientific test suite, FASTQ run, reference download, Auto-build execution, wheel build/gate, package publication, tag, Release, Pages deployment, formal Web/MongoDB/reference modification or version-route change was performed.
