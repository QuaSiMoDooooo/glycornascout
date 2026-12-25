# Public documentation editorial review

- Review date: 2026-12-25, Asia/Shanghai (`+08:00`).
- Package checkout: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`.
- Branch: `codex/glycornascout-web-sync-stage2-20261217`.
- Main editorial commit: `b0359d7081c64ebe2b9bd3053eae9217e3754098` (`docs: polish user-facing workflow guidance`).
- Follow-up commit: child of `b0359d7`, containing the Identify cleanup, two direct `prepared` descriptions, the Chinese General deep link and this receipt.
- Scope: user-facing English and Chinese copy, plus the generator for `docs/parameters.md`. No runtime, workflow, parameter, version route, installation command, release asset or scientific behavior changed.
- Publication state: local only. Nothing was pushed, deployed, tagged, released or published during this review.

## Editorial rules

- Open with the task, inputs and next action. Keep maintainer procedures in the Development section.
- Remove defensive independence claims, repeated channel disclaimers, acceptance narratives, implementation steps and maintenance instructions that do not help users run or interpret a task.
- Keep boundaries beside the action they constrain: platform and Python support, reference mode and source roles, offline behavior, input pairing, thresholds, outputs and exit status.
- Keep install download and checksum commands, Release filenames, public URLs, workflow names and scientific terms unchanged.

## File checklist

- `README.md`: rewrote the opening around FASTQ analysis through the CLI or API, the 12 published workflows and General Pipeline, reference choice and the quick start. Merged the package feature list and repeated channel and independence statements into that introduction. Kept the `v0.1.1` GitHub Releases download, verification, install and bootstrap path.
- `docs/index.md`: replaced the standalone-distribution and capability inventory with the analysis task, supported workflow choice, reference choice, result types and a first-run link. Kept the install and verification block.
- `docs/index.zh.md`: applied the same task-first structure in natural Chinese. Removed the feature inventory and independence wording. Kept the `v0.1.1` download, verification and install commands.
- `docs/installation.md`: removed the Python 3.10 implementation rationale, wheel-rejection mechanics, standalone-runtime paragraph and repeated PyPI/TestPyPI disclaimer. Kept Linux x86-64, glibc 2.39, Python 3.11 through 3.13, writable directories, a Conda-compatible solver, network needs, Release download and verification.
- `docs/installation.zh.md`: mirrored the shorter requirements and direct download wording. Kept the same platform, solver, network and verification boundaries.
- `docs/quickstart.md`: replaced the generic walkthrough description with the two-library WGA glycoRNA profiling task, SRR27034834 and SRR27034830, and the packaged-example option. Rewrote the `prepared` note as direct guidance for clean installs to use `custom` bundle or root. Kept pairing, dynamic `N`, commands and output names.
- `docs/quickstart.zh.md`: matched the English task opening and direct `prepared` guidance. Kept the same accessions, pairing, `N` rule and commands.
- `docs/input-schema.md`: added one sentence stating that the YAML chooses the workflow, reference, samples and output directory. Kept the schema and examples unchanged.
- `docs/input-schema.zh.md`: added the matching purpose sentence. Kept the schema and examples unchanged.
- `docs/parameters.md`: removed the frozen registry snapshot ID, registry counts, generic species statement and regeneration command from the rendered user reference. Added a one-sentence explanation of the tables. Kept every workflow role, parameter, default, range and purpose.
- `docs/parameters.zh.md`: made the same editorial change in Chinese. Kept all generated contract values.
- `scripts/render-contract-docs.py`: removed the internal snapshot and regeneration preamble and the now-unused `contract_document` import. The generator still renders the same workflow roles, parameters and defaults from the public contract.
- `docs/identify.md`: replaced the 11-step internal execution narrative with four user actions: review the plan, select a reference mode, execute with validation and threads, and review outputs. Removed Snakemake, runtime activation, template staging and other implementation narration. Kept `execute: true`, `prepared` scope, validation, threads and output types.
- `docs/identify.zh.md`: mirrored the four-step user sequence. The follow-up added the missing blank line before the site motif section.
- `docs/reference-auto-build.md`: replaced the long acceptance table and historical narrative with a concise source-route table. Condensed downloader lock, retry, Range, ETag and checkpoint mechanics into what a user needs to know: rerun with the same plan and cache, choose the cache location, and prepare Dfam before an offline Human build. Kept supported workflows and species, workflow/species counts, reference modes, source roles, offline requirements, cache paths, YAML fields, commands and the concise Human recovery facts.
- `docs/reference-auto-build.zh.md`: mirrored the source-route table, recovery steps, cache locations, Dfam preparation and local-source YAML instructions. Removed the duplicated evidence paragraphs and low-level transfer mechanics. Kept the same operational boundaries and verified counts.
- `docs/workflows/general-pipeline.md`: replaced the negative standalone and no-Web wording with enrichment or abundance use, rPAL-compatible reference requirements, seven core species and a link to non-core Ensembl options. Kept analysis modes, preprocessing, input, run, reference and output sections.
- `docs/workflows/general-pipeline.zh.md`: mirrored the task opening. The follow-up linked directly to the rendered `#ensembl` section of the Chinese Auto-build page, matching the English deep link.
- `docs/workflows/glycorna-rt-stop-mapping.md`: added an opening that states the comparison, FASTQ and reference needs, and the strand and coordinate carried by each reported site. Kept source and method details.
- `docs/workflows/glycorna-rt-stop-mapping.zh.md`: added the matching opening in Chinese. Kept the existing scientific sections.
- `docs/examples/wga-pmn-real-subset.md`: opened with what the reader can inspect, retained the accessions, first 250,000 records per library and file roles, and removed the checksum column from the user-facing table. Kept the custom GRCm39 reference, `count > 30 * N`, `N=2` and the 39-row scope.
- `docs/examples/wga-pmn-real-subset.zh.md`: mirrored the opening and table change. Kept the same source and statistical boundaries.
- `docs/troubleshooting.md`: changed the doctor introduction to an action, replaced the warning about deleting cache files with direct guidance to fix the named required item, and kept exit status 1 plus optional `motif_resources` state. Kept the remaining troubleshooting procedures.
- `docs/troubleshooting.zh.md`: mirrored the direct doctor guidance and optional library status. Kept the procedures and exit semantics.
- `docs/release.md`: removed channel disclaimers from the opening, made the download path direct, and replaced the long Pages migration and retry implementation with channel names, language paths, stable-follows-Release behavior and preview-wheel upgrade steps. Kept verification, tag, asset and distribution procedures because this page is the maintainer Release process under Development.
- `docs/release.zh.md`: mirrored the user channel guidance and upgrade instruction, and condensed the retry mechanics. Kept the same maintainer gates, asset names and excluded-channel statement.
- `docs/PROCESS.md`: appended the `2026-12-25T16:39:09+08:00` entry pointing to this receipt. Earlier entries were not rewritten.
- `audit-receipts/public-docs-editorial-review.md`: this internal checklist. It is not part of the MkDocs site.

## Local validation

The final content was checked with the isolated documentation environment `tmp/cisbp-rna-011-preflight-20261223-1/venv`. MkDocs ran with the Documentation workflow values: `GITHUB_PAGES=true`, `DOCS_REPO_URL=https://github.com/QuaSiMoDooooo/glycornascout`, `DOCS_REPO_NAME=QuaSiMoDooooo/glycornascout`, `DOCS_SITE_URL=https://quasimodooooo.github.io/glycornascout/` and an empty `DOCS_RELEASE_TAG`.

- `mkdocs build --strict`: exit 0. The Material end-of-life notice was informational; no documentation warning or error occurred.
- `python scripts/check-release-distribution.py --mode staging --site site`: exit 0, `checked 3 distribution components in staging mode; blocked=none; external=cisbp-rna-2.00-motif-resources`.
- `python scripts/verify-docs-i18n.py`: exit 0, `Verified 36 English and Chinese documentation pages and 5656 internal links`.
- `python scripts/verify-versioned-docs.py`: exit 0, `verified versioned docs: dev, 0.1.1, latest, English and Chinese`.
- `python -m pytest -q -o addopts= tests/test_docs_i18n.py tests/test_docs_public_contract.py`: exit 0, `42 passed in 4.11s`.
- `PYTHONPATH=src python scripts/render-contract-docs.py --output <temporary-directory>/parameters.md` followed by `cmp` against `docs/parameters.md`: exit 0, byte-identical, SHA-256 `5e4e025ed48e48910fceec4fbf76860b7f18c4af67a1d80dee88448789e09a37`.
- Rendered Chinese General Pipeline links to `../../reference-auto-build/#ensembl`; that target exists in the rendered Chinese Auto-build page.
- `git diff --check`: exit 0 on the final working tree.

No scientific suite, FASTQ run, reference download, Auto-build execution, package build, Release operation or Pages deployment was part of this review.

## Read-only online baseline

The deployed site was inspected separately before any local review commit was pushed. Remote state from the GitHub API was `main=10c266a600c8589ac7140272086f8e74aee48d56`, `gh-pages=5d447815d5987e41e1f4f087e4e7627d07639a00`, and annotated tag `v0.1.1` object `6fd5c0958d3f5886799fcf2500b7af0149796ef3` dereferencing to `19bd7e24d3d215db6e266361413a5a1da710d702`. Remote `v0.1.0` did not resolve. The local historical annotated tag `v0.1.0` remained `fa5cadfd167745e3a4db9d6a49597c61694f4af7` pointing to `1447525eb9f41a528f4aa2060ecca3be20557af8`. The local `origin/main` tracking ref was stale at `e062f40`; no fetch was needed for the public-site check.

- Public `versions.json` returned only `dev` and `0.1.1`, with `latest` as the alias of `0.1.1`.
- Public `/`, `/dev/`, `/0.1.1/` and `/latest/` returned 200. `/0.1.0/` and `/0.1.0/zh/` returned 404.
- Thirty-four English and Chinese pages across `dev` and `0.1.1` returned 200: home, installation, quickstart, input schema, parameters, identify, Auto-build, General Pipeline, RT-stop mapping, WGA example, troubleshooting and Release where present in the channel.
- Every inspected page exposed the correct counterpart language link for its channel.
- A 152-URL check of internal page links and page assets referenced by the bilingual installation, General Pipeline and Auto-build pages on `dev` and `0.1.1` returned 200.
- The online installation pages still contained the older, longer channel and standalone-package wording. The online Auto-build pages still contained the detailed transfer implementation and acceptance history. Those pages are the pre-review baseline, not the revised local copy.
- The online Auto-build facts remained accurate on both channels and both languages: first process exit after a timeout, eight verified sources and the Rfam partial file, second-process cache reuse with the NCBI report re-request, all 13 sources totaling 2,492,069,288 bytes, and an offline GRCh38.p14 build. The revised local page keeps these facts in a shorter form.

The deployed site therefore passed routing, language-switch and asset checks, but it does not yet contain this local editorial revision. Updating it requires separate push and Pages deployment authorization.
