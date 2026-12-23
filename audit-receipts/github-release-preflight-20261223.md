# GitHub Releases first-release preflight — 2026-12-23

## Scope and source identity

- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Branch: `codex/glycornascout-web-sync-stage2-20261217`
- Baseline and remote `main`: `7a27d86cd255926bd6ce8ae6ccd9da8493261214`
- Local preparation commits:
  - `e03b01407ade02ad27b073c42fb2021ebbf3320f` — replace PyPI publication with GitHub Release preparation and aligned public documentation
  - `734aca9a823771a0114c026bd9584c9d47c261c6` — accept build-normalized `Requires-Python` metadata during artifact verification
- Candidate package version: `0.1.0`
- Final candidate artifacts were built from the exact clean source commit `734aca9a823771a0114c026bd9584c9d47c261c6`. The report and `docs/PROCESS.md` entry are documentation-only follow-up records and are not part of that candidate build.
- No remote action was performed in this round: no push, tag creation, GitHub Release or draft, Pages deployment, PyPI/TestPyPI upload, or production Web change.

## Outcome summary

| Status | Item | Result |
| --- | --- | --- |
| Pass | PyPI/TestPyPI path removal | Release workflow, helper scripts, and reachable reusable workflow paths contain no PyPI upload action or OIDC publication permission. |
| Pass | GitHub Release state machine | Draft assets are uploaded only when missing, read back and SHA-256 checked, and made public only after the exact five-asset set matches. A public release is reused only when every asset hash matches; differences fail without overwrite or `--clobber`. |
| Pass | Helper-level authorization | `scripts/publish-github-release.py` runs the distribution contract in publish mode before any `git` or `gh` call. |
| Pass | Pages mixed-version migration | `dev` checks only the rebuilt `dev` channel while preserving inherited `0.1.0` and `latest`; stable checks `0.1.0` and `latest` while preserving inherited `dev`. All three channels must retain bilingual installation pages. |
| Pass | Candidate build and isolated install | One exact-commit build produced the wheel and sdist; the wheel was installed in a new virtual environment and verified from `site-packages`. |
| Blocked | CISBP-RNA 2.00 motif archive redistribution | `contracts/release-distribution.json` records the unresolved redistribution terms. Staging mode exits 0 with a recorded blocker; publish mode exits 1 by design. |
| Blocked before publication | Existing local `v0.1.0` tag | Local annotated tag `fa5cadfd167745e3a4db9d6a49597c61694f4af7` resolves to old commit `1447525eb9f41a528f4aa2060ecca3be20557af8`; remote `refs/tags/v0.1.0` is absent. The tag must be preserved until an explicit release decision is made. |
| Verify after publication | Real Release assets and stable Pages | A real remote Release, stable/latest Pages update, checksum verification, and download-to-install check can only occur after an authorized publication. |

## Distribution path and permissions

`.github/workflows/publish.yml` now has four ordered jobs:

1. `build` validates the tag, metadata, code, tests, strict documentation, and builds the distributions with read-only repository permission.
2. `release-gate` calls the shared wheel gate on Python 3.11, 3.12, and 3.13 and seals `verified-dist` plus the release receipt.
3. `publish-release` owns GitHub Release writes and has `contents: write`. It verifies the exact tag/source commit/artifact set, enforces the distribution contract in publish mode, prepares `RELEASE_NOTES.md`, `SHA256SUMS`, and the versioned receipt, then calls `scripts/publish-github-release.py`.
4. `docs-release` runs only after `publish-release` succeeds and also receives `contents: write` because it pushes the Mike data branch, in addition to `pages: write` and `id-token: write`. It re-verifies the same sealed artifacts and publishes the stable Mike version and `latest` alias through the single non-force Pages transaction.

The former PyPI upload job, `pypa/gh-action-pypi-publish`, and its `id-token: write` permission were removed. `.github/workflows/stable-docs.yml`, `scripts/publish-release-pages-assets.py`, and `scripts/rewrite-pages-candidate-links.py` were removed because they belonged to the former release-branch/Pages-distribution path and are not called by the new workflow.

The release helper verifies both the tag ref and receipt source commit, handles existing drafts by uploading only missing assets, downloads every draft asset back for hash verification before `release edit --draft=false`, and never overwrites an existing public release. The direct helper entrypoint also invokes `scripts/check-release-distribution.py --mode publish` before any `git` or `gh` subprocess, so a manual helper invocation cannot bypass the workflow-level CISBP-RNA gate.

## Third-party distribution evidence

`THIRD_PARTY_NOTICES.md` and `contracts/release-distribution.json` record two bundled components:

- `wga-collapse-fastq` — approved. Project-authored MIT C++ source and packaged executable, with source SHA-256 `191775f7d76c892d94aaa38f0e69679cccb807f8a217f8098eec457b8026c192` and executable SHA-256 `488cd619d34ebab510019826f1a09721ff0eda2f63cd5a336bf7c0260ff0edf9`. The executable dynamically links host `libz.so.1`; zlib is not bundled.
- `cisbp-rna-2.00-motif-resources` — blocked. Archive `src/glycornascout/resources/native-runtime/web/runtime/motif-resources.tar.gz` has SHA-256 `3daba3c872f6e5889663fa6c096983893b436c7f0430adf1913b7b56aaafc3c6`. Official bulk/help/citation material does not establish redistribution permission for the complete derived archive, and the paper CC BY statement does not by itself cover the complete bulk dataset. A written rights decision or replacement/removal of the archive is required before public release.

Actual gate results:

```text
$ python scripts/check-release-distribution.py --mode staging
checked 2 distribution components in staging mode; blocked=cisbp-rna-2.00-motif-resources
exit=0

$ python scripts/check-release-distribution.py --mode publish
distribution authorization check failed: public release is blocked: cisbp-rna-2.00-motif-resources: Obtain written redistribution permission from the rights holder or replace/remove the bundled CISBP-RNA archive before public release.
exit=1
```

## Candidate artifacts and isolated install

The final build ran from exact commit `734aca9a823771a0114c026bd9584c9d47c261c6` with `python -m build --outdir tmp/github-release-preflight-734aca9-20261223T1140+0800/dist`. The build backend created the sdist first and then built the wheel from that sdist in a fresh isolated PEP 517 environment.

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl` | 12,375,399 | `7c67a5bb7fdad2965fe9a5cb4584d34760b6e77ae36f9752d2ca3e6310b12087` |
| `glycornascout-0.1.0.tar.gz` | 23,421,010 | `301d0e2bf4c07be8a9921335fe8a0e44034fdd56ff923aa4a54ca484a2d3457e` |

The versioned receipt is in the ignored build directory `tmp/github-release-preflight-734aca9-20261223T1140+0800/release-receipt.json`; it binds both hashes to `734aca9a823771a0114c026bd9584c9d47c261c6`, package version `0.1.0`, and Python requirement `>=3.11,<3.14`. `twine check` passed for both files. The wheel contains 1,038 entries, `THIRD_PARTY_NOTICES.md`, the bundled runtime, the `collapse-fastq` source and executable, and the CISBP-RNA motif archive. The sdist contains 1,235 entries including `THIRD_PARTY_NOTICES.md`, `contracts/release-distribution.json`, release scripts, and bilingual docs.

The first preflight build from `e03b01407ade02ad27b073c42fb2021ebbf3320f` exposed a validator defect: build metadata normalizes `>=3.11,<3.14` to `<3.14,>=3.11`. Commit `734aca9a823771a0114c026bd9584c9d47c261c6` normalizes comma-separated requirement terms before comparison and adds a regression test. The failed preflight remains under its own `tmp/` directory and was not treated as the final candidate.

A new virtual environment installed the final wheel and its declared runtime dependencies without `PYTHONPATH`, from `/tmp` outside the source checkout:

```text
import_file=.../tmp/github-release-preflight-734aca9-20261223T1140+0800/venv/lib/python3.11/site-packages/glycornascout/__init__.py
version=0.1.0
from_site_packages=True
requires_python=<3.14,>=3.11
third_party_notices=True (2926 bytes)
entry_point=glycornascout=glycornascout.cli:main
glycornascout --help exit=0
catalog --json: 13 public workflows; General Pipeline present
```

`glycornascout doctor --json` returned exit 1 in the isolated empty tool environment with 40 checks. Five expected external-tool rows were missing: `bootstrap_receipt`, `native_tool:rt_stop_bowtie2`, `native_tool:rt_stop_bowtie2_build`, `native_tool:salmon`, and `native_tool:quantifier.pl`. Each carried a remediation string. This is a clean-environment bootstrap requirement, not missing package metadata.

## Validation commands and results

| Command | Actual result |
| --- | --- |
| `ruff check .` and `ruff format --check .` | All checks passed; 233 files already formatted. |
| `mypy --strict src` | Success: no issues found in 36 source files. |
| `pytest --no-cov -q tests/test_release_workflows.py tests/test_docs_public_contract.py tests/test_docs_i18n.py tests/test_release_metadata.py tests/test_source_lock.py tests/test_autobuild_download_recovery.py` | Passed before the metadata-normalization fix; focused rerun of release contract tests after the fix passed. |
| `pytest --no-cov -q tests/test_release_workflows.py` after the final fix | 34 tests passed. |
| `python scripts/check-release-metadata.py` | `Release metadata is ready.` |
| `python -m mkdocs build --strict` | Passed: English and Chinese site built in 6.10 seconds. |
| `PYTHONPATH=src python scripts/verify-docs-i18n.py` | Verified 36 English and Chinese pages and 5,567 internal links. |
| `python scripts/verify-versioned-docs.py` | Verified `dev`, `0.1.0`, and `latest` routes in English and Chinese. |
| `python -m build --outdir ...` from `734aca9...` | Built sdist and wheel; `twine check` passed. |
| `python scripts/verify-release-artifacts.py --dist ... --write-receipt ... --source-commit 734aca9...` and read-back verification | Passed for both artifacts. |
| `git diff --check` and `tmp/audit_git_candidates.py` | No whitespace errors; no large-file or sibling-count finding. |

The Pages tests exercised a real prior mixed directory shape rather than a synthetic empty layout: updating `dev` preserves inherited `0.1.0` and `latest`; updating stable preserves inherited `dev`; stale retired wheels or PyPI links in the rebuilt channel fail. If Release publication succeeds but `docs-release` fails, rerunning only the failed `docs-release` job reuses the successful `build`, `release-gate`, and `publish-release` dependencies and checks the sealed artifacts before retrying the single non-force Pages transaction. Only rerunning `publish-release` downloads and verifies every existing public Release asset again.

## Ref and tag audit

Read-only remote and local checks on 2026-12-23:

```text
remote refs/heads/main = 7a27d86cd255926bd6ce8ae6ccd9da8493261214
remote refs/tags/v0.1.0 = absent
local v0.1.0 tag object = fa5cadfd167745e3a4db9d6a49597c61694f4af7
local v0.1.0 peeled commit = 1447525eb9f41a528f4aa2060ecca3be20557af8
```

This historical local tag is not the candidate commit. Do not copy `git push origin v0.1.0` or use `git push --tags` without an explicit decision. The release maintainer must choose either a new version, or an explicitly authorized tag/ref resolution that preserves auditability; this preparation round neither deletes nor moves the tag.

## Release procedure after approval

1. Decide whether the existing local `v0.1.0` tag conflict is resolved by a new version or an explicitly authorized tag operation; do not push tags implicitly.
2. Resolve the CISBP-RNA redistribution decision, or replace/remove that archive, then rerun the affected distribution gate and package checks. Do not call `--clobber` or bypass publish mode.
3. Push the audited implementation and documentation commits to `main` without tags, and confirm the remote workflow files still have no reachable PyPI/TestPyPI publication path.
4. After explicit authorization, create/push exactly the approved version tag that resolves to the audited commit; never use `git push --tags`.
5. Let the tag workflow complete build, `release-gate`, `publish-release`, and `docs-release`. Verify the public Release has the exact five assets and that each hash matches the receipt, then confirm Pages `stable`/`latest` now serve the release-bound docs while `dev` remains the main preview channel.
6. Download the wheel and `SHA256SUMS` from the actual GitHub Release, run `sha256sum -c`, install into a fresh environment, and run the same import-directory, catalog (13 workflows including General Pipeline), and `doctor` checks. These checks remain pending until a real Release exists.

## Still unverified or blocked

- CISBP-RNA redistribution authorization remains unresolved; publication is intentionally blocked.
- Local `v0.1.0` tag conflict remains unresolved; remote tag does not exist.
- No real GitHub Release, remote tag, stable/latest Pages deployment, or download-from-Release installation has occurred.
- Bioconda remains an independent pending item because `recipes/meta.yaml` still records the historical PyPI sdist URL. README and Pages no longer offer PyPI as an installation channel; a future Bioconda submission would need a verified GitHub Release sdist URL and checksum plus recipe review.
- No scientific FASTQ execution was repeated in this round; previously accepted scientific receipts remain separate evidence and are not replaced by this packaging validation.
