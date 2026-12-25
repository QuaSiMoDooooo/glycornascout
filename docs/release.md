# Release process

## Distribution channels

GitHub Releases is the only official package distribution channel. A release
provides the versioned wheel, source distribution, `SHA256SUMS`, release notes,
and a JSON receipt bound to the source commit. GitHub Pages hosts the English
and Chinese documentation only.

PyPI, TestPyPI, and Bioconda are not package distribution or publication
targets. The repository contains no Bioconda recipe, and no workflow, tag,
branch, manual dispatch, or reusable workflow calls a PyPI upload action or
builds a Bioconda package. Historical process logs retain their original
wording.

## Version policy

The package uses PEP 440 and Semantic Versioning:

- major: incompatible Python API or YAML contract changes;
- minor: new workflow, tool, or backward-compatible option;
- patch: bug fix without a public contract change.

The current release is `v0.1.1`; no prerelease or patch suffix is used.
The release tag is exactly `v0.1.1`, matching `pyproject.toml` and
`CITATION.cff`.

## Pre-release verification

```bash
python scripts/check-release-metadata.py
python scripts/check-release-distribution.py --mode staging
ruff check .
ruff format --check .
mypy --strict src
pytest
mkdocs build --strict
python scripts/verify-docs-i18n.py
python scripts/verify-versioned-docs.py
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist --tag v0.1.1
```

Installation and runtime support are fixed to Linux x86-64, glibc 2.39 or
newer, and Python `>=3.11,<3.14`. The wheel tag remains
`py3-none-manylinux_2_39_x86_64`.

The reusable wheel gate verifies the wheel and sdist on Python 3.11, 3.12, and
3.13. Its seal job writes a receipt containing the source commit, Python
requirement, artifact names, sizes, and SHA-256 values. The same bytes are
passed to the GitHub Release job without rebuilding.

## Third-party distribution decision

`contracts/release-distribution.json` binds third-party components to their
evidence and file digests. `scripts/check-release-distribution.py` checks the
record and scans the candidate source tree, package resources, distribution
artifacts and rendered documentation site:

- staging mode permits candidate builds but still rejects forbidden external
  CISBP-RNA payloads;
- publish mode fails closed while any component is `blocked` and rejects the
  same forbidden payloads before GitHub Release publication.

`wga-collapse-fastq` is approved as project-authored MIT source with a
source-to-executable provenance record. It dynamically uses the host
`libz.so.1`, which is not bundled in the wheel.

`cpup` is packaged under its upstream MIT license together with `cpup.cpp`,
its `Makefile`, `README`, license text, and Linux x86-64 executable. The
executable dynamically uses the host C/C++ runtime libraries, which are not
bundled in the wheel.

CISBP-RNA 2.00 motif data are recorded as `external` with
`redistribution: forbidden`. They are no longer bundled in wheels, sdists,
source snapshots or Pages artifacts. Users obtain the official Build 2.00 RBP
info and PFMs directly from
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) and
prepare a local species library with `glycornascout motif-library prepare`.
The contract retains the historical bundled-archive review as blocked and
requires the release gate to reject official CISBP-RNA tables, PWM files,
archives and legacy motif archives in distributed content. The citation and
redistribution record remains in `THIRD_PARTY_NOTICES.md`.

## Tag publication

Before publication, an authorized maintainer checks whether the version tag
already exists and whether it resolves to the audited release commit:

```bash
git rev-parse --verify v0.1.1^{commit}
```

If a historical tag uses the same version and points to another commit, treat it
as a release decision: keep the version as a candidate and choose a new version,
or obtain explicit authorization for the tag workflow. Do not delete or re-point
an existing tag during preparation, and never use `git push --tags`. For a new,
approved version, push the exact tag normally:

```bash
git tag -a v0.1.1 -m "Release v0.1.1"
git push origin v0.1.1
```

This checkout also contains a historical local annotated tag `v0.1.0` that
points to an older commit. It is retained unchanged for audit and must not be
pushed or reused for the current release.

The tag workflow performs these ordered jobs:

1. `build` validates the exact tag, release metadata, code, tests, bilingual
   documentation, and builds the distributions with read-only repository
   permissions.
2. `release-gate` reuses `wheel-gate.yml` to install and verify the candidate on
   Python 3.11-3.13 and seals `verified-dist` plus `release-receipt`.
3. `publish-release` is the only job that writes GitHub Release assets. It
   re-verifies the tag, source commit, artifact bytes, Python requirement, and
   receipt, runs the distribution authorization check in publish mode, prepares
   `RELEASE_NOTES.md`, `SHA256SUMS`, and receipt assets, then asks
   `scripts/publish-github-release.py` to create or resume a draft for the exact
   tag. The helper also runs the distribution gate itself before any `git` or
   `gh` call. It uploads only missing draft assets, downloads every asset back
   to verify its SHA-256, and makes the release public only after the complete
   asset set matches. An existing public release is reused only when its tag
   and complete asset hashes match; any difference fails without overwrite or
   `--clobber`. The job has no PyPI, TestPyPI, or OIDC permission.
4. `docs-release` waits for the GitHub Release job, advances the fast-forward
   `release/pages` dispatch commit with the exact tag tree, and triggers the
   `Documentation` workflow on that unique commit. GitHub Pages associates
   deployments with `GITHUB_SHA`; a tag workflow running at a commit already
   deployed for `dev` can otherwise report success without replacing the site.
   The separate workflow run re-verifies the published Release assets against
   the tag commit, publishes the stable Mike version and `latest` copy alias,
   deploys the official Pages artifact, and compares the public
   `versions.json` and key bilingual pages byte-for-byte with that artifact.
   Only the `Documentation` workflow owns the `pages: write` and
   `id-token: write` permissions and the `github-pages` environment gate.

No local tag, remote Release, or deployment is performed during release
preparation.

## GitHub Release assets

`scripts/prepare-github-release.py` copies the exact verified bytes into a new
output directory and adds:

- `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`;
- `glycornascout-0.1.1.tar.gz`;
- `glycornascout-0.1.1-SHA256SUMS`;
- `glycornascout-0.1.1-release-receipt.json`;
- `RELEASE_NOTES.md`.

The release notes are rendered from the frozen `[0.1.1]` section of
`CHANGELOG.md` and include the exact tag, source commit, asset names, and
installation command. A changed receipt, source commit, tag, filename, metadata
field, or source Python requirement fails before an output directory is
published.

## Documentation channels

- `dev` follows `main` and contains preview documentation.
- A stable version and `latest` are updated only after the matching GitHub
  Release job succeeds for the exact tag commit and the Documentation workflow
  on the unique `release/pages` dispatch commit completes its public-site
  verification.
- Both channels contain English pages at their root and Chinese pages under
  `/zh/`.
- `scripts/verify-pages-install-links.py` rejects retired Pages wheel locations,
  PyPI locations, and bare PyPI install commands from every channel rebuilt by
  the current transaction. A `dev` transaction strictly checks `dev` while
  preserving inherited stable channels; a stable transaction strictly checks
  `0.1.1` and `latest`, removes retired numeric version channels such as
  `0.1.0` from the public Pages tree and index, preserves inherited `dev`, and
  keeps older releases in Git history. Every remaining channel must still
  expose its English and Chinese entry and installation pages.

This selective check allows the current mixed Pages history to migrate without
one deployment rejecting the other channels it did not rebuild. Updating `dev`
keeps the existing stable entry points until the release transaction updates
them; updating the stable channels keeps the inherited `dev` entry points.

If GitHub Release publication succeeds but `docs-release` or the dispatched
Documentation workflow fails, rerun the failed job or rerun the tag workflow
for the same commit. Each dispatch advances `release/pages` to a new commit
whose tree is the exact release tag, so the retry receives a new Pages
deployment identity. The release job verifies and reuses the already public,
digest-matching assets without uploading replacements; the stable Pages
transaction then retries the single non-force Pages push. Do not delete or
recreate the Release, create a second version, or force-push `gh-pages` for a
Pages-only retry.

Older `0.1.0` preview wheels stored in the durable Pages history came from an
earlier 12-workflow revision and carried old bundled motif resources. The new
documentation no longer links to them, and the stable Pages transaction removes
the retired `0.1.0` version channel from the public version index. Users who
installed such a wheel should reinstall the `v0.1.1` GitHub Release asset and
verify that
`glycornascout catalog --json` reports 13 public workflows including
`General Pipeline`.

## Versioned documentation gate

```bash
python scripts/verify-versioned-docs.py
```

The check builds `dev`, `0.1.1`, and `latest` in a temporary repository and
verifies bilingual routes, canonical links, and language switching. The
production transaction uses one non-force Pages push after all checks and
content-addresses the immutable root assets.

## Excluded package channels

This project does not provide a Bioconda package. The legacy recipe and its
candidate-build helper were removed rather than redirected to GitHub Releases.
PyPI and TestPyPI are likewise excluded. Users install versioned artifacts
only from GitHub Releases; GitHub Pages serves documentation and is not a
package download channel.

## Container

```bash
docker build -t glycornascout:0.1.1 .
```

Publishing a container image requires a separate registry and authorization.
