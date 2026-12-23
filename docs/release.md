# Release process

## Distribution channels

GitHub Releases is the official package distribution channel. A release
provides the versioned wheel, source distribution, `SHA256SUMS`, release notes,
and a JSON receipt bound to the source commit. GitHub Pages hosts the English
and Chinese documentation only.

PyPI and TestPyPI are not publication targets. No workflow, tag, branch, manual
dispatch, or reusable workflow calls a PyPI upload action. Historical process
logs retain their original wording.

## Version policy

The package uses PEP 440 and Semantic Versioning:

- major: incompatible Python API or YAML contract changes;
- minor: new workflow, tool, or backward-compatible option;
- patch: bug fix without a public contract change.

The first release candidate is `v0.1.0`; no prerelease or patch suffix is used.
The release tag is exactly `v0.1.0`, matching `pyproject.toml` and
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
python scripts/verify-release-artifacts.py --dist dist --tag v0.1.0
```

Installation and runtime support are fixed to Linux x86-64, glibc 2.39 or
newer, and Python `>=3.11,<3.14`. The wheel tag remains
`py3-none-manylinux_2_39_x86_64`.

The reusable wheel gate verifies the wheel and sdist on Python 3.11, 3.12, and
3.13. Its seal job writes a receipt containing the source commit, Python
requirement, artifact names, sizes, and SHA-256 values. The same bytes are
passed to the GitHub Release job without rebuilding.

## Third-party distribution decision

`contracts/release-distribution.json` binds bundled third-party components to
their evidence and file digests. `scripts/check-release-distribution.py`
checks that record before publication:

- staging mode reports blockers but permits a local or CI candidate build;
- publish mode fails closed while any component is `blocked`.

`wga-collapse-fastq` is approved as project-authored MIT source with a
source-to-executable provenance record. It dynamically uses the host
`libz.so.1`, which is not bundled in the wheel.

The bundled CISBP-RNA 2.00 motif archive is currently blocked. The official
bulk, help, and citation pages describe download and citation, but the archive
contains no redistribution license and the repository has no written
permission covering the complete derived archive. The decision required before
publication is recorded in `THIRD_PARTY_NOTICES.md` and the contract JSON.
Publication remains blocked until the rights decision is recorded or the
archive is replaced or removed.

## Tag publication

Before publication, an authorized maintainer checks whether the version tag
already exists and whether it resolves to the audited release commit:

```bash
git rev-parse --verify v0.1.0^{commit}
```

If a historical tag uses the same version and points to another commit, treat it
as a release decision: keep the version as a candidate and choose a new version,
or obtain explicit authorization for the tag workflow. Do not delete or re-point
an existing tag during preparation, and never use `git push --tags`. For a new,
approved version, push the exact tag normally:

```bash
git tag -a v0.1.0 -m "Release v0.1.0"
git push origin v0.1.0
```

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
4. `docs-release` waits for the GitHub Release job. It re-verifies the same
   sealed artifacts against the same source commit, deploys the stable Mike
   version and `latest` copy alias, and publishes the official GitHub Pages
   artifact. Pages keeps its own `pages: write` and `id-token: write`
   permissions and gates.

No local tag, remote Release, or deployment is performed during release
preparation.

## GitHub Release assets

`scripts/prepare-github-release.py` copies the exact verified bytes into a new
output directory and adds:

- `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`;
- `glycornascout-0.1.0.tar.gz`;
- `glycornascout-0.1.0-SHA256SUMS`;
- `glycornascout-0.1.0-release-receipt.json`;
- `RELEASE_NOTES.md`.

The release notes are rendered from the frozen `[0.1.0]` section of
`CHANGELOG.md` and include the exact tag, source commit, asset names, and
installation command. A changed receipt, source commit, tag, filename, metadata
field, or source Python requirement fails before an output directory is
published.

## Documentation channels

- `dev` follows `main` and contains preview documentation.
- A stable version and `latest` are updated only after the matching GitHub
  Release job succeeds for the exact tag commit.
- Both channels contain English pages at their root and Chinese pages under
  `/zh/`.
- `scripts/verify-pages-install-links.py` rejects retired Pages wheel locations,
  PyPI locations, and bare PyPI install commands from every channel rebuilt by
  the current transaction. A `dev` transaction strictly checks `dev` while
  preserving inherited `0.1.0` and `latest`; a stable transaction strictly
  checks `0.1.0` and `latest` while preserving inherited `dev`. All three
  channels must still expose their English and Chinese installation pages.

This selective check allows the current mixed Pages history to migrate without
one deployment rejecting the other channels it did not rebuild. Updating `dev`
keeps the existing stable entry points until the release transaction updates
them; updating the stable channels keeps the inherited `dev` entry points.

If GitHub Release publication succeeds but `docs-release` fails, rerun the
failed documentation job or rerun the tag workflow for the same commit. The
release job verifies and reuses the already public, digest-matching assets
without uploading replacements; the stable Pages transaction then retries the
single non-force Pages push. Do not delete or recreate the Release, create a
second version, or force-push `gh-pages` for a Pages-only retry.

Older `0.1.0` preview wheels stored in the durable Pages history came from an
earlier 12-workflow revision. The new documentation no longer links to them.
Users who installed such a wheel should reinstall the `v0.1.0` GitHub Release
asset, or the source preview before publication, and verify that
`glycornascout catalog --json` reports 13 public workflows including
`General Pipeline`.

## Versioned documentation gate

```bash
python scripts/verify-versioned-docs.py
```

The check builds `dev`, `0.1.0`, and `latest` in a temporary repository and
verifies bilingual routes, canonical links, and language switching. The
production transaction uses one non-force Pages push after all checks and
content-addresses the immutable root assets.

## Bioconda

Bioconda remains an independent pending item. The checked-in `recipes/meta.yaml`
still records the former PyPI sdist URL and checksum, and is not part of the
GitHub Release publication path. Before submitting a Bioconda recipe, update
the source block to the verified GitHub Release sdist URL and checksum, review
the noarch/platform constraints for the bundled native wheel runtime, and test
the recipe in a clean Bioconda environment.

## Container

```bash
docker build -t glycornascout:0.1.0 .
```

Publishing a container image requires a separate registry and authorization.
