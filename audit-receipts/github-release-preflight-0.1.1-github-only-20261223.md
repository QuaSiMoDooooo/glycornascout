# GlycoRNAScout 0.1.1 GitHub-only release preflight

Recorded: `2026-12-23T13:10:43+08:00`

## Distribution scope

GitHub Releases is the only package distribution channel. PyPI, TestPyPI,
and Bioconda are excluded as installation and publication targets.

The legacy `recipes/meta.yaml`, its candidate-build helper
`scripts/update-conda-recipe.py`, and helper tests were removed. Neither the
wheel nor sdist contains a Bioconda recipe or recipe helper. The public
installation pages no longer present Bioconda as a package option; the English
and Chinese release guides state the channel exclusion explicitly.

The four repository workflows are `ci.yml`, `docs.yml`, `publish.yml`, and
the reusable `wheel-gate.yml`. Static workflow checks and reachable job review
confirm that none uses a PyPI or TestPyPI upload action, builds a Bioconda
package, or calls a retired package distribution script. `publish-release`
owns GitHub Release writes with job-scoped `contents: write`.
`docs-release` has separate `contents: write`, `pages: write`,
`actions: write`, and `id-token: write` permissions for its Pages transaction;
the release job has no OIDC permission.

The GitHub Release helper enforces the distribution gate before any Git or
GitHub CLI operation, requires the exact audited tag and source commit,
verifies all draft assets by download and SHA-256 before publication, reuses a
public release only when every asset digest matches, and never uses
`--clobber`.

## Frozen source and rebuilt artifacts

- Candidate version: `0.1.1`
- Release source commit:
  `8030210c49c3f453c7c7b8074c7d023e5e9d61f6`
  (`chore(release): exclude Bioconda from distribution`)
- Build directory (ignored): `tmp/github-only-011-preflight-20261223T1310+0800`

The only build chain started from a clean `git archive` of that commit,
built an sdist, unpacked it, and built the wheel from the unpacked sdist.

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` | 5,866,475 | `9933f5ddf28422d9a15522b4c9b9c86e5461e69cb3fd99727e87c395af9dde26` |
| `glycornascout-0.1.1.tar.gz` | 16,927,155 | `42e5ff51d3269a4098680ca9f8af746d743860843f804d2c78c947d29552abcc` |

The wheel digest is unchanged from the prior candidate because the changed
files are release metadata, documentation, tests, and an unpublished recipe;
those files do not enter the wheel payload. The sdist digest changed because
the source distribution includes documentation, tests, and scripts. Both new
artifacts passed `twine check`.

The generated artifact receipt records source commit
`8030210c49c3f453c7c7b8074c7d023e5e9d61f6`, version `0.1.1`, Python
`>=3.11,<3.14`, sizes, and digests. Its file SHA-256 is
`b5bb670505f3fab8bf6912bb057b3088465e206e14064dfa51d3daf8448c5f92`.

## Verification

- Affected tests: 108 passed, 0 failed, exit 0. The selection covered release
  workflows and helpers, public documentation contracts, release metadata,
  distribution authorization, bilingual documentation, and Pages migration.
- Ruff check passed and the two modified test files were already formatted.
- `scripts/check-release-metadata.py` passed.
- `mkdocs build --strict` passed. The site contains 36 bilingual pages and
  5,597 internal links; `verify-docs-i18n.py` passed.
- `verify-versioned-docs.py` passed for `dev`, `0.1.1`, and `latest` in English
  and Chinese. Pages transactions read the version from `pyproject.toml`; a
  `dev` update preserves inherited stable channels, while a stable update
  verifies `0.1.1` and `latest` and preserves inherited `dev` plus historical
  `0.1.0`.
- Distribution gates passed in staging and publish modes with two components,
  no blocked component, and CISBP-RNA 2.00 as an external
  forbidden-to-redistribute component.
- The wheel and sdist contain no forbidden CISBP-RNA payload. The sdist has no
  `recipes/` member and no `update-conda-recipe.py` member.
- A fresh virtual environment inheriting the existing Conda packages installed
  the exact rebuilt wheel with `--no-index --no-deps`; no network or dependency
  download occurred. From outside the source tree it imported `glycornascout`
  from that environment's `site-packages`, used the bundled runtime, exposed
  13 public workflows including General Pipeline, retained 12 native template
  workflows across 7 core species (84 pairs), and contained no CISBP-RNA
  payload. The installed CLI help exited 0.
- `git diff --check` passed.

## Local tag and remote state

The historical local annotated tag `v0.1.0` remains unchanged:

```text
tag object:   fa5cadfd167745e3a4db9d6a49597c61694f4af7
peeled commit 1447525eb9f41a528f4aa2060ecca3be20557af8
```

No local or remote `v0.1.1` tag exists. Read-only GitHub API checks at receipt
time found:

- remote `main`: `7a27d86cd255926bd6ce8ae6ccd9da8493261214`;
- remote `gh-pages`: `b0e1e0fd7306842599bde4c020f0149f9a3610de`;
- no matching remote `v0.1*` tags and no published GitHub Releases.

No push, tag creation, GitHub Release or draft, Pages deployment, PyPI or
TestPyPI upload, Bioconda build, formal Web change, reference change, or FASTQ
run occurred.

## Minimum release sequence after authorization

1. Push the release source and receipt commits without force and confirm the
   remote workflow has no automatic PyPI, TestPyPI, or Bioconda path.
2. Create and push `v0.1.1` at the exact release source commit
   `8030210c49c3f453c7c7b8074c7d023e5e9d61f6`. Do not push `v0.1.0` or use
   `git push --tags`.
3. Let the tag workflow verify and publish the GitHub Release without
   overwriting mismatched assets.
4. Confirm the stable Pages transaction exposes `0.1.1` and `latest` while
   retaining inherited `dev` and historical `0.1.0`.
5. Download the public wheel, verify its checksum, install it in a fresh
   environment, and repeat the CLI/API catalog smoke.
