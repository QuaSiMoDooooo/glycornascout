# Release process

## Version policy

The package uses PEP 440 and Semantic Versioning:

- major: incompatible Python API or YAML contract change;
- minor: new workflow, tool or backward-compatible option;
- patch: bug fix without a public contract change.

## Pre-release

```bash
python scripts/check-release-metadata.py
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist
```

Update the version in `pyproject.toml`, then update `CHANGELOG.md`,
`CITATION.cff` and `recipes/meta.yaml`.

The release workflow runs `check-release-metadata.py` before installing build
requirements. A tag fails before publication while example repository values,
placeholder author addresses, Conda source checksums or missing metadata files
remain.

## Tag

```bash
git tag -a v0.1.0 -m "Release v0.1.0"
git push origin v0.1.0
```

The candidate remains `0.1.0`; no pre-release or patch suffix is introduced.
The publication workflow accepts only `v0.1.0`. It verifies the exact wheel
name `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, the sdist
`glycornascout-0.1.0.tar.gz`, both metadata records and the source commit.

The reusable wheel gate runs on Python 3.11, 3.12 and 3.13. Its final seal job
uploads `verified-dist` plus a JSON receipt containing both SHA-256 values. The
PyPI job downloads those artifacts, recomputes the hashes and only then invokes
Trusted Publishing. It never rebuilds a distribution.

## PyPI Trusted Publishing

Configure:

- PyPI project: `glycornascout`;
- workflow: `publish.yml`;
- GitHub environment: `release`;
- permissions: OIDC `id-token: write`.

No PyPI API token is stored in the repository.

## Documentation versions

```bash
mike deploy --push --alias-type copy 0.1.0
python scripts/sync-latest-doc-alias.py --repair
mike set-default --push latest
```

The documentation workflow deploys `dev` from the main branch. A tag such as
`v0.1.0` deploys `0.1.0` only after the shared wheel gate passes. Alias repair
then points `latest` at the newest stable semantic release instead of allowing
an older tag to roll the alias backward. Material reads the active version
through the configured `mike` provider.

The same gated release documentation can be rebuilt without creating or moving
a tag by pushing the exact `release/0.1.0` branch. That workflow rejects a
branch whose final path segment differs from `pyproject.toml`, runs the shared
wheel gate, and only then updates `0.1.0`, repairs `latest`, and deploys the
official Pages artifact. This path exists so documentation fixes do not force
an early PyPI tag.

Mike's `gh-pages` branch is the durable version store. The workflow exports
that branch with `scripts/export-pages-site.py` and deploys the result through
`actions/upload-pages-artifact` and `actions/deploy-pages`. Documentation
deployment does not depend on PyPI publication. A failed build, contract check
or artifact validation stops before the Pages deployment step, leaving the
current public site in place.

Before uploading the official Pages artifact, the deployment job removes any
`github-pages` artifact left by an earlier attempt of the same workflow run.
This keeps retries idempotent: `actions/deploy-pages` always sees exactly one
artifact and cannot fail because a successful upload appears twice.

The exact wheel and sdist sealed by the shared gate are persisted in both the
version-level compatibility path `assets/dist/0.1.0/` and the immutable
`assets/dist/0.1.0/<source-commit>/` path on `gh-pages`. Publication happens only
after the receipt, source commit, size and SHA-256 values are verified again.
The same bytes and receipt are then exported into the official Pages artifact.
After export, every `dev`, `0.1.0` and `latest` installation command is rewritten
to the commit-scoped path. Later deployments re-export the durable branch and
repeat that rewrite. Public installation therefore identifies the exact source
revision and artifact bytes until a later PyPI publication succeeds.

Each Mike version contains the English documentation at its root and Chinese
documentation under `/zh/`. Release acceptance checks the language switch,
bilingual search and localized navigation in `dev`, `0.1.0` and `latest`.

## Versioned documentation gate

Run the self-contained versioned-site check before a release:

```bash
python scripts/verify-versioned-docs.py
```

The check copies the documentation inputs into a temporary Git repository,
builds `0.1.0` with a `latest` copy alias, sets `latest` as the default, and
asserts that both English and Chinese pages exist in both version paths. It
does not push to a remote. The same check runs in CI before wheel validation and
in the documentation deployment workflow before a tag can publish.

`dev`, `0.1.0` and `latest` remain independent Mike versions under the same
GitHub Pages artifact. The language switch and canonical links must stay within
the selected version; the public check covers both languages for all three
channels.

## Bioconda

1. Publish the reviewed source distribution to PyPI.
2. Confirm that the PyPI sdist downloads from the canonical URL and matches the
   SHA-256 recorded in `recipes/meta.yaml`:

   ```bash
   curl -L --fail \
     https://files.pythonhosted.org/packages/source/g/glycornascout/glycornascout-0.1.0.tar.gz \
     -o /tmp/glycornascout-0.1.0.tar.gz
   sha256sum /tmp/glycornascout-0.1.0.tar.gz
   ```

   Use `scripts/update-conda-recipe.py` when preparing a later version. It computes
   the checksum from the built sdist and updates only the recipe source block.
   The Python sdist excludes `recipes/`, so binding its checksum does not modify the
   archive being described.
3. Test the recipe in a clean Bioconda environment.
4. Submit the recipe to `bioconda-recipes`.

## Container

```bash
docker build -t ghcr.io/example/glycornascout:0.1.0 .
```

Publishing a container image requires the target registry and repository
permissions.
