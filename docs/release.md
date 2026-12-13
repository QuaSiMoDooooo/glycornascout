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

## PyPI Trusted Publishing

Configure:

- PyPI project: `glycornascout`;
- workflow: `publish.yml`;
- GitHub environment: `release`;
- permissions: OIDC `id-token: write`.

No PyPI API token is stored in the repository.

## Documentation versions

```bash
mike deploy --push --update-aliases 0.1 latest
mike set-default --push latest
```

The documentation workflow deploys `dev` from the main branch. A tag such as
`v0.1.0` deploys `0.1.0`, updates the `latest` alias and sets it as the default
version. Material reads the active version through the configured `mike`
provider.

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
