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

## Bioconda

1. Build the source distribution.
2. Bind the release URL and SHA-256 to `recipes/meta.yaml`:

   ```bash
   python scripts/update-conda-recipe.py \
     --url https://downloads.example.org/glycornascout-0.1.0.tar.gz
   ```

3. Test the recipe in a clean Bioconda environment.
4. Submit the recipe to `bioconda-recipes`.

## Container

```bash
docker build -t ghcr.io/example/glycornascout:0.1.0 .
```

Publishing a container image requires the target registry and repository
permissions.
