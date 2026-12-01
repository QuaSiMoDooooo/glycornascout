# Release process

## Version policy

The package uses PEP 440 and Semantic Versioning:

- major: incompatible Python API or YAML contract change;
- minor: new workflow, tool or backward-compatible option;
- patch: bug fix without a public contract change.

## Pre-release

```bash
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
python -m build
twine check dist/*
```

Update `CHANGELOG.md` and `CITATION.cff`.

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

## Bioconda

1. Build the source distribution.
2. Fill the release URL and SHA-256 in `recipes/meta.yaml`.
3. Test the recipe in a clean Bioconda environment.
4. Submit the recipe to `bioconda-recipes`.

## Container

```bash
docker build -t ghcr.io/example/glycornascout:0.1.0 .
```

Publishing a container image requires the target registry and repository
permissions.
