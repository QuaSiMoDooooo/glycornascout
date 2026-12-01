# Contributing

See the repository `CONTRIBUTING.md`.

## Required checks

```bash
pre-commit run --all-files
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
```

## Contract changes

Update package code, tests, docs and examples in one change. A native contract
change also updates the matching Web/native acceptance record.
