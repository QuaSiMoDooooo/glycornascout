# Contributing

## Development setup

```bash
python -m venv .venv
. .venv/bin/activate
pip install -e ".[dev,docs,workflows]"
pre-commit install
```

Run the local checks:

```bash
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
python -m build
twine check dist/*
```

## Scientific changes

The native algorithms and reference contracts live in the adjacent
`GlycoRNA_webserver` and unified `GlycoRNA_pipeline` projects. Package changes
must preserve:

- workflow IDs and native sample-role semantics;
- count units, denominators, statistical tests and candidate thresholds;
- direct-source reference roles and checksums;
- genomic 0-based half-open coordinates and explicit strand;
- public biological identifiers in user-facing results.

Changes to a native contract require a matching package test and documentation
update. Lightweight contract tests do not replace the required full FASTQ
acceptance for GlycoRNA RT-stop mapping and WGA glycoRNA profiling.

## Commits

Use Conventional Commits:

```text
feat(config): add explicit source-link fallback
fix(tools): preserve reverse-strand BLAST coordinates
docs(workflows): clarify WGA glycoRNA profiling matched Input selection
test(autobuild): cover unknown-species template generation
```

## Pull requests

Include:

1. the scientific or engineering problem;
2. changed contracts and compatibility impact;
3. tests and documentation;
4. exact commands and observed results;
5. remaining native-runtime or full-FASTQ validation.

## Workflow parity audit

With the selected WebServer runtime available, run the package-to-native
configuration audit from the package root:

```bash
python scripts/validate-workflow-parity.py --runtime .. --out tmp/workflow-parity --bind all
```

The audit checks all 84 registered workflow/species profiles. It uses synthetic
FASTQ fixtures and checks uneven group sizes, missing controls, per-run mate
ordering, parameter binding, configuration checksums, and required reference
source roles. It does not execute the scientific workflows or rebuild the
references. The JSON receipt distinguishes profile checks from configurations
bound to a native task.
