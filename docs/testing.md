# Testing

## Unit tests

```bash
pytest
```

Coverage includes:

- 12-workflow catalog and 84 core combinations;
- YAML schema and design rules;
- species aliases and explicit auto-build plans;
- runtime layout validation;
- result selection and FASTA export;
- CLI catalog behavior.

## Quality checks

```bash
ruff check .
ruff format --check .
mypy src/
mkdocs build --strict
python -m build
twine check dist/*
```

## Native contract tests

The package must cover:

- parameter binding for all twelve workflows;
- sample-role and condition contracts;
- reference role inventories for 12 × 7 combinations;
- tool request/result compatibility;
- auto-build source-template generation.

## Full FASTQ acceptance

Two complete representative runs are required:

- Cell21 human: site-level identification and annotation;
- Cell24 mouse PMN Input/WGA: RNA-level identification and annotation.

Each run compares its candidates, evidence, statistics, source annotations and
count units with the accepted Web baseline.

## Auto-build acceptance

Cover:

- seven core species;
- a non-core species with valid explicit provider links;
- unresolved species with an actionable YAML template;
- missing source role;
- wrong checksum or format;
- multi-file roles.
