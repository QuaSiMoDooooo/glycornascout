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

Run from a saved accepted job while the configured output location has enough
space:

```bash
PYTHONPATH=src python scripts/validate-identify-configuration.py \
  --runtime /path/to/GlycoRNA_webserver \
  --job /path/to/runtime/jobs/cell24_demo \
  --out /path/to/new-cell24-run \
  --threads 32 \
  --validate-fastq \
  --execute
```

Compare the package tables with the saved baseline:

```bash
python scripts/compare-e2e-result.py \
  --package-result /path/to/new-cell24-run/task \
  --baseline-job /path/to/runtime/jobs/cell24_demo \
  --output /path/to/comparison.json
```

The comparison checks header identity, row counts and order-independent row
equality for candidates and evidence. Native cohort files remain part of the
full scientific audit.

For multi-hour runs, start through `scripts/run-detached.py`. It uses
`start_new_session=True`, records the real child PID and appends stdout/stderr
to an explicit log:

```bash
PYTHONPATH=src python scripts/run-detached.py \
  --cwd "$PWD" \
  --pid-file tmp/e2e/run.pid \
  --log tmp/e2e/run.log \
  -- .venv/bin/python scripts/validate-identify-configuration.py ...
```

## Auto-build acceptance

Cover:

- seven core species;
- a non-core species with valid explicit provider links;
- unresolved species with an actionable YAML template;
- missing source role;
- wrong checksum or format;
- multi-file roles.
