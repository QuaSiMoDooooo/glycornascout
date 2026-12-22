# Stage 2 auto-build contract acceptance

Recorded: 2026-12-22T11:50:00+08:00

## Implemented contract

- Non-core General `custom` and `auto-build` configurations are accepted;
  `prepared` mode remains limited to the seven registered core species.
- Ensembl AMOUR and SCOOPS-seq source-only ZIPs retain
  `rna_coordinates.tsv`.
- Ensembl General planning requests genome, GTF, cDNA and ncRNA sources and
  compiles the five General source roles:
  `transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates` and
  `rna_catalog`.
- General reference identity is carried from the selected manifest through
  template validation, configuration and receipts. The original rPAL identity
  remains the default for core rPAL references.
- Ensembl 400/404, missing roles, HTTP 429/5xx and transport failures map to
  distinct domain errors. Only species-resolution and missing-role failures
  become a manual General source template; provider-unavailable failures
  remain retryable.
- When an executable task lacks required roles, the engine writes an editable
  `auto-build.yml` template and raises `MissingReferenceRolesError` with the
  workflow, species, missing roles and `--spec` recovery path before indexing
  or FASTQ analysis.

## Verification

Command:

```bash
PYTHONPATH=src tmp/final-wheel-venv/bin/python -m pytest -q -o addopts='' \
  tests/test_ensembl_autobuild.py tests/test_general_pipeline.py \
  tests/test_prepared_roles.py tests/test_runtime.py \
  tests/test_autobuild.py tests/test_source_lock.py \
  tests/test_engine_runtime_contract.py
```

Result: `196 passed in 6.45s`.

Additional checks:

- `git diff --check`: passed.
- `python -m py_compile` on modified package and test files: passed.
- Ruff and mypy executables were not available in the task environment and
  were not run in this stage.

## Deferred to stage 3

Official-source downloads, isolated wheel installation, online human
auto-build, dog/chicken General abundance runs and the bat manual recovery
execution were not started in stage 2. No large download or complete FASTQ
run was started.
