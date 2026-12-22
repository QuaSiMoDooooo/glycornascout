# Stage 2 implementation progress

Updated: 2026-12-22 +0800

## Batch 1: compiled roles and provider identity

- `ensembl_autobuild.py` now retains `rna_coordinates.tsv` in AMOUR and SCOOPS-seq
  source-only ZIPs.
- General Pipeline is registered as an Ensembl-only workflow that requests
  genome, GTF, cDNA and ncRNA sources and emits the five General source roles.
- The General source roles are derived from the compiled Ensembl library with
  sequence digest and length checks before the source-only ZIP is written.
- Ensembl HTTP 400/404, missing roles and provider transport failures now map
  to distinct `ReferenceError` subclasses.
- Existing stage-1 regression selection: 90 passed across
  `test_ensembl_autobuild.py`, `test_runtime.py`, `test_source_lock.py` and
  `test_autobuild.py` before adding new stage-2 cases.

## Batch 2: non-core General contract and missing-source recovery

- General custom/auto-build configuration accepts safe non-core species while
  prepared references remain limited to the seven registered core species.
- Reference identity is derived from the selected manifest for Ensembl and
  prepared-role bundles; the original rPAL identity remains the default.
- Tasks bind normalized species, requested species, reference identity and
  assembly into configuration, audits and receipts.
- Missing provider roles produce an editable source template and a
  `MissingReferenceRolesError` before indexing or FASTQ analysis.

## Batch 3: provider failure classification and stage-2 acceptance

- Ensembl source checks now classify HTTP 429 and 5xx as provider-unavailable
  errors instead of converting them into missing-role plans.
- Added focused tests for AMOUR/SCOOPS-seq coordinate packaging, General
  five-role compilation, provider error classes, manual-template fallback and
  engine refusal before indexing or FASTQ analysis.
- Stage-2 targeted suite: 196 passed across the Ensembl, General, prepared
  role, runtime, auto-build, source-lock and engine runtime contract tests.
- `git diff --check` and `py_compile` passed. Ruff and mypy executables are not
  installed in the available task environment, so they were not run.
- Real official-source downloads, wheel installation and full FASTQ execution
  remain stage-3 work; no large download or complete FASTQ run was started in
  this stage.
