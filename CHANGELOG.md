# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Python API and Typer CLI for the twelve validated GlycoRNAScout workflows.
- Typed YAML analysis and reference auto-build schemas.
- Species-alias resolution and source planning for the frozen seven-species contracts.
- Native auto-build ZIP compilation for registered core species.
- Official Ensembl auto-build for non-core `surface`, `merr`, `amour`, `scoops`
  and `ont` workflows, with explicit assembly accession, release and taxonomy
  provenance.
- Complete prepared-role auto-build fallback for explicit cross-database links
  across all twelve workflows.
- Rfam multi-file, RNAcentral pagination and Surface adapter source resolution.
- Candidate selection and FASTA export from result directories.
- BLAST, secondary-structure and motif tool adapters.
- One-stop Cell21 motif analysis through `identify --mode site --motif` and
  the `AnalysisConfig.motif` Python API field.
- Compatibility for MEME AME text output when the installed version omits its
  documented table header.
- Task-bound Cell21 site evidence export to oriented Motif FASTA and TSV inputs.
- Frozen workflow parameter and sample-role reference generation.
- Self-contained HTML result reports with candidate and RNA-type summaries.
- Reference-aware Cell24 acceptance that recomputes Fisher/BH statistics and
  audits unified-reference Genome reclassification.
- Wheel packaging for the Surface adapter, expanded top-level Python API
  exports, actionable CLI errors and source-first container installation.
- A release metadata gate that blocks tagged publication while repository,
  contact or Conda source placeholders remain.
- MkDocs Material documentation, examples and GitHub Actions workflows.
- English and Chinese documentation with persistent language switching and
  localized Material search.

## [0.1.0] - 2026-12-01

### Added

- Initial package scaffold.
