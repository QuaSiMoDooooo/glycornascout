# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- Use the current WebServer workflow names in the documentation, examples,
  CLI and Python API. Analysis and reference configurations require the public
  name reported by `glycornascout catalog`.

### Added

- Group-aware analysis inputs with uneven library counts, technical-run lists,
  and compatibility for the legacy `cohort` and `template_role` fields.
- RNA type selection for registered workflows and species, with the complete
  WGA glycoRNA profiling count and multiple-testing background retained.
- Native WebServer execution with group-scoped fan-out, result merging,
  GlycoRNA RT-stop mapping post-processing, rPAL dependency verification, and downstream result
  sections.
- Current public workflow names and GlycoRNA RT-stop mapping example parameters in the package
  catalog, examples, reports, and bilingual reference pages.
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
- Public result tables, group-aware candidate selection and WGA glycoRNA profiling reference
  sequence selection. GlycoRNA RT-stop mapping motif analysis reads both grouped and historical
  native archives.
- BLAST, secondary-structure and motif tool adapters.
- One-stop GlycoRNA RT-stop mapping motif analysis through `identify --mode site --motif` and
  the `AnalysisConfig.motif` Python API field.
- Compatibility for MEME AME text output when the installed version omits its
  documented table header.
- Task-bound GlycoRNA RT-stop mapping site evidence export to oriented Motif FASTA and TSV inputs.
- Frozen workflow parameter and sample-role reference generation.
- Self-contained HTML result reports with candidate and RNA-type summaries.
- Reference-aware WGA glycoRNA profiling acceptance that recomputes Fisher/BH statistics and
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
