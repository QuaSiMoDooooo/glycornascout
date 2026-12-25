# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

No unreleased changes after the `v0.1.1` release.

## [0.1.1] - 2026-12-23

### Added

- Add `glycornascout motif-library prepare --species <species> --source-dir <path>`
  and `GlycoRNAScout.prepare_motif_library()` for preparing content-addressed
  CISBP-RNA 2.00 libraries from the official merged ZIP or an extracted directory.
- Validate the CISBP-RNA source table, species, nonempty PWM matrices, motif IDs
  and MEME identifiers; publish prepared caches atomically behind a process lock.
- Keep STREME-only motif analysis usable without a motif library, while AME and
  FIMO fail before creating outputs with an actionable missing-library message.

### Changed

- Remove the legacy Bioconda recipe and recipe-update helper so GitHub
  Releases is the only package distribution channel. Installation and release
  documentation no longer present Bioconda, PyPI, or TestPyPI as pending
  publication or installation routes.
- Remove the bundled CISBP-RNA 2.00 archive from wheel, sdist, source snapshots
  and rendered documentation. The distribution contract now classifies
  CISBP-RNA as a forbidden-to-redistribute external resource while retaining
  the earlier blocked review.
- Record prepared or explicit library identity, source digest, content digest
  and manifest digest in Motif task provenance; explicit
  `--motif-resource-dir` remains higher priority than the prepared cache.
- Make package version resolution and GitHub Release artifact verification read
  the package metadata instead of hard-coding a single release version.
- Let development Pages transactions advance without requiring the future
  `0.1.1` stable channel to exist, while stable transactions require and verify
  the matching `0.1.1` and `latest` channels, remove retired public numeric
  versions such as `0.1.0` from the Pages index, and retain Git history.

## [0.1.0] - 2026-12-23

### Changed

- Replace PyPI publication with source-bound GitHub Release assets, a checksum
  manifest, deterministic release notes, and a fail-closed third-party
  distribution decision gate.
- Keep package artifacts out of GitHub Pages and tie stable documentation and
  the `latest` alias to successful publication of the matching GitHub Release.
- Narrow declared Python support to the verified `>=3.11,<3.14` range and
  publish third-party notices with the wheel and sdist.
- Keep GitHub Release drafts private until every expected asset has been
  uploaded, downloaded back and verified by SHA-256; reuse an identical public
  release on retry and fail without overwrite when any asset differs.
- Make Auto Build HTTP source downloads resumable across processes and rolled
  back output transactions through a persistent source cache with bounded
  64 MiB ranges, strong ETag and `If-Range` validation, finite backoff with
  `Retry-After`, and atomic checksum-verified publication.
- Make SCOOPS-seq accept arbitrary nonempty Input and SCOOPS library counts in
  each group at both planning and execution time, share all-library
  median-of-ratios normalization with within-group thresholds, and keep the
  historical eight-library template roles reproducible.
- Freeze isolated Web-to-wheel scientific execution evidence for Cell24
  identification, Cell21 RT-stop inference and complete AME/FIMO/STREME Motif
  analysis. Release gates now bind the checked-in receipt, three worker hashes,
  package scientific payload and bounded numeric tolerances while keeping
  `production_cutover=false`.
- Redact isolated wheel runtime roots from cross-runtime execution receipts so
  temporary virtual-environment paths cannot leak into the public repository.
- Keep Pages transaction staging inside the repository boundary so the secure
  site exporter can validate and materialize CI candidates without weakening
  its path-escape guard.
- Restore non-core Ensembl scientific identity and canonical species keys from
  saved auto-build metadata, reject contradictory `species`,
  `scientific_name` and `ensembl_slug` fields, and preserve `builder=ensembl`
  when CLI or API execution rewrites the reusable source plan.
- Seal the exact wheel and sdist that passed the shared Python 3.11-3.13 gate
  with a source-bound SHA-256 receipt, and reject any release tag other than
  `v0.1.0` before publication.
- Keep Mike as the durable documentation version store while deploying `dev`,
  released versions and `latest` through the official GitHub Pages artifact and
  deployment actions after all strict checks pass.
- Remove stale `github-pages` artifacts from earlier attempts of the same
  workflow run before uploading the current Pages artifact, so an otherwise
  valid deployment can be retried without duplicate-artifact failures.
- Wait until the exact artifact reported by the Pages upload action is visible
  and unique in the current workflow run before invoking deployment, avoiding
  immediate post-upload API races.
- Publish stable documentation from the exact matched GitHub Release workflow
  only after that Release has been verified and published, including retry
  reuse of the same release assets.
- Publish one non-force Pages transaction from a verified Mike site while
  explicitly preserving inherited stable channels during `dev` updates and the
  inherited `dev` channel during stable updates.
- Keep the `latest` documentation alias on the newest stable semantic release,
  use copied aliases in production, and reject canonical or language links
  that escape the selected release channel.
- Publish the seven verified rPAL archive snapshots to immutable root-level
  Pages asset URLs and fail closed if an existing snapshot at the same
  versioned path differs from the checked-in source.
- Require Python 3.11 or newer to match the bundled native runtime's use of
  `hashlib.file_digest`; Python 3.10 is now rejected at installation time.
- Publish the wheel with the PEP 600
  `manylinux_2_39_x86_64` platform tag, reject unsupported hosts before native
  tool execution, and gate release artifacts with `auditwheel`.
- Make clean-install quickstarts build a source reference and consume its
  generated `public-reference.zip`; `reference.mode: prepared` is now
  documented strictly as a Web-staging compatibility path.
- Document that a custom reference `root` must retain the source-only role file
  set; build result directories with indexes or validation receipts must be
  consumed through the generated `public-reference.zip` or repacked.
- Standardize workflow IDs in the CLI, Python API, result exports and reference
  plans. The catalog includes the stable public ID and display name.
- Publish candidate, evidence and annotation projections under `analysis/public/`.
- Seal committed results with a `schema_version: 2` artifact inventory and an
  ordered `Candidate-NNNNNN` contract. Result reads reject staging receipts,
  missing receipt status, path drift, size/checksum or row-count mismatches,
  non-public candidate IDs and annotations that reference unknown candidates.
- Permit an audited schema-1 committed lifecycle only through the explicit
  `legacy-result` compatibility marker, preferring its preserved native result
  files over ambiguous public annotation aliases.
- Apply the same public candidate mapping and evidence redaction when a saved
  native table is exported without eagerly discovering the native runtime.
- Clarify exact candidate versus full-length representative RNA in downstream
  tools and reject options that do not apply to the selected input form.
- Validate the bilingual examples against the CLI and configuration schema in CI.
- Resolve the MkDocs site root before reporting broken internal links, so
  relative invocation paths cannot hide the failing page or link.
- Use the current WebServer workflow names in the documentation, examples,
  CLI and Python API. Analysis and reference configurations require the public
  name reported by `glycornascout catalog`.
- Split task planning and configuration rendering from materialization and native
  execution. `execute: false` now writes only `config.json` and `effective.json`
  for every CLI subcommand and the Python API.
- Make `glycornascout reference` plan-only by default. Downloads, source
  templates and native builds require explicit execution options or
  `GlycoRNAScout.reference_build()`.
- Apply one shared custom-reference contract in configuration validation and
  execution. A ready `root` directory and a source `bundle`/`zip` archive are
  mutually exclusive and both enter the native execution path.
- Reject sample fields and execution-switch combinations that the native design
  cannot consume instead of silently dropping them or failing late in a worker.
- Keep CLI logging configuration, runtime discovery, reference downloads and
  subprocess dispatch behind the execution gate.
- Reject ambiguous reference actions and normalize species consistently across
  analysis and reference planning.
- Reject custom reference roots that contain the task output and validate ZIP
  manifest, member paths and transactional plan-file writes before execution.
- Resolve native tools through manifest-declared Conda environments. Salmon
  1.10.0 now has an isolated prefix so its pinned ICU and zlib requirements no
  longer make the primary MEME/samtools environment unsolvable.
- Report bundled runtime selection paths against the verified wheel
  materialization and retain upstream build paths only as explicit `source_*`
  provenance fields.
- Align the bilingual WGA tutorial receipt with the public species contract:
  normalized core species produce `requested_species: null`.

### Added

- Initial package scaffold.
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
- Official Ensembl auto-build for non-core Surface-FISHseq, MERR HRP-seq, AMOUR,
  SCOOPS-seq and GalNAz-ONT glycoRNA profiling workflows, with explicit assembly
  accession, release and taxonomy provenance.
- Complete prepared-role auto-build fallback for explicit cross-database links
  across all twelve workflows.
- Rfam multi-file, RNAcentral pagination and Surface adapter source resolution.
- Use immutable versioned Pages archives for rPAL RNAcentral metadata cold
  starts, with whole-archive and per-page integrity checks before compilation.
- Disable HTTP transfer compression for source downloads so Range offsets, persisted bytes
  and checksums share one byte representation, with bounded resume and atomic commit.
- Candidate selection and FASTA export from result directories.
- Public result tables, group-aware candidate selection and WGA glycoRNA profiling reference
  sequence selection. GlycoRNA RT-stop mapping motif analysis reads both grouped and historical
  native archives.
- BLAST, secondary-structure and motif tool adapters.
- Site-level and RNA-level motif modes with explicit input-form validation,
  complete-RNA exact deduplication and optional RNA annotation metadata.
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
- Build-time verification now checks every bootstrap recipe and every external
  tool's declared environment inside the built wheel.
- A release metadata gate that blocks tagged publication while repository,
  contact or Conda source placeholders remain.
- MkDocs Material documentation, examples and GitHub Actions workflows.
- English and Chinese documentation with persistent language switching and
  localized Material search.
- An immutable source lock covering 4,346 static source records, 4,227 Rfam
  family files and 275 RNAcentral/rPAL metadata pages.
- A checked-in Web science-contract snapshot with an explicit list of intended
  package adaptations and a fail-closed drift test.
- A versioned Web-authority contract covering all 12 workflows, public
  parameters, 84 workflow/species reference plans, result fields, coordinate
  and measure-unit rules, and downstream tool inputs. Provenance records the
  committed source, reviewed worktree state and patch digest separately from
  production equivalence.
- Real, de-identified WGA candidate, evidence and annotation example outputs in
  the wheel and on the documentation site.
- A reusable release-candidate wheel gate shared by CI and GitHub tag release publication,
  including isolated installation, API/CLI smoke tests and contract tests.
- `dev`, released-version and `latest` documentation channels with bilingual
  canonical-route verification.
