# Public documentation third-party review follow-up

Date: 2026-12-25 (Asia/Shanghai)

Baseline: local and remote `main` at
`cf9233fc984b57657504989519c63873e4682ae1`; worktree clean before this pass.
This review changes user-facing documentation only.

## Baseline corrections

- The deployed `dev` quick-start pages already contained the installed-wheel
  verification flow. The frozen `latest` channel remains `0.1.1`; no deployment
  failure or version-route change is involved.
- Chinese source pages use the `*.zh.md` suffix structure. The generated public
  route `/dev/zh/...` is intentional; `docs/zh/...` is not a source path.

## File decisions

| File | Change | Removed, merged, or retained content |
| --- | --- | --- |
| `README.md` | Lead the FASTQ path with the purpose of Auto-build; explain result paths and source-only bundles. | Merged duplicate installation wording; retained the verified WGA example, release link, platform requirements, and resource-scale pointer. |
| `docs/quickstart.md`, `docs/quickstart.zh.md` | Start explicitly from an installed wheel; merge the repeated installation opening; explain that `reference --build` creates a source-only `public-reference.zip` for `reference.mode: custom` and `bundle:`; state that analysis prepares tool indices. | Removed repeated setup prose; kept every existing compatibility anchor and the recorded WGA resource case unchanged. |
| `docs/python-api.md`, `docs/python-api.zh.md` | Put common user tasks first; add one CLI-to-API table with CLI section links; explain that `print(result.candidates)` prints a path while `repository.candidates()` returns rows; keep export, migration, motif, bootstrap, and offline recovery conditions; move development-facing classes to the generated API reference at the bottom. | Removed repeated `AutoBuildManager` validation and SHA-256 implementation detail from the main user path; retained every public `:::` entry and `reference_build(..., action="build")` requirement. |
| `docs/index.md`, `docs/index.zh.md` | Describe Auto-build by the user outcome before the source-only term. | Retained workflow split, release link, export summary, and tool boundary. |
| `docs/installation.md`, `docs/installation.zh.md` | State when to run `bootstrap` and `doctor`; keep commands and recovery visible. | Moved low-frequency environment composition details into a collapsible note; retained platform requirements, release download, checksum verification, offline reuse, runtime cache, and environment variables. |
| `docs/troubleshooting.md`, `docs/troubleshooting.zh.md` | Explain the exact output-conflict error as a different configuration and direct the reader to a new `output_dir`. | Kept the searchable runtime error string and the warning not to edit `config.json` or `effective.json`; did not change runtime text. |
| `docs/workflows/index.md`, `docs/workflows/index.zh.md` | Add one practical entry to sample fields, the minimal YAML, and per-workflow parameters; state that historical SRR roles are examples. | Avoided duplicating YAML across 13 workflow pages and avoided promising a universal library count. |
| `docs/architecture.md`, `docs/architecture.zh.md` | Record that CLI and Python API call the same operations, `AnalysisResult` returns paths, and `ResultRepository` reads public records. | Kept `RuntimePaths`, `AutoBuildManager`, and direct tool classes as development-facing extension points. |

## Review disposition

- **Adopted:** installed-wheel starting point, conceptual Auto-build wording,
  source-only ZIP versus prepared indices, accurate result-path examples,
  one CLI/API table, workflow-to-parameters entry, and configuration-focused
  conflict guidance.
- **Already present:** shared sample fields and minimal YAML in the generated
  parameters page; historical SRR role tables; release download and checksum
  steps; offline and interrupted-download recovery; searchable troubleshooting
  error text.
- **Not changed:** runtime error strings, scientific parameters, workflow
  behavior, public URLs, release assets, tags, stable routes, or Pages version
  logic. No per-workflow YAML duplication or new compatibility abstraction was
  added.

## Validation

- `PYTHONPATH=src python -m mkdocs build --strict` -> exit 0.
- `PYTHONPATH=src python scripts/verify-docs-i18n.py --site site --docs docs`
  -> exit 0; 36 English/Chinese pages and 5,706 internal links verified.
- `PYTHONPATH=src python scripts/verify-versioned-docs.py --site site` -> exit 0;
  `dev`, `0.1.1`, and `latest` verified in English and Chinese.
- `PYTHONPATH=src python -m pytest -q -o addopts= tests/test_docs_i18n.py
  tests/test_docs_public_contract.py tests/test_docs_cli_parity.py` -> exit 0;
  339 passed.
- Rendered-page assertions -> exit 0; English and Chinese quick-start anchors,
  Python API table and path explanation, workflow-to-parameters links,
  installation details, and troubleshooting wording were present.
- `git diff --check` -> exit 0.

No FASTQ, reference download, Auto-build, wheel gate, tag, Release, PyPI,
TestPyPI, Bioconda, stable Pages, formal Web, database, or production reference
was run or modified.
