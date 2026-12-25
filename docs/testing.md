# Testing

## Unit tests

```bash
pytest
```

Coverage includes:

- 13 public workflows, 12 native adapters, and 84 core combinations;
- YAML schema and design rules;
- species aliases and explicit auto-build plans;
- runtime layout validation;
- result selection and FASTA export;
- CLI catalog behavior.

## Quality checks

```bash
ruff check .
ruff format --check .
mypy --strict src
mkdocs build --strict
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist
```

## Versioned documentation

Build and inspect a temporary versioned site without pushing:

```bash
python scripts/verify-versioned-docs.py
```

The check uses a temporary Git repository, builds `0.1.1` with a `latest` copy
alias, sets `latest` as the default, and verifies the English and Chinese pages
exist under both paths. The local check never pushes a branch.

Mike maintains the `dev` and current `0.1.1` version data on `gh-pages`; the
stable transaction removes retired public numeric versions such as `0.1.0`
from the Pages tree and version index while preserving their Git history.
The workflows export those exact files into `.pages-artifact` and deploy them
with `actions/upload-pages-artifact` and `actions/deploy-pages`. Development
updates only rebuild `dev`; the alias repair selects the newest stable semantic
release for `latest`.

The tag workflow runs the same shared wheel gate before publishing a GitHub
Release. Stable documentation and `latest` update only after that Release job
succeeds for the exact tag commit. Release publication has its own
`contents: write` permission; build and wheel-gate jobs remain read-only, and no
job calls PyPI or TestPyPI.

```bash
python scripts/export-pages-site.py --branch gh-pages --output .pages-artifact
```

Acceptance verifies `versions.json` lists each release, `latest` has exactly one
stable owner, both languages remain inside the selected release channel, and
the official Pages deployment starts only after strict documentation and wheel
contract checks pass.

## Bilingual documentation

`mkdocs-static-i18n` builds English pages at the version root and Chinese pages
under `/zh/` with separate search indexes:

```bash
mkdocs build --strict
test -f site/index.html
test -f site/zh/index.html
test -f site/search/search_index.json
test -f site/zh/search/search_index.json
```

Acceptance covers navigation labels, the language switch on every page, both
search indexes, and the `dev`, `0.1.1` and `latest` Mike paths.

## Native contract tests

The package must cover:

- parameter binding for all twelve workflows;
- sample-role and condition contracts;
- reference role inventories for 12 × 7 combinations;
- tool request/result compatibility;
- auto-build source-template generation.

## Web authority parity

Run both contract layers:

```bash
PYTHONPATH=src python scripts/validate-cross-runtime-receipt.py
PYTHONPATH=src python scripts/export-web-contract-snapshot.py --check
PYTHONPATH=src python scripts/check-web-authority-contract.py
```

The receipt gate covers three isolated executions: WGA glycoRNA profiling
identification from sealed native counts, GlycoRNA RT-stop mapping inference
through both edgeR and the exact fallback, and complete AME/FIMO/STREME Motif
analysis. Numeric text may differ only within an absolute tolerance of `1e-15`
and relative tolerance of `1e-12`; every tolerated difference is recorded. The
RNA case starts from native counts, and the RT-stop and Motif inputs are
deterministic synthetic fixtures.

When an authorized Web source checkout is mounted in the job, regenerate its
contract and compare it without changing any package file:

```bash
PYTHONPATH=src python scripts/verify-current-web-authority.py \
  --root /path/to/GlycoRNA_webserver
```

Tests mutate the Web authority baseline one field at a time and require a
failure path that names the drifted workflow, parameter, source, result field
or tool contract. The checked scope includes all 12 workflows, the public
parameter projection, all 84 workflow/species reference plans, database release
and assembly identities, result schema, coordinate basis, measure units and the
Motif downstream contract. A package snapshot self-check and cross-repository
parity check remain separate results.
The current-checkout gate reports the exact Web commit and every drifted field;
it does not claim production cutover. The separately frozen cross-runtime
receipt verifies the three representative scientific cases; it does not cover
all 84 workflow/species planning combinations or production Web activation.

## Release artifact receipt

The reusable wheel gate verifies the wheel and sdist on Python 3.11, 3.12, and
3.13, then uploads the same bytes as `verified-dist` together with a receipt
bound to version `0.1.1`, Python `>=3.11,<3.14`, the source commit, sizes, and
SHA-256 values:

```bash
python scripts/verify-release-artifacts.py \
  --dist dist \
  --write-receipt release-receipt/release-receipt.json \
  --source-commit "$(git rev-parse HEAD)"
```

The `publish-release` job downloads only the sealed artifacts and receipt,
rejects tags other than `v0.1.1`, and verifies the bytes before preparing the
GitHub Release asset directory. `scripts/prepare-github-release.py` adds the
checksum manifest, versioned receipt, and rendered release notes:

```bash
python scripts/check-release-distribution.py --mode staging
python scripts/prepare-github-release.py \
  --dist verified-dist \
  --receipt release-receipt/release-receipt.json \
  --tag v0.1.1 \
  --source-commit "$(git rev-parse HEAD)" \
  --output release-assets
```

The distribution gate records CISBP-RNA 2.00 as an external component whose
redistribution is forbidden and rejects official tables, PWMs, archives or
legacy motif payloads in the candidate source tree, distribution artifacts
and rendered documentation site. Publish mode also fails while any component
remains `blocked`. `publish-github-release.py` also runs this gate itself
before any `git` or `gh` call, so invoking the helper directly cannot bypass
workflow admission. The helper creates a draft for the exact tag, verifies
every remote asset by SHA-256, and sets the draft public only after the full
asset set matches. A later run reuses an identical published release; a
changed asset fails without overwrite.

Stable documentation runs only after the GitHub Release job succeeds. The Pages
transaction no longer receives or embeds distribution files. A development
transaction strictly checks rebuilt `dev` pages while preserving inherited
stable channels. A stable transaction strictly checks `0.1.1` and `latest`
and succeeds only when the public version index contains exactly `dev`,
`0.1.1`, and `latest`; retired numeric versions such as `0.1.0` are removed
while inherited `dev` remains present. Every required channel entry must
remain present. Updated channels must use GitHub Releases guidance and contain
no retired Pages wheel or PyPI route before the single non-force `git push`.
Re-running identical content is idempotent. If publication succeeds and Pages
fails, rerun the same tag workflow or failed documentation job: the release job
reuses the verified public assets and the Pages transaction retries.

## Full FASTQ acceptance

Two complete representative runs are required:

- GlycoRNA RT-stop mapping human: site-level identification and annotation;
- WGA glycoRNA profiling mouse PMN Input/WGA: RNA-level identification and annotation.

Each run compares its candidates, evidence, statistics, source annotations and
count units with the accepted Web baseline.

Run from a saved accepted job while the configured output location has enough
space:

```bash
PYTHONPATH=src python scripts/validate-identify-configuration.py \
  --runtime /path/to/GlycoRNA_webserver \
  --job /path/to/saved-wga-result \
  --out /path/to/new-wga-glycorna-run \
  --threads 32 \
  --validate-fastq \
  --execute
```

Compare the package tables with the saved baseline:

```bash
python scripts/compare-e2e-result.py \
  --package-result /path/to/new-wga-glycorna-run/task \
  --baseline-job /path/to/saved-wga-result \
  --wga-glycorna-unified-reference \
  --output /path/to/comparison.json
```

The WGA glycoRNA profiling mode verifies that sequence-level purified/Input counts and
selection decisions are identical, then independently recomputes RPM, fold,
right-tail Fisher p-values, within-comparison BH and enrichment decisions from
each run's own all-mapped denominators. It also verifies that each public
candidate table equals the non-Genome set from its selected reference, checks
evidence key closure, retained baseline identities and annotation completeness,
and reports every Genome sequence reclassified by the unified reference.
Reference-specific mapped denominators and the statistics derived from them
may therefore differ while the same native algorithm is retained. Annotation
names and types may differ only through this explicit reference-aware path;
ordinary comparisons remain strict row equality checks.

The paper-version PMN baseline contains 1,618 displayed candidates and 3,244
native candidates. The unified reference may classify additional exact
sequences outside Genome, so those historical counts are audit facts rather
than constants for every reference release.

The independent Fisher/BH recomputation uses NumPy and SciPy from the
`workflows` optional dependency.

For the unified GlycoRNA RT-stop mapping reference, run the source-site and annotation-expansion
audit:

```bash
python scripts/compare-e2e-result.py \
  --package-result /path/to/new-rt-stop-mapping-run/task \
  --baseline-job /path/to/saved-rt-stop-result \
  --rt-stop-mapping-unified-reference \
  --output /path/to/comparison.json
```

This mode retains the paper candidate count as historical context while
auditing the selected unified reference. It checks RT-stop source-site counts,
assignment totals, coordinate entities, stable RNA IDs, projected loci,
annotation evidence, public candidates and public evidence as one closed
contract. Every public candidate ID is reconstructed from its projection and
entity key, and every candidate/evidence field is compared with the native
annotation evidence.

## One-stop motif acceptance

Run the GlycoRNA RT-stop mapping result path with `AnalysisConfig.motif` or:

```bash
glycornascout identify \
  --config rt-stop-mapping.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame
```

Acceptance verifies positive/control window generation, task reference
provenance, tool request construction, native AME/FIMO/STREME execution and
`analysis/motif/motif-result.json`. The package also normalizes MEME AME text
output to its documented 17-column header before the native parser consumes it.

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
- all twelve prepared-role link manifests and one real non-core
  `prepared-role` build;
- unresolved species with an actionable YAML template;
- missing source role;
- wrong checksum or format;
- multi-file roles.
