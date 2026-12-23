# GlycoRNAScout 0.1.1 GitHub-first release preflight

Recorded: `2026-12-23T12:41:30+08:00`

## Frozen source and artifacts

- Candidate version: `0.1.1`
- Frozen source commit:
  `92d13cc1cf0f43633ca2c545020f2635ced64f00`
- Build workspace (ignored):
  `tmp/cisbp-rna-011-preflight-20261223-1`

The build came from a clean `git archive` of the frozen commit. It created an
sdist, unpacked that sdist, and built the wheel from the unpacked sdist:

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` | 5,866,475 | `9933f5ddf28422d9a15522b4c9b9c86e5461e69cb3fd99727e87c395af9dde26` |
| `glycornascout-0.1.1.tar.gz` | 16,926,705 | `4817fbe2f882e61548da6680b60d938466d8cf481692763b80ec260739c5395a` |

`twine check` passed for both artifacts. The generated receipt binds those
bytes, version `0.1.1`, Python `>=3.11,<3.14`, and source commit
`92d13cc1cf0f43633ca2c545020f2635ced64f00`; its SHA-256 is
`65e68674f1aaf78bbcc9ac05b7c1ac2aa75237a748c6b1c11f84d932244c534a`.

The wheel installs into an isolated environment outside the source tree.
With `PYTHONPATH` unset, it reports version and CLI version `0.1.1` and
imports from the isolated environment's `site-packages`. The installed
catalog has 13 public workflows, including `General Pipeline`; the native
adapter boundary remains 12 workflows across 7 core species, or 84 native
workflow/species pairs. The wheel and sdist include `LICENSE` and
`THIRD_PARTY_NOTICES.md`.

## Distribution authorization

`contracts/release-distribution.json` version `0.1.1` records two components:

1. `wga-collapse-fastq`: approved, with the two bound file digests retained.
2. `cisbp-rna-2.00-motif-resources`: external, redistribution forbidden,
   with the prior blocked review retained as historical evidence.

The package, source snapshot, wheel, sdist, and rendered site are checked by
`scripts/check-release-distribution.py`. Both staging and publish-mode checks
exited 0 against the frozen source, distribution outputs, and strict-built
site:

```text
checked 2 distribution components in publish mode; blocked=none;
external=cisbp-rna-2.00-motif-resources
```

The scanner rejects the former archive, CISBP-style official table/PWM
filenames, extracted `pwms/` paths, official ZIP names, packaged MEME files,
and packaged Motif library JSON files. The candidate tree, wheel, sdist, and
site contain none of them. The release helper executes this gate before any
GitHub CLI mutation, so a caller cannot bypass workflow checks by directly
invoking the helper.

## Installed-wheel Motif evaluation

The verified local official CISBP-RNA 2.00 merged ZIP was used without any
network download. On-demand preparation reports 639 metadata motif IDs, 40
empty PWM entries, and 599 valid matrices. Those 599 `source_id` values match
the historical bundled Human library exactly: intersection 599, additions 0,
removals 0, and zero differences across RBP name, D/I evidence, source type,
and full matrix values (554 direct, 45 inferred).

The installed wheel executed the existing small site-level fixture with
AME/FIMO (exit 0, 599 FIMO records), executed RNA-level FIMO (exit 0, 599
records), executed STREME-only from an empty library cache (exit 0, 5 STREME
records), and selected an explicit legacy resource directory over the
prepared cache. Missing, corrupted, and wrong-species libraries failed before
analysis output with actionable errors; repairing a corrupted copy did not
modify the separate valid cache.

Detailed evidence is in
`audit-receipts/cisbp-rna-2.00-motif-library-20261223.md` and its JSON
companion. No FASTQ, reference build, CISBP-RNA download, or production Web action
was performed.

## Documentation and local gates

- `ruff check src tests scripts` and `ruff format --check src tests scripts`:
  passed; 122 files formatted.
- `mypy --strict src`: passed for 37 source files.
- Targeted affected test suite: 533 collected tests, exit 0. It covers the
  Motif library parser and cache, site/RNA tool paths, runtime/doctor,
  CLI/API, bilingual docs, release workflow, Pages migration, and
  distribution gates.
- `mkdocs build --strict`: passed.
- `scripts/verify-docs-i18n.py`: verified 36 bilingual pages and 5,597
  internal links.
- `scripts/verify-versioned-docs.py`: verified `dev`, `0.1.1`, and `latest`
  routes in English and Chinese.
- `git diff --check`: passed.
- Source/artifact/site distribution checks: passed in staging and publish
  modes.

The installed-wheel Motif smoke initially asserted that the entire `--out`
directory would be absent after missing-library rejection. The CLI's normal
plan-first contract created only `<out>/.plan/config.json` and
`effective.json`. Re-running with an independent `--plan-dir` confirmed that
no analysis output was created; the receipt records both facts.

## Local tag and release boundary

The historical local annotated tag `v0.1.0` remains untouched:

```text
tag object:   fa5cadfd167745e3a4db9d6a49597c61694f4af7
peeled commit 1447525eb9f41a528f4aa2060ecca3be20557af8
```

There is no local `v0.1.1` tag. The previous preflight recorded that remote
`v0.1.0` was absent; that old tag is not a release input and must not be
pushed, amended, or used with `git push --tags`. The candidate `0.1.1` remains
local and unannounced until a separate remote publication authorization.

No push, tag creation, GitHub Release or draft, Pages deployment,
PyPI/TestPyPI action, formal Web change, MongoDB/reference/raw-data change, or
FASTQ run occurred.

## Minimum next release sequence

1. Review and push the implementation commit and this receipt commit without
   force, after confirming remote `main` has no divergent reviewed changes.
2. Confirm the active remote workflow has no automatic PyPI/TestPyPI upload
   path, and that all release gates still use the verified 0.1.1 source.
3. With explicit remote-release authorization, create `v0.1.1` at the exact
   verified source commit `92d13cc1cf0f43633ca2c545020f2635ced64f00`. Do not
   push unrelated local tags or use `git push --tags`.
4. Let the tag workflow verify the complete draft asset set and receipt
   before public release; publish the GitHub Release without replacing
   mismatched assets.
5. Deploy the stable Pages transaction only after the Release is public;
   confirm `0.1.1` and `latest` resolve to this release while inherited `dev`
   and historical `0.1.0` pages remain available.
6. Download the public Release wheel into a fresh environment, verify its
   SHA-256, install it, and repeat the installed import/catalog smoke.

The exact source/artifact/site checks are already complete; remote Release
identity and public download remain pending until that explicit step.
