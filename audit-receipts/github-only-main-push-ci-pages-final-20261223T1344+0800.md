# Final main-push, CI, and GitHub Pages receipt

- Recorded: `2026-12-23T13:44:01+08:00`
- Repository: `QuaSiMoDooooo/glycornascout`
- Branch: `main`
- Worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package branch: `codex/glycornascout-web-sync-stage2-20261217`
- Release artifact source commit: `8030210c49c3f453c7c7b8074c7d023e5e9d61f6`

## Pushed commits

The GitHub-only preparation reached remote `main` through three ordinary,
non-force fast-forward pushes:

1. `aa332fb60f63164810cc8b2b5b5f0fe1c7603463`
2. `46e87d21e69654dd75e7004e048ec1938c1c4edd`
3. `72247af8e418fe64b2f677089d57f9a01d84924b` (this receipt's record commit)

The final command was `git push origin HEAD:main`. Remote `main` advanced
`46e87d2..72247af` without divergence or history rewriting.

No tag was pushed. Local annotated tag `v0.1.0`
(`fa5cadfd167745e3a4db9d6a49597c61694f4af7`, peeled to
`1447525eb9f41a528f4aa2060ecca3be20557af8`) remains unchanged.

## Workflow results

- CI #33, run `51258008409`: **success**.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51258008409
  All jobs passed: lint/type/docs, Python 3.11-3.13 tests, build
  distributions, and Python 3.11-3.13 release-candidate gates.
- Documentation #33, run `51258008313`: **success**.
  https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51258008313
  Strict build, bilingual and versioned checks, distribution checks, artifact
  upload, and GitHub Pages deployment all passed.

## Pages and publication state

Documentation #33 deployed `gh-pages`
`71292ab6e9d4bcd06e2b653dbb8263697907133f`. Its `versions.json` contains
`dev` and the historical `0.1.0` channel with alias `latest`.

Live checks:

- English `dev` installation: HTTP 200, 49,677 bytes, GitHub Releases and
  0.1.1 guidance present, no retired archive links.
- Chinese `dev/zh` installation: HTTP 200, 48,557 bytes, GitHub Releases and
  0.1.1 guidance present, no retired archive links.
- Inherited `0.1.0` and `latest` installation pages: HTTP 200, 47,737 bytes
  each, unchanged historical release content.

GitHub Releases API returned `[]`; remote matching `v0.1*` tag refs returned
`[]`. PyPI, TestPyPI, and Bioconda package endpoints returned HTTP 404. No
publication, tag push, formal Web update, database change, reference change,
FASTQ run, or download occurred.

## Local verification

- `mkdocs build --strict`: passed.
- `scripts/verify-docs-i18n.py` with `PYTHONPATH=src`: 36 English/Chinese pages
  and 5,600 internal links verified.
- `scripts/verify-versioned-docs.py`: passed.
- `scripts/check-release-distribution.py --mode staging --site site`: passed.
- `git diff --check` and git-hygiene candidate audit: passed.

The raw MkDocs `site/` is not a versioned Pages artifact and has no
`versions.json`; the complete Pages transaction gate passed in Documentation
#33.
