# GlycoRNAScout Auto-build end-to-end evaluation

This project evaluates the installed `glycornascout` wheel through public
entry points on four workflows and species that require independent reference
preparation:

- human GlycoRNA RT-stop mapping with the GSE136967 H9 runs;
- canine General Pipeline abundance detection with `SRR3659971`;
- chicken General Pipeline abundance detection with `SRR10868942`;
- bat MERR HRP-seq missing-source recovery with NCBI RefSeq and a real
  `Eptesicus fuscus` technical read subset.

The evaluation follows the sequential stages under `main/`. Concise commands,
inputs, source identities, outcomes, resources and limitations are retained in
Git. Downloaded references, indexes, environments and full analysis outputs
live in the ignored `scratch` mapping to the dedicated tank directory created
for this task. The mapping and scratch tree are removed after the concise
receipts are committed.

See `docs/auto-build-e2e-evaluation-design.md` for the frozen scenarios,
source probes, acceptance rules and resource budget.

Stage 1 baseline records are under `main/01-baseline/`. Stage 2 auto-build
contract implementation and acceptance are under `main/02-auto-build-contract/`;
the accepted contract is summarized in
`main/02-auto-build-contract/result/stage2-summary.md`.

Stage 3 installed-wheel execution records are under
`main/03-end-to-end-execution/`. They cover complete dog and chicken General
Pipeline abundance runs from Ensembl Auto-build, the human H9 four-run
RT-stop run from the round's verified official source cache, and the bat
MERR HRP-seq missing-role recovery using NCBI RefSeq and a real paired
technical subset. The summary, result-consumption receipt, whole-reference
coordinate audit and bat source traceability receipt are stored in that
stage's `result/` directory. A supplemental AMOUR coordinate-handoff receipt
records the real chicken subset's `k=31` length incompatibility, the local
official-source receipt fix in `531f2dc`, and a deterministic synthetic
technical positive that verifies the installed-wheel `rna_coordinates`
annotation path. Large inputs, references, indexes, environments and
execution outputs remain in the ignored `scratch` mapping and are removed
after the concise receipts are committed.

Stage 4 HTTP recovery records are under `main/04-http-recovery/`. The first
installed-wheel cold start retained an Rfam partial file and strong ETag
before failing on reconnect timeouts. A second process resumed that transfer
from the confirmed offset and completed all 13 release-pinned sources with
matching byte counts and SHA-256 values. The final candidate wheel then reused
all 13 verified cache entries with `--download --offline` in 33.87 seconds and
compiled the Human reference offline in 19:02.03 with maximum RSS 1,844,140 KiB.
`result/http-recovery-summary.json` records the receipts, retry events, final
terminal attempt states, build hashes and whole-library comparison against the
accepted Human reference. `result/http-recovery-summary.md` summarizes the
same evidence without the large scratch artifacts.

## Stage 5 fixed method source verification

Stage 5 records are under `main/05-fixed-method-source/`. They document the
Human RT-stop fixed method-source contract after the independent server
reproduced `Fixed method source is unavailable: dfam-human-consensus`.
The code fix in `1e025b8` keeps the three small viral-filter FASTA files
bundled, downloads Dfam 4.0 only through an explicit `--download` or `--build`
step, and makes `--offline` fail before compilation and before any network
request when that verified cache entry is missing.

The installed candidate wheel reused all 13 official workflow sources
(`2,492,069,288` B, every checksum matched), fetched the 30,902,108-byte Dfam
file, and compiled the Human GRCh38.p14 reference offline. The whole-reference
audit matched all 16 role hashes and the accepted whole-library metrics. The
subsequent synthetic identify smoke staged the reference, built task-local
indexes and quantified all four samples, then stopped at
`Zero source RPM denominator: human/H9/Input/trna/+` because the first
synthetic tRNA reads were multi-mapping. A statically checked replacement
fixture was not executed to avoid another full index build; the smoke is
recorded as blocked by synthetic signal design, not as a package or Dfam build
failure. `result/human-dfam-method-source.md` and `.json` contain the full
commands, resource use, source identities and cleanup boundary.
