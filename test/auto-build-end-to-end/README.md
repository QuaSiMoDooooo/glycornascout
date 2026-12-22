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
