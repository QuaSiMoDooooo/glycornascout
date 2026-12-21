# GlycoRNAScout real-world end-to-end evaluation

This project evaluates the installed `glycornascout` wheel from public entry
points against real FASTQ libraries and frozen source references. Large
generated data live in the task-specific scratch tree linked as `scratch/`;
only scripts, configurations, concise receipts and reports belong in Git.

The `scratch/` symlink is ignored by Git and is removed after the evaluation.
Input FASTQ files and official reference sources are read-only external data.
Each stage records commands, package and tool identities, resource use,
scientific results and failure boundaries under `main/<stage>/`.

Current stages:

1. `01-install-bootstrap`: clean Python 3.12 virtual environment, candidate
   wheel installation, native-tool bootstrap and `doctor`.
2. `02-general-enrichment`: full four-library Mouse General Pipeline
   enrichment with explicit `rpal-compatible` preprocessing.
3. `03-cell21-rtstop`: full eight-run human GlycoRNA RT-stop mapping.
4. `04-wga-cell24`: real two-library WGA Cell24 compatibility execution.
5. `05-general-pe-abundance`: real paired-end poly(A) mock General Pipeline
   abundance engineering execution.
6. `06-result-consumption`: fresh-process reopening, filtering, category
   summaries, table and artifact export of all four completed scenarios.
7. `07-failure-boundaries`: isolated rejection checks for missing paired mate,
   changed plan inputs/references, repeated committed directory and missing
   tools.
8. `08-motif-downstream`: H9 site-window Motif analysis from the completed
   human RT-stop result after the repeat-segment resolution fix.

The consolidated evaluation report is in
`docs/real-world-end-to-end-evaluation.md`, with a cleanup receipt in
`docs/scratch-cleanup-receipt.json`. The temporary scratch paths recorded in
stage receipts are provenance only after cleanup; reproducible configurations
and concise tables remain in Git.
