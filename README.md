# GlycoRNAScout

GlycoRNAScout is a Python API and command-line interface for reproducible
glycoRNA, cell-surface RNA and ER-RNA identification. It exposes the twelve
validated workflows used by the GlycoRNAScout Web server and connects selected
RNA or site results to BLAST, RNA secondary-structure comparison, and motif
analysis.

The package drives a pinned native workflow runtime. `glycornascout doctor`
checks that runtime, the unified reference registry and required external
programs are available before an analysis starts.

## Install

```bash
pip install glycornascout
glycornascout doctor
```

For a source checkout:

```bash
pip install -e ".[dev,docs,workflows]"
pytest
```

## Quick start

Create an analysis file:

```yaml
schema_version: 1
workflow: cell24
species: mouse
reference:
  mode: prepared
samples:
  - sample_id: pMN_Input
    condition: Input
    cohort: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    cohort: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /data/results/pmn
threads: 32
```

Run it:

```bash
glycornascout identify --config analysis.yml
```

Call the same workflow from Python:

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout("/path/to/GlycoRNA_webserver")
result = client.identify(load_analysis_config("analysis.yml"))
print(result.candidates)
print(result.report)
```

## Workflows

`glycornascout catalog` lists one site-level workflow and eleven RNA-level
workflows. The catalog includes the source publication, dataset accession,
biological object, library strategy, native analysis and evidence unit.

```bash
glycornascout catalog --route site
glycornascout catalog --route rna --json
```

## Tools

Select a sequence from a completed result:

```bash
glycornascout tool \
  --result /data/results/pmn \
  --rna-id URS0001BC57AD_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

The same selector feeds BLAST and secondary-structure comparison:

```bash
glycornascout tool \
  --result /data/results/pmn \
  --rna-name "RNA one" \
  --secondary-structure \
  --query query.fa \
  --out structure-result
```

Site-level motif analysis accepts a sequences FASTA and a site design TSV:

```bash
glycornascout tool \
  --motif \
  --workflow cell21 \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --out motif-result
```

## Documentation

Build the documentation locally:

```bash
pip install -e ".[docs]"
mkdocs serve
```

The site includes workflow selection guidance, CLI and Python API references,
YAML schemas, output fields, tutorials, and release instructions. English is
served from the version root, Chinese is available under `/zh/`, and the
language switch preserves the current page.

Completed analyses also write a self-contained `report.html` with candidate,
evidence and RNA-type summaries.

## Distribution

- PyPI: wheel and source distribution built with Hatchling.
- Conda/Bioconda: recipe under `recipes/`.
- Container: `Dockerfile`.
- Documentation: bilingual MkDocs Material with versioned deployments through `mike`.
- CI: GitHub Actions for tests, documentation, build checks and Trusted Publishing.

## Citation

Use `CITATION.cff`. Cite the source publication for the workflow used in an
analysis and include the generated `glycornascout-run.json` with the result.

## License

MIT. See `LICENSE`.
