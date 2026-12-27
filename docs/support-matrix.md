# Supported species and sources

## Core species

| Public value | Species name | Registered assembly |
| --- | --- | --- |
| `human` | Homo sapiens | GRCh38 |
| `mouse` | Mus musculus | GRCm39 |
| `rat` | Rattus norvegicus | GRCr8 |
| `zebrafish` | Danio rerio | GRCz11 |
| `fruit-fly` | Drosophila melanogaster | BDGP6 |
| `yeast` | Saccharomyces cerevisiae | R64 |
| `arabidopsis` | Arabidopsis thaliana | TAIR10 |

All thirteen public workflows have a tested planning path for all seven core species,
giving 91 workflow/species plan combinations. Twelve are literature workflow templates
that retain their frozen 84 core combinations; General Pipeline supplies the other
seven combinations.
GlycoRNAScout records the selected assembly and source roles (the expected files,
such as genome, annotation, or transcript sequences) in `auto-build.yml`.

<a id="source-families"></a>
<a id="source-families-by-workflow"></a>

## Required source files by workflow

| Workflow | Route | Required public source roles |
| --- | --- | --- |
| GlycoRNA RT-stop mapping | site | `repeat_fasta`, `trna_fasta`, `genome`, `annotation`, `metadata`, `compatible_annotation`, `reference_loci` |
| Surface-FISHseq | RNA | `genome`, `gtf`, `adapter` |
| MERR HRP-seq | RNA | `genome`, `gtf` |
| SPCgRNA (N-glycoRNA) | RNA | `blast_fasta`, `blast_metadata`, `mature`, `hairpin`, `rna_coordinates` |
| WGA glycoRNA profiling | RNA | `adapters_fasta`, `ncrna_fasta`, `genome` |
| GalNAz-ONT glycoRNA profiling | RNA | `transcripts`, `genome`, `tx2gene` |
| rPAL-seq | RNA | `transcripts`, `transcript_family` |
| General Pipeline | RNA | `transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates`, `rna_catalog` |
| TnORNA (Tn-type O-glycoRNA) | RNA | `blast_fasta`, `blast_metadata`, `mature`, `hairpin`, `rna_coordinates` |
| SCOOPS-seq | RNA | `transcripts`, `tx2gene`, `tx2type`, `rna_coordinates` |
| AMOUR | RNA | `transcripts`, `tx2gene`, `tx2type`, `rna_coordinates` |
| Large-EV glycoRNA profiling | RNA | `genome`, `features`, `feature_map`, `assembly_report` |
| VEGF-A165 RNA capture | RNA | `transcripts`, `transcripts_metadata` |

Each generated Auto Build plan records the exact source ID, filename, format,
database release, assembly, URL and expected checksum. Inspect it with
`glycornascout reference --write-template`, then bind it with `--build`.
Cyclic RNAcentral metadata pages found in rPAL plans use a versioned,
immutable Pages-hosted archive. The package verifies the archive SHA-256,
size, schema, species, page and record counts, unique IDs and every canonical
page checksum.

## Non-core species

Official Ensembl planning is implemented for:

| Workflow | Ensembl source set |
| --- | --- |
| Surface-FISHseq | genome, GTF, packaged adapter |
| MERR HRP-seq | genome, GTF |
| AMOUR | genome, GTF, cDNA, ncRNA |
| SCOOPS-seq | genome, GTF, cDNA, ncRNA |
| GalNAz-ONT glycoRNA profiling | genome, GTF, cDNA, ncRNA |

The plan records the Ensembl species slug, species name, assembly, assembly
accession, release and taxonomy ID. The reference build uses these recorded
provider details.

For other workflows, use a complete explicit source YAML. The
[reference auto-build guide](reference-auto-build.md) lists prepared-role
requirements and examples.

## Version and cache rules

- A plan binds source ID, role, provider, URL, filename and file format.
- Same-named files from different origins are distinct cache entries.
- A checksum mismatch stops the build.
- Partial downloads remain in `.part` files until verification completes.
- Network-disabled mode requires a saved plan and a verified local cache.
- Each source file, built reference, and public workflow ZIP has its own
  checksum in the run records. Files are reused only when their checksums match.
