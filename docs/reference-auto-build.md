# Reference auto-build

Auto-build resolves original database sources and records every download before
native compilation.

## Prepared references

```yaml
reference:
  mode: prepared
```

Use one of the seven registered core species. The package reads the frozen
registry selected by the Web server.

## Custom reference ZIP

```yaml
reference:
  mode: custom
  bundle: /data/references/workflow-species-reference.zip
  assembly: GRCh38-custom
```

The ZIP follows the selected workflow source-only contract.

## Auto-build

```yaml
reference:
  mode: auto-build
  auto_build:
    output_dir: /data/references/my-species
    spec_file: /data/references/my-species-sources.yml
    allow_network: true
    execute: true
```

## Source plan

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /data/references/human-merr \
  --write-template auto-build.yml
```

The command writes every known role, URL, filename and missing reason.

For a registered core species, execute the native source compiler directly:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /data/references/human-merr \
  --build
```

This downloads the declared original sources and writes a task-ready
`native-reference.zip`. Rfam family roles are planned as their complete
accession-specific file set. RNAcentral page queries are expanded to all pages
before compilation. The downloaded role map and source receipt remain under the
auto-build output directory.

For rPAL-seq, the automatic RNAcentral query requests the same annotation
fields as the WebServer. The complete page set is checked for duplicate IDs,
missing records and changed page checksums. `allow_network: false` can reuse a
verified cache for the same query.

An explicit YAML assembly must match the selected core source contract. The
analysis inherits the assembly from its source ZIP; an explicit
`reference.assembly` is checked against the bundle rather than overriding it.
An explicit source list may use `Rfam.fa.gz` for `source__rfam-family-fastas`
and `RNAcentral.json.gz` for `source__rnacentral-metadata-pages`. Use one file
for each combined role, instead of mixing combined and separate originals.
An optional `sha256` pins a single local or URL source, including reused downloads.

## Ensembl-only non-core workflows

The `reference` command can prepare bundles for non-core species. Submitting
them through `identify` also requires a native runtime that accepts a custom
species profile. The current active WebServer registry accepts the seven core
profiles for execution. The package reports a rejected profile without
substituting a core assembly.

The following workflows can resolve a non-core scientific name or Ensembl
species slug automatically:

| Workflow | Ensembl sources | Compiled roles |
| --- | --- | --- |
| Surface-FISHseq | genome, GTF | genome, annotation, adapter |
| MERR HRP-seq | genome, GTF | genome, annotation |
| AMOUR | genome, GTF, cDNA, ncRNA | transcripts, tx2gene, tx2type |
| SCOOPS-seq | genome, GTF, cDNA, ncRNA | transcripts, tx2gene, tx2type |
| GalNAz-ONT glycoRNA profiling | genome, GTF, cDNA, ncRNA | genome, transcripts, tx2gene |

The resolver records the official scientific name, assembly, assembly
accession, Ensembl release and taxonomy ID in the plan. Compilation uses that
metadata directly; it is never inferred from an FTP filename.

```bash
glycornascout reference \
  --workflow "AMOUR" \
  --species "Canis lupus familiaris" \
  --out /data/references/dog-amour \
  --build
```

An unknown species or missing Ensembl source returns an actionable error. For
cross-database workflows such as GlycoRNA RT-stop mapping, rPAL-seq, Large-EV glycoRNA profiling and VEGF-A165 RNA capture, use an explicit
source YAML.

## Species resolution

The resolver recognizes:

- common names;
- scientific names;
- core assembly aliases such as `GRCh38`, `GRCm39`, `GRCz11`, `R64` and
  `TAIR10`;
- explicit provider links in YAML.

When an automatic lookup cannot identify a species or a workflow-specific
database file, the build stops with the requested species or source role in the
error. The generated YAML records any unresolved role that needs a URL.

The native compiler bridge uses the frozen source contract for the seven
registered core species. Non-core `surface`, `merr`, AMOUR, SCOOPS-seq and
`ont` tasks use the Ensembl-only compiler. Other non-core workflows require an
explicit source specification and their complete workflow-specific compiler.

## Explicit source YAML

An explicit specification must repeat the selected workflow and declare every
source role. Ensembl-only builds must include the scientific identity fields:

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Canis lupus familiaris
assembly: ROS_Cfam_1.0
assembly_accession: GCA_014441545.1
release: 116
taxonomy_id: 9615
provider: Ensembl
sources:
  - source_id: genome
    role: source__genome
    name: Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz
    format: FASTA.GZ
    urls:
      - https://ftp.ensembl.org/pub/release-116/fasta/canis_lupus_familiaris/dna/Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz
  - source_id: gtf
    role: source__gtf
    name: Canis_lupus_familiaris.ROS_Cfam_1.0.116.gtf.gz
    format: GTF.GZ
    urls:
      - https://ftp.ensembl.org/pub/release-116/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.ROS_Cfam_1.0.116.gtf.gz
```

`glycornascout reference --write-template` preserves resolved URLs, roles and
metadata for review. `--spec` validates explicit links before any download.
Runnable core and non-core examples are provided in
`examples/auto-build.yml` and `examples/auto-build-ensembl-non-core.yml`.

## Prepared-role explicit links

When a cross-database workflow cannot resolve a non-core species
automatically, provide the complete final source roles through an explicit
`provider: prepared-role` YAML. This path supports all twelve workflows and
uses the same source-only manifest and native index builder as a custom ZIP.

```yaml
schema_version: 1
workflow: rPAL-seq
species: Canis lupus familiaris
assembly: ROS_Cfam_1.0
provider: prepared-role
sources:
  - source_id: transcripts
    role: source__transcripts
    name: transcripts.fa.gz
    format: FASTA
    urls:
      - https://example.org/transcripts.fa.gz
    destination: source/transcripts.fa.gz
  - source_id: transcript_family
    role: source__transcript_family
    name: transcript-family.csv
    format: CSV
    urls:
      - https://example.org/transcript-family.csv
    destination: source/transcript-family.csv
```

The package validates role completeness before download, records each role and
checksum in the generated manifest, and writes `<workflow>-custom-reference.zip`.
`examples/auto-build-prepared-role.yml` is a starting template.

| Workflow | Required prepared roles |
| --- | --- |
| GlycoRNA RT-stop mapping | repeat_fasta, trna_fasta, genome, annotation, metadata, compatible_annotation, reference_loci |
| WGA glycoRNA profiling | adapters_fasta, ncrna_fasta, genome |
| Surface-FISHseq | genome, gtf, adapter |
| MERR HRP-seq | genome, gtf |
| AMOUR, SCOOPS-seq | transcripts, tx2gene, tx2type |
| GalNAz-ONT glycoRNA profiling | transcripts, genome, tx2gene |
| SPCgRNA (N-glycoRNA), TnORNA (Tn-type O-glycoRNA) | blast_fasta, blast_metadata, mature, hairpin |
| rPAL-seq | transcripts, transcript_family |
| VEGF-A165 RNA capture | transcripts, transcripts_metadata |
| Large-EV glycoRNA profiling | genome, features, feature_map, assembly_report |

`glycornascout reference --write-template` generates the exact role names,
formats and filenames for the selected workflow.

## Integrity

Each downloaded source is written through a temporary file and moved into place
only after a successful response. Source IDs, roles, filenames, URLs, official
release metadata and checksums remain in the auto-build YAML and result
provenance. A missing role, malformed metadata, checksum mismatch or failed
download stops the build before task execution.
