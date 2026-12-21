# Reference auto-build

Auto-build resolves original database sources, verifies their identity and
records every download before native compilation. The workflow registry,
source contracts and compilers are shipped in the wheel; no Web or pipeline
checkout is required.

## Support boundary

All twelve workflows have an executable planning path for each of the seven
registered core species:

| Species | Core assembly |
| --- | --- |
| human | GRCh38 |
| mouse | GRCm39 |
| rat | GRCr8 |
| zebrafish | GRCz11 |
| fruit-fly | BDGP6 |
| yeast | R64 |
| Arabidopsis | TAIR10 |

That is 84 workflow/species plan combinations. A plan is not a claim that every
upstream service is permanently available. Execution additionally requires a
successful source download, a complete compiled bundle and the native tools
reported by `doctor`.

For `GlycoRNA RT-stop mapping` with `human`, core source builds select the
fixed human RT-stop method contract. The public reference ZIP records that
contract and includes `repeat-segments.tsv` and `trna-sequences.tsv`, retaining
the 19 Repeat representatives with their 393 nt spacer layout and the 354
mature tRNA members with post-CCA identity rules. Other workflows and
non-human species do not select this human-specific schema.

For non-core species:

- Surface-FISHseq, MERR HRP-seq, AMOUR, SCOOPS-seq and GalNAz-ONT glycoRNA
  profiling can resolve official Ensembl metadata and source URLs;
- other workflows require a complete explicit source YAML or a prepared-role
  YAML that declares every workflow source role.

## Web-staged prepared references

```yaml
reference:
  mode: prepared
```

Use one of the seven registered core species. The package reads the frozen
workflow registry bundled in the wheel, but it does not bundle the external
reference payloads themselves. This mode is available only inside a deployment
where the original Web application has already staged the matching reference.
The packaged runtime rejects it in a clean third-party environment with an
actionable error and directs the caller to `auto-build` or a local `custom`
root/bundle.

## Custom reference source

Use `root` for a directory that still contains exactly the selected workflow's
source-only role files and `web-reference.json`:

```yaml
reference:
  mode: custom
  root: /path/to/ready-reference
  assembly: GRCh38-custom
```

Use `bundle` for a reference or source ZIP that must be unpacked and
materialized during execution. `zip` is an input alias for `bundle`:

```yaml
reference:
  mode: custom
  bundle: /path/to/reference.zip
  assembly: GRCh38-custom
```

Provide exactly one of `root` and `bundle`/`zip`. Replace the documented
placeholder path with an existing local path before running the command.
The directory or ZIP follows the selected workflow source-only contract. Do not
pass a build result directory containing `built/` indexes,
`validated-reference.json`, downloaded intermediates, or extra files as `root`.
Pass the generated `public-reference.zip` from Auto Build through `bundle`, or
repack only the required roles as a source-only root.

## Plan and execution phases

`glycornascout reference` is a pure planning command by default:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq
```

It writes only `config.json` and `effective.json` under `<out>/plan`, or under
`--plan-dir`. Planning does not discover the native runtime, access the network,
write a source template, download files, unpack a ZIP or build an index.

`--write-template`, `--download` and `--build` enter the execution phase.
`--write-template` writes the resolved source template to the given path;
relative paths are resolved from the current working directory. `--dry-run`
keeps the pure planning behavior and cannot be combined with any action flag.
`--download` and `--build` are mutually exclusive; `--build` includes the
required source downloads.

### Offline planning and build

Use `--offline` for an air-gapped rebuild:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --build \
  --offline
```

Offline mode:

- disables remote species resolution;
- requires `--spec` or a regular `<out>/auto-build.yml`;
- accepts only a source cache whose origin identity and observed checksum still
  match the plan;
- never falls back to an online request after a cache miss.

If the source plan has not been written, create it during an online preparation
step:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --write-template auto-build.yml
```

The explicit equivalent is:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --spec /path/to/reference-sources.yml \
  --build \
  --offline
```

`allow_network: false` in a typed analysis model is the same contract exposed
as `allow_network=False` in `GlycoRNAScout.reference_build()`.

### Reuse a source cache from another directory

After the first successful download, Auto Build writes:

- `auto-build.yml`: the editable source plan;
- `auto-build.lock.yml`: observed SHA-256 values for every downloaded file;
- `source/`: the downloaded files and their `.source.json` provenance records;
- `source-download.json`: the role-to-file download receipt.

To reuse the cache in another task directory, preserve the relative layout and
copy all four items:

```bash
mkdir -p /path/to/reused-reference
cp /path/to/first/auto-build.yml /path/to/reused-reference/
cp /path/to/first/auto-build.lock.yml /path/to/reused-reference/
cp /path/to/first/source-download.json /path/to/reused-reference/
cp -a /path/to/first/source /path/to/reused-reference/

glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reused-reference \
  --spec /path/to/reused-reference/auto-build.yml \
  --build \
  --offline
```

The source lock is validated against the workflow, normalized species slug,
assembly and complete source-ID set. Every cached file must match both its
provenance record and the locked SHA-256. A missing lock, missing provenance,
extra source or changed byte stops before network access or native compilation.
The new build directory receives its own `source-download.json`,
`reference-build.json` and `public-reference.zip`; it never rewrites the source
directory being reused.

For rPAL-seq this is the supported way to move the validated RNAcentral page
archive between hosts. The seven public snapshots remain available under the
`assets/reference-snapshots/` Pages asset path, and the package still verifies
the archive member set and every page checksum after copying.

## Auto-build

Auto-build is the self-contained third-party path:

```yaml
reference:
  mode: auto-build
  auto_build:
    output_dir: /path/to/generated-reference
    spec_file: /path/to/reference-sources.yml
    allow_network: true
    execute: true
```

The first online build has substantial download, temporary-disk and compile
costs. With a complete cache for the same workflow, species, provider release
and source roles, `allow_network: false` reuses that cache. A cache miss stops
before any species-resolution or source-download HTTP request.

## Source plan

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --write-template auto-build.yml
```

The command writes every known role, URL, filename and missing reason.

For a registered core species, execute the native source compiler directly:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --build
```

This downloads the declared original sources and writes a task-ready
`public-reference.zip`. Rfam family roles are planned as their complete
accession-specific file set. RNAcentral page queries are expanded to all pages
before compilation. The downloaded role map and source receipt remain under the
auto-build output directory.

For rPAL-seq, the automatic RNAcentral query requests the same annotation
fields as the WebServer. A cold build downloads a versioned, immutable gzip
snapshot from the project's GitHub Pages site rather than querying the mutable
EBI pages. The package verifies the archive size and SHA-256 before decoding
it, then checks its schema, species, page count, record count, unique IDs and
every canonical page checksum. A malformed archive, wrong species, page-count
mismatch, record-count mismatch or checksum mismatch stops before compilation.
`allow_network: false` reuses only a cache that has passed the same validation;
a missing or invalid cache fails closed without an HTTP request.

The first verified non-core Ensembl download also writes
`auto-build.lock.yml`. Keep that lock with the copied `auto-build.yml` and
`source/` tree. An empty cache can then be rebuilt from the release-pinned
Ensembl URLs with the observed SHA-256 values, and an upstream replacement at
the same URL and release is rejected before compilation.

An explicit YAML assembly must match the selected core source contract. The
analysis inherits the assembly from its source ZIP; an explicit
`reference.assembly` is checked against the bundle rather than overriding it.
An explicit source list may use `Rfam.fa.gz` for `source__rfam-family-fastas`
and `RNAcentral.json.gz` for `source__rnacentral-metadata-pages`. Use one file
for each combined role, instead of mixing combined and separate originals.
An optional `sha256` pins a single local or URL source, including reused downloads.

## Ensembl-only non-core workflows

The `reference` command can prepare bundles for non-core species. Reference
preparation and scientific workflow acceptance are separate checks: the
selected workflow must consume the roles produced by the compiler, and the
bound assembly must remain explicit. The package never substitutes a core
assembly for a rejected custom profile.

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
  --out /path/to/dog-amour \
  --build
```

An unknown species or missing Ensembl source returns an actionable error. For
cross-database workflows such as GlycoRNA RT-stop mapping, rPAL-seq, Large-EV glycoRNA profiling and VEGF-A165 RNA capture, use an explicit
source YAML.

For offline reuse, pass `--spec <out>/auto-build.yml`. A non-core Ensembl plan
cannot be reconstructed offline without that saved metadata because the
canonical assembly, accession, release and source filenames come from Ensembl.
Keep `auto-build.lock.yml` alongside it. Reloading restores the provider-resolved
scientific name, canonical species key and `builder: ensembl` metadata; the
command fails before download or compilation if `species`, `scientific_name`
and `ensembl_slug` disagree.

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
registered core species. Non-core Surface-FISHseq, MERR HRP-seq, AMOUR,
SCOOPS-seq and GalNAz-ONT glycoRNA profiling use the Ensembl-only compiler.
Other non-core workflows require an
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
| AMOUR, SCOOPS-seq | transcripts, tx2gene, tx2type, rna_coordinates |
| GalNAz-ONT glycoRNA profiling | transcripts, genome, tx2gene |
| SPCgRNA (N-glycoRNA), TnORNA (Tn-type O-glycoRNA) | blast_fasta, blast_metadata, mature, hairpin, rna_coordinates |
| rPAL-seq | transcripts, transcript_family |
| VEGF-A165 RNA capture | transcripts, transcripts_metadata |
| Large-EV glycoRNA profiling | genome, features, feature_map, assembly_report |

`glycornascout reference --write-template` generates the exact role names,
formats and filenames for the selected workflow.

For workflows requiring `rna_coordinates`, supply the sidecar for the complete
selected library. Preserve its reference roles and coordinate systems; when
there is no direct genomic mapping, record the specific reason rather than
inventing a genomic location.

## Integrity

Each downloaded source is written through a temporary file and moved into place
only after a successful response. Source IDs, roles, filenames, URLs, official
release metadata and checksums remain in the auto-build YAML and result
provenance. A missing role, malformed metadata, checksum mismatch or failed
download stops the build before task execution.
