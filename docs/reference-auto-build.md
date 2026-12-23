# Reference auto-build

Auto-build resolves original database sources, verifies their identity and
records every download before native compilation. The workflow registry,
source contracts and compilers are shipped in the wheel; no Web or pipeline
checkout is required.

## Support boundary

`glycornascout catalog` exposes 13 public workflows: twelve literature
workflows backed by native templates and General Pipeline. The twelve
literature workflows each have an executable planning path for the seven
registered core species, giving 84 native workflow/species reference
combinations:

| Species | Core assembly |
| --- | --- |
| human | GRCh38 |
| mouse | GRCm39 |
| rat | GRCr8 |
| zebrafish | GRCz11 |
| fruit-fly | BDGP6 |
| yeast | R64 |
| Arabidopsis | TAIR10 |

General Pipeline adds custom and auto-build references for non-core species;
its prepared mode remains limited to the seven registered core species.
Execution requires a successful source download, a complete compiled bundle
and the native tools reported by `doctor`.

For `GlycoRNA RT-stop mapping` with `human`, core source builds select the
fixed human RT-stop method contract. The public reference ZIP records that
contract and includes `repeat-segments.tsv` and `trna-sequences.tsv`, retaining
the 19 Repeat representatives with their 393 nt spacer layout and the 354
mature tRNA members with post-CCA identity rules. Other workflows and
non-human species do not select this human-specific schema.

For non-core species:

- General Pipeline, Surface-FISHseq, MERR HRP-seq, AMOUR, SCOOPS-seq and
  GalNAz-ONT glycoRNA profiling can resolve official Ensembl metadata and
  source URLs;
- other workflows require a complete explicit source YAML or a prepared-role
  YAML that declares every workflow source role.

## Validated reference paths

The installed wheel was exercised through normal public entry points with
release-pinned official files:

| Workflow | Species | Official sources | Compiled reference and annotation | Acceptance scope |
| --- | --- | --- | --- | --- |
| GlycoRNA RT-stop mapping | `Homo sapiens` | Ensembl genome and GTF; RNAcentral sequences, BED and mappings; NCBI assembly report; miRBase; GtRNAdb; RefSeq; Rfam | Genome, annotation, fixed Repeat panel, 393 nt spacer layout, mature tRNA panel and direct projection windows | Complete H9 four-run execution from 13 verified official source files through local-source YAML; separate installed-wheel HTTP cold start completed all 13 sources across two processes, and the final wheel reused that cache offline to compile the reference |
| General Pipeline | `Canis lupus familiaris`, `Gallus gallus` | Ensembl release 116 genome, GTF, cDNA and ncRNA | Transcripts, transcript family, RNA metadata, whole-library `rna_coordinates` and `rna_catalog` | Complete single-end abundance runs and direct genomic annotation |
| MERR HRP-seq | `Eptesicus fuscus` | NCBI RefSeq `GCF_027574615.1` genome FASTA and GTF | Genome and annotation with matching sequence IDs | Automatic missing-role response, manual RefSeq completion and a real paired technical execution |

The Human build accepts the same release-pinned official files through the
online downloader or an explicit local-source YAML. An earlier stage-3
installed-wheel HTTP cold start stopped during the RNAcentral human sequences
download after five consecutive connection failures (`peer closed connection
without sending complete message body`), before reference compilation,
indexing or FASTQ analysis. The H9 four-run FASTQ execution then supplied the 13
verified official files through an explicit local-source YAML with
`allow_network: false`; the normal `identify` entry validated those files,
compiled and bound the reference, and produced 11,927 public RT-stop site
candidates across 10 RNA types. A separate installed-wheel HTTP recovery
evaluation started from an empty cache, completed the 13-source download across
two processes, resumed the interrupted human RNAcentral FASTA automatically,
and reused all 13 verified sources offline in the final wheel to compile
GRCh38.p14. The exact counts and timings are under
[Installed-wheel HTTP recovery evidence](#installed-wheel-http-recovery-evidence);
the HTTP recovery did not rerun FASTQ analysis.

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

For human `GlycoRNA RT-stop mapping`, the compiler also requires fixed method
sources. Three small viral-filter FASTA files are bundled. Dfam 4.0
`Dfam-curated_only-1.embl.gz` (`30,902,108` bytes, SHA-256
`d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`) is fetched
on demand by `--download` or `--build` and cached separately from the editable
13-source plan. `--offline` succeeds only when every fixed method source is
bundled or present in this cache; a missing file raises `ReferenceError` before
compilation and before any network request. The persistent method-source cache
is `GLYCORNASCOUT_METHOD_SOURCE_CACHE` when set, otherwise
`$GLYCORNASCOUT_HOME/runtime/method-reference-sources`,
`$XDG_CACHE_HOME/glycornascout/runtime/method-reference-sources`, or
`~/.cache/glycornascout/runtime/method-reference-sources`.

`allow_network: false` in a typed analysis model is the same contract exposed
as `allow_network=False` in `GlycoRNAScout.reference_build()`.

### Resumable HTTP downloads

The shared HTTP downloader keeps incomplete bytes and validation metadata in a
persistent source cache outside the task output directory. The cache location
is `GLYCORNASCOUT_DOWNLOAD_CACHE` when set, otherwise
`$GLYCORNASCOUT_HOME/source-download-cache`,
`$XDG_CACHE_HOME/glycornascout/source-download-cache`, or
`~/.cache/glycornascout/source-download-cache`.

Each source file uses a per-file lock, a `.part` file and a `.part.json` state
file keyed by source identity, role, URL, filename and expected SHA-256. The
key does not include the output directory. A verified complete download remains
in this cache, so if a later source fails and the task output transaction rolls
back, retrying the same plan can restore the earlier verified source without a
network request. `allow_network: false` also accepts only complete verified
cache entries. A complete cached file with a pinned SHA-256 is verified and
reused even when the origin supplied no ETag; incomplete bytes require a
strong ETag before any range request.

Connection resets, read timeouts, HTTP 408, 425, 429, 500, 502, 503 and 504 are
retried with bounded exponential backoff, jitter and `Retry-After` support.
Defaults allow 64 total attempts, stop after 5 consecutive attempts without
byte progress, and enforce a 6-hour per-file elapsed limit with a 120-second
read timeout. The initial request establishes the strong ETag and total length.
Resume requests use a bounded 64 MiB single-connection byte range with
`If-Range`, and progress is checkpointed every 16 MiB. A `206` response must
match the requested offset, finite range, total length, strong ETag,
`Content-Range`, `Content-Length` and identity encoding. A changed object,
missing strong validator, ignored range or invalid range restarts safely from
zero. Each chunk is checked against both the current range segment and the
total before it is written.

HTTP 4xx errors other than retryable statuses fail immediately. Transport
failures retain the partial state and report the retry diagnostics. Final byte
length and the locked SHA-256 are verified before the verified file and its
provenance record are published atomically. A checksum mismatch discards the
partial file and never reaches compilation.

### Installed-wheel HTTP recovery evidence

A candidate installed wheel started Human Auto-build with an empty source cache,
no prepared reference and no local-source YAML, using the built-in resolver and
downloader. The human RNAcentral FASTA transfer was interrupted and resumed
automatically from confirmed byte offsets with bounded `Range` requests, then
matched its pinned SHA-256.

The first process exited 1 after `1:08:46` when Rfam reconnects repeatedly
timed out during the TLS handshake. It had validated 8 of the 13 sources, and
Rfam retained `5,559,683` of `324,064,825` bytes with its strong ETag. A second
process reused the same output directory and persistent cache. Seven of the
eight previously verified sources required no network transfer; the
`80,454`-byte NCBI assembly report had no ETag and was requested again in that
process. It completed all 13 release-pinned official sources, totalling
`2,492,069,288` bytes, with every observed SHA-256 matching the pinned
baseline (exit 0, `20:10.19`).

A narrow final-wheel change wrote terminal attempt fields before saving the
verified cache state. After the task `source/` directory was removed, that
wheel ran the same source plan with `--download --offline`; all 13 verified
sources were reused without network access and all final attempts succeeded.
`reference --build --offline` compiled GRCh38.p14 in `19:02.03` with exit 0 and
maximum RSS `1,844,140 KiB`; all 16 reference-role digests matched the accepted
Human baseline. This was a separate offline verification, not a second full
download and not a rerun of the earlier H9 FASTQ analysis.

The earlier receipt is retained at its original scope. Current package
contracts make the Dfam 4.0 fixed method source explicit: an air-gapped host
must seed it through online `--download` or an already verified method-source
cache. `--offline` fails clearly when that entry is absent and never downloads
it implicitly.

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
| General Pipeline | genome, GTF, cDNA, ncRNA | transcripts, transcript_family, rna_metadata, rna_coordinates, rna_catalog |
| AMOUR | genome, GTF, cDNA, ncRNA | transcripts, tx2gene, tx2type, rna_coordinates |
| SCOOPS-seq | genome, GTF, cDNA, ncRNA | transcripts, tx2gene, tx2type, rna_coordinates |
| GalNAz-ONT glycoRNA profiling | genome, GTF, cDNA, ncRNA | genome, transcripts, tx2gene |

The resolver records the official scientific name, assembly, assembly
accession, Ensembl release and taxonomy ID in the plan. Compilation uses that
metadata directly; it is never inferred from an FTP filename. General Pipeline
builds all five source roles from the same release and assembly, including the
whole-library `rna_coordinates` sidecar consumed by result annotations and
exports.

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
database file, the build stops with the requested workflow, species and missing
roles in the error. For an executable General Pipeline or MERR HRP-seq
`identify` task, the package writes an editable `auto-build.yml` under the
auto-build output directory before indexing or FASTQ analysis.

The native compiler bridge uses the frozen source contract for the seven
registered core species. Non-core Surface-FISHseq, MERR HRP-seq, AMOUR,
SCOOPS-seq, GalNAz-ONT glycoRNA profiling and General Pipeline use the
Ensembl-only compiler. Other non-core workflows require an explicit source
specification and their complete workflow-specific compiler.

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
The repository examples are:

- [`examples/auto-build.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build.yml)
  for a core species;
- [`examples/auto-build-ensembl-non-core.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build-ensembl-non-core.yml)
  for a non-core Ensembl species;
- [`examples/auto-build-prepared-role.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build-prepared-role.yml)
  for workflow-specific files supplied as standard roles;
- [`examples/source-only-reference-zip.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/source-only-reference-zip.yml)
  for reusing an Auto Build source-only ZIP.

## Prepared-role explicit links

When a cross-database workflow cannot resolve a non-core species
automatically, provide the complete final source roles through an explicit
`provider: prepared-role` YAML. This path supports all thirteen public
workflows and uses the same source-only manifest and native index builder as a
custom ZIP.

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
| General Pipeline | transcripts, transcript_family, rna_metadata, rna_coordinates, rna_catalog |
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

## Workflow roles, files and coordinates

Inspect the exact contract for one workflow before assembling manual files:

```bash
glycornascout reference \
  --workflow "General Pipeline" \
  --species "Canis lupus familiaris" \
  --out references/dog-general-auto \
  --write-template auto-build.yml
```

The generated `auto-build.yml` lists every required `source_id`, `role`,
standard filename, format, provider, release and assembly field for that
workflow. Keep `source_id` stable and match the declared `role` and `format`.
The package rejects a missing or extra role before compilation.

The assembly identity must agree across the source YAML, genome FASTA, GTF or
RNA annotation and coordinate sidecar. The package does not infer a different
assembly from a filename or substitute a core assembly when a custom assembly
conflicts. FASTA record identifiers must connect to the matching annotation
and coordinate rows. For General Pipeline, the complete library must agree
across `transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates`
and `rna_catalog`. For MERR HRP-seq, genome FASTA sequence IDs must match the
GTF sequence IDs.

Genomic coordinates use 0-based half-open `[start, end)` intervals and retain
the sequence ID and strand. RNA-reference coordinates remain distinct from
genomic coordinates. `rna_coordinates` covers the complete selected reference
library, not only genes that appear in a sample. A record without a direct
source mapping keeps its explicit coordinate system and missing-location
reason; the package does not create a genomic position by sequence similarity.

Missing species metadata or source roles raise
`SpeciesResolutionError`, `MissingReferenceRolesError`,
`ReferenceProviderUnavailableError` or `ReferenceAssemblyConflictError` with
the selected workflow, species, assembly when known, missing roles and a
recovery action. These failures stop before indexing or FASTQ analysis.

## Reuse a source-only ZIP

Auto Build writes a source-only ZIP whose manifest binds workflow, species,
assembly, roles and checksums. Pass that ZIP through `reference.mode: custom`
and `reference.bundle`:

```yaml
schema_version: 1
workflow: General Pipeline
species: Canis lupus familiaris
reference:
  mode: custom
  bundle: "references/dog-general-auto/General Pipeline-custom-reference.zip"
  assembly: ROS_Cfam_1.0
quantification_mode: abundance_detection
read_layout: single_end
preprocessing_preset: none
execution_version: cutadapt-em-v2
samples:
  - sample_id: SRR3659971
    condition: input
    group: dog
    replicate: "1"
    fastq1: /data/SRR3659971.fastq.gz
output_dir: results/dog-general
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

Run it and reopen the annotations and candidate table through public commands:

```bash
glycornascout identify --config dog-general.yml
glycornascout export --result results/dog-general --kind annotations --out dog-annotations.json
glycornascout export --result results/dog-general --kind candidates --out dog-candidates.tsv
```

The complete analysis example is
[`examples/source-only-reference-zip.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/source-only-reference-zip.yml).
The same result is available in Python through `GlycoRNAScout().results(...)`,
`annotations()`, `distribution()` and `export_table()`.

## Installed-wheel examples

These examples run from an installed wheel and use public entry points. Replace
`/data/...` with local FASTQ paths.

### Human RT-stop mapping from official sources

```yaml
schema_version: 1
workflow: GlycoRNA RT-stop mapping
species: human
reference:
  mode: auto-build
  auto_build:
    output_dir: references/human-rt-stop-auto
    allow_network: true
    execute: true
samples:
  - sample_id: SRR10075168
    condition: Input
    group: H9
    replicate: "1"
    template_role: SRR10075168
    fastq1: /data/GSE136967/SRR10075168.fastq.gz
  - sample_id: SRR10075169
    condition: Input
    group: H9
    replicate: "2"
    template_role: SRR10075169
    fastq1: /data/GSE136967/SRR10075169.fastq.gz
  - sample_id: SRR10075170
    condition: Enriched
    group: H9
    replicate: "1"
    template_role: SRR10075170
    fastq1: /data/GSE136967/SRR10075170.fastq.gz
  - sample_id: SRR10075171
    condition: Enriched
    group: H9
    replicate: "2"
    template_role: SRR10075171
    fastq1: /data/GSE136967/SRR10075171.fastq.gz
parameters:
  log2fc_strict_threshold: 1
  mapq: 30
output_dir: results/human-h9
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config human-rt-stop.yml
```

The task downloads the release-pinned Ensembl, RNAcentral, NCBI, miRBase,
GtRNAdb, RefSeq and Rfam sources into the auto-build directory, compiles the
human RT-stop method contract and then starts FASTQ analysis. The public
reference contains the fixed Repeat panel, 393 nt spacer layout,
`repeat_segments.tsv`, mature tRNA sequences and post-CCA identity rules.

The installed-wheel evaluation separates two evidence paths. The four-run H9
FASTQ analysis used the explicit local-source YAML described below and produced
11,927 public RT-stop site candidates. The built-in HTTP download path was
evaluated separately: its first process exited during Rfam TLS retries, a second
process completed all 13 sources from the same persistent cache, and the final
wheel reused those sources offline to compile GRCh38.p14.
[Installed-wheel HTTP recovery evidence](#installed-wheel-http-recovery-evidence)
records the exact counts and timings; FASTQ analysis was not rerun for the HTTP
recovery.

For recovery, keep the 13 verified official files obtained from the same
release-pinned sources and write them into an explicit source YAML: in the
`sources` list, set `provider: local` and `local_source: /path/to/downloaded/file`
for each role, retain its release-pinned `sha256` and original `urls` as
provenance, and set `reference.auto_build.spec_file` to that YAML with
`allow_network: false`. In this offline recovery mode, `local_source` must
point to an already downloaded file; remote URLs are provenance records, or
download inputs only when network access is enabled or a validated cache
already exists. The normal `identify` entry then validates the local files,
compiles and binds the human reference, and completes FASTQ analysis. In the
verified recovery run this path completed all four H9 runs and produced
11,927 public RT-stop site candidates across 10 RNA types. The local-source
YAML remains a supported offline recovery path and does not replace the
compiler.

### Dog General Pipeline from Ensembl

```yaml
schema_version: 1
workflow: General Pipeline
species: Canis lupus familiaris
reference:
  mode: auto-build
  auto_build:
    output_dir: references/dog-general-auto
    allow_network: true
    execute: true
quantification_mode: abundance_detection
read_layout: single_end
preprocessing_preset: custom
preprocessing:
  version: 1
  cutadapt:
    umi:
      source: none
    passes:
      - name: Trim Illumina small RNA 3 prime adapter
        adapters:
          - read: read1
            end: three_prime
            sequence: TGGAATTCTCGGGTGCCAAGG
            anchored: false
        error_rate: 0.1
        minimum_overlap: 8
        minimum_length:
          read1: 15
execution_version: cutadapt-em-v2
samples:
  - sample_id: SRR3659971
    condition: input
    group: dog
    replicate: "1"
    fastq1: /data/SRR3659971.fastq.gz
parameters:
  alignment_mode: end_to_end
  alignment_sensitivity: custom
  score_min: L,0,-0.6
  align_d: 15
  align_r: 2
  seed_mismatches: 0
  seed_length: 22
  seed_interval: S,1,1.15
  align_strand: forward
  max_alignments: 10
  alignment_seed: 0
  mapq: 0
  em_max_iterations: 30
  em_tolerance: 0.001
  em_weight_mode: AS
  em_beta: 0.1
  em_per_read_delta_as: 2
  em_per_read_top_k: 0
output_dir: results/dog-general
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config dog-general.yml
glycornascout export --result results/dog-general --kind annotations --out dog-annotations.json
glycornascout export --result results/dog-general --kind candidates --out dog-candidates.tsv
```

The task resolves `Canis lupus familiaris` through Ensembl, builds the five
General source roles and runs abundance detection. Replace the species with
`Gallus gallus` for chicken; the resolver records the matching assembly,
accession and release automatically. The explicit `end_to_end` and
`score_min` settings above were used for short small-RNA libraries while the
General default remains unchanged. `preprocessing_preset: none` is the normal
General default; select `rpal-compatible` or `custom` explicitly when the
library metadata calls for trimming or UMI handling.

### Bat MERR HRP-seq after a missing-role response

First run normal Auto-build with `Eptesicus fuscus`. When Ensembl does not list
the species, the task stops before indexing and writes an editable
`auto-build.yml` with `genome` and `gtf` roles. Fill those roles with the
same-assembly NCBI RefSeq genome FASTA and GTF:

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Eptesicus fuscus
assembly: GCF_027574615.1
assembly_accession: GCF_027574615.1
release: GCF_027574615.1-RS_2023_03
taxonomy_id: 29078
builder: prepared-role
provider: prepared-role
scientific_name: Eptesicus fuscus
species_label: Eptesicus fuscus
sources:
  - source_id: genome
    role: source__genome
    name: GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    format: FASTA.GZ
    urls:
      - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    destination: source/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    filenames:
      - GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    provider: NCBI RefSeq
    database: NCBI RefSeq
    release: GCF_027574615.1-RS_2023_03
    assembly: DD_ASM_mEF_20220401
    accession: GCF_027574615.1
  - source_id: gtf
    role: source__gtf
    name: GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    format: GTF.GZ
    urls:
      - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    destination: source/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    filenames:
      - GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    provider: NCBI RefSeq
    database: NCBI RefSeq
    release: GCF_027574615.1-RS_2023_03
    assembly: DD_ASM_mEF_20220401
    accession: GCF_027574615.1
```

Save that specification as `/path/to/reference-sources.yml`, point a normal
identify task at it and run:

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Eptesicus fuscus
reference:
  mode: auto-build
  auto_build:
    output_dir: references/bat-merr-auto
    spec_file: /path/to/reference-sources.yml
    allow_network: true
    execute: true
samples:
  - sample_id: SRR36489423
    condition: control_enriched
    group: bat_technical
    replicate: "1"
    template_role: SRR23851077
    fastq1: /data/SRR36489423_1.fastq.gz
    fastq2: /data/SRR36489423_2.fastq.gz
  - sample_id: SRR36489430
    condition: label_enriched
    group: bat_technical
    replicate: "1"
    template_role: SRR23851074
    fastq1: /data/SRR36489430_1.fastq.gz
    fastq2: /data/SRR36489430_2.fastq.gz
output_dir: results/bat-merr
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config bat-merr.yml
glycornascout export --result results/bat-merr --kind annotations --out bat-annotations.json
```

The package verifies assembly, FASTA/GTF sequence-ID connection and source
checksums before compiling the reference. The same `prepared-role` format can
be supplied as local files by replacing each URL with a local path. Use a
source-only ZIP when moving an already validated set of standard role files to
another machine.

## Integrity

Each downloaded source is staged in the persistent source cache, resumed with
bounded validated ranges when interrupted, checked against its locked byte
length and SHA-256, and published into place only after verification. Source
IDs, roles, filenames, URLs, official release metadata, checksums and download
attempt diagnostics remain in the auto-build YAML and result provenance. A
missing role, malformed metadata, checksum mismatch or failed download stops
the build before task execution.
