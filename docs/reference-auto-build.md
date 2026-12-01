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
  --workflow merr \
  --species human \
  --out /data/references/human-merr \
  --write-template auto-build.yml
```

The command writes every known role, URL, filename and missing reason.

For a registered core species, execute the native source compiler directly:

```bash
glycornascout reference \
  --workflow merr \
  --species human \
  --out /data/references/human-merr \
  --build
```

This downloads the declared original sources and writes a task-ready
`native-reference.zip`. Rfam family roles are planned as their complete
accession-specific file set. RNAcentral page queries are expanded to all pages
before compilation. The downloaded role map and source receipt remain under the
auto-build output directory.

## Species resolution

The resolver recognizes:

- common names;
- scientific names;
- core assembly aliases such as `GRCh38`, `GRCm39`, `GRCz11`, `R64` and
  `TAIR10`;
- explicit provider links in YAML.

When an automatic lookup cannot identify a species or a workflow-specific
database file, the generated YAML records the exact role that needs a URL.

The native compiler bridge is activated for the seven registered core species.
A non-core species can use explicit provider links to create the source plan;
native task binding requires a package-specific general compiler or a
previously built custom ZIP.

## Integrity

Each downloaded source is written through a temporary file and moved into place
only after a successful response. Source IDs, roles, filenames, URLs and
checksums remain in the auto-build YAML and result provenance.
