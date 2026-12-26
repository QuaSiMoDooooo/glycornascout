# GlycoRNAScout 0.1.1 Docker and GHCR preflight

Date: 2026-12-26 (Asia/Shanghai)

Status: local image build and runtime acceptance passed; GHCR publication is
pending. No formal Web service, MongoDB, production reference, Python Release,
PyPI/TestPyPI/Bioconda channel, FASTQ run, or reference download was modified
or executed in this stage.

## Published package baseline

The official GitHub Release assets for `v0.1.1` were copied into
`python-package-dist/dist/` and verified against their release receipt. The
historical 0.1.0 files remain under `dist/archive/0.1.0/`.

| Item | Value |
| --- | --- |
| Release | `v0.1.1` |
| Source commit | `19bd7e24d3d215db6e266361413a5a1da710d702` |
| Wheel | `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` |
| Wheel SHA-256 | `2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475` |
| sdist SHA-256 | `53548f28e367528fe5826f55fe7b46c0bf01eaad818865ca6665de1767340e1d` |
| Python requirement | `>=3.11,<3.14` |
| Parent-repository audit commit | `de9af26` (`chore(dist): stage official 0.1.1 artifacts`) |

The earlier installed-wheel scientific receipts belong to source commit
`951fecf5843588644b5786530a401bcc31b376fa`. The `src/` tree and
`environment.yml` are identical between `951fecf` and `19bd7e2`
(`src` tree `5637b3d...`; `environment.yml` `2d7c1d...`). Those receipts remain
scientific evidence for the same runtime tree; the 13 workflows were not
rerun in this Docker stage.

## Image builds

1. `final-build-r5` completed a clean `docker build --no-cache --network host`
   with exit 0 in `12:25.21` (maximum Docker client RSS `51,672 KiB`). The
   source-built wheel matched the official Release SHA-256, and bootstrap
   installed the three tool environments and 31 native tools.
2. `final-build-r6` was cancelled with exit 130 after `9:21.16` because a
   direct PyPI probe measured about 39 KB/s while the allowed local proxy
   measured about 628 KB/s. The log and exit status are retained. No scientific
   execution occurred in that attempt.
3. `final-build-r6b` reran with the existing local proxy build arguments and
   reused the already verified heavy BuildKit layers. It completed in `16.19`
   and changed only the validation-helper COPY layer and the generated
   inventory layer.

The final local image is:

```text
glycornascout:0.1.1-local-20261226-r6b
sha256:df7cf0eb50857c9da52f42cb620fadfbde94d1c2597df069d588527ad6297dd3
5,904,235,444 bytes
```

It runs as `uid=10001(glycornascout) gid=10001`, uses Ubuntu 24.04.3 with
glibc 2.39 and Python 3.12.3 in `/opt/glycornascout-venv`, and has entrypoint
`glycornascout` with default command `--help`. OCI labels bind the v0.1.1
version, release source commit, and official wheel digest.

## Runtime acceptance

All following commands exited 0 against the final local image:

- `--help`, `catalog --json`, `doctor --json`, and an identity check returning
  `uid=10001(glycornascout) gid=10001`.
- `verify_installed_wheel.py`: 1,043 installed files matched the official
  wheel; no mismatches, unexpected members, or forbidden CISBP-RNA assets.
  Metadata matched for `Name`, `Version=0.1.1`, and
  `Requires-Python=<3.14,>=3.11`.
- `verify_container.py`: 13 catalog workflows, 13 API workflows, 13 reference
  plans, 39 example candidates, 39 evidence rows, and annotations JSON.
  Comparison with the earlier official-venv baseline returned
  `equal=true` and `differences=[]`.
- `catalog --json` includes `General Pipeline`. `doctor --json` returned 41
  checks and no required-environment failure.
- `container_inventory.py` reported `bootstrap.status=succeeded`, three Conda
  environments (`primary`, `rt_stop_bowtie2`, `salmon`), 31 native tools,
  42 Python distributions, 135 system packages, and 1,290 materialized runtime
  files.
- Inventory flags: `package_cisbp_assets_present=false`,
  `conda_environment_has_cisbp_package=false`,
  `cisbp_or_motif_library_present=false`, and
  `reference_database_present=false`.

The longest validation command took `5.95 s`; maximum recorded Docker client
RSS was `26,960 KiB`. The clean build grew Docker images from about 41.87 GB
to 47.7 GB and build cache from 28.98 GB to 35.08 GB. These activities stayed
well inside the agreed resource limits.

## Repository validation

- `ruff check` and `ruff format --check` passed for the new Docker helpers and
  the container contract tests.
- `tests/test_container_distribution.py`: 4 passed.
- `tests/test_docs_i18n.py` and `tests/test_docs_public_contract.py`: 42
  passed.
- `tests/test_release_workflows.py`: 52 passed.
- `mkdocs build --strict`: exit 0.
- `verify-docs-i18n.py`: 37 English and Chinese pages, 5,852 internal links.
- `verify-versioned-docs.py`: `dev`, `0.1.1`, `latest`, English and Chinese.

Machine-readable evidence is stored beside this file in
`ghcr-image-preflight-v0.1.1-20261226.json`. Raw build logs, validation logs,
the official release asset copy, and runtime inventory are under
`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-docker-assets-20261226/`.

## Pending before publication

- The container workflow has been statically tested but has not run in GitHub
  Actions.
- No image has been pushed to GHCR, and no public pull/digest verification has
  occurred.
- External CISBP-RNA libraries and reference databases were not mounted or
  downloaded into the image; they remain user-supplied cache content.
