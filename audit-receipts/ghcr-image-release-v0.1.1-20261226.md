# GlycoRNAScout 0.1.1 GHCR image release

Date: 2026-12-26 (Asia/Shanghai)

Status: published to GHCR and verified through the anonymous registry API and
anonymous Buildx inspect. The complete public Docker pull was interrupted after
9:27.85 with 6 of 16 layers complete.

## Published image

| Item | Value |
| --- | --- |
| Registry | `ghcr.io/quasimodooooo/glycornascout` |
| Tags | `0.1.1`, `latest`, `sha-7fddfe0296b02701ec07c342c9007803c6482f99` |
| OCI image index | `sha256:82d349f93ad6c94c422a3a5310e553c0fc3900ee060fb0f8299fc98a3081eba1` |
| Linux amd64 manifest | `sha256:cbba9efe0430dcb662ff87cab1c7d868b01a6a14d5af22c7193a0c8a4e8498c0` |
| Package version | `0.1.1` |
| Package source commit | `19bd7e24d3d215db6e266361413a5a1da710d702` |
| Image revision label | `7fddfe0296b02701ec07c342c9007803c6482f99` |
| Runtime user | `10001:10001` |
| Entrypoint / CMD | `glycornascout` / `--help` |

The image is based on the official `v0.1.1` wheel
`glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256
`2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475`).
The workflow verified all 1,043 installed package files with no mismatches or
forbidden assets, 13 catalog and API workflows, 13 reference plans, 39 example
candidates and evidence rows, no required doctor failures, and a successful
bootstrap of 31 native tools.

## Workflow runs

The successful publication is
[Container image run 51926175850](https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/51926175850),
run attempt 1, job `160544573526`, at commit `7fddfe0`. All 19 steps succeeded.
It uploaded:

- `container-acceptance-0.1.1` (88,998 B, SHA-256
  `9f32068ee6ae33da69820f9a0444d58242b0bd3b16ef771e8aaad3ed547ea18f`)
- `container-release-0.1.1` (53,281 B, SHA-256
  `d44c107fe694f9e9181f568f380cab752ad88f75152dde1852ac5239c94540bb`)

Run `51924181030`, triggered by the Docker Git tag at `680fc91`, failed in
step 10 because `annotations.json` uses `top_level_keys` instead of `rows`.
Commit `7fddfe0` fixed that summary. Run `51925191543` then passed the image
checks and failed at the final GHCR manifest push with `registry denied`.
After package visibility and repository Actions access were confirmed, the
same workflow at the same commit succeeded in run `51926175850`.

## Commits and tags

The Docker branch `docker/ghcr-image-0.1.1-20261226` contains:

| Commit | Subject |
| --- | --- |
| `7d7f2af032f2ed5849890926fc5e9699f6f21312` | `build(docker): add verified 0.1.1 container runtime` |
| `ed167974089986d3d0caed3bea45e39d56a8a6db` | `ci(container): add verified GHCR publishing workflow` |
| `37933c2ffab6b7e66d72ad81f9cde787235aca3a` | `docs(docker): document container and GHCR usage` |
| `680fc9143270a8bb29acba98070f4958efa93427` | `docs(audit): record docker preflight acceptance` |
| `7fddfe0296b02701ec07c342c9007803c6482f99` | `fix(container): summarize structured exports in workflow` |

The Docker Git tag `docker-v0.1.1` remains the annotated tag object
`42933ea779025a35289eed90c1d0dc2e954ca3e3` pointing to `680fc91`. The
published images bind `7fddfe0` as their image revision. The Python `v0.1.1`
tag object `6fd5c0958d3f5886799fcf2500b7af0149796ef3` remains unchanged.

## Public registry verification

Anonymous requests confirmed that the public tag list is exactly `0.1.1`,
`latest`, and `sha-7fddfe0296b02701ec07c342c9007803c6482f99`. Manifest HEAD
requests for all three returned HTTP 200 and the same OCI index digest.
`docker buildx imagetools inspect ghcr.io/quasimodooooo/glycornascout:0.1.1`
with an empty `DOCKER_CONFIG` also exited 0 and returned the linux/amd64 manifest
`sha256:cbba9efe0430dcb662ff87cab1c7d868b01a6a14d5af22c7193a0c8a4e8498c0`.

An anonymous `docker pull` was started with an empty `DOCKER_CONFIG`. Direct
layer transfer completed 6 of 16 layers in 9:27.85. The pull was interrupted
with exit 130 and its process group was terminated; the log and `/usr/bin/time`
record remain under `public-pull-51926175850/`. No published GHCR tag was
stored locally.

## Retained resources

The two verified local build images remain:

- `glycornascout:0.1.1-local-20261226`, image ID
  `sha256:ebbd0024d3ba4930c8497d3140a9a7c2c304ee417f3573f91b4a690ba57a1216`,
  5,904,235,383 B.
- `glycornascout:0.1.1-local-20261226-r6b`, image ID
  `sha256:df7cf0eb50857c9da52f42cb620fadfbde94d1c2597df069d588527ad6297dd3`,
  5,904,235,444 B.

Docker reports 46 images totaling 47.7 GB and 35.71 GB of build cache. At
closeout the load average was 2.46/2.46/2.86, 559 GiB of 881 GiB memory was
available, `/mnt/raid` had 1.6 TiB available, and the root filesystem had
148 GiB available. No pull process remains.

Workflow artifacts and the publication receipt are retained under
`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-docker-assets-20261226/publication-51926175850/`.
The earlier local acceptance evidence remains under
`runtime-acceptance-r6b/` and
`audit-receipts/ghcr-image-preflight-v0.1.1-20261226.{json,md}`.

## Scope

This closeout changed only audit receipts and `docs/PROCESS.md`. It did not
change the Python Release or its tags, remote `main`, GitHub Pages, the formal
Web service, MongoDB, production references, FASTQ inputs, or scientific
workflows. No package was published to PyPI, TestPyPI, or Bioconda. Local
images, BuildKit cache, and evidence were retained.
