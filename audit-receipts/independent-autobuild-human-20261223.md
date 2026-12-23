# Independent Auto-build: Human official-source cold start

- Recorded: `2026-12-23T18:50:46+08:00` on `biotree_tang_12`
- Status: **blocked** (real download attempt; not a completed cold start)
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Wheel: `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)
- Command: `glycornascout reference --workflow "GlycoRNA RT-stop mapping" --species human --out /home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-download-20261223T183201+0800 --download`

## Actual result

The installed wheel started from an empty source-download cache. It resolved the official Ensembl release-116 Human genome source and wrote a resumable partial file. The endpoint transferred about 21-32 KB/s; a 1 MiB Range probe received 647,693 B in 30 s. The first 936,478,864-byte genome implied roughly 8 hours, so the attempt was manually terminated after 9:07.10 with exit 143. This was not a protocol or checksum rejection.

- Partial: `/home/data/t120455/tmp/glycornascout-test/cache/xdg/glycornascout/source-download-cache/3fdb6c8d50ca5a4b28099d7aad71537f/Homo_sapiens.GRCh38.dna.toplevel.fa.gz.part` — 17,879,689 bytes
- Checkpoint offset: 16,783,689 bytes
- Strong ETag: `"37d18890-64db15b4e0e65"`
- Expected SHA-256: `a9b98f01b34057693db124a8e276f7d62822c3380e538c386c98512e0f6211d1`
- Template: `/home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-download-20261223T183201+0800/auto-build.yml` (SHA-256 `30648dadb8ffe2cbcfe9599219d5f3b3264c59bbd5b4db8965dbcb2a6b0cf0b7`)

No reference build, identify, annotation, export, or FASTQ analysis was run. No official source was substituted.
