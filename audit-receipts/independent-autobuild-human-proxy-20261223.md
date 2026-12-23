# Independent Auto-build: Human official sources through proxy

- Recorded: `2026-12-23T22:53:19+08:00` on `biotree_tang_12`
- Status: **blocked incomplete** (9 of 13 sources verified; intentionally stopped)
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Wheel SHA-256: `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d` (version `0.1.1`)
- Proxy used only for this command: `http://127.0.0.1:17890`
- Download command: `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-311dd8e/bin/glycornascout reference --workflow "GlycoRNA RT-stop mapping" --species human --out /home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-proxy-download-20261223T185527+0800 --download`

## Verified sources (9/13)

- `ensembl-human-genome` — Homo_sapiens.GRCh38.dna.toplevel.fa.gz — 936,478,864 B verified
- `ensembl-human-gtf` — Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz — 145,778,890 B verified
- `rnacentral-human-sequences` — homo_sapiens.fasta.gz — 703,029,348 B verified
- `rnacentral-human-bed` — homo_sapiens.GRCh38.bed.gz — 59,164,937 B verified
- `ncbi-human-assembly-report` — GCA_000001405.29_GRCh38.p14_assembly_report.txt — 80,454 B verified
- `rnacentral-mapping-mirbase` — mirbase.tsv — 5,372,560 B verified
- `rnacentral-mapping-gtrnadb` — gtrnadb.tsv — 44,085,504 B verified
- `rnacentral-mapping-refseq` — refseq.tsv — 6,759,313 B verified
- `rnacentral-mapping-rfam` — rfam.tsv — 324,064,825 B verified

## Partial source

- `ensembl.tsv`: attempt 8 ended with `_ssl.c:984: The handshake operation timed out`; attempt 9 resumed with HTTP 206 and `If-Range` from 180,154,262 B.
- At intentional stop: checkpoint 196,937,881 B, partial file 207,817,881 B, target 252,931,314 B. Metadata was left unchanged (`status=downloading`).

## Not started

- `mirbase-mature-fa`, `mirbase-hairpin-fa`, `mirbase-human-gff`.

## Process and resources

- Ran from 18:55:27 to 22:51:23 (+08:00), elapsed 3:55:54, peak RSS 75,840 KiB, CPU 0%.
- Terminated by SIGTERM (signal 15; exit equivalent 143) on coordinator instruction.
- 5-minute progress log: `/home/data/t120455/tmp/glycornascout-test/logs/e-autobuild-human-proxy-monitor.tsv`.
- Final cache bytes: 2,432,657,993; test root 14 GiB; quota 58.55% free.

No reference build, offline integrity test, identify smoke, Dog/Chicken download or FASTQ analysis was run.
