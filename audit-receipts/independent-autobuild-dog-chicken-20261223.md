# Independent Auto-build: Dog and Chicken official source resolution

- Recorded: `2026-12-23T18:50:46+08:00` on `biotree_tang_12`
- Status: **blocked for download/build/identify**; official Ensembl plan passed
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Wheel: `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)

## Dog

- Query: `Canis lupus familiaris`; General Pipeline; Ensembl release 116
- Assembly: `ROS_Cfam_1.0` (`GCA_014441545.1`)
- Resolved sources: 4
- Plan exit: 0; source directory present: False

## Chicken

- Query: `Gallus gallus`; General Pipeline; Ensembl release 116
- Assembly: `bGalGal1.mat.broiler.GRCg7b` (`GCA_016699485.1`)
- Resolved sources: 4
- Plan exit: 0; source directory present: False

No matching installed-wheel Dog/Chicken official-source cache was present. Because `ftp.ensembl.org` measured about 21-32 KB/s from this independent machine and the genome files are hundreds of MiB to ~1 GiB, no download, reference build, integrity, identify, annotation, or export was run. Official URL resolution does not count as build or identification acceptance.
