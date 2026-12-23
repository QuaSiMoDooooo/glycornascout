# Third-party notices

GlycoRNAScout is distributed under the MIT License in `LICENSE`. The root MIT
license does not replace the terms of third-party data or software identified
below.

## wga-collapse-fastq

- Project-authored source:
  `src/glycornascout/resources/native-runtime/unified/03-workflow-templates/main/01-build-templates/result/templates/isolated-v8/24-Cell-rerun-GSE224128/source/script/collapse-fastq.cpp`
- Source SHA-256:
  `191775f7d76c892d94aaa38f0e69679cccb807f8a217f8098eec457b8026c192`
- Packaged executable:
  `src/glycornascout/resources/native-tools/wga-collapse-fastq/collapse-fastq`
- Executable SHA-256:
  `488cd619d34ebab510019826f1a09721ff0eda2f63cd5a336bf7c0260ff0edf9`
- The source header records `Creator: Quasimodo`, `Created: 2026-10-30`, and
  was introduced in repository commit `b6d4fffdd76dd0ae99d89549ac3c5c25984c76ae`.
  This project source and the packaged executable are covered by the repository
  MIT License.
- The executable is a dynamically linked Linux x86-64 ELF file. It links to
  the host system `libz.so.1`; zlib is not bundled in the wheel and remains
  subject to the host distribution's zlib license and notices.
- Rebuilding the checked-in source with GCC 13.3.0 and `-O2 -std=c++17 -lz`
  produced identical FASTQ and QC output on a three-read fixture. The rebuilt
  binary is not byte-identical to the checked-in executable because the
  recorded compiler package revision is `13.3.0-6ubuntu2~24.04.1` while the
  current build host reports `13.3.0-6ubuntu2~24.04.2`.

## CISBP-RNA 2.00 motif resources

CISBP-RNA 2.00 motif data are not bundled in GlycoRNAScout 0.1.1 wheels, source
distributions or GitHub Pages artifacts. They remain an optional external
resource that users obtain directly from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page and
prepare locally for AME/FIMO analysis. The package never downloads this
resource during bootstrap or analysis.

- Library identity: CISBP-RNA release `2.00`, source
  `https://cisbp-rna.ccbr.utoronto.ca/`, source table `RBP_Information.txt`,
  source SHA-256
  `7d351a25b67b85556e6a522b286cfca6d35ea5b9ea191fb13b2176933198475e`.
- Citation for the underlying resource: Ray D, Kazan H, Cook KB, Weirauch MT,
  Najafabadi HS, et al. "A compendium of RNA-binding motifs for decoding gene
  regulation." Nature 499, 172-177 (2013), doi:10.1038/nature12311.
- Earlier candidate archives, including `motif-resources.tar.gz` with SHA-256
  `3daba3c872f6e5889663fa6c096983893b436c7f0430adf1913b7b56aaafc3c6`, were
  removed after licensing review. The bulk archive contained no `LICENSE`,
  `NOTICE`, or redistribution statement, and a journal article's license or
  CC BY statement does not by itself establish permission for the complete
  bulk archive.
- `contracts/release-distribution.json` records this component as external
  with redistribution forbidden for the package artifacts. Release gates
  reject official CISBP-RNA tables, PWM files, archives and legacy motif
  resource payloads in the candidate source tree, wheel, sdist and rendered
  Pages output. The historical bundled-archive review remains documented as
  blocked in that contract.
