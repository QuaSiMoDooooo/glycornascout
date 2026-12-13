#!/usr/bin/env bash
# Purpose: Run the project-local R2DT image through PRoot without Docker access
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-10-15
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
WORKDIR="${1:?Provide an absolute work directory containing input.fasta}"
[[ "$WORKDIR" = /* && -f "$WORKDIR/input.fasta" ]] || { echo 'R2DT work directory needs input.fasta' >&2; exit 2; }

exec "$PROJECT_ROOT/bin/proot-v5.5.0" \
  -R "$PROJECT_ROOT/bin/r2dt-rootfs" -b "$WORKDIR:/work" \
  /usr/bin/env -i HOME=/tmp RNA=/rna LANG=C.UTF-8 LC_ALL=C.UTF-8 \
  PATH=/rna/venv/bin:/rna/traveler/bin:/rna/ribovore/ribovore:/rna/ribovore/infernal/binaries:/rna/jiffy-infernal-hmmer-scripts:/rna/r2dt:/usr/local/bin:/usr/bin:/bin \
  R2DT_TRAVELER_UTILS=/rna/traveler/utils \
  RIBOINSTALLDIR=/rna/ribovore RIBOEASELDIR=/rna/ribovore/infernal/binaries \
  RIBOINFERNALDIR=/rna/ribovore/infernal/binaries RIBOSCRIPTSDIR=/rna/ribovore/ribovore \
  RIBOSEQUIPDIR=/rna/ribovore/sequip RIBOBLASTDIR=/usr/bin RIBOTIMEDIR=/usr/bin \
  RIBODIR=/rna/ribovore DATAPATH=/rna/RNAstructure/data_tables \
  PERL5LIB=/usr/lib/tRNAscan-SE:/rna/ribovore/ribovore:/rna/ribovore/sequip:/rna/Bio-Easel/blib/lib:/rna/Bio-Easel/blib/arch:/rna/Bio-Easel:/rna/Bio-Easel/lib \
  /rna/venv/bin/python /rna/r2dt/r2dt.py draw /work/input.fasta /work/output
