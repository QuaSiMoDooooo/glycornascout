#!/usr/bin/env bash
# Build the Bowtie2 index for the custom human small ncRNA reference used by
# Chai et al., Nature 2026 (GSE279647). The reference is the db distributed with
# the m6A-SACseq pipeline (Ge et al., Nat Protoc 2023; github.com/y9c/m6A-SACseq).
#
# FASTA headers have the form
#   ><type>_<geneName>_<index> [type=...;location=...;geneName=...;product=...]
# and the first whitespace-delimited token is the transcript ID used throughout
# this reproduction.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STAGE="$(dirname "$HERE")"
REF_DIR="$STAGE/data/reference"
FA_GZ="$REF_DIR/Homo_sapiens.GRCh38.sncRNA.fa.gz"
FA="$REF_DIR/Homo_sapiens.GRCh38.sncRNA.fa"
PY="${CONDA_PREFIX:-/mnt/raid/wutian/.conda/envs/glycorna}/bin/python"

mkdir -p "$REF_DIR"

# Optional: copy the compressed FASTA from a local checkout/rawdata drop.
if [[ ! -s "$FA_GZ" ]]; then
    SRC="${1:-}"
    if [[ -z "$SRC" || ! -s "$SRC" ]]; then
        echo "usage: $0 /path/to/Homo_sapiens.GRCh38.sncRNA.fa.gz" >&2
        exit 2
    fi
    cp "$SRC" "$FA_GZ"
fi

gzip -dc "$FA_GZ" > "$FA"

"$PY" - "$FA" "$REF_DIR/transcripts.tsv" <<'PY'
import re, sys
fa, out = sys.argv[1], sys.argv[2]
records = []
header = None
seq = []
with open(fa) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq)))

def attr(h, k):
    m = re.search(rf'{k}=([^;\]]+)', h)
    return m.group(1) if m else ""

with open(out, "w") as o:
    o.write("transcript_id\ttype\tgene_name\tproduct\tlength\n")
    for h, s in records:
        tid = h.split()[0]
        o.write(f"{tid}\t{attr(h,'type')}\t{attr(h,'geneName')}\t{attr(h,'product')}\t{len(s)}\n")
PY

BT2="${BOWTIE2:-bowtie2-build}"
"$BT2" --threads "${THREADS:-16}" "$FA" "$REF_DIR/human_sncRNA" > "$REF_DIR/bowtie2-build.log" 2>&1

echo "reference built: $REF_DIR/human_sncRNA"
