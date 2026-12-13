#!/usr/bin/env bash
# Purpose: Retrieve frozen primary reference sources and verify their recorded checksums
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
set -Eeuo pipefail
TASK_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd -- "$TASK_ROOT"
mkdir -p reference
while IFS=$'\t' read -r name url; do
    [[ "$name" == 'file' ]] && continue
    if [[ ! -s "reference/$name" ]]; then
        curl -LsSf --retry 3 --max-time 1200 "$url" -o "reference/$name.partial"
        mv -- "reference/$name.partial" "reference/$name"
    fi
done < config/reference-sources.tsv
sha256sum -c config/reference-source-checksums.sha256
