#!/usr/bin/env bash
# Purpose: Activate the glycorna environment and invoke the independent ONT workflow
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26
set -Eeuo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
exec python "$SCRIPT_DIR/workflow.py" "$@"
