#!/usr/bin/env bash
# Purpose: Audit preset RNA structures after all active reference builders exit
# Created: 2026-10-16
# Creator: Quasimodo
# Last modified: 2026-10-16
set -Eeuo pipefail

SERVER_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUNTIME="${GLYCO_RUNTIME:-$SERVER_ROOT/runtime}"
PYTHON_BIN="/mnt/raid/wutian/.conda/envs/glycorna/bin/python"

[[ -x "$PYTHON_BIN" ]] || { printf 'glycorna Python is unavailable: %s\n' "$PYTHON_BIN" >&2; exit 2; }
mkdir -p "$RUNTIME/structures"

pid_files=(build-all-structures.pid build-arabidopsis-structures.pid
           build-human-structures.pid build-rat-structures.pid
           build-zebrafish-current.pid build-human-rna-current.pid
           build-rat-rna-current.pid
           rebuild-fruit-fly-full-length.pid rebuild-yeast-current.pid)
commands=('scripts/build-all-structures.sh' 'build_reference_structures.py --species arabidopsis'
          'build_reference_structures.py --species human' 'build_reference_structures.py --species rat'
          'build_reference_structures.py --species zebrafish'
          'build_reference_structures.py --species human --route rna'
          'build_reference_structures.py --species rat --route rna'
          'build_reference_structures.py --species fruit-fly' 'build_reference_structures.py --species yeast')

active_builders() {
    local index file pid command
    for index in "${!pid_files[@]}"; do
        file="$RUNTIME/${pid_files[$index]}"
        [[ -f "$file" ]] || continue
        pid="$(< "$file")"
        [[ "$pid" =~ ^[0-9]+$ ]] || continue
        command="$(ps -p "$pid" -o args= 2>/dev/null || true)"
        if [[ "$command" == *"${commands[$index]}"* ]]; then
            printf '%s:%s\n' "${pid_files[$index]}" "$pid"
        fi
    done
}

if [[ "${1:-}" == '--status' ]]; then
    active_builders
    exit 0
fi
[[ "$#" -eq 0 ]] || { printf 'Usage: %s [--status]\n' "$0" >&2; exit 2; }
existing_args=()
if [[ -n "${GLYCO_EXISTING_STRUCTURE_TSV:-}" ]]; then
    [[ -s "$GLYCO_EXISTING_STRUCTURE_TSV" ]] || {
        printf 'Existing structure TSV is missing or empty: %s\n' "$GLYCO_EXISTING_STRUCTURE_TSV" >&2
        exit 2
    }
    existing_args=(--existing-tsv "$(realpath -e "$GLYCO_EXISTING_STRUCTURE_TSV")")
fi

while true; do
    active="$(active_builders)"
    [[ -n "$active" ]] || break
    printf '%s waiting for reference builders: %s\n' "$(date --iso-8601=seconds)" "${active//$'\n'/, }"
    sleep 60
done

printf '%s reconciling preset structures with current source priority\n' "$(date --iso-8601=seconds)"
if "$PYTHON_BIN" "$SERVER_ROOT/scripts/build_reference_structures.py" \
        --species all --route both --reference-source all --runtime "$RUNTIME" \
        --batch-size 256 --r2dt-workers 8 --fold-workers 8 \
        "${existing_args[@]}" \
        > "$RUNTIME/build-final-structures.log" 2>&1; then
    build_result=0
else
    build_result=$?
fi
printf '%s final reference build exit code: %s\n' "$(date --iso-8601=seconds)" "$build_result"

printf '%s starting deep preset structure audit\n' "$(date --iso-8601=seconds)"
if "$PYTHON_BIN" "$SERVER_ROOT/scripts/audit_reference_structures.py" \
        --runtime "$RUNTIME" --deep --verify-reference-sequences \
        "${existing_args[@]}" \
        > "$RUNTIME/structures/audit-source-latest.jsonl"; then
    result=0
else
    result=$?
fi
printf '%s preset structure audit exit code: %s\n' "$(date --iso-8601=seconds)" "$result"
if [[ "$build_result" -ne 0 ]]; then
    exit "$build_result"
fi
exit "$result"
