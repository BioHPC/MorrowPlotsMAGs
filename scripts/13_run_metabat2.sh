#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_study.sh"
GROUP="${1:?Usage: bash 13_run_metabat2.sh GROUP DEPTH_TSV [NEW_OUTPUT_DIRECTORY]}"
DEPTH="${2:?Depth TSV required}"
OUT="${3:-$PROJECT/$GROUP/bins/metabat2}"
# A fresh directory prevents old and new bins from being mixed.
mkdir "$OUT"
metabat2 -i "$PROJECT/$GROUP/asm/final.contigs.fa" -a "$DEPTH" \
    -o "$OUT/$GROUP.bin" -m 2000 -t "$THREADS"
