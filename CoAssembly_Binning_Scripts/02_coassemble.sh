#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
MASTER="${1:-$PROJECT/group_samples_master_newdata.tsv}"
while IFS= read -r group; do
    R1S=$(awk -F '\t' -v g="$group" 'NR>1 && $1==g {print $3}' "$MASTER" | paste -sd, -)
    R2S=$(awk -F '\t' -v g="$group" 'NR>1 && $1==g {print $4}' "$MASTER" | paste -sd, -)
    mkdir -p "$PROJECT/$group"
    megahit --presets meta-large -1 "$R1S" -2 "$R2S" \
        --min-contig-len 2000 -t "$THREADS" -o "$PROJECT/$group/asm"
done < <(awk -F '\t' 'NR>1{print $1}' "$MASTER" | sort -u)
