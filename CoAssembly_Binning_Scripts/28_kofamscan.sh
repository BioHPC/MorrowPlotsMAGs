#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

GENES="${GENES:-$(study_path "$REVISION/results/fixed252_cgt70_conlt10/functional_genes_20261013T154353493912Z")}"
DB="${KOFAM_DB:-$(study_path "$REVISION/databases/kofam_20261013T002100745040839Z")}"
OUT="${1:-$GENES/kofam_$(date -u +%Y%m%dT%H%M%SZ)}"
ENV_PREFIX="$REVISION/envs/morrow_functional"
mkdir -p "$OUT/tmp"
printf 'hmmsearch: "%s/bin/hmmsearch"\nparallel: "%s/bin/parallel"\n'     "$ENV_PREFIX" "$ENV_PREFIX" > "$OUT/config.yml"
conda run --no-capture-output -p "$ENV_PREFIX" exec_annotation     -c "$OUT/config.yml" -p "$DB/profiles" -k "$DB/ko_list" --cpu "$THREADS"     --tmp-dir "$OUT/tmp" --threshold-scale 1.0 -f detail-tsv     -o "$OUT/all_152.kofam.detail.tsv" "$GENES/all_152.proteins.faa"
printf '%s\n' "$OUT"
