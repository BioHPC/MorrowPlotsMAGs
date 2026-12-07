#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
MSA="${1:?Usage: bash 19_marker_bootstrap.sh AR53_ALIGNMENT TAXA_TSV OUTPUT_DIRECTORY}"
TAXA="${2:?Taxa TSV required}"
OUT="${3:?New output directory required}"
ENV_PREFIX="${FUNCTIONAL_ENV:-$REVISION/envs/morrow_functional}"
mkdir -p "$OUT"
conda run --no-capture-output -p "$ENV_PREFIX" python \
    "$SCRIPT_DIR/18_prepare_marker_alignment.py" --msa "$MSA" --taxa "$TAXA" \
    --out "$OUT/figure3_ar53_42.faa"
conda run --no-capture-output -p "$ENV_PREFIX" iqtree2 \
    -s "$OUT/figure3_ar53_42.faa" -st AA -m MFP -B 1000 -keep-ident \
    -T "$THREADS" -seed 20261114 --prefix "$OUT/figure3_ar53"
