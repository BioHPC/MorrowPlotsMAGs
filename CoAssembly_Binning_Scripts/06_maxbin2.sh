#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

GROUP="${1:?Usage: bash 06_maxbin2.sh GROUP}"
export PATH="${MAXBIN_ENV:-$REVISION/envs/mg-binning}/bin:$PATH"
OUT="$PROJECT/$GROUP/bins/maxbin2_fixed"
run_MaxBin.pl -contig "$PROJECT/$GROUP/asm/final.contigs.fa"     -abund_list "$OUT/abundance_files.list" -out "$OUT/$GROUP"     -min_contig_length 2000 -prob_threshold 0.8 -thread "$THREADS"
