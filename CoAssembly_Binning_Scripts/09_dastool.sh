#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

GROUP="${1:?Usage: bash 09_dastool.sh GROUP [OUTPUT_DIRECTORY]}"
OUT="${2:-$PROJECT/$GROUP/refine_fixed}"
INPUT="$REVISION/inputs/dastool_fixed/$GROUP"
export PATH="${DASTOOL_ENV:-$REVISION/envs/dastool_fixed}/bin:$PATH"
ASSEMBLY="$(awk -F '\t' '$1=="assembly_path"{print $2}' "$INPUT/config.tsv")"
MAPS="$INPUT/metabat2_scaffolds2bin.tsv,$INPUT/maxbin2_fixed_scaffolds2bin.tsv,$INPUT/concoct_scaffolds2bin.tsv"
mkdir -p "$OUT"
R_DOCOPT_USE_S4=FALSE DAS_Tool -i "$MAPS" -l metabat2,maxbin2_fixed,concoct     -c "$ASSEMBLY" -o "$OUT/${GROUP}_DASTool" --search_engine blastp     --score_threshold 0.6 --threads "$THREADS" --write_bins --write_bin_evals
