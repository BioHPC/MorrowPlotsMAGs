#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

export PATH="${MAPPING_ENV:-$REVISION/envs/morrow_mapping}/bin:$PATH"
REF_DIR="$REVISION/results/fixed252_cgt70_conlt10/mapping_reference_ani99"
INDEX="$REF_DIR/bowtie2_index"
mkdir -p "$INDEX"
bowtie2-build --threads "$THREADS" "$REF_DIR/catalogue_ani99.fa" "$INDEX/catalogue_ani99"
# These small manifests are read by the downstream mapping/aggregation scripts.
sha256sum "$REF_DIR/catalogue_ani99.fa" | awk '{print $1}' > "$INDEX/reference_sha256.txt"
{ printf 'sha256\tfile\n'; for f in "$INDEX"/*.bt2*; do
    printf '%s\t%s\n' "$(sha256sum "$f" | awk '{print $1}')" "$(basename "$f")"
done; } > "$INDEX/sha256.tsv"
