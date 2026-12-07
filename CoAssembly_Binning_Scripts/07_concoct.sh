#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
GROUP="${1:?Usage: bash 07_concoct.sh GROUP [BAM_DIRECTORY]}"
DIR="$PROJECT/$GROUP"
BAMS="${2:-$DIR/map}"
FASTA="$DIR/asm/final.contigs.clean.fa"
OUT="$DIR/concoct"
BINS="$DIR/bins/concoct"
mkdir -p "$OUT" "$BINS"
cut_up_fasta.py "$FASTA" -c 10000 -o 0 --merge_last \
    -b "$OUT/chunks.bed" > "$OUT/chunks.fa"
concoct_coverage_table.py "$OUT/chunks.bed" "$BAMS/"*.sorted.bam > "$OUT/coverage.tsv"
concoct --composition_file "$OUT/chunks.fa" --coverage_file "$OUT/coverage.tsv" \
    -b "$OUT/${GROUP}_" -t "$THREADS"
merge_cutup_clustering.py "$OUT/${GROUP}_clustering_gt1000.csv" > "$OUT/clustering_merged.csv"
extract_fasta_bins.py "$FASTA" "$OUT/clustering_merged.csv" --output_path "$BINS"
for fasta in "$BINS/"*.fa; do
    name="$(basename "$fasta")"
    [[ "$name" == "$GROUP"_concoct.* ]] && continue
    mv "$fasta" "$BINS/${GROUP}_concoct.$name"
done
