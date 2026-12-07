#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

SAMPLE="${1:?Usage: bash 18_map_sample_to_catalogue.sh MS1}"
export PATH="${MAPPING_ENV:-$REVISION/envs/morrow_mapping}/bin:$PATH"
MANIFEST="$REVISION/inputs/fixed252_c50/sample_read_pairs.tsv"
REF="$REVISION/results/fixed252_cgt70_conlt10/mapping_reference_ani99"
BASE="$REVISION/results/fixed252_cgt70_conlt10/read_mapping_ani99"
OUT="$BASE/$SAMPLE"
MAPQ="${MAPQ:-10}"
SORT_THREADS="${SORT_THREADS:-4}"
# One manifest row per sample; paired read files may be comma-separated.
ROW="$(python - "$MANIFEST" "$SAMPLE" <<'PYCODE'
import csv, sys
with open(sys.argv[1]) as f:
    rows = [r for r in csv.DictReader(f, delimiter='\t') if r['sample']==sys.argv[2]]
if len(rows)!=1: raise SystemExit('Expected exactly one row for the requested sample')
r=rows[0]
print(r['group'], r['r1_files'], r['r2_files'], sep='\t')
PYCODE
)"
IFS=$'\t' read -r GROUP R1 R2 <<< "$ROW"
if [[ -e "$OUT" ]]; then
    printf 'Output already exists: %s\n' "$OUT" >&2
    exit 1
fi
mkdir -p "$BASE"
BUILD="$(mktemp -d "$BASE/.${SAMPLE}_build_XXXXXXXX")"
BAM="$BUILD/${SAMPLE}.mapq${MAPQ}.sorted.bam"
bowtie2 --very-sensitive --end-to-end --no-unal --seed 17     --rg-id "$SAMPLE" --rg "SM:$SAMPLE"     -x "$REF/bowtie2_index/catalogue_ani99" -1 "$R1" -2 "$R2" -p "$THREADS"     2> "$BUILD/$SAMPLE.bowtie2.log" |     samtools view -@ "$SORT_THREADS" -b -q "$MAPQ" -F 0xF04 - |     samtools sort -@ "$SORT_THREADS" -m 768M -T "$BUILD/sort_tmp" -o "$BAM" -
samtools quickcheck -v "$BAM"
samtools index -@ "$SORT_THREADS" "$BAM"
samtools flagstat -@ "$SORT_THREADS" "$BAM" > "$BUILD/$SAMPLE.flagstat.txt"
samtools coverage -q "$MAPQ" -Q 0 --ff 0xF04 "$BAM" > "$BUILD/$SAMPLE.coverage.tsv"
# Aggregation reads these input identities and the completion marker.
{
    printf 'metric\tvalue\nsample\t%s\ngroup\t%s\n' "$SAMPLE" "$GROUP"
    printf 'reference_sha256\t%s\n' "$(sha256sum "$REF/catalogue_ani99.fa" | awk '{print $1}')"
    printf 'sample_manifest_sha256\t%s\n' "$(sha256sum "$MANIFEST" | awk '{print $1}')"
    printf 'min_mapq\t%s\nbowtie2_threads\t%s\nsamtools_threads\t%s\n' "$MAPQ" "$THREADS" "$SORT_THREADS"
    printf 'r1_files\t%s\nr2_files\t%s\n' "$R1" "$R2"
} > "$BUILD/COMPLETE.tsv"
{ printf 'sha256\tfile\n'; for f in "$BAM" "${BAM}.bai" "$BUILD/$SAMPLE.bowtie2.log" "$BUILD/$SAMPLE.flagstat.txt" "$BUILD/$SAMPLE.coverage.tsv" "$BUILD/COMPLETE.tsv"; do
    printf '%s\t%s\n' "$(sha256sum "$f" | awk '{print $1}')" "$(basename "$f")"
done; } > "$BUILD/sha256.tmp"
mv "$BUILD/sha256.tmp" "$BUILD/sha256.tsv"
mv "$BUILD" "$OUT"
printf '%s\n' "$OUT"
