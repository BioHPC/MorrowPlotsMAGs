#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
MASTER="${1:-$PROJECT/group_samples_master_newdata.tsv}"
HEAP="${BBMAP_HEAP:-16g}"
while IFS= read -r group; do
    DIR="$PROJECT/$group"
    mkdir -p "$DIR/map" "$DIR/coverage"
    awk '/^>/{split(substr($0,2),a,/[\t ]+/); print ">" a[1]; next} {print}' \
        "$DIR/asm/final.contigs.fa" > "$DIR/asm/final.contigs.clean.fa"
    bbmap.sh ref="$DIR/asm/final.contigs.clean.fa" path="$DIR/bbmap_index" -Xmx"$HEAP"
    while IFS=$'\t' read -r sample r1 r2; do
        bbmap.sh in1="$r1" in2="$r2" out=stdout.sam path="$DIR/bbmap_index" \
            threads="$THREADS" -Xmx"$HEAP" | \
            samtools sort -@ "$THREADS" -o "$DIR/map/$sample.sorted.bam" -
        samtools index "$DIR/map/$sample.sorted.bam"
    done < <(awk -F '\t' -v g="$group" 'NR>1 && $1==g {print $2"\t"$3"\t"$4}' "$MASTER")
    DEPTH_GROUP="$group"
    case "$group" in
        SG_CCC) DEPTH_GROUP=sod_grass_CCC_Control ;;
        SG_COA) DEPTH_GROUP=sod_grass_COA_Control ;;
        SG_CS) DEPTH_GROUP=sod_grass_CS_Control ;;
    esac
    jgi_summarize_bam_contig_depths \
        --outputDepth "$DIR/coverage/$DEPTH_GROUP.metabat_depth.tsv" "$DIR/map/"*.sorted.bam
done < <(awk -F '\t' 'NR>1{print $1}' "$MASTER" | sort -u)
