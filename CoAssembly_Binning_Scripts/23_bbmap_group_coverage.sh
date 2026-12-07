#!/usr/bin/env bash
set -euo pipefail
# Optional original group-reference coverage workflow, separate from catalogue mapping.
# Usage: bash 23_bbmap_group_coverage.sh reference.fa R1.fq.gz R2.fq.gz output_prefix
REF="${1:?Reference FASTA required}"
R1="${2:?R1 required}"
R2="${3:?R2 required}"
OUT="${4:?Output prefix required}"
mkdir -p "$(dirname "$OUT")"
bbmap.sh ref="$REF" in1="$R1" in2="$R2" minid=0.90     threads="${THREADS:-8}" nodisk=t covstats="$OUT.covstats.txt" statsfile="$OUT.stats.txt"
