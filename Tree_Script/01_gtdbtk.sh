#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

export GTDBTK_DATA_PATH="${GTDBTK_DATA_PATH:?Set GTDBTK_DATA_PATH to the GTDB release 226 directory}"
CHECKM="$(study_path "$REVISION/results/checkm_fixed252_20260928T212446Z")"
OUT="${1:-$REVISION/results/fixed252_cgt70_conlt10/gtdbtk_all252_$(date -u +%Y%m%dT%H%M%SZ)}"
mkdir -p "$OUT"
python - "$CHECKM" "$OUT/input_genomes.tsv" <<'PYCODE'
import csv, sys
from pathlib import Path
root=Path(sys.argv[1])
with (root/'bin_manifest.tsv').open() as f, open(sys.argv[2], 'w') as out:
    for row in csv.DictReader(f, delimiter='\t'):
        name=row['bin_id']
        out.write(f"{root / 'input_mags' / (name+'.fa')}\t{name}\n")
PYCODE
gtdbtk classify_wf --batchfile "$OUT/input_genomes.tsv" --out_dir "$OUT"     --cpus "$THREADS" --pplacer_cpus "$THREADS" --tmpdir "$TMPDIR" --skip_ani_screen
printf '%s\n' "$OUT"
