#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

while IFS= read -r sample; do
    out="$REVISION/results/fixed252_cgt70_conlt10/read_mapping_ani99/$sample"
    [[ -s "$out/COMPLETE.tsv" ]] && continue
    bash "$SCRIPT_DIR/18_map_sample_to_catalogue.sh" "$sample"
done < <(python - "$REVISION/inputs/fixed252_c50/sample_read_pairs.tsv" <<'PYCODE'
import csv, sys
with open(sys.argv[1]) as f:
    for r in csv.DictReader(f,delimiter='\t'): print(r['sample'])
PYCODE
)
