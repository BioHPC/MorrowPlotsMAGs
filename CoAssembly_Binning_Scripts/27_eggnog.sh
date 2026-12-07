#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"

GENES="${GENES:-$(study_path "$REVISION/results/fixed252_cgt70_conlt10/functional_genes_20261013T154353493912Z")}"
DB="${EGGNOG_DATA_DIR:-$REVISION/databases/eggnog_mapper_2.1.13}"
OUT="$GENES/eggnog"
mkdir -p "$OUT/tmp"
conda run --no-capture-output -p "$REVISION/envs/morrow_eggnog"     emapper.py -i "$GENES/all_152.proteins.faa" --itype proteins     -m diamond --sensmode sensitive --cpu "$THREADS" --data_dir "$DB"     --tax_scope auto --target_orthologs all --pfam_realign none     --seed_ortholog_evalue 0.001 --output all_152 --output_dir "$OUT" --temp_dir "$OUT/tmp"
