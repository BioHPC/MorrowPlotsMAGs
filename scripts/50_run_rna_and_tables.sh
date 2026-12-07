#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_study.sh"

conda run --no-capture-output -p "$REVISION/envs/morrow_rna"     python "$SCRIPT_DIR/50_rna_and_catalogue_tables.py"
