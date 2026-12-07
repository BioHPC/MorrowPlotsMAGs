#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_study.sh"

RUN="${1:?Usage: bash 22_checkm_fixed252.sh CHECKM_RUN_DIRECTORY}"
export PATH="${CHECKM_ENV:-$REVISION/envs/morrow_drep}/bin:$PATH"
checkm lineage_wf -x fa -t "$THREADS" "$RUN/input_mags" "$RUN/checkm"
checkm qa "$RUN/checkm/lineage.ms" "$RUN/checkm" -o 2 --tab_table     -f "$RUN/qa_summary.tsv"
