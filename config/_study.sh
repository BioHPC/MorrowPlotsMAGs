#!/usr/bin/env bash
set -euo pipefail
# Shared locations only; analysis commands live in their own scripts.
CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[1]}")" && pwd)"
REVISION="${MORROW_WORKDIR:-$(dirname "$SCRIPT_DIR")}"
PROJECT="${PROJECT_ROOT:-$(dirname "$REVISION")}"
THREADS="${THREADS:-8}"
export TMPDIR="${MORROW_TMPDIR:-$REVISION/tmp}"
export TMP="$TMPDIR" TEMP="$TMPDIR"
mkdir -p "$TMPDIR"
# Resolve dated directory names using the same aliases as the Python scripts.
study_path() {
    PYTHONPATH="$CONFIG_DIR${PYTHONPATH:+:$PYTHONPATH}" python -c       'import sys; from _study import configured_path; print(configured_path(sys.argv[1]))' "$1"
}
