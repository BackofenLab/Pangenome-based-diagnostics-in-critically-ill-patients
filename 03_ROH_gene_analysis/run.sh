#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -lt 1 ]]; then
    echo "Usage: bash run.sh CONFIG.json [analysis options]" >&2
    exit 2
fi
python -u "$SCRIPT_DIR/run_pipeline.py" --config "$1" "${@:2}"
