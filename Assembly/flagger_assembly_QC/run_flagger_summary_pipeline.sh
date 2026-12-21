#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: $0 RESULTS_DIR SUMMARY_DIR [trio|per-haplotype]" >&2
    exit 1
fi
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python3 "$SCRIPT_DIR/summarize_flagger_results.py" --root "$1" --outdir "$2" --layout "${3:-trio}"
