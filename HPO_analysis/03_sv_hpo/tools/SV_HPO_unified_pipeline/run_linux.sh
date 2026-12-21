#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
python "$HERE/run_unified_sv_hpo.py" --config "$HERE/config.json"
