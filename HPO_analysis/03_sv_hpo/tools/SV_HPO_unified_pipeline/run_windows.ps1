$ErrorActionPreference = "Stop"
$Here = Split-Path -Parent $MyInvocation.MyCommand.Path
python "$Here\run_unified_sv_hpo.py" --config "$Here\config.json"
