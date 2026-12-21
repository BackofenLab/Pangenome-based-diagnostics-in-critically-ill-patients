#!/usr/bin/env bash
#SBATCH --job-name=sv_read_validate
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=72:00:00
#SBATCH --output=sv_read_validate.%j.out
#SBATCH --error=sv_read_validate.%j.err

# Supply the same arguments as for the Python entry point.
# Activate the required Python environment before submission.
set -euo pipefail
python run_sv_validation.py --workers "${SLURM_CPUS_PER_TASK:-8}" "$@"
