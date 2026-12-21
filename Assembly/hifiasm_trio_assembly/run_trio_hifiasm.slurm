#!/usr/bin/env bash
#SBATCH --job-name=trio_hifiasm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=400G
#SBATCH --time=48:00:00
#SBATCH --output=trio_hifiasm_%j.out
#SBATCH --error=trio_hifiasm_%j.err
set -euo pipefail

# Run from the module directory, with the required software environment active.
# SLURM copies this submission script to a spool directory, so resolve the
# workflow script using the original submission directory, not BASH_SOURCE.
runner="${HIFIASM_RUNNER:-${SLURM_SUBMIT_DIR:-$PWD}/run_trio_hifiasm.sh}"
[[ -f "$runner" ]] || { echo "ERROR: workflow script not found: $runner" >&2; exit 1; }
if [[ $# -ne 6 ]]; then
    echo "Usage: sbatch $0 SAMPLE_ID CHILD_ONT_FASTQ FATHER_CRAM MOTHER_CRAM CRAM_REFERENCE_FASTA OUTPUT_ROOT" >&2
    exit 1
fi
exec bash "$runner" "$@" "${SLURM_CPUS_PER_TASK:-32}"
