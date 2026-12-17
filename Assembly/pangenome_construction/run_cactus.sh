#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# Reference-based pangenome construction using Minigraph-Cactus v3.3.0
#
# Usage:
#   bash run_cactus.sh <reference> <run_directory> <container> [new|restart]
#
# The reference name must match its identifier in assemblies.seqfile.
###############################################################################

if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 <reference> <run_directory> <container> [new|restart]"
    exit 1
fi

# =============================================================================
# Configuration
# =============================================================================

REFERENCE="$1"
BASE="$(realpath "$2")"
SIF="$(realpath "$3")"
MODE="${4:-new}"

THREADS=60
MG_CORES=60
MAP_CORES=8
CONS_CORES=12
INDEX_CORES=59

JOBSTORE="${BASE}/jobstore"
OUTDIR="${BASE}/output_v2"
SEQFILE="${BASE}/assemblies.seqfile"
OUTNAME="mypg_${REFERENCE}"

# =============================================================================
# Temporary and working directories
# =============================================================================

TMPBASE="${CACTUS_TMPBASE:-${BASE}/scratch}"
TMPBASE="$(realpath -m "$TMPBASE")"

WORKDIR="${TMPBASE}/work"
COORDDIR="${TMPBASE}/coord"
TMPDIR="${TMPBASE}/tmp"

# Common directory containing the input assemblies and reference genomes.
BIND_ROOT="$(realpath "${CACTUS_BIND_ROOT:-$PWD}")"

mkdir -p "$OUTDIR" "$WORKDIR" "$COORDDIR" "$TMPDIR"

export TMPDIR
export SINGULARITYENV_TMPDIR="$TMPDIR"

# =============================================================================
# Input validation
# =============================================================================

[[ -f "$SIF" ]] || {
    echo "ERROR: Container not found: $SIF"
    exit 1
}

[[ -s "$SEQFILE" ]] || {
    echo "ERROR: Sequence file missing or empty: $SEQFILE"
    exit 1
}

command -v singularity >/dev/null || {
    echo "ERROR: Singularity is not available."
    exit 1
}

# =============================================================================
# Run or restart an existing workflow
# =============================================================================

EXTRA_ARGS=()

case "$MODE" in
    new)
        if [[ -e "$JOBSTORE" ]]; then
            echo "ERROR: Jobstore already exists. Use restart or a new directory."
            exit 1
        fi
        ;;
    restart)
        if [[ ! -d "$JOBSTORE" ]]; then
            echo "ERROR: Existing jobstore not found."
            exit 1
        fi
        EXTRA_ARGS+=(--restart)
        ;;
    *)
        echo "ERROR: Mode must be 'new' or 'restart'."
        exit 1
        ;;
esac

# =============================================================================
# Run Minigraph-Cactus
# =============================================================================

echo "============================================================"
echo "MINIGRAPH-CACTUS PANGENOME CONSTRUCTION"
echo "============================================================"
echo "Reference:  $REFERENCE"
echo "Container:  $SIF"
echo "Sequence:   $SEQFILE"
echo "Output:     $OUTDIR"
echo "Jobstore:   $JOBSTORE"
echo "Threads:    $THREADS"
echo "Run mode:   $MODE"
echo "Temporary:  $TMPBASE"
echo "============================================================"

df -h "$TMPBASE"

singularity exec \
    --bind "${BIND_ROOT}:${BIND_ROOT}" \
    --bind "${BASE}:${BASE}" \
    --bind "${TMPBASE}:${TMPBASE}" \
    "$SIF" \
    cactus-pangenome \
    "$JOBSTORE" \
    "$SEQFILE" \
    --outDir "$OUTDIR" \
    --outName "$OUTNAME" \
    --reference "$REFERENCE" \
    --gfa full \
    --gbz full \
    --vcf full \
    --binariesMode local \
    --workDir "$WORKDIR" \
    --coordinationDir "$COORDDIR" \
    --maxCores "$THREADS" \
    --mgCores "$MG_CORES" \
    --mapCores "$MAP_CORES" \
    --consCores "$CONS_CORES" \
    --indexCores "$INDEX_CORES" \
    "${EXTRA_ARGS[@]}"

echo "Pangenome construction completed."