#!/usr/bin/env bash
set -Eeuo pipefail

# Concatenate unaligned ONT BAM files by sample, including multiple sequencing runs.
# Usage: bash combine_bams.sh samples.tsv combined_bams [sample_id]
# Manifest: sample_id<TAB>bam_directory; repeat sample IDs for multiple runs.

if (( $# < 2 || $# > 3 )); then
    echo 'Usage: bash combine_bams.sh samples.tsv output_directory [sample_id]' >&2
    exit 1
fi
MANIFEST=$1
OUT_ROOT=$2
SELECT_SAMPLE=${3:-}
MAX_JOBS=${MAX_JOBS:-4}
[[ "$MAX_JOBS" =~ ^[1-9][0-9]*$ ]] || { echo 'MAX_JOBS must be positive.' >&2; exit 1; }
command -v samtools >/dev/null
command -v python3 >/dev/null
[[ -r "$MANIFEST" ]] || { echo 'Cannot read sample manifest.' >&2; exit 1; }
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$OUT_ROOT"

# Validate the manifest and select samples in deterministic order.
sample_list=$(mktemp)
trap 'rm -f -- "$sample_list"' EXIT
awk -F '\t' -v selected="$SELECT_SAMPLE" '
    NR==1 {sub(/\r$/, ""); if ($0 != "sample_id\tbam_directory") exit 2; next}
    {sub(/\r$/, "")}
    NF==0 {next}
    NF!=2 || $1 !~ /^[A-Za-z0-9][A-Za-z0-9._-]*$/ || $2=="" {exit 2}
    selected=="" || $1==selected {print $1}
' "$MANIFEST" | LC_ALL=C sort -u > "$sample_list"
[[ -s "$sample_list" ]] || { echo 'No samples selected.' >&2; exit 1; }
samtools --version > "$OUT_ROOT/samtools.version.txt"

combine_sample() (
    set -Eeuo pipefail
    local sample=$1 outdir="$OUT_ROOT/$1"
    local list="$outdir/bam_list.txt" combined="$outdir/${sample}_combined.bam"
    mkdir -p "$outdir"
    exec > "$outdir/concatenation.log" 2>&1
    local work
    work=$(mktemp -d "$outdir/.combine.XXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    echo "Sample: $sample"
    awk -F '\t' -v sample="$sample" 'NR>1 && $1==sample {sub(/\r$/, "", $2); print $2}' "$MANIFEST" \
        | LC_ALL=C sort -u > "$work/directories.txt"
    while IFS= read -r indir; do
        [[ -d "$indir" ]] || { echo "Missing input directory: $indir" >&2; exit 1; }
        find "$indir" -maxdepth 1 -type f -name '*.bam' -print > "$work/current.txt"
        [[ -s "$work/current.txt" ]] || { echo "No BAM files in $indir" >&2; exit 1; }
        cat "$work/current.txt"
    done < "$work/directories.txt" | LC_ALL=C sort -u | LC_ALL=C sort -V > "$work/bam_list.txt"
    [[ -s "$work/bam_list.txt" ]]

    # Unaligned BAMs need not contain reference sequence records.
    while IFS= read -r bam; do
        samtools quickcheck -u -v "$bam"
    done < "$work/bam_list.txt"

    # Preserve read-group definitions across runs; reject conflicting headers.
    python3 "$SCRIPT_DIR/combine_bam_headers.py" "$work/bam_list.txt" "$work/header.sam"
    samtools cat -h "$work/header.sam" -b "$work/bam_list.txt" -o "$work/combined.bam"
    samtools quickcheck -u -v "$work/combined.bam"
    mv -f -- "$work/bam_list.txt" "$list"
    mv -f -- "$work/header.sam" "$outdir/combined_header.sam"
    mv -f -- "$work/combined.bam" "$combined"
    echo "Completed: $combined"
)
export -f combine_sample
export MANIFEST OUT_ROOT SCRIPT_DIR
tr '\n' '\0' < "$sample_list" | xargs -0 -r -n 1 -P "$MAX_JOBS" bash -c 'combine_sample "$1"' _
echo 'BAM concatenation completed.'
