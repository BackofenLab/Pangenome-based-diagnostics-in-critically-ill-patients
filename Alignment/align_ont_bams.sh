#!/usr/bin/env bash
set -Eeuo pipefail

# Align combined ONT BAMs to one reference using Dorado's minimap2 backend.
# Usage: bash align_ont_bams.sh combined_dir reference.fa reference_label output_dir
# Run independently for GRCh38 and T2T-CHM13.

if (( $# != 4 )); then
    echo 'Usage: bash align_ont_bams.sh combined_dir reference.fa reference_label output_dir' >&2
    exit 1
fi
INPUT_ROOT=$1
REF=$2
REF_LABEL=$3
OUT_ROOT=$4
MAX_JOBS=${MAX_JOBS:-3}
DORADO_THREADS=${DORADO_THREADS:-20}
SORT_THREADS=${SORT_THREADS:-20}
SORT_MEM_PER_THREAD=${SORT_MEM_PER_THREAD:-2G}
MODKIT_THREADS=${MODKIT_THREADS:-8}
MODKIT_CHECK_READS=${MODKIT_CHECK_READS:-10000}
RUN_MODKIT_CHECK=${RUN_MODKIT_CHECK:-1}
KEEP_UNSORTED=${KEEP_UNSORTED:-0}

for n in "$MAX_JOBS" "$DORADO_THREADS" "$SORT_THREADS" "$MODKIT_THREADS" "$MODKIT_CHECK_READS"; do
    [[ "$n" =~ ^[1-9][0-9]*$ ]] || { echo 'Thread, job and record counts must be positive integers.' >&2; exit 1; }
done
[[ "$RUN_MODKIT_CHECK" =~ ^[01]$ && "$KEEP_UNSORTED" =~ ^[01]$ ]]
[[ "$REF_LABEL" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]
[[ -d "$INPUT_ROOT" && -r "$REF" ]]
command -v dorado >/dev/null
command -v samtools >/dev/null
if (( RUN_MODKIT_CHECK )); then command -v modkit >/dev/null; fi
mkdir -p "$OUT_ROOT"

# Record versions and parameters used for the current execution.
{
    dorado --version 2>&1
    samtools --version
    if (( RUN_MODKIT_CHECK )); then modkit --version; fi
} > "$OUT_ROOT/software_versions.txt"
{
    printf 'reference_label\t%s\nreference_fasta\t%s\n' "$REF_LABEL" "$REF"
    printf 'minimap2_options\t-x lr:hq -Y\n'
    printf 'max_jobs\t%s\ndorado_threads\t%s\nsort_threads\t%s\nsort_memory_per_thread\t%s\n' \
        "$MAX_JOBS" "$DORADO_THREADS" "$SORT_THREADS" "$SORT_MEM_PER_THREAD"
    printf 'modkit_check\t%s\nmodkit_threads\t%s\nmodkit_check_records\t%s\nkeep_unsorted\t%s\n' \
        "$RUN_MODKIT_CHECK" "$MODKIT_THREADS" "$MODKIT_CHECK_READS" "$KEEP_UNSORTED"
} > "$OUT_ROOT/run_parameters.tsv"

align_sample() (
    set -Eeuo pipefail
    local input=$1 sample outdir prefix sorted unsorted
    sample=$(basename -- "$(dirname -- "$input")")
    outdir="$OUT_ROOT/$sample"
    mkdir -p "$outdir/logs"
    exec > "$outdir/logs/workflow.log" 2>&1
    prefix="$outdir/${sample}.${REF_LABEL}.aligned"
    unsorted="${prefix}.bam"
    sorted="${prefix}.sorted.bam"
    local work
    work=$(mktemp -d "$outdir/.align.XXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    rm -f -- "$outdir/.alignment_complete" "$outdir/.modkit_check.OK" "$outdir/.modkit_check.WARNING"
    echo "Sample: $sample; reference: $REF_LABEL"
    samtools quickcheck -u -v "$input"

    # Preserve modified-base tags and soft-clip supplementary alignments.
    dorado aligner "$REF" "$input" -t "$DORADO_THREADS" \
        --mm2-opts '-x lr:hq -Y' > "$work/aligned.bam" 2> "$outdir/logs/dorado.log"
    samtools quickcheck -v "$work/aligned.bam"

    samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM_PER_THREAD" \
        -T "$work/sorttmp" -o "$work/sorted.bam" "$work/aligned.bam" \
        2> "$outdir/logs/samtools_sort.log"
    samtools quickcheck -v "$work/sorted.bam"
    samtools index -@ "$SORT_THREADS" "$work/sorted.bam" \
        2> "$outdir/logs/samtools_index.log"
    [[ -s "$work/sorted.bam.bai" ]]

    # This check examines only the first mapped records, not all reads.
    # Warnings are retained for review; they do not invalidate the alignment.
    if (( RUN_MODKIT_CHECK )); then
        if modkit modbam check-tags "$work/sorted.bam" --head "$MODKIT_CHECK_READS" \
            --mapped-only -t "$MODKIT_THREADS" > "$outdir/logs/modkit_check_tags.txt" 2>&1; then
            touch "$outdir/.modkit_check.OK"
        else
            touch "$outdir/.modkit_check.WARNING"
            echo 'WARNING: Modified-base tag check reported a problem.' >&2
        fi
    fi

    mv -f -- "$work/sorted.bam" "$sorted"
    mv -f -- "$work/sorted.bam.bai" "$sorted.bai"
    if (( KEEP_UNSORTED )); then
        mv -f -- "$work/aligned.bam" "$unsorted"
    else
        rm -f -- "$unsorted"
    fi
    touch "$outdir/.alignment_complete"
    echo "Completed: $sorted"
)
export -f align_sample
export REF REF_LABEL OUT_ROOT DORADO_THREADS SORT_THREADS SORT_MEM_PER_THREAD
export MODKIT_THREADS MODKIT_CHECK_READS RUN_MODKIT_CHECK KEEP_UNSORTED

# Only discover one combined BAM per immediate sample directory.
list=$(mktemp)
trap 'rm -f -- "$list"' EXIT
find "$INPUT_ROOT" -mindepth 2 -maxdepth 2 -type f -name '*_combined.bam' -print0 \
    | LC_ALL=C sort -z > "$list"
[[ -s "$list" ]] || { echo 'No combined BAMs found.' >&2; exit 1; }
# Prevent concurrent writes when a sample directory contains multiple combined BAMs.
declare -A seen=()
while IFS= read -r -d '' bam; do
    sample=$(basename -- "$(dirname -- "$bam")")
    [[ "$sample" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]
    [[ ! -v 'seen[$sample]' ]] || { echo "Duplicate sample BAM: $sample" >&2; exit 1; }
    seen[$sample]=1
done < "$list"

status=0
xargs -0 -r -n 1 -P "$MAX_JOBS" bash -c 'align_sample "$1"' _ < "$list" || status=$?
failed=0
printf 'sample_id\talignment_status\tmodified_base_check\n' > "$OUT_ROOT/alignment_summary.tsv"
while IFS= read -r -d '' bam; do
    sample=$(basename -- "$(dirname -- "$bam")")
    outdir="$OUT_ROOT/$sample"
    result=complete
    tag_status=not_run
    if [[ ! -f "$outdir/.alignment_complete" ]]; then result=failed; failed=1; fi
    if [[ -f "$outdir/.modkit_check.OK" ]]; then tag_status=pass; fi
    if [[ -f "$outdir/.modkit_check.WARNING" ]]; then tag_status=warning; fi
    printf '%s\t%s\t%s\n' "$sample" "$result" "$tag_status" >> "$OUT_ROOT/alignment_summary.tsv"
done < "$list"
(( status == 0 && failed == 0 )) || { echo 'One or more alignments failed. Review sample logs.' >&2; exit 1; }
echo "Alignment completed for $REF_LABEL. Review the modified-base check summary."
