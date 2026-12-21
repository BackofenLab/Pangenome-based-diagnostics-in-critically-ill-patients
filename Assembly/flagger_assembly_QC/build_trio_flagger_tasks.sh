#!/usr/bin/env bash
set -euo pipefail

# Build one Flagger task per patient by joining:
#   1) trio hifiasm assembly directories
#   2) a reads manifest containing sample_id and read_paths
#
# Usage:
#   ./build_trio_flagger_tasks.sh ASSEMBLY_ROOT READS_TSV [OUTPUT_TSV]
#
# READS_TSV format (tab-delimited):
#   sample_id    read_paths
#   SAMPLE_001  reads/proband.fastq.gz
#
# Multiple FASTQ files for one sample may be comma-separated:
#   SAMPLE_001  reads/a.fastq.gz,reads/b.fastq.gz

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: $0 ASSEMBLY_ROOT READS_TSV [OUTPUT_TSV]" >&2
    exit 1
fi

ASSEMBLY_ROOT="$(realpath -e "$1")"
READS_TSV="$(realpath -e "$2")"
OUTPUT_TSV="$(realpath -m "${3:-trio_flagger_tasks.tsv}")"
[[ -d "$ASSEMBLY_ROOT" ]] || { echo "ERROR: assembly root is not a directory" >&2; exit 1; }
[[ "$OUTPUT_TSV" != "$READS_TSV" ]] || { echo "ERROR: output must differ from input" >&2; exit 1; }
mkdir -p "$(dirname "$OUTPUT_TSV")"
ISSUES_TSV="${OUTPUT_TSV%.tsv}.issues.tsv"

[[ -s "$READS_TSV" ]] || {
    echo "ERROR: reads TSV is missing or empty: $READS_TSV" >&2
    exit 1
}

declare -A READS_BY_SAMPLE

while IFS=$'\t' read -r sample_id read_paths extra; do
    sample_id="${sample_id//$'\r'/}"
    read_paths="${read_paths//$'\r'/}"

    [[ -z "$sample_id" ]] && continue
    [[ "$sample_id" == "sample_id" ]] && continue
    [[ "$sample_id" =~ ^# ]] && continue
    [[ "$sample_id" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "ERROR: invalid sample id: $sample_id" >&2; exit 1; }

    if [[ -z "$read_paths" ]]; then
        echo "WARNING: no read path for $sample_id" >&2
        continue
    fi

    if [[ -n "${READS_BY_SAMPLE[$sample_id]:-}" ]]; then
        echo "ERROR: duplicate sample in reads TSV: $sample_id" >&2
        exit 1
    fi

    READS_BY_SAMPLE["$sample_id"]="$read_paths"
done < "$READS_TSV"

printf 'sample_id\thap1_gfa\thap2_gfa\tread_paths\n' > "$OUTPUT_TSV"
printf 'sample_id\tissue_type\tdetails\n' > "$ISSUES_TSV"

n_tasks=0
declare -A SEEN

while IFS= read -r -d '' sample_dir; do
    sample_id="$(basename "$sample_dir")"
    [[ "$sample_id" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || continue
    SEEN["$sample_id"]=1

    mapfile -t hap1_hits < <(
        find "$sample_dir" -maxdepth 1 -type f \
            -name '*.asm.dip.hap1.p_ctg.gfa' \
            ! -name '*.noseq.gfa' | sort
    )

    mapfile -t hap2_hits < <(
        find "$sample_dir" -maxdepth 1 -type f \
            -name '*.asm.dip.hap2.p_ctg.gfa' \
            ! -name '*.noseq.gfa' | sort
    )

    if [[ ${#hap1_hits[@]} -ne 1 ]]; then
        printf '%s\t%s\t%s\n' \
            "$sample_id" "HAP1_GFA_COUNT" "found=${#hap1_hits[@]}" \
            >> "$ISSUES_TSV"
        continue
    fi

    if [[ ${#hap2_hits[@]} -ne 1 ]]; then
        printf '%s\t%s\t%s\n' \
            "$sample_id" "HAP2_GFA_COUNT" "found=${#hap2_hits[@]}" \
            >> "$ISSUES_TSV"
        continue
    fi

    read_paths="${READS_BY_SAMPLE[$sample_id]:-}"

    if [[ -z "$read_paths" ]]; then
        printf '%s\t%s\t%s\n' \
            "$sample_id" "MISSING_READS_MANIFEST_ENTRY" "$READS_TSV" \
            >> "$ISSUES_TSV"
        continue
    fi

    IFS=',' read -r -a reads_array <<< "$read_paths"
    reads_ok=1

    for i in "${!reads_array[@]}"; do
        read_file="${reads_array[$i]}"
        read_file="${read_file#"${read_file%%[![:space:]]*}"}"
        read_file="${read_file%"${read_file##*[![:space:]]}"}"

        if [[ "$read_file" != /* ]]; then read_file="$(dirname "$READS_TSV")/$read_file"; fi
        if [[ ! -s "$read_file" ]]; then
            printf '%s\t%s\t%s\n' \
                "$sample_id" "READ_FILE_MISSING_OR_EMPTY" "$read_file" \
                >> "$ISSUES_TSV"
            reads_ok=0
        else
            reads_array[$i]="$(realpath -e "$read_file")"
        fi
    done

    [[ "$reads_ok" -eq 1 ]] || continue
    read_paths="$(IFS=,; echo "${reads_array[*]}")"

    printf '%s\t%s\t%s\t%s\n' \
        "$sample_id" \
        "${hap1_hits[0]}" \
        "${hap2_hits[0]}" \
        "$read_paths" \
        >> "$OUTPUT_TSV"

    n_tasks=$((n_tasks + 1))

done < <(
    find "$ASSEMBLY_ROOT" \
        -mindepth 1 -maxdepth 1 \
        -type d \
        -print0 | sort -z
)

for sample_id in "${!READS_BY_SAMPLE[@]}"; do
    if [[ -z "${SEEN[$sample_id]:-}" ]]; then
        printf '%s\tMISSING_ASSEMBLY_DIRECTORY\t%s\n' "$sample_id" "$ASSEMBLY_ROOT" >> "$ISSUES_TSV"
    fi
done

echo "Tasks written:  $n_tasks"
echo "Task manifest:  $OUTPUT_TSV"
echo "Issue report:   $ISSUES_TSV"

if [[ "$n_tasks" -eq 0 ]]; then
    echo "ERROR: no valid tasks were created." >&2
    exit 1
fi
