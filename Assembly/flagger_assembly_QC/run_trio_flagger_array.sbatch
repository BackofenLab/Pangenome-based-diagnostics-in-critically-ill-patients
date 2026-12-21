#!/usr/bin/env bash
#SBATCH --job-name=trio_flagger
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=60
#SBATCH --time=72:00:00
#SBATCH --mem=100G
#SBATCH --output=flagger_%A_%a.out
#SBATCH --error=flagger_%A_%a.err

set -euo pipefail

# One SLURM array element processes one patient:
#   paternal trio assembly + maternal trio assembly + proband ONT reads
#
# Submit:
#   sbatch --array=1-N%MAX_CONCURRENT run_trio_flagger_array.sbatch TASKS_TSV CONTAINER ALPHA_TSV RESULTS_DIR
#
# Set RUN_CONSERVATIVE=1 at submission to additionally create the optional
# assembly-to-self alignment and conservative Flagger BED:
#   RUN_CONSERVATIVE=1 sbatch ...

if [[ $# -ne 4 ]]; then
    echo "Usage: sbatch --array=1-N $0 TASKS_TSV CONTAINER ALPHA_TSV RESULTS_DIR" >&2
    exit 1
fi

TASKS_TSV="$(readlink -f "$1")"
TASK_ID="${SLURM_ARRAY_TASK_ID:-}"

[[ "$TASK_ID" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: SLURM_ARRAY_TASK_ID is not set." >&2
    exit 1
}

[[ -s "$TASKS_TSV" ]] || {
    echo "ERROR: missing task manifest: $TASKS_TSV" >&2
    exit 1
}

task_line="$(sed -n "$((TASK_ID + 1))p" "$TASKS_TSV")"

[[ -n "$task_line" ]] || {
    echo "ERROR: no task row for array index $TASK_ID" >&2
    exit 1
}

IFS=$'\t' read -r SAMPLE_ID HAP1_GFA HAP2_GFA READ_PATHS <<< "$task_line"

# ============================================================
# USER-SUPPLIED LOCATIONS
# ============================================================

[[ "$SAMPLE_ID" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || {
    echo "ERROR: invalid sample identifier." >&2
    exit 1
}
SIF="$(realpath -e "$2")"
ALPHA_TSV="$(realpath -e "$3")"
RESULTS_ROOT="$(realpath -m "$4")"
OUTDIR="${RESULTS_ROOT}/${SAMPLE_ID}"
MANIFEST_DIR="$(dirname "$TASKS_TSV")"
resolve_input() {
    if [[ "$1" = /* ]]; then realpath -e "$1"; else realpath -e "$MANIFEST_DIR/$1"; fi
}
HAP1_GFA="$(resolve_input "$HAP1_GFA")"
HAP2_GFA="$(resolve_input "$HAP2_GFA")"

THREADS="${SLURM_CPUS_PER_TASK:-60}"
SORT_THREADS="${SORT_THREADS:-16}"
WINDOW_LEN=8000
export LC_ALL=C
RUN_CONSERVATIVE="${RUN_CONSERVATIVE:-0}"
FORCE="${FORCE:-0}"

mkdir -p "$OUTDIR"/{assembly,logs,mapping,hmm_flagger_outputs,qc,tmp}

LOG="$OUTDIR/logs/${SAMPLE_ID}.trio_flagger.log"
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "Sample:            $SAMPLE_ID"
echo "Paternal GFA:      $HAP1_GFA"
echo "Maternal GFA:      $HAP2_GFA"
echo "Reads:             $READ_PATHS"
echo "Output:            $OUTDIR"
echo "Job ID:            ${SLURM_JOB_ID:-NA}"
echo "Array task:        $TASK_ID"
echo "Threads:           $THREADS"
echo "Conservative BED:  $RUN_CONSERVATIVE"
echo "Start:             $(date --iso-8601=seconds)"
echo "============================================================"

# ============================================================
# SOFTWARE
# ============================================================

# Activate the required software environment before submitting this script.
# Bind only the output directory and the directory containing the model.
CONTAINER_ARGS=(--bind "$OUTDIR:$OUTDIR" --bind "$(dirname "$ALPHA_TSV"):$(dirname "$ALPHA_TSV"):ro")

for tool in python3 singularity gfatools minimap2 samtools awk sort comm stat sha256sum; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: required tool not found: $tool" >&2
        exit 1
    }
done

echo "Singularity: $(singularity --version)"
echo "gfatools:    $(command -v gfatools)"
echo "minimap2:    $(minimap2 --version)"
echo "samtools:    $(samtools --version | head -n1)"

# ============================================================
# INPUT VALIDATION
# ============================================================

for file in "$HAP1_GFA" "$HAP2_GFA" "$SIF" "$ALPHA_TSV"; do
    [[ -s "$file" ]] || {
        echo "ERROR: missing or empty input: $file" >&2
        exit 1
    }
done

[[ "$HAP1_GFA" != *.noseq.gfa ]] || {
    echo "ERROR: hap1 input is a no-sequence GFA." >&2
    exit 1
}
[[ "$HAP2_GFA" != *.noseq.gfa ]] || {
    echo "ERROR: hap2 input is a no-sequence GFA." >&2
    exit 1
}

IFS=',' read -r -a READ_FILES <<< "$READ_PATHS"

if [[ ${#READ_FILES[@]} -eq 0 ]]; then
    echo "ERROR: no read files parsed." >&2
    exit 1
fi

for i in "${!READ_FILES[@]}"; do
    READ_FILES[$i]="${READ_FILES[$i]#"${READ_FILES[$i]%%[![:space:]]*}"}"
    READ_FILES[$i]="${READ_FILES[$i]%"${READ_FILES[$i]##*[![:space:]]}"}"

    READ_FILES[$i]="$(resolve_input "${READ_FILES[$i]}")"
    [[ -s "${READ_FILES[$i]}" ]] || {
        echo "ERROR: missing or empty read file: ${READ_FILES[$i]}" >&2
        exit 1
    }

    case "${READ_FILES[$i]}" in
        *.fastq|*.fq|*.fastq.gz|*.fq.gz)
            ;;
        *)
            echo "ERROR: this script expects original FASTQ/FQ input, not a T2T BAM:"
            echo "       ${READ_FILES[$i]}"
            echo "Use BAM only after confirming it contains every read and its sequence."
            exit 1
            ;;
    esac
done

# ============================================================
# INPUT SIGNATURE / STALE OUTPUT PROTECTION
# ============================================================

SIGNATURE_FILE="$OUTDIR/input_signature.sha256"
CURRENT_SIGNATURE="$(
    {
        stat -Lc '%n\t%s\t%Y' "$HAP1_GFA" "$HAP2_GFA" "$SIF" "$ALPHA_TSV"
        for file in "${READ_FILES[@]}"; do
            stat -Lc '%n\t%s\t%Y' "$file"
        done
        printf 'window_len\t%s\n' "$WINDOW_LEN"
        printf 'mapping_preset\tmap-ont\n'
        printf 'lowq_inputs\n'
        for file in "${HAP1_GFA%.gfa}.lowQ.bed" "${HAP2_GFA%.gfa}.lowQ.bed"; do
            if [[ -f "$file" ]]; then stat -Lc '%n\t%s\t%Y' "$file"; else printf 'missing\t%s\n' "$file"; fi
        done
    } | sha256sum | awk '{print $1}'
)"

if [[ -s "$SIGNATURE_FILE" ]]; then
    PREVIOUS_SIGNATURE="$(cat "$SIGNATURE_FILE")"

    if [[ "$PREVIOUS_SIGNATURE" != "$CURRENT_SIGNATURE" ]]; then
        if [[ "$FORCE" != "1" ]]; then
            echo "ERROR: inputs/settings changed since the previous run."
            echo "Previous signature: $PREVIOUS_SIGNATURE"
            echo "Current signature:  $CURRENT_SIGNATURE"
            echo "Re-submit with FORCE=1 only if replacing the previous outputs."
            exit 1
        fi

        echo "FORCE=1: removing stale derived outputs."
        rm -f "$OUTDIR/coverage_file.cov.gz" "$OUTDIR/coverage_file.cov.gz.index" "$OUTDIR/DONE" "$OUTDIR/bam2cov.done" "$OUTDIR/hmm_flagger.done"
        rm -rf \
            "$OUTDIR/assembly" \
            "$OUTDIR/mapping" \
            "$OUTDIR/hmm_flagger_outputs" \
            "$OUTDIR/qc" \
            "$OUTDIR/tmp"

        mkdir -p "$OUTDIR"/{assembly,mapping,hmm_flagger_outputs,qc,tmp}
    fi
fi

if [[ ! -s "$SIGNATURE_FILE" && ( -e "$OUTDIR/coverage_file.cov.gz" || -e "$OUTDIR/hmm_flagger_outputs/final_flagger_prediction.bed" ) ]]; then
    echo "ERROR: existing unsigned outputs; use a new results directory." >&2
    exit 1
fi
printf '%s\n' "$CURRENT_SIGNATURE" > "$SIGNATURE_FILE"
rm -f "$OUTDIR/DONE"

# ============================================================
# ASSEMBLY PREPARATION
# ============================================================

HAP1_FA="$OUTDIR/assembly/${SAMPLE_ID}.paternal.fa"
HAP2_FA="$OUTDIR/assembly/${SAMPLE_ID}.maternal.fa"
DIPLOID_FA="$OUTDIR/assembly/${SAMPLE_ID}.trio_diploid.fa"

convert_gfa() {
    local gfa="$1"
    local fasta="$2"
    local tmp="${fasta}.tmp"

    if [[ ! -s "$fasta" || "$gfa" -nt "$fasta" ]]; then
        gfatools gfa2fa "$gfa" > "$tmp"

        [[ -s "$tmp" ]] || {
            rm -f "$tmp"
            echo "ERROR: empty FASTA generated from $gfa" >&2
            exit 1
        }

        mv "$tmp" "$fasta"
    fi

    samtools faidx "$fasta"
}

echo "[1] Converting trio GFAs to FASTA"
convert_gfa "$HAP1_GFA" "$HAP1_FA"
convert_gfa "$HAP2_GFA" "$HAP2_FA"

cut -f1 "${HAP1_FA}.fai" | sort -u > "$OUTDIR/assembly/paternal_contigs.txt"
cut -f1 "${HAP2_FA}.fai" | sort -u > "$OUTDIR/assembly/maternal_contigs.txt"

DUPLICATE_CONTIGS="$OUTDIR/qc/duplicate_contig_names_between_haplotypes.txt"

comm -12 \
    "$OUTDIR/assembly/paternal_contigs.txt" \
    "$OUTDIR/assembly/maternal_contigs.txt" \
    > "$DUPLICATE_CONTIGS"

if [[ -s "$DUPLICATE_CONTIGS" ]]; then
    echo "ERROR: paternal and maternal assemblies share contig identifiers."
    echo "The two FASTAs must be renamed before concatenation."
    head "$DUPLICATE_CONTIGS"
    exit 1
fi

if [[ ! -s "$DIPLOID_FA" || "$HAP1_FA" -nt "$DIPLOID_FA" || "$HAP2_FA" -nt "$DIPLOID_FA" ]]; then
    cat "$HAP1_FA" "$HAP2_FA" > "${DIPLOID_FA}.tmp"
    mv "${DIPLOID_FA}.tmp" "$DIPLOID_FA"
fi

samtools faidx "$DIPLOID_FA"

N_PATERNAL="$(wc -l < "${HAP1_FA}.fai")"
N_MATERNAL="$(wc -l < "${HAP2_FA}.fai")"
N_DIPLOID="$(wc -l < "${DIPLOID_FA}.fai")"

[[ "$N_DIPLOID" -eq $((N_PATERNAL + N_MATERNAL)) ]] || {
    echo "ERROR: combined FASTA contig count is inconsistent." >&2
    exit 1
}

WHOLE_GENOME_BED="$OUTDIR/whole_genome.bed"
awk 'BEGIN{OFS="\t"} {print $1,0,$2}' "${DIPLOID_FA}.fai" > "$WHOLE_GENOME_BED"
awk 'BEGIN{OFS="\t"} {print $1,0,$2}' "${HAP1_FA}.fai" > "$OUTDIR/whole_genome.hap1.bed"
awk 'BEGIN{OFS="\t"} {print $1,0,$2}' "${HAP2_FA}.fai" > "$OUTDIR/whole_genome.hap2.bed"

# ============================================================
# COMBINE HIFIASM LOW-Q TRACKS IN MATCHING ASSEMBLY COORDINATES
# ============================================================

HAP1_LOWQ="${HAP1_GFA%.gfa}.lowQ.bed"
HAP2_LOWQ="${HAP2_GFA%.gfa}.lowQ.bed"
COMBINED_LOWQ="$OUTDIR/assembly/${SAMPLE_ID}.hifiasm_lowQ.combined.bed"
ANNOT_JSON="$OUTDIR/annotations_path.json"

if [[ -s "$HAP1_LOWQ" && -s "$HAP2_LOWQ" ]]; then
    {
        awk 'BEGIN{FS=OFS="\t"} !/^#/ && !/^track/ && !/^browser/ && NF>=3 {print}' "$HAP1_LOWQ"
        awk 'BEGIN{FS=OFS="\t"} !/^#/ && !/^track/ && !/^browser/ && NF>=3 {print}' "$HAP2_LOWQ"
    } | sort -k1,1 -k2,2n > "$COMBINED_LOWQ"

    python3 - "$ANNOT_JSON" "$WHOLE_GENOME_BED" "$COMBINED_LOWQ" <<'PYJSON'
import json, sys
with open(sys.argv[1], "w") as out:
    json.dump({"whole_genome": sys.argv[2], "hifiasm_lowQ": sys.argv[3]}, out)
PYJSON
else
    echo "WARNING: one or both hifiasm lowQ BEDs are missing."
    python3 - "$ANNOT_JSON" "$WHOLE_GENOME_BED" <<'PYJSON'
import json, sys
with open(sys.argv[1], "w") as out:
    json.dump({"whole_genome": sys.argv[2]}, out)
PYJSON
fi

# ============================================================
# MAP PROBAND ONT READS TO THE COMBINED DIPLOID ASSEMBLY
# ============================================================

BAM="$OUTDIR/mapping/${SAMPLE_ID}.reads_to_trio_diploid_assembly.bam"

echo "[2] Mapping ONT reads to combined paternal+maternal assembly"

if [[ ! -s "$BAM" ]]; then
    minimap2 \
        -t "$THREADS" \
        -ax map-ont \
        --eqx \
        --cs \
        --MD \
        -Y \
        -L \
        -y \
        -I8g \
        "$DIPLOID_FA" \
        "${READ_FILES[@]}" \
    | samtools sort \
        -@ "$SORT_THREADS" \
        -m 2G \
        -o "${BAM}.tmp" \
        -

    mv "${BAM}.tmp" "$BAM"
fi

samtools quickcheck -v "$BAM"
samtools index -@ "$SORT_THREADS" "$BAM"

samtools flagstat -@ "$SORT_THREADS" "$BAM" \
    > "$OUTDIR/mapping/${SAMPLE_ID}.flagstat.txt"

samtools stats -@ "$SORT_THREADS" "$BAM" \
    > "$OUTDIR/mapping/${SAMPLE_ID}.samtools_stats.txt"

# ============================================================
# BAM -> COVERAGE
# ============================================================

COV="$OUTDIR/coverage_file.cov.gz"

echo "[3] Running bam2cov"

if [[ ! -s "$COV" || ! -f "$OUTDIR/bam2cov.done" ]]; then
    rm -f "$COV" "${COV}.index" "$OUTDIR/bam2cov.done"
    singularity exec \
        "${CONTAINER_ARGS[@]}" \
        "$SIF" \
        bam2cov \
            --bam "$BAM" \
            --output "$COV" \
            --annotationJson "$ANNOT_JSON" \
            --threads "$THREADS" \
            --baselineAnnotation whole_genome
    [[ -s "$COV" ]] || exit 1
    touch "$OUTDIR/bam2cov.done"
fi

[[ -s "$COV" ]] || {
    echo "ERROR: bam2cov did not create $COV" >&2
    exit 1
}

# ============================================================
# HMM-FLAGGER
# ============================================================

FINAL_BED="$OUTDIR/hmm_flagger_outputs/final_flagger_prediction.bed"
FINAL_SUMMARY="$OUTDIR/hmm_flagger_outputs/prediction_summary_final.tsv"

echo "[4] Running HMM-Flagger with the ONT-R10 8-kb model"

if [[ ! -s "$FINAL_BED" || ! -s "$FINAL_SUMMARY" || ! -f "$OUTDIR/hmm_flagger.done" ]]; then
    rm -f "$OUTDIR/hmm_flagger.done"
    singularity exec \
        "${CONTAINER_ARGS[@]}" \
        "$SIF" \
        hmm_flagger \
            --input "$COV" \
            --outputDir "$OUTDIR/hmm_flagger_outputs" \
            --alphaTsv "$ALPHA_TSV" \
            --labelNames Err,Dup,Hap,Col \
            --threads "$THREADS" \
            --windowLen "$WINDOW_LEN"
    [[ -s "$FINAL_BED" && -s "$FINAL_SUMMARY" ]] || exit 1
    touch "$OUTDIR/hmm_flagger.done"
fi

[[ -s "$FINAL_BED" && -s "$FINAL_SUMMARY" ]] || {
    echo "ERROR: HMM-Flagger did not create the expected prediction and summary" >&2
    exit 1
}

# Split the combined final BED into paternal and maternal tracks while
# preserving the original assembly contig names and coordinates.
awk '
    NR==FNR {p[$1]=1; next}
    /^track/ || /^browser/ || /^#/ {print; next}
    $1 in p
' "$OUTDIR/assembly/paternal_contigs.txt" "$FINAL_BED" \
    > "$OUTDIR/hmm_flagger_outputs/final_flagger_prediction.paternal.bed"

awk '
    NR==FNR {m[$1]=1; next}
    /^track/ || /^browser/ || /^#/ {print; next}
    $1 in m
' "$OUTDIR/assembly/maternal_contigs.txt" "$FINAL_BED" \
    > "$OUTDIR/hmm_flagger_outputs/final_flagger_prediction.maternal.bed"

# ============================================================
# OPTIONAL CONSERVATIVE BED: ASSEMBLY-TO-SELF ALIGNMENT
# ============================================================

if [[ "$RUN_CONSERVATIVE" == "1" ]]; then
    SELF_BAM="$OUTDIR/mapping/${SAMPLE_ID}.diploid_assembly_self_homology.bam"
    CONSERVATIVE_BED="$OUTDIR/hmm_flagger_outputs/final_flagger_prediction.conservative.bed"

    echo "[5] Building optional assembly-to-self homology alignment"

    if [[ ! -s "$SELF_BAM" ]]; then
        minimap2 \
            -k19 \
            -a \
            -x asm5 \
            -D \
            -I8g \
            -t "$THREADS" \
            "$DIPLOID_FA" \
            "$DIPLOID_FA" \
        | samtools sort \
            -@ "$SORT_THREADS" \
            -m 2G \
            -o "${SELF_BAM}.tmp" \
            -

        mv "${SELF_BAM}.tmp" "$SELF_BAM"
    fi

    samtools quickcheck -v "$SELF_BAM"
    samtools index -@ "$SORT_THREADS" "$SELF_BAM"

    if [[ ! -s "$CONSERVATIVE_BED" ]]; then
        singularity exec \
            "${CONTAINER_ARGS[@]}" \
            "$SIF" \
            python3 "${FLAGGER_FILTER_SCRIPT:?Set FLAGGER_FILTER_SCRIPT to the installed container-internal filter script}" \
                --inputBam "$SELF_BAM" \
                --inputBed "$FINAL_BED" \
                --outputBed "$CONSERVATIVE_BED" \
                --threads "$THREADS"
    fi
else
    echo "[5] Conservative BED disabled; set RUN_CONSERVATIVE=1 to enable."
fi

# ============================================================
# PROVENANCE AND COMPLETION
# ============================================================

{
    printf 'sample_id\t%s\n' "$SAMPLE_ID"
    printf 'hap1_gfa\t%s\n' "$HAP1_GFA"
    printf 'hap2_gfa\t%s\n' "$HAP2_GFA"
    printf 'read_paths\t%s\n' "$READ_PATHS"
    printf 'diploid_fasta\t%s\n' "$DIPLOID_FA"
    printf 'minimap2_version\t%s\n' "$(minimap2 --version)"
    printf 'samtools_version\t%s\n' "$(samtools --version | head -n1)"
    printf 'flagger_container\t%s\n' "$SIF"
    printf 'alpha_tsv\t%s\n' "$ALPHA_TSV"
    printf 'window_len\t%s\n' "$WINDOW_LEN"
    printf 'input_signature\t%s\n' "$CURRENT_SIGNATURE"
    printf 'finish_time\t%s\n' "$(date --iso-8601=seconds)"
} > "$OUTDIR/provenance.tsv"

touch "$OUTDIR/DONE"

echo "============================================================"
echo "Completed: $(date --iso-8601=seconds)"
echo "Read-to-assembly BAM:"
echo "  $BAM"
echo "Combined Flagger BED:"
echo "  $FINAL_BED"
echo "Paternal Flagger BED:"
echo "  $OUTDIR/hmm_flagger_outputs/final_flagger_prediction.paternal.bed"
echo "Maternal Flagger BED:"
echo "  $OUTDIR/hmm_flagger_outputs/final_flagger_prediction.maternal.bed"
echo "Summary:"
echo "  $FINAL_SUMMARY"
echo "============================================================"
