#!/usr/bin/env bash
set -euo pipefail

# Joint SV calling from sample-level Sniffles2 SNF files.
# Usage: bash run_sniffles2_cohort.sh <snf_manifest> <reference_label> <output_directory>
# Optional environment variables: THREADS (default: 64), SNIFFLES, BCFTOOLS.

usage() {
    echo "Usage: bash $0 <snf_manifest> <reference_label> <output_directory>" >&2
}

if [[ $# -ne 3 ]]; then
    usage
    exit 1
fi

SNF_LIST="$1"
REFERENCE="$2"
OUTDIR="$3"
THREADS="${THREADS:-64}"
SNIFFLES="${SNIFFLES:-sniffles}"
BCFTOOLS="${BCFTOOLS:-bcftools}"

[[ -s "$SNF_LIST" && -r "$SNF_LIST" ]] || { echo "Missing, empty or unreadable SNF manifest: $SNF_LIST" >&2; exit 1; }
[[ "$REFERENCE" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "Invalid reference label." >&2; exit 1; }
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "THREADS must be a positive integer." >&2; exit 1; }
command -v "$SNIFFLES" >/dev/null 2>&1 || { echo "Sniffles2 not found: $SNIFFLES" >&2; exit 1; }
command -v "$BCFTOOLS" >/dev/null 2>&1 || { echo "BCFtools not found: $BCFTOOLS" >&2; exit 1; }

mkdir -p "$OUTDIR"
PREFIX="cohort.sniffles2.${REFERENCE}"
RAW_NAME="${PREFIX}.unsorted.vcf"
SORTED_NAME="${PREFIX}.vcf.gz"
TAGGED_NAME="${PREFIX}.tags.vcf.gz"
LOG="${OUTDIR}/${PREFIX}.log"

# Refuse to reuse previous cohort results: a changed SNF manifest requires
# a fresh joint call. This also prevents accidental overwriting of prior runs.
for name in "$RAW_NAME" "$SORTED_NAME" "${SORTED_NAME}.tbi" \
            "$TAGGED_NAME" "${TAGGED_NAME}.tbi"; do
    if [[ -e "${OUTDIR}/${name}" || -L "${OUTDIR}/${name}" ]]; then
        echo "Output already exists: ${OUTDIR}/${name}. Use a fresh output directory." >&2
        exit 1
    fi
done

# Stage intermediate files on the same filesystem as the final outputs.
WORK=$(mktemp -d "${OUTDIR}/.sniffles2.XXXXXX")
cleanup() {
    local rc=$?
    trap - EXIT
    rm -rf -- "$WORK"
    if (( rc != 0 )); then
        printf 'Pipeline failed (exit %s); review %s\n' "$rc" "$LOG" >&2
    fi
    exit "$rc"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

RAW_VCF="${WORK}/${RAW_NAME}"
SORTED_VCF="${WORK}/${SORTED_NAME}"
TAGGED_VCF="${WORK}/${TAGGED_NAME}"
mkdir -p "${WORK}/sort"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$LOG"
}

run() {
    "$@" 2>&1 | tee -a "$LOG"
}

log "Sniffles2 cohort joint calling"
log "Reference label: $REFERENCE"
log "SNF manifest: $SNF_LIST"
log "Threads: $THREADS"
log "Software versions:"
run "$SNIFFLES" --version
run "$BCFTOOLS" --version

# 1. Jointly call and genotype SVs from the sample-level SNF files.
# A plain VCF is used as the intermediate; compression follows sorting.
log "Step 1: Multisample SV calling"
run "$SNIFFLES" \
    --input "$SNF_LIST" \
    --vcf "$RAW_VCF" \
    --threads "$THREADS"
[[ -s "$RAW_VCF" ]] || { log "ERROR: Missing or empty raw VCF."; exit 1; }

# 2. Coordinate-sort and BGZF-compress the multisample VCF.
log "Step 2: VCF sorting and compression"
run "$BCFTOOLS" sort \
    --temp-dir "${WORK}/sort/" \
    --output-type z \
    --output "$SORTED_VCF" \
    "$RAW_VCF"
[[ -s "$SORTED_VCF" ]] || { log "ERROR: Missing or empty sorted VCF."; exit 1; }

# 3. Index the sorted cohort VCF.
log "Step 3: Indexing sorted VCF"
run "$BCFTOOLS" index --threads "$THREADS" --tbi --force "$SORTED_VCF"

# 4. Calculate genotype-derived cohort INFO annotations.
# AC: alternate allele count; AN: total called alleles;
# AF: alternate allele frequency; NS: samples with data.
log "Step 4: Adding AC, AN, AF and NS annotations"
run "$BCFTOOLS" +fill-tags "$SORTED_VCF" \
    --output-type z \
    --output "$TAGGED_VCF" \
    -- -t AC,AN,AF,NS
[[ -s "$TAGGED_VCF" ]] || { log "ERROR: Missing or empty annotated VCF."; exit 1; }

# 5. Index the annotated cohort VCF.
log "Step 5: Indexing annotated VCF"
run "$BCFTOOLS" index --threads "$THREADS" --tbi --force "$TAGGED_VCF"

# 6. Report sample and VCF record counts and SVTYPE distribution.
# Record counts are not necessarily equivalent to ALT-allele/event counts.
log "Step 6: Basic cohort validation"
N_SAMPLES=$("$BCFTOOLS" query -l "$TAGGED_VCF" | wc -l)
N_RECORDS=$("$BCFTOOLS" view -H "$TAGGED_VCF" | wc -l)
log "Samples: $N_SAMPLES"
log "VCF records: $N_RECORDS"
(( N_SAMPLES > 0 )) || { log "ERROR: No samples in the final VCF."; exit 1; }
log "SVTYPE record counts:"
"$BCFTOOLS" query -f '%INFO/SVTYPE\n' "$TAGGED_VCF" \
    | LC_ALL=C sort | uniq -c | sort -nr | tee -a "$LOG"

# 7. Inspect the first ten records and their cohort INFO annotations.
# awk consumes the full stream, avoiding SIGPIPE from head under pipefail.
log "Step 7: Example cohort annotations (first 10 records)"
log "CHROM  POS  SVTYPE  AC  AN  AF  NS"
"$BCFTOOLS" query \
    -f '%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/AC\t%INFO/AN\t%INFO/AF\t%INFO/NS\n' \
    "$TAGGED_VCF" | awk 'NR <= 10' | tee -a "$LOG"

# Publish outputs only after all calling, annotation and validation steps finish.
for name in "$RAW_NAME" "$SORTED_NAME" "${SORTED_NAME}.tbi" \
            "$TAGGED_NAME" "${TAGGED_NAME}.tbi"; do
    [[ -s "${WORK}/${name}" ]] || { log "ERROR: Missing output: $name"; exit 1; }
done
for name in "$RAW_NAME" "$SORTED_NAME" "${SORTED_NAME}.tbi" \
            "$TAGGED_NAME" "${TAGGED_NAME}.tbi"; do
    mv -- "${WORK}/${name}" "${OUTDIR}/${name}"
done
log "Pipeline completed. Final VCF: ${OUTDIR}/${TAGGED_NAME}"
