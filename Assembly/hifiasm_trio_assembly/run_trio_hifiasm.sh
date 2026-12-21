#!/usr/bin/env bash
set -euo pipefail

# Trio-based ONT assembly with parental CRAMs and Yak.
# Activate a software environment containing samtools, yak and hifiasm first.
usage() {
    echo "Usage: $0 SAMPLE_ID CHILD_ONT_FASTQ FATHER_CRAM MOTHER_CRAM CRAM_REFERENCE_FASTA OUTPUT_ROOT [THREADS]" >&2
}
if [[ $# -lt 6 || $# -gt 7 ]]; then usage; exit 1; fi

sample_id="$1"
child_reads="$2"
father_cram="$3"
mother_cram="$4"
cram_ref="$5"
out_root="$6"
threads="${7:-${SLURM_CPUS_PER_TASK:-32}}"

[[ "$sample_id" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || {
    echo "ERROR: invalid sample identifier" >&2; exit 1;
}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: THREADS must be a positive integer" >&2; exit 1;
}
for tool in samtools yak hifiasm gzip realpath; do
    command -v "$tool" >/dev/null || { echo "ERROR: missing tool: $tool" >&2; exit 1; }
done
for file in "$child_reads" "$father_cram" "$mother_cram" "$cram_ref"; do
    [[ -s "$file" && -f "$file" ]] || { echo "ERROR: missing or empty input: $file" >&2; exit 1; }
done
case "$child_reads" in
    *.fastq|*.fq|*.fastq.gz|*.fq.gz) ;;
    *) echo "ERROR: child input must be FASTQ or compressed FASTQ" >&2; exit 1 ;;
esac
child_reads="$(realpath -e "$child_reads")"
father_cram="$(realpath -e "$father_cram")"
mother_cram="$(realpath -e "$mother_cram")"
cram_ref="$(realpath -e "$cram_ref")"
[[ "$father_cram" != "$mother_cram" ]] || { echo "ERROR: parent inputs must differ" >&2; exit 1; }
case "$cram_ref" in
    *.gz) echo "ERROR: provide an uncompressed, indexed CRAM reference FASTA" >&2; exit 1 ;;
esac
[[ -s "${cram_ref}.fai" ]] || { echo "ERROR: index the reference with samtools faidx first" >&2; exit 1; }

mkdir -p "$out_root"
out_root="$(realpath -e "$out_root")"
sample_dir="$out_root/$sample_id"
# Never overwrite previous runs or mix intermediate files from different runs.
mkdir "$sample_dir" || { echo "ERROR: use a new output root or sample directory" >&2; exit 1; }
mkdir "$sample_dir/parental" "$sample_dir/assembly" "$sample_dir/logs" "$sample_dir/tmp"
export TMPDIR="$sample_dir/tmp"

father_fq="$sample_dir/parental/${sample_id}.father.fq.gz"
mother_fq="$sample_dir/parental/${sample_id}.mother.fq.gz"
father_yak="$sample_dir/parental/${sample_id}.father.yak"
mother_yak="$sample_dir/parental/${sample_id}.mother.yak"
asm_prefix="$sample_dir/assembly/${sample_id}.asm"

exec > >(tee -a "$sample_dir/logs/workflow.log") 2>&1
trap 'rc=$?; echo "ERROR: workflow failed (exit $rc); inspect the logs and use a new output directory." >&2; exit "$rc"' ERR

{
    printf 'sample_id\t%s\n' "$sample_id"
    printf 'child_reads\t%s\n' "$child_reads"
    printf 'father_cram\t%s\n' "$father_cram"
    printf 'mother_cram\t%s\n' "$mother_cram"
    printf 'cram_reference\t%s\n' "$cram_ref"
    printf 'threads\t%s\n' "$threads"
    printf 'yak_k\t31\n'
    printf 'yak_b\t37\n'
    printf 'hifiasm_mode\tont_trio\n'
} > "$sample_dir/run_parameters.tsv"
{
    echo "samtools:"
    samtools --version || true
    echo "hifiasm:"
    hifiasm --version || true
    echo "yak executable:"
    command -v yak
    echo "yak help/version output:"
    yak || true
} > "$sample_dir/logs/software_versions.txt" 2>&1

# Decode the complete CRAM using the exact reference with which it was encoded.
# Collate by read name, then export primary reads to a single FASTQ per parent.
# Read pairing order is not required by Yak's k-mer counting.
cram_to_fastq() {
    local cram="$1" fq="$2"
    samtools view -u -T "$cram_ref" "$cram" |
        samtools collate -u -O - |
        samtools fastq -n -F 0x900 - |
        gzip -c > "${fq}.tmp"
    # Confirm that the compressed stream contains at least one read header.
    # Consume the complete stream to avoid SIGPIPE under pipefail.
    gzip -dc "${fq}.tmp" | awk 'NR==1 { ok=substr($0,1,1)=="@" } END { exit !(NR>=4 && ok && NR%4==0) }'
    mv "${fq}.tmp" "$fq"
}

echo "[1/3] Converting paternal CRAM and counting paternal k-mers"
cram_to_fastq "$father_cram" "$father_fq"
yak count -k31 -b37 -t"${threads}" -o "${father_yak}" "${father_fq}"
[[ -s "$father_yak" ]] || { echo "ERROR: paternal Yak file missing" >&2; exit 1; }

echo "[2/3] Converting maternal CRAM and counting maternal k-mers"
cram_to_fastq "$mother_cram" "$mother_fq"
yak count -k31 -b37 -t"${threads}" -o "${mother_yak}" "${mother_fq}"
[[ -s "$mother_yak" ]] || { echo "ERROR: maternal Yak file missing" >&2; exit 1; }

echo "[3/3] Running trio-based ONT assembly"
hifiasm --ont -o "${asm_prefix}" -t "${threads}" \
    -1 "${father_yak}" -2 "${mother_yak}" "${child_reads}" \
    2> "$sample_dir/logs/hifiasm.log"

for hap in 1 2; do
    gfa="${asm_prefix}.dip.hap${hap}.p_ctg.gfa"
    [[ -s "$gfa" ]] || { echo "ERROR: expected assembly missing: $gfa" >&2; exit 1; }
    printf '%s\t%s\n' "hap${hap}_gfa" "$gfa" >> "$sample_dir/run_parameters.tsv"
done
touch "$sample_dir/DONE"
echo "Completed: $sample_dir"
