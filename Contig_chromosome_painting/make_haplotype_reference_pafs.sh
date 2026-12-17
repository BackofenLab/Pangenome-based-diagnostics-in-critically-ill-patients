#!/usr/bin/env bash
# Align each haplotype independently; retain sample/haplotype-prefixed contig names.
# Manifest paths are interpreted relative to the invoking working directory.
set -euo pipefail
[[ $# == 4 ]] || { echo "Usage: $0 assemblies.tsv CHM13.primary.fa GRCh38.primary.fa output_directory" >&2; exit 2; }
manifest=$1; chm=$2; grch=$3; out=$4
threads=${THREADS_PER_JOB:-16}; jobs=${JOBS:-1}; preset=${PRESET:-asm20}; index_batch=${INDEX_BATCH:-8G}
[[ $threads =~ ^[1-9][0-9]*$ && $jobs =~ ^[1-9][0-9]*$ ]] || { echo 'THREADS_PER_JOB and JOBS must be positive integers' >&2; exit 2; }
command -v minimap2 >/dev/null
for f in "$manifest" "$chm" "$grch"; do [[ -s "$f" ]] || { echo "Missing: $f" >&2; exit 1; }; done
# Validate the manifest before launching any alignments; reject duplicate IDs.
[[ $(head -n1 "$manifest" | tr -d '\r' | cut -f1-3) == $'sample\thap\tfasta' ]] || { echo 'Expected sample, hap, fasta (tab-separated)' >&2; exit 2; }
declare -A seen=(); samples=(); haps=(); fastas=()
while IFS=$'\t' read -r sample hap fasta rest || [[ -n "${sample:-}" ]]; do
    fasta=${fasta%$'\r'}
    [[ -n "$sample" ]] || continue
    [[ $sample =~ ^[A-Za-z0-9_.-]+$ && $hap =~ ^[12]$ && -s "$fasta" ]] || { echo "Invalid manifest entry: $sample $hap $fasta" >&2; exit 1; }
    key="${sample}_hap${hap}"
    [[ ! ${seen[$key]+present} ]] || { echo "Duplicate sample/haplotype: $key" >&2; exit 1; }
    seen[$key]=1; samples+=("$sample"); haps+=("$hap"); fastas+=("$fasta")
done < <(tail -n +2 "$manifest")
(( ${#samples[@]} > 0 )) || { echo 'Empty manifest' >&2; exit 1; }
# Use a fresh output directory to avoid mixing indexes and PAFs from different runs.
if [[ -e "$out" ]]; then echo "Output directory already exists: $out (choose a new directory)" >&2; exit 1; fi
mkdir -p "$out/per_haplotype/CHM13" "$out/per_haplotype/GRCh38" "$out/logs"
printf 'minimap2\t%s\npreset\t%s\nindex_batch\t%s\nthreads_per_job\t%s\njobs\t%s\nsecondary\tno\n' "$(minimap2 --version)" "$preset" "$index_batch" "$threads" "$jobs" > "$out/alignment_parameters.tsv"
for label in CHM13 GRCh38; do
    if [[ $label == CHM13 ]]; then ref=$chm; else ref=$grch; fi
    minimap2 -x "$preset" -I "$index_batch" -d "$out/$label.primary.mmi" "$ref" 2> "$out/logs/$label.index.log"
done
run_one() (
    set -euo pipefail
    label=$1; sample=$2; hap=$3; fasta=$4
    dest="$out/per_haplotype/$label/${sample}_hap${hap}.paf"
    tmp="$dest.tmp.$BASHPID"
    trap 'rm -f -- "$tmp"' EXIT
    minimap2 -x "$preset" -I "$index_batch" --secondary=no -t "$threads" "$out/$label.primary.mmi" "$fasta" 2> "$out/logs/${label}.${sample}_hap${hap}.log" | awk -v prefix="${sample}_hap${hap}|" 'BEGIN{OFS="\t"} {$1=prefix $1; print}' > "$tmp"
    mv "$tmp" "$dest"
)
pids=()
wait_batch() {
    local failed=0 pid
    for pid in "${pids[@]}"; do if ! wait "$pid"; then failed=1; fi; done
    pids=(); return "$failed"
}
for i in "${!samples[@]}"; do
    for label in CHM13 GRCh38; do
        run_one "$label" "${samples[i]}" "${haps[i]}" "${fastas[i]}" & pids+=("$!")
        if (( ${#pids[@]} >= jobs )); then wait_batch || { echo 'Alignment failed; inspect logs' >&2; exit 1; }; fi
    done
done
wait_batch || { echo 'Alignment failed; inspect logs' >&2; exit 1; }
for label in CHM13 GRCh38; do
    combined="$out/$label.sample_haplotypes.primary.paf"
    : > "$combined"
    for i in "${!samples[@]}"; do cat "$out/per_haplotype/$label/${samples[i]}_hap${haps[i]}.paf" >> "$combined"; done
    printf '%s\t%s\n' "$label" "$combined"
done
