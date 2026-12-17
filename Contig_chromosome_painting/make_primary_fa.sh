#!/usr/bin/env bash
# Extract the 24 primary nuclear chromosomes from each reference.
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo "Usage: $0 CHM13.fa GRCh38.fa [output_directory]" >&2; exit 2; }
command -v samtools >/dev/null
out=${3:-.}
mkdir -p "$out"
chroms=(); for i in {1..22}; do chroms+=("chr$i"); done; chroms+=(chrX chrY)
for label in CHM13 GRCh38; do
    if [[ $label == CHM13 ]]; then ref=$1; else ref=$2; fi
    [[ -s "$ref" ]] || { echo "Missing reference: $ref" >&2; exit 1; }
    dest="$out/$label.primary.fa"
    [[ ! -e "$dest" && ! -e "$dest.fai" ]] || { echo "Output exists: $dest" >&2; exit 1; }
    samtools faidx "$ref"
    for c in "${chroms[@]}"; do
        awk -F '\t' -v c="$c" '$1==c {found=1} END {exit !found}' "$ref.fai" || { echo "Missing $c in $ref" >&2; exit 1; }
    done
    tmp="$dest.tmp.$$"
    trap 'rm -f -- "$tmp" "$tmp.fai"' EXIT
    samtools faidx "$ref" "${chroms[@]}" > "$tmp"
    samtools faidx "$tmp"
    [[ $(wc -l < "$tmp.fai") == 24 ]]
    mv "$tmp" "$dest"; mv "$tmp.fai" "$dest.fai"
    cut -f1 "$dest.fai" > "$out/$label.primary.reference_seqids.txt"
    trap - EXIT
    printf '%s\t%s\n' "$label" "$dest"
done
