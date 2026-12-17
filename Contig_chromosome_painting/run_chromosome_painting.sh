#!/usr/bin/env bash
# Run from the data directory; all input/output defaults are relative to it.
set -euo pipefail
script_dir=$(dirname -- "${BASH_SOURCE[0]}")
export MPLBACKEND=Agg
metadata_args=()
if [[ -f sample_metadata.tsv ]]; then metadata_args=(--metadata sample_metadata.tsv); fi
python -u "$script_dir/make_chromosome_painting.py" \
    --chm13-paf paf/CHM13.sample_haplotypes.primary.paf \
    --grch38-paf paf/GRCh38.sample_haplotypes.primary.paf \
    --chm13-fai CHM13.primary.fa.fai \
    --grch38-fai GRCh38.primary.fa.fai \
    --manifest assemblies.tsv \
    --outdir chromosome_painting_results \
    --modes all --min-mapq 10 --min-aligned-bp 10000 \
    --placement best --overlap stack --columns 5 --panels-per-page 10 \
    --formats png svg pdf --dpi 300 \
    "${metadata_args[@]}" "$@"
