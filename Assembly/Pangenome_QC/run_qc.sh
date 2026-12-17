#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
[[ $# -ge 1 && $# -le 2 ]] || { echo "Usage: bash run_qc.sh config.sh [core|completeness|all|sample-qc]" >&2; exit 2; }
source "$(realpath "$1")"
MODE=${2:-core}
case "$MODE" in
    core|completeness|all|sample-qc) ;;
    *) echo "Unknown mode: $MODE" >&2; exit 2 ;;
esac
: "${RESULTS:?Set RESULTS}"
RESULTS=$(realpath -m "$RESULTS")
mkdir -p "$RESULTS/logs"
S="$HERE/scripts"
export CHM13_GBZ GRCH38_GBZ CHM13_REF GRCH38_REF
CHM13_GFA=${CHM13_EXISTING_GFA:-$RESULTS/01_primary/CHM13.primary.normalized.gfa.gz}
GRCH38_GFA=${GRCH38_EXISTING_GFA:-$RESULTS/01_primary/GRCh38.primary.normalized.gfa.gz}
export CHM13_GFA GRCH38_GFA
run() { local log=$1; shift; echo "Running $log"; "$@" 2>&1 | tee "$RESULTS/logs/$log.log"; }
if [[ "$MODE" == core || "$MODE" == all ]]; then
    for stage in 01_primary 02_cohort 03_graph_stats 04_walk_coverage 05_chromosomes 08_summary; do
        [[ ! -e "$RESULTS/$stage" ]] || {
            echo "Existing stage output: $RESULTS/$stage. Use a fresh RESULTS directory." >&2
            exit 1
        }
    done
    [[ ! -e "$RESULTS/CORE_COMPLETE" ]] || exit 1
    for x in "$CHM13_GBZ" "$GRCH38_GBZ" "$CHM13_REF" "$GRCH38_REF"; do [[ -s "$x" ]] || { echo "Missing $x" >&2; exit 1; }; done
    for t in vg samtools python3 gzip awk sha256sum; do command -v "$t" >/dev/null; done
    {
        vg version
        samtools --version
        python3 --version
        python3 -c 'import numpy, pandas, matplotlib; print("numpy", numpy.__version__); print("pandas", pandas.__version__); print("matplotlib", matplotlib.__version__)'
    } > "$RESULTS/software_versions.txt"
    if [[ -z ${CHM13_EXISTING_GFA:-} && -z ${GRCH38_EXISTING_GFA:-} ]]; then
        OUT="$RESULTS/01_primary" run 01_primary bash "$S/01_primary_graphs.sh"
    elif [[ -z ${CHM13_EXISTING_GFA:-} || -z ${GRCH38_EXISTING_GFA:-} ]]; then
        echo 'Provide both existing GFAs, or neither.' >&2; exit 1
    fi
    OUT="$RESULTS/02_cohort" run 02_cohort bash "$S/02_cohort_check.sh"
    mkdir -p "$RESULTS/03_graph_stats"
    run 03_CHM13 python3 "$S/03_graph_stats.py" --input "$CHM13_GFA" --output "$RESULTS/03_graph_stats/CHM13.tsv" --label CHM13 --reference-sample CHM13
    run 03_GRCh38 python3 "$S/03_graph_stats.py" --input "$GRCH38_GFA" --output "$RESULTS/03_graph_stats/GRCh38.tsv" --label GRCh38 --reference-sample GRCh38
    run 04_walks python3 "$S/04_walk_coverage.py" --chm13 "$CHM13_GFA" --grch38 "$GRCH38_GFA" --outdir "$RESULTS/04_walk_coverage" --expected-samples 22 --expected-haplotypes 44
    export CHM13_PRIMARY_GFA="$CHM13_GFA" GRCH38_PRIMARY_GFA="$GRCH38_GFA"
    export CHM13_WHOLE_STATS="$RESULTS/03_graph_stats/CHM13.tsv" GRCH38_WHOLE_STATS="$RESULTS/03_graph_stats/GRCh38.tsv"
    OUT="$RESULTS/05_chromosomes" run 05_chromosomes bash "$S/05_chromosome_comparison.sh"
    run 08_summary python3 "$S/08_summary_plots.py" --root "$RESULTS"
    touch "$RESULTS/CORE_COMPLETE"
fi
if [[ "$MODE" == completeness || "$MODE" == all ]]; then
    [[ -f "$RESULTS/CORE_COMPLETE" && -s "$RESULTS/02_cohort/CHM13.samples.txt" ]] || { echo 'Run core first.' >&2; exit 1; }
    [[ ! -e "$RESULTS/COMPLETENESS_COMPLETE" ]] || { echo 'Completeness already complete.' >&2; exit 1; }
    {
        command -v odgi >/dev/null && odgi version || true
        command -v minimap2 >/dev/null && minimap2 --version || true
    } > "$RESULTS/completeness_software_versions.txt" 2>&1
    mkdir -p "$RESULTS/07_completeness"
    for ref in CHM13 GRCh38; do
        if [[ $ref == CHM13 ]]; then fasta=$CHM13_REF; og=${CHM13_OG:-}; paf=${CHM13_PAF:-}; map=${CHM13_PATH_MAP:-}; else fasta=$GRCH38_REF; og=${GRCH38_OG:-}; paf=${GRCH38_PAF:-}; map=${GRCH38_PATH_MAP:-}; fi
        extra=()
        if [[ -n "$paf" ]]; then [[ -s "$paf" && -s "$map" ]] || exit 1; extra+=(--existing-paf "$paf" --path-map "$map");
        else [[ -s "$og" ]] || { echo "Supply existing $ref ODGI graph or PAF+path map." >&2; exit 1; }; extra+=(--graph "$og"); fi
        [[ -z ${NA_ROWS:-} ]] || extra+=(--na-rows "$NA_ROWS")
        run "07_$ref" python3 "$S/07_chromosome_completeness.py" --reference-name "$ref" --reference "$fasta" --samples-file "$RESULTS/02_cohort/CHM13.samples.txt" --workdir "$RESULTS/07_completeness/$ref" --output "$RESULTS/07_completeness/$ref.tsv" --threads "${THREADS:-40}" --odgi-threads "${ODGI_THREADS:-8}" --preset asm20 --index-size 4G --min-mapq "${MIN_MAPQ:-5}" --min-aln-bp "${MIN_ALN_BP:-1000}" --denominator "${DENOMINATOR:-full}" "${extra[@]}"
    done
    run 08_summary python3 "$S/08_summary_plots.py" --root "$RESULTS" --completeness
    touch "$RESULTS/COMPLETENESS_COMPLETE"
fi
if [[ "$MODE" == sample-qc ]]; then
    # Per-sample metadata mode requires unique source-contig keys.
    # Do not silently deduplicate these; use the unioned stage-4 summaries instead.
    [[ -f "$RESULTS/CORE_COMPLETE" ]] || { echo 'Run core first.' >&2; exit 1; }
    mkdir -p "$RESULTS/06_metadata"
    for ref in CHM13 GRCh38; do tail -n +2 "$RESULTS/02_cohort/$ref.cohort_W_metadata.tsv" > "$RESULTS/06_metadata/$ref.W.metadata.tsv"; done
    run 06_per_sample python3 "$S/06_per_sample_qc.py" --input "$RESULTS/06_metadata" --output "$RESULTS/06_per_sample"
fi
