#!/usr/bin/env bash
set -euo pipefail

# Default comparison thresholds; environment variables may override each value.
MIN_SIZE=${MIN_SIZE:-50}
REFDIST=${REFDIST:-500}
PCTSIZE=${PCTSIZE:-0.70}
MIN_RO=${MIN_RO:-0.50}
ALLOW_DUP_INS=${ALLOW_DUP_INS:-1}

ROOT=${ROOT:-data}
OUT=${OUT:-results/sv_comparison}
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ENGINE=${SCRIPT_DIR}/sv_compare.py
PLOTTER=${SCRIPT_DIR}/plot_sv_comparison.py

# Reference-specific cohort VCFs and HPRC population catalogues.
SWAVE_CHM13=${SWAVE_CHM13:-${ROOT}/swave_chm13.vcf.gz}
SWAVE_HG38=${SWAVE_HG38:-${ROOT}/swave_grch38.vcf.gz}
SNIFFLES_CHM13=${SNIFFLES_CHM13:-${ROOT}/sniffles_chm13.vcf.gz}
SNIFFLES_HG38=${SNIFFLES_HG38:-${ROOT}/sniffles_grch38.vcf.gz}
HPRC_CHM13=${HPRC_CHM13:-${ROOT}/hprc_chm13.wave.vcf.gz}
HPRC_HG38=${HPRC_HG38:-${ROOT}/hprc_grch38.wave.vcf.gz}

# GRCh38-to-T2T-CHM13 coordinate conversion resources.
CHAIN=${HG38_TO_CHM13_CHAIN:-${ROOT}/grch38-chm13v2.chain}
ALIAS_MAP=${CHM13_ALIAS_MAP:-}
LIFTOVER=${UCSC_LIFTOVER:-liftOver}

for x in "$SWAVE_CHM13" "$SWAVE_HG38" "$SNIFFLES_CHM13" "$SNIFFLES_HG38" "$HPRC_CHM13" "$HPRC_HG38" "$CHAIN"; do
  [[ -s "$x" ]] || { echo "ERROR: missing or empty input: $(basename "$x")" >&2; exit 1; }
done
command -v python3 >/dev/null || { echo "ERROR: python3 not found" >&2; exit 1; }
command -v "$LIFTOVER" >/dev/null || { echo "ERROR: UCSC liftOver not found" >&2; exit 1; }
[[ -f "$ENGINE" && -f "$PLOTTER" ]] || { echo "ERROR: comparison or plotting script not found" >&2; exit 1; }

ALIAS_ARGS=()
if [[ -n "$ALIAS_MAP" ]]; then
  [[ -s "$ALIAS_MAP" ]] || { echo "ERROR: chromosome alias map missing or empty" >&2; exit 1; }
  ALIAS_ARGS=(--alias-map "$ALIAS_MAP")
fi

# Require a new or empty output directory to avoid mixing independent analyses.
if [[ -e "$OUT" && ! -d "$OUT" ]]; then
  echo "ERROR: output destination is not a directory" >&2; exit 1
fi
if [[ -d "$OUT" && -n "$(find "$OUT" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
  echo "ERROR: output directory is not empty; select a new OUT directory" >&2; exit 1
fi
mkdir -p "$OUT" "$OUT/00_events" "$OUT/00_liftover"
LOG="$OUT/pipeline.log"
exec > >(tee -a "$LOG") 2>&1
export MPLBACKEND=${MPLBACKEND:-Agg}

echo "[$(date)] Starting structural variant comparison"
printf '  %-20s %s\n' SWAVE_CHM13 "$(basename "$SWAVE_CHM13")" SWAVE_HG38 "$(basename "$SWAVE_HG38")" SNIFFLES_CHM13 "$(basename "$SNIFFLES_CHM13")" SNIFFLES_HG38 "$(basename "$SNIFFLES_HG38")" HPRC_CHM13 "$(basename "$HPRC_CHM13")" HPRC_HG38 "$(basename "$HPRC_HG38")" CHAIN "$(basename "$CHAIN")" ALIAS_MAP "${ALIAS_MAP##*/}"
printf '  %-20s %s\n' MIN_SIZE "$MIN_SIZE" REFDIST "$REFDIST" PCTSIZE "$PCTSIZE" MIN_RO "$MIN_RO" ALLOW_DUP_INS "$ALLOW_DUP_INS"

# 1. Normalize VCF records into allele-level event tables.
python3 "$ENGINE" vcf-to-events --vcf "$SWAVE_CHM13" --dataset SWAVE_CHM13 --reference CHM13 --output "$OUT/00_events/swave_chm13.events.tsv" --min-size "$MIN_SIZE" --mode standard "${ALIAS_ARGS[@]}"
python3 "$ENGINE" vcf-to-events --vcf "$SWAVE_HG38" --dataset SWAVE_HG38 --reference hg38 --output "$OUT/00_events/swave_hg38.events.tsv" --min-size "$MIN_SIZE" --mode standard
python3 "$ENGINE" vcf-to-events --vcf "$SNIFFLES_CHM13" --dataset SNIFFLES_CHM13 --reference CHM13 --output "$OUT/00_events/sniffles_chm13.events.tsv" --min-size "$MIN_SIZE" --mode standard "${ALIAS_ARGS[@]}"
python3 "$ENGINE" vcf-to-events --vcf "$SNIFFLES_HG38" --dataset SNIFFLES_HG38 --reference hg38 --output "$OUT/00_events/sniffles_hg38.events.tsv" --min-size "$MIN_SIZE" --mode standard
python3 "$ENGINE" vcf-to-events --vcf "$HPRC_CHM13" --dataset HPRC_CHM13 --reference CHM13 --output "$OUT/00_events/hprc_chm13.events.tsv" --min-size "$MIN_SIZE" --mode hprc "${ALIAS_ARGS[@]}"
python3 "$ENGINE" vcf-to-events --vcf "$HPRC_HG38" --dataset HPRC_HG38 --reference hg38 --output "$OUT/00_events/hprc_hg38.events.tsv" --min-size "$MIN_SIZE" --mode hprc

# Verify that each input yields at least one eligible structural variant.
check_events() {
  local label=$1 file=$2
  local n
  n=$(awk 'END{print (NR>0 ? NR-1 : 0)}' "$file")
  echo "Parsed ${label}: ${n} events"
  if [[ "$n" -le 0 ]]; then
    echo "ERROR: ${label} produced ZERO events. Parser/input mismatch; stopping before comparison." >&2
    [[ -f "${file}.stats.tsv" ]] && cat "${file}.stats.tsv" >&2
    exit 1
  fi
}

check_events SWAVE_CHM13     "$OUT/00_events/swave_chm13.events.tsv"
check_events SWAVE_HG38      "$OUT/00_events/swave_hg38.events.tsv"
check_events SNIFFLES_CHM13  "$OUT/00_events/sniffles_chm13.events.tsv"
check_events SNIFFLES_HG38   "$OUT/00_events/sniffles_hg38.events.tsv"
check_events HPRC_CHM13      "$OUT/00_events/hprc_chm13.events.tsv"
check_events HPRC_HG38       "$OUT/00_events/hprc_hg38.events.tsv"

echo "HPRC CHM13 parse stats:"
cat "$OUT/00_events/hprc_chm13.events.tsv.stats.tsv"
echo "HPRC hg38 parse stats:"
cat "$OUT/00_events/hprc_hg38.events.tsv.stats.tsv"

# 2. Project GRCh38 breakpoints onto T2T-CHM13.
lift_one() {
  local name=$1 events=$2
  python3 "$ENGINE" events-to-bed --events "$events" --bed "$OUT/00_liftover/${name}.hg38.breakpoints.bed"
  "$LIFTOVER" "$OUT/00_liftover/${name}.hg38.breakpoints.bed" "$CHAIN" \
    "$OUT/00_liftover/${name}.chm13.breakpoints.bed" \
    "$OUT/00_liftover/${name}.unmapped.breakpoints.bed"
  python3 "$ENGINE" reconstruct-lift \
    --events "$events" \
    --mapped-bed "$OUT/00_liftover/${name}.chm13.breakpoints.bed" \
    --output "$OUT/00_events/${name}_hg38_lifted_chm13.events.tsv" \
    --failed "$OUT/00_liftover/${name}.non_liftable.tsv" \
    --stats "$OUT/00_liftover/${name}.liftover.stats.tsv" \
    "${ALIAS_ARGS[@]}"
}
lift_one swave "$OUT/00_events/swave_hg38.events.tsv"
lift_one sniffles "$OUT/00_events/sniffles_hg38.events.tsv"
lift_one hprc "$OUT/00_events/hprc_hg38.events.tsv"

compare_sets() {
  local od=$1; shift
  python3 "$ENGINE" compare --outdir "$od" --refdist "$REFDIST" --pctsize "$PCTSIZE" --min-ro "$MIN_RO" --allow-dup-ins "$ALLOW_DUP_INS" "$@"
  python3 "$PLOTTER" "$od" || echo "WARNING: plotting failed for $od; TSV outputs remain valid"
}

# 3. Compare each cohort callset with the HPRC catalogue in native coordinates.
native_pairwise() {
  local caller=$1 ref=$2 caller_events=$3 hprc_events=$4 od=$5
  mkdir -p "$od"
  compare_sets "$od" \
    --set "${caller}=${caller_events}" \
    --set "HPRC=${hprc_events}"
  python3 "$ENGINE" pairwise-classify \
    --caller-events "$caller_events" \
    --hprc-events "$hprc_events" \
    --caller-name "$caller" \
    --reference "$ref" \
    --outdir "$od" \
    --refdist "$REFDIST" --pctsize "$PCTSIZE" --min-ro "$MIN_RO" --allow-dup-ins "$ALLOW_DUP_INS"
}

native_pairwise SWAVE CHM13 \
  "$OUT/00_events/swave_chm13.events.tsv" "$OUT/00_events/hprc_chm13.events.tsv" \
  "$OUT/01_native_swave_chm13_vs_hprc"
native_pairwise SWAVE hg38 \
  "$OUT/00_events/swave_hg38.events.tsv" "$OUT/00_events/hprc_hg38.events.tsv" \
  "$OUT/02_native_swave_hg38_vs_hprc"
native_pairwise SNIFFLES CHM13 \
  "$OUT/00_events/sniffles_chm13.events.tsv" "$OUT/00_events/hprc_chm13.events.tsv" \
  "$OUT/03_native_sniffles_chm13_vs_hprc"
native_pairwise SNIFFLES hg38 \
  "$OUT/00_events/sniffles_hg38.events.tsv" "$OUT/00_events/hprc_hg38.events.tsv" \
  "$OUT/04_native_sniffles_hg38_vs_hprc"

python3 - "$OUT" <<'PY_NATIVE_SUMMARY'
import csv,os,sys
out=sys.argv[1]
dirs=[
 ('SWAVE','CHM13','01_native_swave_chm13_vs_hprc'),
 ('SWAVE','hg38','02_native_swave_hg38_vs_hprc'),
 ('SNIFFLES','CHM13','03_native_sniffles_chm13_vs_hprc'),
 ('SNIFFLES','hg38','04_native_sniffles_hg38_vs_hprc')]
rows=[]
for caller,ref,d in dirs:
    p=os.path.join(out,d,'reference.summary.tsv')
    with open(p,newline='') as fh:
        rows.append(next(csv.DictReader(fh,delimiter='\t')))
with open(os.path.join(out,'summary.native_caller_vs_hprc.tsv'),'w',newline='') as fh:
    w=csv.DictWriter(fh,delimiter='\t',fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
PY_NATIVE_SUMMARY

# 4. SWave three-way in one common CHM13 coordinate system.
compare_sets "$OUT/05_swave_threeway" \
  --set SWAVE_CHM13="$OUT/00_events/swave_chm13.events.tsv" \
  --set SWAVE_HG38_LIFTED="$OUT/00_events/swave_hg38_lifted_chm13.events.tsv" \
  --set HPRC_CHM13="$OUT/00_events/hprc_chm13.events.tsv"

# 5. Sniffles three-way in one common CHM13 coordinate system.
compare_sets "$OUT/06_sniffles_threeway" \
  --set SNIFFLES_CHM13="$OUT/00_events/sniffles_chm13.events.tsv" \
  --set SNIFFLES_HG38_LIFTED="$OUT/00_events/sniffles_hg38_lifted_chm13.events.tsv" \
  --set HPRC_CHM13="$OUT/00_events/hprc_chm13.events.tsv"

# 6. Caller/reference four-way (no HPRC).
compare_sets "$OUT/07_swave_vs_sniffles_fourway" \
  --set SWAVE_CHM13="$OUT/00_events/swave_chm13.events.tsv" \
  --set SWAVE_HG38_LIFTED="$OUT/00_events/swave_hg38_lifted_chm13.events.tsv" \
  --set SNIFFLES_CHM13="$OUT/00_events/sniffles_chm13.events.tsv" \
  --set SNIFFLES_HG38_LIFTED="$OUT/00_events/sniffles_hg38_lifted_chm13.events.tsv"

# 7. HPRC reference concordance.
compare_sets "$OUT/08_hprc_reference_two_way" \
  --set HPRC_CHM13="$OUT/00_events/hprc_chm13.events.tsv" \
  --set HPRC_HG38_LIFTED="$OUT/00_events/hprc_hg38_lifted_chm13.events.tsv"

# 8. All six reference/caller sets in common CHM13 coordinates.
compare_sets "$OUT/09_all_sixway" \
  --set SWAVE_CHM13="$OUT/00_events/swave_chm13.events.tsv" \
  --set SWAVE_HG38_LIFTED="$OUT/00_events/swave_hg38_lifted_chm13.events.tsv" \
  --set SNIFFLES_CHM13="$OUT/00_events/sniffles_chm13.events.tsv" \
  --set SNIFFLES_HG38_LIFTED="$OUT/00_events/sniffles_hg38_lifted_chm13.events.tsv" \
  --set HPRC_CHM13="$OUT/00_events/hprc_chm13.events.tsv" \
  --set HPRC_HG38_LIFTED="$OUT/00_events/hprc_hg38_lifted_chm13.events.tsv"

# 9. Collapse six-way clusters to caller/resource-level presence.
python3 "$ENGINE" collapse \
  --clusters "$OUT/09_all_sixway/clusters.tsv" \
  --group SWAVE=SWAVE_CHM13,SWAVE_HG38_LIFTED \
  --group SNIFFLES=SNIFFLES_CHM13,SNIFFLES_HG38_LIFTED \
  --group HPRC=HPRC_CHM13,HPRC_HG38_LIFTED \
  --output "$OUT/00_events/caller_collapsed.events.tsv"

python3 - "$OUT/00_events/caller_collapsed.events.tsv" "$OUT/00_events" <<'PY_COLLAPSE'
import csv,sys,os
src,od=sys.argv[1:3]
rows=list(csv.DictReader(open(src),delimiter='\t')); fields=list(rows[0].keys()) if rows else []
for d in ('SWAVE','SNIFFLES','HPRC'):
    with open(os.path.join(od,f'collapsed_{d.lower()}.events.tsv'),'w',newline='') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows([r for r in rows if r['DATASET']==d])
PY_COLLAPSE

compare_sets "$OUT/10_caller_collapsed_threeway" \
  --set SWAVE="$OUT/00_events/collapsed_swave.events.tsv" \
  --set SNIFFLES="$OUT/00_events/collapsed_sniffles.events.tsv" \
  --set HPRC="$OUT/00_events/collapsed_hprc.events.tsv"

# 10. Record the generated output inventory using relative paths.
(cd "$OUT" && find . -maxdepth 3 -type f | sort) > "$OUT/FILES.generated.txt"

echo "[$(date)] COMPLETE"
echo "Output directory: $(basename "$OUT")"
