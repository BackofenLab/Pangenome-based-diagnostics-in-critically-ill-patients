#!/usr/bin/env bash
# Reference-independent BUSCO and reference-coordinate annotation coverage.
set -euo pipefail
if [[ $# -ne 2 ]]; then
  echo "Usage: bash run_annotation_coverage.sh assembly_manifest.tsv busco|gene" >&2
  exit 2
fi
MANIFEST="$1"
MODE="$2"
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT="${OUT:-$PWD/annotation_coverage_results}"
THREADS="${THREADS:-12}"
MAPQ="${MAPQ:-10}"
SORT_THREADS="${SORT_THREADS:-4}"
SORT_MEM="${SORT_MEM:-512M}"
REFERENCES="${REFERENCES:-CHM13 GRCh38}"
LINEAGE="${LINEAGE:-mammalia_odb12.2}"
TMPDIR="${TMPDIR:-$OUT/tmp}"
export TMPDIR TMP="$TMPDIR" TEMP="$TMPDIR"

CHM13_ANNOTATION="${CHM13_ANNOTATION:-}"
GRCh38_ANNOTATION="${GRCh38_ANNOTATION:-}"
mkdir -p "$OUT" "$TMPDIR"
# Accept extra future columns, require the first 3 columns in order.
[[ "$(head -n1 "$MANIFEST" | cut -f1-3)" == $'sample\thap\tfasta' ]] || {
  echo 'Manifest first 3 columns must be: sample TAB hap TAB fasta' >&2
  exit 1
}
python - "$MANIFEST" <<'PY_CHECK_MANIFEST'
import csv, re, sys
from pathlib import Path
with open(sys.argv[1], newline='') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
if not rows:
    raise SystemExit('Manifest must contain at least one assembly')
seen = set()
for row in rows:
    sample, hap, fasta = row['sample'], row['hap'], row['fasta']
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sample) or hap not in ('1', '2'):
        raise SystemExit('Use safe sample identifiers and haplotype 1 or 2')
    if (sample, hap) in seen or not Path(fasta).is_file() or not Path(fasta).stat().st_size:
        raise SystemExit('Duplicate manifest key or missing/empty FASTA')
    seen.add((sample, hap))
PY_CHECK_MANIFEST
if [[ "$MODE" == 'busco' ]]; then
    command -v busco >/dev/null || { echo 'BUSCO not installed' >&2; exit 1; }
    mkdir -p "$OUT/busco"
    while IFS=$'\t' read -r sample hap fasta extras; do
       [[ -n "$sample" ]] || continue
       [[ -s "$fasta" ]] || { echo "Missing FASTA $fasta" >&2; exit 1; }
       label="${sample}_hap${hap}"
       echo "[BUSCO] $label"
       # BUSCO is graph-independent here; run once per original haplotype FASTA.
       busco -i "$fasta" -m genome -l "$LINEAGE" -c "$THREADS" \
           -o "$label" --out_path "$OUT/busco"
    done < <(tail -n +2 "$MANIFEST")
elif [[ "$MODE" == 'gene' ]]; then
    for bin in python minimap2 samtools bedtools sort; do
        command -v "$bin" >/dev/null || { echo "Missing program: $bin" >&2; exit 1; }
    done
    for ref in $REFERENCES; do
        [[ "$ref" == CHM13 || "$ref" == GRCh38 ]] || { echo "Invalid reference: $ref" >&2; exit 1; }
        refvar="${ref}_REF_FASTA"
        ref_fa="${!refvar:-}"
        if [[ "$ref" == CHM13 ]]; then
            annotation="$CHM13_ANNOTATION"
        else
            annotation="$GRCh38_ANNOTATION"
        fi
        [[ -s "$ref_fa" ]] || { echo "Set $refvar to a reference FASTA (not a GFA)" >&2; exit 1; }
        [[ -s "$annotation" ]] || { echo "Missing $ref annotation: $annotation" >&2; exit 1; }
        mkdir -p "$OUT/index" "$OUT/genes/$ref" "$OUT/tmp" "$OUT/annotation"
        prefix="$OUT/annotation/$ref"
        echo "[ANNOTATION] $ref: $annotation"
        python "$SCRIPT_DIR/annotation_coverage.py" annotation-bed \
            --annotation "$annotation" \
            --prefix "$prefix"
        index="$OUT/index/$ref.mmi"
        if [[ "${RESUME:-0}" != 1 || ! -s "$index" ]]; then
            echo "[INDEX] $ref"
            minimap2 -d "$index" "$ref_fa"
        fi
        while IFS=$'\t' read -r sample hap fasta extras; do
           [[ -n "$sample" ]] || continue
           [[ -s "$fasta" ]] || { echo "Missing FASTA $fasta" >&2; exit 1; }
           label="${sample}_hap${hap}"
           root="$OUT/genes/$ref/$label"
           # A summary is written last by summarize-annotation. Validate its
           # identity and feature counts, plus the complete per-feature tables.
           if [[ "${RESUME:-0}" == 1 && -f "${root}.covered.bed" && -s "${root}.summary.tsv" && -s "${root}.by_biotype.tsv" && -s "${root}.per_gene.tsv" && -s "${root}.per_transcript.tsv" ]] &&
              python - "$root" "$ref" "$sample" "$hap" "$prefix" <<'PY_CHECK'
import csv, sys
root, ref, sample, hap, prefix = sys.argv[1:]
def lines(path):
    with open(path) as f:
        return sum(1 for _ in f)
try:
    with open(root + '.summary.tsv') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == 1
    r = rows[0]
    assert (r['graph'], r['sample'], r['hap']) == (ref, sample, hap)
    for field, suffix, bed in [('total_genes', '.per_gene.tsv', '.genes.bed'), ('total_transcripts', '.per_transcript.tsv', '.transcripts.bed')]:
        assert int(r[field]) == lines(prefix + bed) == lines(root + suffix) - 1
    assert lines(root + '.by_biotype.tsv') > 1
except (OSError, ValueError, KeyError, AssertionError):
    sys.exit(1)
PY_CHECK
           then
               echo "[SKIP completed] $ref $label"
               continue
           fi
           # Never treat a stale summary as a successful new run.
           rm -f "${root}.summary.tsv"
           # A prior interrupted alignment may have left a partial BAM.
           rm -f "${root}.bam" "${root}.bam.bai"
           echo "[ALIGN] $ref $label"
           # Keep supplementary alignments to capture nonoverlapping split blocks.
           # -F 260 excludes unmapped (4) and secondary (256) alignments.
           minimap2 -t "$THREADS" -ax asm5 --secondary=no "$index" "$fasta" \
               | samtools view -b -F 260 -q "$MAPQ" - \
               | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$OUT/tmp/${ref}_${label}" -o "${root}.bam" -
           samtools index "${root}.bam"
           # -splitD splits deletions and skipped reference regions;
           # merged blocks avoid counting overlapping assembly alignments twice.
           bedtools bamtobed -splitD -i "${root}.bam" \
               | cut -f1-3 | LC_ALL=C sort -k1,1 -k2,2n \
               | bedtools merge -i - > "${root}.covered.bed"
           for kind in gene exon cds transcript; do
               case "$kind" in
                   gene) bed="$prefix.genes.bed" ;;
                   exon) bed="$prefix.exon_union.bed" ;;
                   cds) bed="$prefix.cds_union.bed" ;;
                   transcript) bed="$prefix.transcripts.bed" ;;
               esac
               cov="${root}.${kind}_coverage.tsv"
               if [[ -s "$bed" ]]; then
                   bedtools coverage -a "$bed" -b "${root}.covered.bed" > "$cov"
               else
                   : > "$cov"
               fi
           done
           python "$SCRIPT_DIR/annotation_coverage.py" summarize-annotation \
               --graph "$ref" --sample "$sample" --hap "$hap" \
               --gene-coverage "${root}.gene_coverage.tsv" \
               --exon-coverage "${root}.exon_coverage.tsv" \
               --cds-coverage "${root}.cds_coverage.tsv" \
               --transcript-coverage "${root}.transcript_coverage.tsv" \
               --output-prefix "$root"
        done < <(tail -n +2 "$MANIFEST")
    done
else
    echo 'Mode must be busco or gene' >&2
    exit 2
fi
