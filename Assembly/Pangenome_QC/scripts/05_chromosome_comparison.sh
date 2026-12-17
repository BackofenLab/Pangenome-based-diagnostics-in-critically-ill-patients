#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# ============================================================
# CHROMOSOME-RESOLVED PRIMARY PANGENOME COMPARISON
#
# Compares CHM13-anchored vs GRCh38-anchored pangenome graphs
# on the matched primary nuclear chromosome scope only:
#
#   chr1-22, chrX, chrY
#
# Source of chromosome components:
#   authoritative GBZ files
#
# Whole-graph accounting target:
#   primary-only normalized GFAs/statistics generated in stages
#   01 and 03.
#
# Primary outputs:
#   chromosome_stats.long.tsv
#   chromosome_comparison.tsv
#   chromosome_excess_ranking.tsv
#   chromosome_haplotype_coverage.long.tsv
#   primary_chromosome_accounting.tsv
# ============================================================

# ------------------------- INPUTS ----------------------------
: "${CHM13_GBZ:?Set CHM13_GBZ in the workflow environment}"

: "${GRCH38_GBZ:?Set GRCH38_GBZ in the workflow environment}"

: "${CHM13_PRIMARY_GFA:?Set CHM13_PRIMARY_GFA in the workflow environment}"

: "${GRCH38_PRIMARY_GFA:?Set GRCH38_PRIMARY_GFA in the workflow environment}"

: "${CHM13_WHOLE_STATS:?Set CHM13_WHOLE_STATS in the workflow environment}"

: "${GRCH38_WHOLE_STATS:?Set GRCH38_WHOLE_STATS in the workflow environment}"

: "${CHM13_REF:?Set CHM13_REF in the workflow environment}"

: "${GRCH38_REF:?Set GRCH38_REF in the workflow environment}"

# ------------------------- OUTPUT ----------------------------
: "${OUT:?Set OUT in the workflow environment}"

TMP="${OUT}/tmp"
ROWS="${OUT}/per_chromosome"
HAPROWS="${OUT}/per_chromosome_haplotypes"
LOGS="${OUT}/logs"

mkdir -p "$OUT"
rm -rf "$TMP" "$ROWS" "$HAPROWS" "$LOGS"
mkdir -p "$TMP" "$ROWS" "$HAPROWS" "$LOGS"

CHROMS=(
    chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10
    chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18
    chr19 chr20 chr21 chr22 chrX chrY
)

# ============================================================
# SOFTWARE / INPUT QC
# ============================================================
echo "============================================================"
echo "CHROMOSOME-RESOLVED PRIMARY GRAPH COMPARISON"
echo "============================================================"
echo
date
echo

echo "vg version:"
vg version | sed -n '1,10p'

echo
for cmd in vg samtools python3 gzip awk grep sort find tr; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "ERROR: required command not found: $cmd" >&2
        exit 1
    }
done

for file in \
    "$CHM13_GBZ" \
    "$GRCH38_GBZ" \
    "$CHM13_PRIMARY_GFA" \
    "$GRCH38_PRIMARY_GFA" \
    "$CHM13_WHOLE_STATS" \
    "$GRCH38_WHOLE_STATS" \
    "$CHM13_REF" \
    "$GRCH38_REF"
do
    [[ -s "$file" ]] || {
        echo "ERROR: missing or empty input: $file" >&2
        exit 1
    }
done

gzip -t "$CHM13_PRIMARY_GFA"
gzip -t "$GRCH38_PRIMARY_GFA"

# ============================================================
# FASTA INDEX MANAGEMENT
# ============================================================
fai_has_chrom() {
    local fai="$1"
    local chr="$2"
    local alt="${chr#chr}"
    awk -v a="$chr" -v b="$alt" '
        $1==a || $1==b { found=1; exit }
        END { exit(found ? 0 : 1) }
    ' "$fai"
}

refresh_fai() {
    local label="$1"
    local ref="$2"
    local fai="${ref}.fai"
    local rebuild=0
    local chr

    if [[ ! -s "$fai" || "$ref" -nt "$fai" ]]; then
        rebuild=1
    else
        for chr in "${CHROMS[@]}"; do
            if ! fai_has_chrom "$fai" "$chr"; then
                echo "$label FASTA index missing $chr; rebuilding."
                rebuild=1
                break
            fi
        done
    fi

    if [[ "$rebuild" -eq 1 ]]; then
        rm -f "$fai"
        samtools faidx "$ref"
    fi

    [[ -s "$fai" ]] || {
        echo "ERROR: failed to create FASTA index: $fai" >&2
        exit 1
    }
}

refresh_fai "CHM13" "$CHM13_REF"
refresh_fai "GRCh38" "$GRCH38_REF"

# ============================================================
# GBZ CONTIG LABELS
# ============================================================
echo
echo "Extracting GBZ contig names..."

vg gbwt -Z "$CHM13_GBZ" -C -L > "$OUT/CHM13.gbz.contigs.txt"
vg gbwt -Z "$GRCH38_GBZ" -C -L > "$OUT/GRCh38.gbz.contigs.txt"

[[ -s "$OUT/CHM13.gbz.contigs.txt" ]] || { echo "ERROR: empty CHM13 GBZ contig list" >&2; exit 1; }
[[ -s "$OUT/GRCh38.gbz.contigs.txt" ]] || { echo "ERROR: empty GRCh38 GBZ contig list" >&2; exit 1; }

resolve_name() {
    local want="$1"
    local file="$2"
    local alt="${want#chr}"

    if grep -Fxq "$want" "$file"; then
        printf '%s\n' "$want"
        return 0
    fi
    if grep -Fxq "$alt" "$file"; then
        printf '%s\n' "$alt"
        return 0
    fi
    return 1
}

resolve_fasta_name() {
    local want="$1"
    local fai="$2"
    local alt="${want#chr}"

    if awk -v x="$want" '$1==x {found=1; exit} END{exit(found ? 0 : 1)}' "$fai"; then
        printf '%s\n' "$want"
        return 0
    fi
    if awk -v x="$alt" '$1==x {found=1; exit} END{exit(found ? 0 : 1)}' "$fai"; then
        printf '%s\n' "$alt"
        return 0
    fi
    return 1
}

# ============================================================
# STRICT PRIMARY-CHROMOSOME PRE-FLIGHT
# ============================================================
check_all_chromosomes() {
    local label="$1"
    local contigs="$2"
    local fai="$3"
    local failed=0
    local chr gbz_name ref_name

    echo
    echo "============================================================"
    echo "PRE-FLIGHT: $label"
    echo "============================================================"

    for chr in "${CHROMS[@]}"; do
        gbz_name=$(resolve_name "$chr" "$contigs" || true)
        ref_name=$(resolve_fasta_name "$chr" "$fai" || true)

        if [[ -z "$gbz_name" ]]; then
            printf '%s\tGBZ_MISSING\n' "$chr"
            failed=1
        elif [[ -z "$ref_name" ]]; then
            printf '%s\tREFERENCE_MISSING\n' "$chr"
            failed=1
        else
            printf '%s\tPASS\tGBZ=%s\tREF=%s\n' "$chr" "$gbz_name" "$ref_name"
        fi
    done

    [[ "$failed" -eq 0 ]] || {
        echo "ERROR: $label primary chromosome pre-flight failed." >&2
        exit 1
    }
}

check_all_chromosomes "CHM13" "$OUT/CHM13.gbz.contigs.txt" "${CHM13_REF}.fai"
check_all_chromosomes "GRCh38" "$OUT/GRCh38.gbz.contigs.txt" "${GRCH38_REF}.fai"

# ============================================================
# PYTHON HELPER: CHROMOSOME GFA STATS + UNIONED COHORT SPAN
# ============================================================
cat > "$TMP/chr_stats.py" <<'PY'
#!/usr/bin/env python3
import argparse
import csv
import sys
from collections import Counter, defaultdict

p = argparse.ArgumentParser()
p.add_argument("--summary", required=True)
p.add_argument("--haplotypes", required=True)
p.add_argument("--reference-sample", required=True)
a = p.parse_args()

segments = links = walks = 0
graph_bp = acgt_bp = n_bp = other_bp = 0
all_n_segments = n_rich_segments = 0
segment_hist = Counter()

intervals = defaultdict(list)
w_count = Counter()
reference_seqids = set()
reference_w_records = 0
invalid_w = 0

for line in sys.stdin:
    if line.startswith("S\t"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 or f[2] == "*":
            continue
        seq = f[2].upper()
        L = len(seq)
        segments += 1
        graph_bp += L
        segment_hist[L] += 1
        aa = seq.count("A")
        cc = seq.count("C")
        gg = seq.count("G")
        tt = seq.count("T")
        nn = seq.count("N")
        acgt = aa + cc + gg + tt
        acgt_bp += acgt
        n_bp += nn
        other_bp += L - acgt - nn
        if L and nn == L:
            all_n_segments += 1
        if L and nn / L >= 0.5:
            n_rich_segments += 1

    elif line.startswith("L\t"):
        links += 1

    elif line.startswith("W\t"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            invalid_w += 1
            continue
        walks += 1
        sample, hap, seqid = f[1], f[2], f[3]
        try:
            start = int(f[4])
            end = int(f[5])
        except ValueError:
            invalid_w += 1
            continue
        if start < 0 or end <= start:
            invalid_w += 1
            continue
        if sample.startswith("RWGS-"):
            intervals[(sample, hap, seqid)].append((start, end))
            w_count[(sample, hap, seqid)] += 1
        elif sample == a.reference_sample:
            reference_w_records += 1
            reference_seqids.add(seqid)


def merge_intervals(vals):
    if not vals:
        return [], 0
    vals = sorted(vals)
    merged = []
    s, e = vals[0]
    for ns, ne in vals[1:]:
        if ns <= e:
            if ne > e:
                e = ne
        else:
            merged.append((s, e))
            s, e = ns, ne
    merged.append((s, e))
    return merged, sum(e - s for s, e in merged)


def nxx(hist, total_bp, frac):
    if not hist or total_bp <= 0:
        return 0, 0
    target = total_bp * frac
    running_bp = 0
    running_n = 0
    for L in sorted(hist, reverse=True):
        count = hist[L]
        contrib = L * count
        if running_bp + contrib >= target:
            remain = target - running_bp
            needed = 0 if remain <= 0 else int((remain + L - 1) // L)
            return L, running_n + needed
        running_bp += contrib
        running_n += count
    return 0, 0

hap_rep = Counter()
hap_raw = Counter()
hap_contigs = Counter()
hap_w = Counter()
hap_merged = Counter()

for key, vals in intervals.items():
    sample, hap, seqid = key
    merged, union_bp = merge_intervals(vals)
    raw_bp = sum(e - s for s, e in vals)
    hk = (sample, hap)
    hap_rep[hk] += union_bp
    hap_raw[hk] += raw_bp
    hap_contigs[hk] += 1
    hap_w[hk] += w_count[key]
    hap_merged[hk] += len(merged)

sample_haps = set(hap_rep)
embedded_bp = sum(hap_rep.values())
assembly_contigs = len(intervals)

seg_n50, seg_l50 = nxx(segment_hist, graph_bp, 0.50)
seg_n90, seg_l90 = nxx(segment_hist, graph_bp, 0.90)
mean_seg = graph_bp / segments if segments else 0

with open(a.summary, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow([
        "segments", "links", "walks", "graph_bp", "ACGT_bp", "N_bp", "other_bp",
        "N_fraction", "all_N_segments", "N_rich_segments_ge50pct", "mean_segment_bp",
        "segment_N50", "segment_L50", "segment_N90", "segment_L90",
        "represented_haplotype_bp", "n_sample_haplotypes", "n_assembly_contigs",
        "reference_W_records", "reference_seqids", "invalid_W_records"
    ])
    w.writerow([
        segments, links, walks, graph_bp, acgt_bp, n_bp, other_bp,
        f"{(n_bp / graph_bp if graph_bp else 0):.8f}",
        all_n_segments, n_rich_segments, f"{mean_seg:.6f}",
        seg_n50, seg_l50, seg_n90, seg_l90,
        embedded_bp, len(sample_haps), assembly_contigs,
        reference_w_records, ",".join(sorted(reference_seqids)), invalid_w
    ])

with open(a.haplotypes, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow([
        "sample", "haplotype", "represented_bp", "raw_W_span_bp",
        "source_contigs", "W_records", "merged_intervals"
    ])
    for sample, hap in sorted(sample_haps):
        hk = (sample, hap)
        w.writerow([
            sample, hap, hap_rep[hk], hap_raw[hk], hap_contigs[hk], hap_w[hk], hap_merged[hk]
        ])
PY

# ============================================================
# REFERENCE FASTA STATS
# ============================================================
reference_stats() {
    local ref="$1"
    local chr="$2"
    samtools faidx "$ref" "$chr" | awk '
        /^>/ { next }
        {
            seq=toupper($0)
            total += length(seq)
            tmp=seq
            n += gsub(/N/, "", tmp)
        }
        END {
            nonN=total-n
            printf "%d\t%d\t%d\n", total, nonN, n
        }
    '
}

HEADER="graph\tchromosome\tgbz_contig\tref_contig\tref_bp\tref_nonN_bp\tref_N_bp\tsegments\tlinks\twalks\tgraph_bp\tACGT_bp\tN_bp\tN_fraction\tall_N_segments\tN_rich_segments_ge50pct\tmean_segment_bp\tsegment_N50\tsegment_L50\tsegment_N90\tsegment_L90\trepresented_haplotype_bp\tn_sample_haplotypes\tn_assembly_contigs\treference_W_records\treference_seqids\tinvalid_W_records\tgraph_expansion_vs_ref\tACGT_expansion_vs_nonN_ref\tcompactness_haplotype_bp_per_graph_ACGT_bp"

# ============================================================
# PROCESS ONE CHROMOSOME
# ============================================================
process_one() {
    local label="$1"
    local ref_sample="$2"
    local gbz="$3"
    local ref="$4"
    local contig_file="$5"
    local chr="$6"

    local gbz_chr ref_chr chr_tmp prefix chunk stat hapstat
    local ref_bp ref_nonn ref_n
    local values
    local segments links walks graph_bp acgt_bp n_bp other_bp n_frac all_n n_rich mean_seg
    local seg_n50 seg_l50 seg_n90 seg_l90 embed_bp n_haps n_contigs ref_w ref_seqids invalid_w
    local graph_exp acgt_exp compact row
    local -a chunks

    echo
    echo "============================================================"
    echo "$label : $chr"
    echo "============================================================"

    gbz_chr=$(resolve_name "$chr" "$contig_file")
    ref_chr=$(resolve_fasta_name "$chr" "${ref}.fai")

    chr_tmp="${TMP}/${label}/${chr}"
    rm -rf "$chr_tmp"
    mkdir -p "$chr_tmp"
    prefix="${chr_tmp}/component"

    echo "GBZ chromosome   : $gbz_chr"
    echo "FASTA chromosome : $ref_chr"
    echo "Running vg chunk..."

    if ! vg chunk \
        -x "$gbz" \
        --gbz \
        --contig "$gbz_chr" \
        -b "$prefix" \
        > "$LOGS/${label}.${chr}.chunk.stdout.log" \
        2> "$LOGS/${label}.${chr}.chunk.stderr.log"
    then
        echo "ERROR: vg chunk failed for $label $chr" >&2
        cat "$LOGS/${label}.${chr}.chunk.stderr.log" >&2
        exit 1
    fi

    mapfile -t chunks < <(
        find "$chr_tmp" -maxdepth 1 -type f -name '*.gbz' | sort
    )

    if [[ "${#chunks[@]}" -ne 1 ]]; then
        echo "ERROR: expected exactly one GBZ chunk for $label $chr; observed ${#chunks[@]}" >&2
        printf '%s\n' "${chunks[@]}" >&2
        exit 1
    fi

    chunk="${chunks[0]}"
    stat="${chr_tmp}/summary.tsv"
    hapstat="${HAPROWS}/${label}.${chr}.tsv"

    echo "Chromosome GBZ:"
    ls -lh "$chunk"

    if ! vg convert -f "$chunk" \
        2> "$LOGS/${label}.${chr}.convert.stderr.log" \
        | python3 "$TMP/chr_stats.py" \
            --summary "$stat" \
            --haplotypes "$hapstat" \
            --reference-sample "$ref_sample"
    then
        echo "ERROR: conversion/statistics failed for $label $chr" >&2
        exit 1
    fi

    [[ -s "$stat" ]] || { echo "ERROR: empty stats for $label $chr" >&2; exit 1; }
    [[ -s "$hapstat" ]] || { echo "ERROR: empty haplotype table for $label $chr" >&2; exit 1; }

    read ref_bp ref_nonn ref_n < <(reference_stats "$ref" "$ref_chr")

    values=$(tail -n1 "$stat" | tr -d '\r')
    IFS=$'\t' read -r \
        segments links walks graph_bp acgt_bp n_bp other_bp n_frac all_n n_rich mean_seg \
        seg_n50 seg_l50 seg_n90 seg_l90 embed_bp n_haps n_contigs ref_w ref_seqids invalid_w \
        <<< "$values"

    for numeric_value in "$segments" "$graph_bp" "$acgt_bp" "$n_haps" "$invalid_w"; do
        if [[ ! "$numeric_value" =~ ^[0-9]+$ ]]; then
            printf 'ERROR: non-integer value parsed from chromosome statistics for %s %s: <%q>\n' \
                "$label" "$chr" "$numeric_value" >&2
            exit 1
        fi
    done

    (( segments > 0 )) || { echo "ERROR: zero segments for $label $chr" >&2; exit 1; }
    (( graph_bp > 0 )) || { echo "ERROR: zero graph bp for $label $chr" >&2; exit 1; }
    (( acgt_bp > 0 )) || { echo "ERROR: zero ACGT bp for $label $chr" >&2; exit 1; }
    (( n_haps > 0 )) || { echo "ERROR: zero cohort haplotypes for $label $chr" >&2; exit 1; }
    (( invalid_w == 0 )) || { echo "ERROR: invalid W coordinates for $label $chr: $invalid_w" >&2; exit 1; }

    if [[ "$ref_seqids" != "$gbz_chr" ]]; then
        echo "ERROR: unexpected reference seqids in $label $chr component" >&2
        echo "Expected: $gbz_chr" >&2
        echo "Observed: $ref_seqids" >&2
        exit 1
    fi

    graph_exp=$(awk -v a="$graph_bp" -v b="$ref_bp" 'BEGIN{if(b>0) printf "%.8f",a/b; else print "NA"}')
    acgt_exp=$(awk -v a="$acgt_bp" -v b="$ref_nonn" 'BEGIN{if(b>0) printf "%.8f",a/b; else print "NA"}')
    compact=$(awk -v e="$embed_bp" -v g="$acgt_bp" 'BEGIN{if(g>0) printf "%.8f",e/g; else print "NA"}')

    row="${ROWS}/${label}.${chr}.tsv"
    printf '%b\n' "$HEADER" > "$row"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$label" "$chr" "$gbz_chr" "$ref_chr" "$ref_bp" "$ref_nonn" "$ref_n" \
        "$segments" "$links" "$walks" "$graph_bp" "$acgt_bp" "$n_bp" "$n_frac" \
        "$all_n" "$n_rich" "$mean_seg" "$seg_n50" "$seg_l50" "$seg_n90" "$seg_l90" \
        "$embed_bp" "$n_haps" "$n_contigs" "$ref_w" "$ref_seqids" "$invalid_w" \
        "$graph_exp" "$acgt_exp" "$compact" \
        >> "$row"

    echo "Reference bp                   : $ref_bp"
    echo "Reference non-N bp             : $ref_nonn"
    echo "Graph ACGT bp                  : $acgt_bp"
    echo "Graph bp                       : $graph_bp"
    echo "Segments                       : $segments"
    echo "Links                          : $links"
    echo "Represented cohort haplotype bp: $embed_bp"
    echo "Sample/haplotypes              : $n_haps"
    echo "ACGT graph / non-N reference   : $acgt_exp"
    echo "Represented bp / graph ACGT    : $compact"

    rm -f "$chunk"
}

process_graph() {
    local label="$1"
    local ref_sample="$2"
    local gbz="$3"
    local ref="$4"
    local contigs="$5"
    local chr

    echo
    echo "############################################################"
    echo "PROCESSING $label"
    echo "############################################################"

    for chr in "${CHROMS[@]}"; do
        process_one "$label" "$ref_sample" "$gbz" "$ref" "$contigs" "$chr"
    done
}

process_graph "CHM13" "CHM13" "$CHM13_GBZ" "$CHM13_REF" "$OUT/CHM13.gbz.contigs.txt"
process_graph "GRCh38" "GRCh38" "$GRCH38_GBZ" "$GRCH38_REF" "$OUT/GRCh38.gbz.contigs.txt"

# ============================================================
# STRICT COMPLETENESS
# ============================================================
echo
echo "============================================================"
echo "CHROMOSOME COMPLETENESS CHECK"
echo "============================================================"

for label in CHM13 GRCh38; do
    for chr in "${CHROMS[@]}"; do
        f="${ROWS}/${label}.${chr}.tsv"
        h="${HAPROWS}/${label}.${chr}.tsv"
        [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
        [[ -s "$h" ]] || { echo "ERROR: missing $h" >&2; exit 1; }
        [[ $(wc -l < "$f") -eq 2 ]] || { echo "ERROR: invalid row count in $f" >&2; exit 1; }
        printf '%s\t%s\tPASS\n' "$label" "$chr"
    done
done

# ============================================================
# MERGE 48 CHROMOSOME SUMMARY ROWS
# ============================================================
LONG="$OUT/chromosome_stats.long.tsv"
printf '%b\n' "$HEADER" > "$LONG"
for label in CHM13 GRCh38; do
    for chr in "${CHROMS[@]}"; do
        tail -n1 "${ROWS}/${label}.${chr}.tsv" >> "$LONG"
    done
done

[[ $(wc -l < "$LONG") -eq 49 ]] || {
    echo "ERROR: expected 49 lines in $LONG" >&2
    exit 1
}

# ============================================================
# MERGE PER-CHROMOSOME PER-HAPLOTYPE TABLES
# ============================================================
HAPLONG="$OUT/chromosome_haplotype_coverage.long.tsv"
printf 'graph\tchromosome\tsample\thaplotype\trepresented_bp\traw_W_span_bp\tsource_contigs\tW_records\tmerged_intervals\n' > "$HAPLONG"

for label in CHM13 GRCh38; do
    for chr in "${CHROMS[@]}"; do
        awk -v g="$label" -v c="$chr" 'BEGIN{FS=OFS="\t"} NR>1 {print g,c,$0}' \
            "${HAPROWS}/${label}.${chr}.tsv" >> "$HAPLONG"
    done
done

# ============================================================
# SIDE-BY-SIDE COMPARISON + EXCESS RANKING
# ============================================================
python3 - "$LONG" "$OUT/chromosome_comparison.tsv" "$OUT/chromosome_excess_ranking.tsv" <<'PY'
import csv
import sys

inp, out, rankout = sys.argv[1:4]
chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
data = {}

with open(inp) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        key = (row["graph"], row["chromosome"])
        if key in data:
            raise SystemExit(f"Duplicate row: {key}")
        data[key] = row

missing = [f"{g}:{c}" for g in ("CHM13", "GRCh38") for c in chroms if (g,c) not in data]
if missing:
    raise SystemExit("Missing rows: " + ", ".join(missing))

rows = []
for c in chroms:
    a = data[("CHM13", c)]
    b = data[("GRCh38", c)]
    chm_acgt = int(a["ACGT_bp"])
    gr_acgt = int(b["ACGT_bp"])
    chm_rep = int(a["represented_haplotype_bp"])
    gr_rep = int(b["represented_haplotype_bp"])
    chm_comp = float(a["compactness_haplotype_bp_per_graph_ACGT_bp"])
    gr_comp = float(b["compactness_haplotype_bp_per_graph_ACGT_bp"])
    delta = gr_acgt - chm_acgt
    rows.append({
        "chromosome": c,
        "CHM13_ref_nonN_bp": a["ref_nonN_bp"],
        "GRCh38_ref_nonN_bp": b["ref_nonN_bp"],
        "CHM13_graph_ACGT_bp": chm_acgt,
        "GRCh38_graph_ACGT_bp": gr_acgt,
        "graph_ACGT_delta_GRCh38_minus_CHM13": delta,
        "graph_ACGT_ratio_GRCh38_over_CHM13": f"{gr_acgt/chm_acgt:.8f}" if chm_acgt else "NA",
        "CHM13_graph_expansion": a["ACGT_expansion_vs_nonN_ref"],
        "GRCh38_graph_expansion": b["ACGT_expansion_vs_nonN_ref"],
        "CHM13_represented_haplotype_bp": chm_rep,
        "GRCh38_represented_haplotype_bp": gr_rep,
        "represented_delta_GRCh38_minus_CHM13": gr_rep - chm_rep,
        "represented_ratio_GRCh38_over_CHM13": f"{gr_rep/chm_rep:.8f}" if chm_rep else "NA",
        "CHM13_compactness": f"{chm_comp:.8f}",
        "GRCh38_compactness": f"{gr_comp:.8f}",
        "compactness_ratio_CHM13_over_GRCh38": f"{chm_comp/gr_comp:.8f}" if gr_comp else "NA",
        "CHM13_segment_N50": a["segment_N50"],
        "GRCh38_segment_N50": b["segment_N50"],
        "CHM13_segments": a["segments"],
        "GRCh38_segments": b["segments"],
        "CHM13_links": a["links"],
        "GRCh38_links": b["links"],
        "CHM13_n_sample_haplotypes": a["n_sample_haplotypes"],
        "GRCh38_n_sample_haplotypes": b["n_sample_haplotypes"],
    })

total_delta = sum(r["graph_ACGT_delta_GRCh38_minus_CHM13"] for r in rows)
for r in rows:
    d = r["graph_ACGT_delta_GRCh38_minus_CHM13"]
    r["percent_of_total_net_ACGT_delta"] = f"{100*d/total_delta:.6f}" if total_delta else "NA"

fields = list(rows[0].keys())
with open(out, "w", newline="") as o:
    w = csv.DictWriter(o, delimiter="\t", fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

ranked = sorted(rows, key=lambda r: r["graph_ACGT_delta_GRCh38_minus_CHM13"], reverse=True)
with open(rankout, "w", newline="") as o:
    fields2 = [
        "rank", "chromosome", "graph_ACGT_delta_GRCh38_minus_CHM13",
        "graph_ACGT_ratio_GRCh38_over_CHM13", "percent_of_total_net_ACGT_delta",
        "CHM13_graph_ACGT_bp", "GRCh38_graph_ACGT_bp",
        "CHM13_represented_haplotype_bp", "GRCh38_represented_haplotype_bp",
        "compactness_ratio_CHM13_over_GRCh38"
    ]
    w = csv.DictWriter(o, delimiter="\t", fieldnames=fields2, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for i, r in enumerate(ranked, 1):
        rr = dict(r)
        rr["rank"] = i
        w.writerow(rr)
PY

# ============================================================
# EXACT ACCOUNTING AGAINST PRIMARY WHOLE-GRAPH STATS
# Because step 1b primary GFAs are the concatenation of these
# same 24 chromosome components, graph_bp and ACGT_bp should
# reconcile exactly.
# ============================================================
python3 - "$LONG" "$CHM13_WHOLE_STATS" "$GRCH38_WHOLE_STATS" "$OUT/primary_chromosome_accounting.tsv" <<'PY'
import csv
import sys

long_tsv, chm_stats, gr_stats, out = sys.argv[1:5]
expected = {*(f"chr{i}" for i in range(1,23)), "chrX", "chrY"}

def read_whole(fn):
    d = {}
    with open(fn) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            d[row["metric"]] = row["value"]
    return d

whole = {"CHM13": read_whole(chm_stats), "GRCh38": read_whole(gr_stats)}
rows = {"CHM13": {}, "GRCh38": {}}
with open(long_tsv) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        rows[row["graph"]][row["chromosome"]] = row

fields = [
    "graph", "n_primary_chromosomes", "whole_graph_bp", "summed_chr_graph_bp",
    "graph_bp_difference", "whole_ACGT_bp", "summed_chr_ACGT_bp",
    "ACGT_bp_difference", "status"
]
output_rows = []
failed = False

for graph in ("CHM13", "GRCh38"):
    observed = set(rows[graph])
    if observed != expected:
        raise SystemExit(f"{graph}: chromosome set mismatch; missing={sorted(expected-observed)} extra={sorted(observed-expected)}")
    chr_graph = sum(int(rows[graph][c]["graph_bp"]) for c in expected)
    chr_acgt = sum(int(rows[graph][c]["ACGT_bp"]) for c in expected)
    whole_graph = int(whole[graph]["graph_bp"])
    whole_acgt = int(whole[graph]["ACGT_bp"])
    dg = whole_graph - chr_graph
    da = whole_acgt - chr_acgt
    status = "PASS" if dg == 0 and da == 0 else "FAIL"
    if status == "FAIL":
        failed = True
    output_rows.append({
        "graph": graph,
        "n_primary_chromosomes": len(expected),
        "whole_graph_bp": whole_graph,
        "summed_chr_graph_bp": chr_graph,
        "graph_bp_difference": dg,
        "whole_ACGT_bp": whole_acgt,
        "summed_chr_ACGT_bp": chr_acgt,
        "ACGT_bp_difference": da,
        "status": status,
    })

with open(out, "w", newline="") as o:
    w = csv.DictWriter(o, delimiter="\t", fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(output_rows)

for r in output_rows:
    print(f"{r['graph']}: graph_bp diff={r['graph_bp_difference']}; ACGT diff={r['ACGT_bp_difference']}; {r['status']}")

if failed:
    raise SystemExit("Primary chromosome accounting FAILED: chromosome sums do not exactly match stage-03 primary whole-graph statistics.")
PY

# ============================================================
# PLOT-FRIENDLY TABLES (stdlib only)
# ============================================================
python3 - "$OUT/chromosome_comparison.tsv" "$OUT" <<'PY'
import csv
import os
import sys

inp, outdir = sys.argv[1:3]
with open(inp) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

def write(name, cols, rename=None):
    rename = rename or {}
    with open(os.path.join(outdir, name), "w", newline="") as o:
        fields = [rename.get(c,c) for c in cols]
        w = csv.DictWriter(o, delimiter="\t", fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({rename.get(c,c): r[c] for c in cols})

write("chromosome_graph_bp.tsv",
      ["chromosome","CHM13_graph_ACGT_bp","GRCh38_graph_ACGT_bp"],
      {"CHM13_graph_ACGT_bp":"CHM13","GRCh38_graph_ACGT_bp":"GRCh38"})
write("chromosome_compactness.tsv",
      ["chromosome","CHM13_compactness","GRCh38_compactness"],
      {"CHM13_compactness":"CHM13","GRCh38_compactness":"GRCh38"})
write("chromosome_expansion.tsv",
      ["chromosome","CHM13_graph_expansion","GRCh38_graph_expansion"],
      {"CHM13_graph_expansion":"CHM13","GRCh38_graph_expansion":"GRCh38"})
write("chromosome_represented_span.tsv",
      ["chromosome","CHM13_represented_haplotype_bp","GRCh38_represented_haplotype_bp"],
      {"CHM13_represented_haplotype_bp":"CHM13","GRCh38_represented_haplotype_bp":"GRCh38"})
write("chromosome_ratios.tsv",
      ["chromosome","graph_ACGT_ratio_GRCh38_over_CHM13","represented_ratio_GRCh38_over_CHM13","compactness_ratio_CHM13_over_GRCh38","percent_of_total_net_ACGT_delta"])
PY

# ============================================================
# FINAL
# ============================================================
echo
echo "============================================================"
echo "DONE — PRIMARY CHROMOSOME COMPARISON"
echo "============================================================"
echo
echo "Primary outputs:"
echo "$OUT/chromosome_stats.long.tsv"
echo "$OUT/chromosome_comparison.tsv"
echo "$OUT/chromosome_excess_ranking.tsv"
echo "$OUT/chromosome_haplotype_coverage.long.tsv"
echo
echo "Accounting QC:"
echo "$OUT/primary_chromosome_accounting.tsv"
echo
echo "Plot-friendly tables:"
echo "$OUT/chromosome_graph_bp.tsv"
echo "$OUT/chromosome_compactness.tsv"
echo "$OUT/chromosome_expansion.tsv"
echo "$OUT/chromosome_represented_span.tsv"
echo "$OUT/chromosome_ratios.tsv"
echo
date

