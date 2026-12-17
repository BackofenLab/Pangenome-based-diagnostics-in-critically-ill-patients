#!/usr/bin/env bash
set -euo pipefail

export LC_ALL=C


# ============================================================
# BUILD PRIMARY-CHROMOSOME PANGENOME GFAs
#
# Purpose
# -------
# Construct directly comparable CHM13-anchored and
# GRCh38-anchored graphs restricted to:
#
#   chr1-chr22
#   chrX
#   chrY
#
# Excluded from the PRIMARY comparison:
#
#   chrM
#   *_random
#   *_alt
#   chrUn_*
#   any other non-primary reference contig
#
#
# IMPORTANT
# ---------
# Source graphs are the authoritative GBZs.
#
# For each primary chromosome:
#
#   GBZ
#     -> vg chunk --gbz --contig chrN
#     -> require exactly one component
#     -> vg convert -f
#     -> verify reference W path is only the requested chromosome
#
# The 24 chromosome GFAs are then combined into a single,
# disconnected GFA representing the PRIMARY nuclear genome.
#
# Output:
#
#   CHM13.primary.normalized.gfa.gz
#   GRCh38.primary.normalized.gfa.gz
#
# These become the inputs for:
#
#   02_cohort_check.sh
#   03_graph_stats.py
#   04_walk_coverage.py
#
# ============================================================


# ============================================================
# AUTHORITATIVE GBZ INPUTS
# ============================================================

: "${CHM13_GBZ:?Set CHM13_GBZ in the workflow environment}"

: "${GRCH38_GBZ:?Set GRCH38_GBZ in the workflow environment}"

# ============================================================
# OUTPUT DIRECTORY
# ============================================================

: "${OUT:?Set OUT in the workflow environment}"

WORK="${OUT}/work"

PARTS="${WORK}/chromosome_gfas"

LOGS="${OUT}/logs"


mkdir -p "$OUT" "$WORK" "$PARTS" "$LOGS"


# ============================================================
# FINAL OUTPUTS
# ============================================================

CHM13_OUT="${OUT}/CHM13.primary.normalized.gfa.gz"

GRCH38_OUT="${OUT}/GRCh38.primary.normalized.gfa.gz"


# ============================================================
# PRIMARY CHROMOSOMES
# ============================================================

CHROMS=(
    chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10
    chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18
    chr19 chr20 chr21 chr22 chrX chrY
)


# ============================================================
# SETTINGS
#
# KEEP_PARTS=1:
#   keep per-chromosome GFA.gz files after successful build
#
# KEEP_PARTS=0:
#   remove them once final combined GFA is verified
# ============================================================

KEEP_PARTS=0


# ============================================================
# SOFTWARE CHECK
# ============================================================

echo "============================================================"
echo "PRIMARY-CHROMOSOME PANGENOME BUILD"
echo "============================================================"
echo

date
echo

echo "vg version:"
vg version | sed -n '1,10p'
echo


for CMD in vg gzip awk grep sort sha256sum
do

    if ! command -v "$CMD" >/dev/null 2>&1
    then
        echo "ERROR: required command not found: $CMD"
        exit 1
    fi

done


# ============================================================
# INPUT CHECK
# ============================================================

for FILE in \
    "$CHM13_GBZ" \
    "$GRCH38_GBZ"
do

    if [[ ! -s "$FILE" ]]
    then
        echo "ERROR: missing or empty input:"
        echo "$FILE"
        exit 1
    fi

done


# ============================================================
# RECORD PRIMARY CHROMOSOME SCOPE
# ============================================================

printf "%s\n" "${CHROMS[@]}" \
    > "${OUT}/primary_chromosomes.txt"


# ============================================================
# SOURCE CHECKSUMS
# ============================================================

echo "Calculating source GBZ checksums..."
echo

sha256sum \
    "$CHM13_GBZ" \
    "$GRCH38_GBZ" \
    > "${OUT}/source_gbz.sha256"

cat "${OUT}/source_gbz.sha256"

echo


# ============================================================
# GET GBZ CONTIG LABELS
# ============================================================

echo "Extracting GBZ contig labels..."

vg gbwt \
    -Z "$CHM13_GBZ" \
    -C -L \
    > "${OUT}/CHM13.gbz.contigs.txt"


vg gbwt \
    -Z "$GRCH38_GBZ" \
    -C -L \
    > "${OUT}/GRCh38.gbz.contigs.txt"


if [[ ! -s "${OUT}/CHM13.gbz.contigs.txt" ]]
then
    echo "ERROR: CHM13 GBZ contig list is empty."
    exit 1
fi


if [[ ! -s "${OUT}/GRCh38.gbz.contigs.txt" ]]
then
    echo "ERROR: GRCh38 GBZ contig list is empty."
    exit 1
fi


# ============================================================
# RESOLVE CONTIG NAME
#
# Supports:
#
#   chr1
#   1
#
# ============================================================

resolve_contig()
{
    local WANT="$1"
    local CONTIG_FILE="$2"
    local ALT

    if grep -Fxq "$WANT" "$CONTIG_FILE"
    then
        printf "%s\n" "$WANT"
        return 0
    fi

    ALT="${WANT#chr}"

    if grep -Fxq "$ALT" "$CONTIG_FILE"
    then
        printf "%s\n" "$ALT"
        return 0
    fi

    return 1
}


# ============================================================
# STRICT PRE-FLIGHT
#
# Require all 24 primary chromosomes in both GBZs.
# ============================================================

check_primary_chromosomes()
{
    local LABEL="$1"
    local CONTIG_FILE="$2"

    local FAILED=0
    local CHR
    local RESOLVED

    echo
    echo "============================================================"
    echo "PRIMARY CHROMOSOME PRE-FLIGHT: $LABEL"
    echo "============================================================"

    for CHR in "${CHROMS[@]}"
    do

        RESOLVED=$(
            resolve_contig \
                "$CHR" \
                "$CONTIG_FILE" \
            || true
        )

        if [[ -z "$RESOLVED" ]]
        then

            printf "%s\tMISSING\n" "$CHR"

            FAILED=1

        else

            printf "%s\tPASS\t%s\n" \
                "$CHR" \
                "$RESOLVED"

        fi

    done


    if [[ "$FAILED" -ne 0 ]]
    then

        echo
        echo "ERROR: $LABEL is missing primary chromosome labels."

        exit 1

    fi
}


check_primary_chromosomes \
    "CHM13" \
    "${OUT}/CHM13.gbz.contigs.txt"


check_primary_chromosomes \
    "GRCh38" \
    "${OUT}/GRCh38.gbz.contigs.txt"


# ============================================================
# BUILD ONE CHROMOSOME GFA
# ============================================================

build_chromosome()
{
    local LABEL="$1"
    local REF_SAMPLE="$2"
    local GBZ="$3"
    local CONTIG_FILE="$4"
    local CHR="$5"

    local GBZ_CHR
    local CHR_WORK
    local PREFIX
    local CHUNK
    local GFA
    local REFERENCE_SEQIDS

    local -a CHUNKS


    echo
    echo "============================================================"
    echo "$LABEL : $CHR"
    echo "============================================================"


    GBZ_CHR=$(
        resolve_contig \
            "$CHR" \
            "$CONTIG_FILE"
    )


    CHR_WORK="${WORK}/${LABEL}/${CHR}"

    mkdir -p "$CHR_WORK"


    PREFIX="${CHR_WORK}/component"

    GFA="${PARTS}/${LABEL}.${CHR}.gfa.gz"


    # --------------------------------------------------------
    # Remove stale chromosome temporary outputs
    # --------------------------------------------------------

    rm -f "${PREFIX}"*.gbz
    rm -f "$GFA"


    # --------------------------------------------------------
    # Extract connected component containing requested
    # primary reference chromosome.
    # --------------------------------------------------------

    echo "Extracting component for $GBZ_CHR..."


    if ! vg chunk \
        -x "$GBZ" \
        --gbz \
        --contig "$GBZ_CHR" \
        -b "$PREFIX" \
        > "${LOGS}/${LABEL}.${CHR}.chunk.stdout.log" \
        2> "${LOGS}/${LABEL}.${CHR}.chunk.stderr.log"
    then

        echo
        echo "ERROR: vg chunk failed:"
        echo "$LABEL $CHR"
        echo

        cat "${LOGS}/${LABEL}.${CHR}.chunk.stderr.log"

        exit 1

    fi


    mapfile -t CHUNKS < <(
        find "$CHR_WORK" \
            -maxdepth 1 \
            -type f \
            -name 'component*.gbz' \
            | sort
    )


    if [[ "${#CHUNKS[@]}" -eq 0 ]]
    then

        echo "ERROR: no GBZ component generated for $LABEL $CHR"

        exit 1

    fi


    if [[ "${#CHUNKS[@]}" -ne 1 ]]
    then

        echo
        echo "ERROR: expected exactly one component for $LABEL $CHR."
        echo "Observed: ${#CHUNKS[@]}"
        echo

        printf "%s\n" "${CHUNKS[@]}"

        exit 1

    fi


    CHUNK="${CHUNKS[0]}"


    echo "Chromosome GBZ:"
    ls -lh "$CHUNK"


    # --------------------------------------------------------
    # Convert chromosome components to GFA using the same options.
    # --------------------------------------------------------

    echo "Converting chromosome with vg convert -f..."


    if ! vg convert \
        -f \
        "$CHUNK" \
        2> "${LOGS}/${LABEL}.${CHR}.convert.stderr.log" \
        | gzip -c \
        > "${GFA}.tmp"
    then

        echo "ERROR: vg convert failed for $LABEL $CHR"

        exit 1

    fi


    mv \
        "${GFA}.tmp" \
        "$GFA"


    gzip -t "$GFA"


    # --------------------------------------------------------
    # CRITICAL SCOPE CHECK
    #
    # For the reference sample, the chromosome component must
    # not contain W paths belonging to _random, _alt, chrUn,
    # another chromosome, etc.
    #
    # RWGS assembly contig W records are allowed.
    # --------------------------------------------------------

    REFERENCE_SEQIDS=$(
        gzip -dc "$GFA" \
        | awk \
            -F'\t' \
            -v ref="$REF_SAMPLE" \
            '
            $1=="W" && $2==ref {
                print $4
            }
            ' \
        | sort -u
    )


    if [[ -z "$REFERENCE_SEQIDS" ]]
    then

        echo
        echo "ERROR: no $REF_SAMPLE reference W path found in:"
        echo "$LABEL $CHR"

        exit 1

    fi


    echo "Reference W seqid(s):"

    printf "%s\n" "$REFERENCE_SEQIDS"


    # Require exactly the requested reference chromosome.
    #
    # Resolve expected label because source may theoretically
    # use 1 instead of chr1.

    if [[ "$REFERENCE_SEQIDS" != "$GBZ_CHR" ]]
    then

        echo
        echo "ERROR: chromosome component contains unexpected"
        echo "reference sequence IDs."
        echo
        echo "Graph      : $LABEL"
        echo "Requested  : $GBZ_CHR"
        echo "Observed:"
        printf "%s\n" "$REFERENCE_SEQIDS"
        echo
        echo "This means the standard chromosome component is"
        echo "not cleanly separable from non-primary reference paths."
        echo "Stopping rather than silently including them."

        exit 1

    fi


    # --------------------------------------------------------
    # Basic GFA sanity
    # --------------------------------------------------------

    local SEGMENTS
    local LINKS
    local WALKS


    SEGMENTS=$(
        gzip -dc "$GFA" \
        | awk -F'\t' '$1=="S"{n++} END{print n+0}'
    )


    LINKS=$(
        gzip -dc "$GFA" \
        | awk -F'\t' '$1=="L"{n++} END{print n+0}'
    )


    WALKS=$(
        gzip -dc "$GFA" \
        | awk -F'\t' '$1=="W"{n++} END{print n+0}'
    )


    if [[ "$SEGMENTS" -le 0 ]]
    then
        echo "ERROR: zero segments in $LABEL $CHR"
        exit 1
    fi


    if [[ "$WALKS" -le 0 ]]
    then
        echo "ERROR: zero walks in $LABEL $CHR"
        exit 1
    fi


    printf \
        "%s\t%s\t%s\t%s\t%s\n" \
        "$LABEL" \
        "$CHR" \
        "$SEGMENTS" \
        "$LINKS" \
        "$WALKS" \
        >> "${OUT}/chromosome_build_stats.tmp.tsv"


    echo "Segments : $SEGMENTS"
    echo "Links    : $LINKS"
    echo "Walks    : $WALKS"


    # Chunk GBZ no longer required.
    rm -f "$CHUNK"
}


# ============================================================
# COMBINE PER-CHROMOSOME GFAs
#
# Node IDs originate from the same source GBZ and therefore
# retain their global source IDs.
#
# Retain the chr1 header; suppress subsequent GFA headers.
#
# Chromosome components remain disconnected.
# ============================================================

combine_graph()
{
    local LABEL="$1"
    local OUTPUT="$2"

    local CHR
    local FIRST=1
    local PART


    echo
    echo "============================================================"
    echo "COMBINING PRIMARY CHROMOSOMES: $LABEL"
    echo "============================================================"


    rm -f "${OUTPUT}.tmp"


    {
        for CHR in "${CHROMS[@]}"
        do

            PART="${PARTS}/${LABEL}.${CHR}.gfa.gz"


            if [[ ! -s "$PART" ]]
            then

                echo "ERROR: missing chromosome GFA:"
                echo "$PART" >&2

                exit 1

            fi


            if [[ "$FIRST" -eq 1 ]]
            then

                gzip -dc "$PART"

                FIRST=0

            else

                # Remove duplicate GFA header records.
                gzip -dc "$PART" \
                    | awk -F'\t' '$1!="H"'

            fi

        done

    } \
    | gzip -c \
    > "${OUTPUT}.tmp"


    mv \
        "${OUTPUT}.tmp" \
        "$OUTPUT"


    echo "Validating gzip..."

    gzip -t "$OUTPUT"


    echo "Final primary GFA:"

    ls -lh "$OUTPUT"
}


# ============================================================
# PREPARE BUILD STATISTICS
# ============================================================

rm -f "${OUT}/chromosome_build_stats.tmp.tsv"

printf \
    "graph\tchromosome\tsegments\tlinks\twalks\n" \
    > "${OUT}/chromosome_build_stats.tmp.tsv"


# ============================================================
# BUILD CHM13 PRIMARY CHROMOSOMES
# ============================================================

for CHR in "${CHROMS[@]}"
do

    build_chromosome \
        "CHM13" \
        "CHM13" \
        "$CHM13_GBZ" \
        "${OUT}/CHM13.gbz.contigs.txt" \
        "$CHR"

done


# ============================================================
# BUILD GRCh38 PRIMARY CHROMOSOMES
# ============================================================

for CHR in "${CHROMS[@]}"
do

    build_chromosome \
        "GRCh38" \
        "GRCh38" \
        "$GRCH38_GBZ" \
        "${OUT}/GRCh38.gbz.contigs.txt" \
        "$CHR"

done


# ============================================================
# VERIFY EXACTLY 48 CHROMOSOME RESULTS
# ============================================================

N_RESULTS=$(
    awk \
        'NR>1{n++} END{print n+0}' \
        "${OUT}/chromosome_build_stats.tmp.tsv"
)


if [[ "$N_RESULTS" -ne 48 ]]
then

    echo
    echo "ERROR: expected 48 graph/chromosome results."
    echo "Observed: $N_RESULTS"

    exit 1

fi


mv \
    "${OUT}/chromosome_build_stats.tmp.tsv" \
    "${OUT}/chromosome_build_stats.tsv"


# ============================================================
# COMBINE
# ============================================================

combine_graph \
    "CHM13" \
    "$CHM13_OUT"


combine_graph \
    "GRCh38" \
    "$GRCH38_OUT"


# ============================================================
# FINAL SCOPE AUDIT
#
# List reference W seqids in the FINAL graphs.
#
# They must be exactly:
#
#   chr1 ... chr22 chrX chrY
#
# ============================================================

audit_final_reference_paths()
{
    local LABEL="$1"
    local REF_SAMPLE="$2"
    local GFA="$3"
    local OUTFILE="$4"

    gzip -dc "$GFA" \
    | awk \
        -F'\t' \
        -v ref="$REF_SAMPLE" \
        '
        $1=="W" && $2==ref {
            print $4
        }
        ' \
    | sort -u \
    > "$OUTFILE"


    local N

    N=$(
        wc -l \
            < "$OUTFILE"
    )


    if [[ "$N" -ne 24 ]]
    then

        echo
        echo "ERROR: $LABEL primary graph has $N unique"
        echo "reference seqids; expected 24."
        echo

        cat "$OUTFILE"

        exit 1

    fi


    local CHR

    for CHR in "${CHROMS[@]}"
    do

        if ! grep -Fxq \
            "$CHR" \
            "$OUTFILE"
        then

            echo
            echo "ERROR: $LABEL final graph missing:"
            echo "$CHR"

            exit 1

        fi

    done


    # No non-primary reference paths allowed.
    if grep -Ev \
        '^chr([1-9]|1[0-9]|2[0-2]|X|Y)$' \
        "$OUTFILE" \
        | grep -q .
    then

        echo
        echo "ERROR: non-primary reference W path detected:"
        echo

        grep -Ev \
            '^chr([1-9]|1[0-9]|2[0-2]|X|Y)$' \
            "$OUTFILE"

        exit 1

    fi


    echo "$LABEL final reference-path scope: PASS"
}


echo
echo "============================================================"
echo "FINAL PRIMARY-SCOPE AUDIT"
echo "============================================================"


audit_final_reference_paths \
    "CHM13" \
    "CHM13" \
    "$CHM13_OUT" \
    "${OUT}/CHM13.primary.reference_seqids.txt"


audit_final_reference_paths \
    "GRCh38" \
    "GRCh38" \
    "$GRCH38_OUT" \
    "${OUT}/GRCh38.primary.reference_seqids.txt"


# ============================================================
# FINAL COHORT SAMPLE/HAPLOTYPE AUDIT
#
# The full membership checks are performed by 02_cohort_check.sh.
#
# It is only a quick construction QC showing how many unique
# RWGS sample/haplotype combinations remain after primary
# chromosome extraction.
# ============================================================

quick_cohort_audit()
{
    local LABEL="$1"
    local GFA="$2"
    local OUTFILE="$3"

    gzip -dc "$GFA" \
    | awk \
        -F'\t' \
        '
        $1=="W" && $2 ~ /^RWGS-/ {
            print $2 "\t" $3
        }
        ' \
    | sort -u \
    > "$OUTFILE"


    local N_SAMPLE_HAP
    local N_SAMPLES


    N_SAMPLE_HAP=$(
        wc -l \
            < "$OUTFILE"
    )


    N_SAMPLES=$(
        cut -f1 "$OUTFILE" \
        | sort -u \
        | wc -l
    )


    echo
    echo "$LABEL"
    echo "  cohort samples    : $N_SAMPLES"
    echo "  sample/hap pairs  : $N_SAMPLE_HAP"
}


echo
echo "============================================================"
echo "QUICK COHORT QC"
echo "============================================================"


quick_cohort_audit \
    "CHM13" \
    "$CHM13_OUT" \
    "${OUT}/CHM13.primary.sample_haplotypes.quick.tsv"


quick_cohort_audit \
    "GRCh38" \
    "$GRCH38_OUT" \
    "${OUT}/GRCh38.primary.sample_haplotypes.quick.tsv"


# ============================================================
# OUTPUT CHECKSUMS
# ============================================================

echo
echo "Calculating final GFA checksums..."


sha256sum \
    "$CHM13_OUT" \
    "$GRCH38_OUT" \
    > "${OUT}/primary_normalized_gfa.sha256"


cat \
    "${OUT}/primary_normalized_gfa.sha256"


# ============================================================
# BUILD MANIFEST
# ============================================================

cat > "${OUT}/build_manifest.tsv" <<EOF
field	CHM13	GRCh38
source_gbz	${CHM13_GBZ}	${GRCH38_GBZ}
output_gfa	${CHM13_OUT}	${GRCH38_OUT}
reference_sample	CHM13	GRCh38
scope	chr1-22,chrX,chrY	chr1-22,chrX,chrY
chrM	excluded	excluded
random	excluded	excluded
alt	excluded	excluded
unplaced	excluded	excluded
normalization	vg convert -f	vg convert -f
vg_version	$(vg version | sed -n '1p')	$(vg version | sed -n '1p')
EOF


# ============================================================
# CLEANUP
# ============================================================

if [[ "$KEEP_PARTS" -eq 0 ]]
then

    echo
    echo "Removing per-chromosome GFA intermediates..."

    rm -rf "$WORK"

fi


# ============================================================
# DONE
# ============================================================

echo
echo "============================================================"
echo "DONE"
echo "============================================================"
echo

echo "Primary CHM13 graph:"
echo "$CHM13_OUT"

echo

echo "Primary GRCh38 graph:"
echo "$GRCH38_OUT"

echo

echo "Manifest:"
echo "${OUT}/build_manifest.tsv"

echo

echo "Next step:"
echo "02_cohort_check.sh"

echo

date
