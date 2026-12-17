#!/usr/bin/env bash
set -euo pipefail

export LC_ALL=C


# ============================================================
# VERIFY COHORT EQUIVALENCE IN PRIMARY GRAPHS
#
# Inputs:
#
#   CHM13.primary.normalized.gfa.gz
#   GRCh38.primary.normalized.gfa.gz
#
# Scope:
#
#   chr1-22, chrX, chrY only
#
# Checks:
#
#   1. gzip integrity
#   2. cohort W records exist
#   3. exactly 22 RWGS samples in each graph
#   4. exactly 44 sample/haplotype pairs in each graph
#   5. sample sets identical
#   6. sample/haplotype sets identical
#   7. only haplotype labels 1 and 2
#   8. every sample has hap1 and hap2
#
# IMPORTANT:
#
# W-record counts are reported but NOT required to be equal.
# Different graph representations can split the same source
# sequence into different numbers of W records.
#
# ============================================================


# ============================================================
# INPUTS
# ============================================================

: "${CHM13_GFA:?Set CHM13_GFA in the workflow environment}"

: "${GRCH38_GFA:?Set GRCH38_GFA in the workflow environment}"

# ============================================================
# OUTPUT
# ============================================================

: "${OUT:?Set OUT in the workflow environment}"

mkdir -p "$OUT"


# ============================================================
# EXPECTED COHORT SIZE
# ============================================================

EXPECTED_SAMPLES=22
EXPECTED_HAPLOTYPES=44


# ============================================================
# START
# ============================================================

echo "============================================================"
echo "PRIMARY-GRAPH COHORT EQUIVALENCE CHECK"
echo "============================================================"
echo

date
echo


# ============================================================
# SOFTWARE CHECK
# ============================================================

command -v python3 >/dev/null 2>&1 || {
    echo "ERROR: python3 not found"
    exit 1
}

command -v gzip >/dev/null 2>&1 || {
    echo "ERROR: gzip not found"
    exit 1
}

command -v sha256sum >/dev/null 2>&1 || {
    echo "ERROR: sha256sum not found"
    exit 1
}


# ============================================================
# INPUT CHECK
# ============================================================

for FILE in "$CHM13_GFA" "$GRCH38_GFA"
do
    if [[ ! -s "$FILE" ]]
    then
        echo "ERROR: missing or empty input:"
        echo "$FILE"
        exit 1
    fi
done


# ============================================================
# GZIP INTEGRITY
# ============================================================

echo "Checking gzip integrity..."

gzip -t "$CHM13_GFA"
echo "CHM13  PASS"

gzip -t "$GRCH38_GFA"
echo "GRCh38 PASS"

echo


# ============================================================
# INPUT CHECKSUMS
# ============================================================

sha256sum \
    "$CHM13_GFA" \
    "$GRCH38_GFA" \
    > "$OUT/input_primary_gfa.sha256"


# ============================================================
# MAIN COHORT ANALYSIS
# ============================================================

python3 - \
    "$CHM13_GFA" \
    "$GRCH38_GFA" \
    "$OUT" \
    "$EXPECTED_SAMPLES" \
    "$EXPECTED_HAPLOTYPES" \
<<'PY'

import gzip
import sys
from pathlib import Path


# ============================================================
# ARGUMENTS
# ============================================================

chm_file = Path(sys.argv[1])
gr_file = Path(sys.argv[2])
outdir = Path(sys.argv[3])

expected_samples = int(sys.argv[4])
expected_haplotypes = int(sys.argv[5])

outdir.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# GRAPH INSPECTION
# ============================================================

def inspect_graph(label, filename):

    total_w_records = 0
    cohort_w_records = 0

    samples = set()
    sample_haps = set()
    hap_labels = set()

    metadata_file = (
        outdir /
        f"{label}.cohort_W_metadata.tsv"
    )

    with gzip.open(
        filename,
        "rt"
    ) as inp, open(
        metadata_file,
        "w"
    ) as meta:

        print(
            "sample",
            "haplotype",
            "seqid",
            "start",
            "end",
            sep="\t",
            file=meta
        )

        for line in inp:

            if not line.startswith("W\t"):
                continue

            total_w_records += 1

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 7:
                continue

            sample = fields[1]
            hap = fields[2]
            seqid = fields[3]
            start = fields[4]
            end = fields[5]

            if not sample.startswith("RWGS-"):
                continue

            cohort_w_records += 1

            samples.add(
                sample
            )

            sample_haps.add(
                (
                    sample,
                    hap
                )
            )

            hap_labels.add(
                hap
            )

            print(
                sample,
                hap,
                seqid,
                start,
                end,
                sep="\t",
                file=meta
            )


    # --------------------------------------------------------
    # Samples
    # --------------------------------------------------------

    with open(
        outdir /
        f"{label}.samples.txt",
        "w"
    ) as out:

        for sample in sorted(samples):
            print(
                sample,
                file=out
            )


    # --------------------------------------------------------
    # Sample/haplotype pairs
    # --------------------------------------------------------

    with open(
        outdir /
        f"{label}.sample_haplotypes.tsv",
        "w"
    ) as out:

        print(
            "sample",
            "haplotype",
            sep="\t",
            file=out
        )

        for sample, hap in sorted(sample_haps):

            print(
                sample,
                hap,
                sep="\t",
                file=out
            )


    # --------------------------------------------------------
    # Haplotype labels
    # --------------------------------------------------------

    with open(
        outdir /
        f"{label}.haplotype_labels.txt",
        "w"
    ) as out:

        for hap in sorted(hap_labels):
            print(
                hap,
                file=out
            )


    # --------------------------------------------------------
    # Haplotype completeness
    # --------------------------------------------------------

    haps_by_sample = {
        sample: set()
        for sample in samples
    }

    for sample, hap in sample_haps:

        haps_by_sample[
            sample
        ].add(
            hap
        )


    completeness = {}

    with open(
        outdir /
        f"{label}.haplotype_completeness.tsv",
        "w"
    ) as out:

        print(
            "sample",
            "n_haplotypes",
            "hap1_present",
            "hap2_present",
            "status",
            sep="\t",
            file=out
        )

        for sample in sorted(samples):

            haps = haps_by_sample[
                sample
            ]

            hap1 = (
                "1" in haps
            )

            hap2 = (
                "2" in haps
            )

            status = (
                "PASS"
                if (
                    haps == {"1", "2"}
                )
                else "FAIL"
            )

            completeness[
                sample
            ] = status

            print(
                sample,
                len(haps),
                int(hap1),
                int(hap2),
                status,
                sep="\t",
                file=out
            )


    return {
        "label":
            label,

        "filename":
            str(filename),

        "total_w_records":
            total_w_records,

        "cohort_w_records":
            cohort_w_records,

        "samples":
            samples,

        "sample_haps":
            sample_haps,

        "hap_labels":
            hap_labels,

        "completeness":
            completeness
    }


# ============================================================
# INSPECT BOTH GRAPHS
# ============================================================

chm = inspect_graph(
    "CHM13",
    chm_file
)

gr = inspect_graph(
    "GRCh38",
    gr_file
)


# ============================================================
# SET DIFFERENCES
# ============================================================

samples_only_chm = (
    chm["samples"] -
    gr["samples"]
)

samples_only_gr = (
    gr["samples"] -
    chm["samples"]
)


haps_only_chm = (
    chm["sample_haps"] -
    gr["sample_haps"]
)

haps_only_gr = (
    gr["sample_haps"] -
    chm["sample_haps"]
)


# ============================================================
# WRITE DIFFERENCE FILES
# ============================================================

with open(
    outdir /
    "samples_only_in_CHM13.txt",
    "w"
) as out:

    for sample in sorted(
        samples_only_chm
    ):
        print(
            sample,
            file=out
        )


with open(
    outdir /
    "samples_only_in_GRCh38.txt",
    "w"
) as out:

    for sample in sorted(
        samples_only_gr
    ):
        print(
            sample,
            file=out
        )


with open(
    outdir /
    "haplotypes_only_in_CHM13.tsv",
    "w"
) as out:

    print(
        "sample",
        "haplotype",
        sep="\t",
        file=out
    )

    for sample, hap in sorted(
        haps_only_chm
    ):

        print(
            sample,
            hap,
            sep="\t",
            file=out
        )


with open(
    outdir /
    "haplotypes_only_in_GRCh38.tsv",
    "w"
) as out:

    print(
        "sample",
        "haplotype",
        sep="\t",
        file=out
    )

    for sample, hap in sorted(
        haps_only_gr
    ):

        print(
            sample,
            hap,
            sep="\t",
            file=out
        )


# ============================================================
# CHECKS
# ============================================================

checks = []


def add_check(
    name,
    observed,
    expected,
    passed
):

    checks.append(
        (
            name,
            str(observed),
            str(expected),
            "PASS" if passed else "FAIL"
        )
    )


# ------------------------------------------------------------
# Sample counts
# ------------------------------------------------------------

add_check(
    "CHM13_sample_count",
    len(chm["samples"]),
    expected_samples,
    len(chm["samples"]) == expected_samples
)

add_check(
    "GRCh38_sample_count",
    len(gr["samples"]),
    expected_samples,
    len(gr["samples"]) == expected_samples
)


# ------------------------------------------------------------
# Sample identity
# ------------------------------------------------------------

add_check(
    "sample_sets_identical",
    len(
        chm["samples"] &
        gr["samples"]
    ),
    expected_samples,
    chm["samples"] == gr["samples"]
)


# ------------------------------------------------------------
# Sample/haplotype counts
# ------------------------------------------------------------

add_check(
    "CHM13_sample_haplotype_count",
    len(
        chm["sample_haps"]
    ),
    expected_haplotypes,
    len(
        chm["sample_haps"]
    ) == expected_haplotypes
)

add_check(
    "GRCh38_sample_haplotype_count",
    len(
        gr["sample_haps"]
    ),
    expected_haplotypes,
    len(
        gr["sample_haps"]
    ) == expected_haplotypes
)


# ------------------------------------------------------------
# Sample/haplotype equality
# ------------------------------------------------------------

add_check(
    "sample_haplotype_sets_identical",
    len(
        chm["sample_haps"] &
        gr["sample_haps"]
    ),
    expected_haplotypes,
    (
        chm["sample_haps"]
        ==
        gr["sample_haps"]
    )
)


# ------------------------------------------------------------
# Allowed hap labels
# ------------------------------------------------------------

allowed_haps = {
    "1",
    "2"
}


add_check(
    "CHM13_haplotype_labels",
    ",".join(
        sorted(
            chm["hap_labels"]
        )
    ),
    "1,2",
    chm["hap_labels"] == allowed_haps
)


add_check(
    "GRCh38_haplotype_labels",
    ",".join(
        sorted(
            gr["hap_labels"]
        )
    ),
    "1,2",
    gr["hap_labels"] == allowed_haps
)


# ------------------------------------------------------------
# Per-sample completeness
# ------------------------------------------------------------

chm_failed = [
    sample
    for sample, status
    in chm["completeness"].items()
    if status != "PASS"
]


gr_failed = [
    sample
    for sample, status
    in gr["completeness"].items()
    if status != "PASS"
]


add_check(
    "CHM13_all_samples_have_hap1_hap2",
    len(chm_failed),
    "0_failed_samples",
    len(chm_failed) == 0
)


add_check(
    "GRCh38_all_samples_have_hap1_hap2",
    len(gr_failed),
    "0_failed_samples",
    len(gr_failed) == 0
)


# ------------------------------------------------------------
# Difference sets
# ------------------------------------------------------------

add_check(
    "samples_only_in_CHM13",
    len(samples_only_chm),
    0,
    len(samples_only_chm) == 0
)


add_check(
    "samples_only_in_GRCh38",
    len(samples_only_gr),
    0,
    len(samples_only_gr) == 0
)


add_check(
    "haplotypes_only_in_CHM13",
    len(haps_only_chm),
    0,
    len(haps_only_chm) == 0
)


add_check(
    "haplotypes_only_in_GRCh38",
    len(haps_only_gr),
    0,
    len(haps_only_gr) == 0
)


# ============================================================
# SUMMARY
# ============================================================

with open(
    outdir /
    "cohort_summary.tsv",
    "w"
) as out:

    print(
        "metric",
        "CHM13",
        "GRCh38",
        sep="\t",
        file=out
    )

    print(
        "total_W_records",
        chm["total_w_records"],
        gr["total_w_records"],
        sep="\t",
        file=out
    )

    print(
        "cohort_W_records",
        chm["cohort_w_records"],
        gr["cohort_w_records"],
        sep="\t",
        file=out
    )

    print(
        "unique_samples",
        len(chm["samples"]),
        len(gr["samples"]),
        sep="\t",
        file=out
    )

    print(
        "unique_sample_haplotypes",
        len(chm["sample_haps"]),
        len(gr["sample_haps"]),
        sep="\t",
        file=out
    )

    print(
        "haplotype_labels",
        ",".join(
            sorted(
                chm["hap_labels"]
            )
        ),
        ",".join(
            sorted(
                gr["hap_labels"]
            )
        ),
        sep="\t",
        file=out
    )


# ============================================================
# VERDICT TABLE
# ============================================================

with open(
    outdir /
    "cohort_equivalence_checks.tsv",
    "w"
) as out:

    print(
        "check",
        "observed",
        "expected",
        "status",
        sep="\t",
        file=out
    )

    for row in checks:

        print(
            *row,
            sep="\t",
            file=out
        )


# ============================================================
# FINAL VERDICT
# ============================================================

failed_checks = [
    row
    for row in checks
    if row[3] == "FAIL"
]


overall = (
    "PASS"
    if not failed_checks
    else "FAIL"
)


with open(
    outdir /
    "FINAL_VERDICT.txt",
    "w"
) as out:

    print(
        overall,
        file=out
    )


# ============================================================
# CONSOLE REPORT
# ============================================================

print()
print(
    "============================================================"
)

print(
    "PRIMARY GRAPH COHORT SUMMARY"
)

print(
    "============================================================"
)

print()

print(
    f"CHM13 total W records         : "
    f"{chm['total_w_records']:,}"
)

print(
    f"GRCh38 total W records        : "
    f"{gr['total_w_records']:,}"
)

print()

print(
    f"CHM13 cohort W records        : "
    f"{chm['cohort_w_records']:,}"
)

print(
    f"GRCh38 cohort W records       : "
    f"{gr['cohort_w_records']:,}"
)

print()

print(
    f"CHM13 cohort samples          : "
    f"{len(chm['samples'])}"
)

print(
    f"GRCh38 cohort samples         : "
    f"{len(gr['samples'])}"
)

print()

print(
    f"CHM13 sample/haplotype pairs  : "
    f"{len(chm['sample_haps'])}"
)

print(
    f"GRCh38 sample/haplotype pairs : "
    f"{len(gr['sample_haps'])}"
)

print()

print(
    "Samples only in CHM13        : "
    f"{len(samples_only_chm)}"
)

print(
    "Samples only in GRCh38       : "
    f"{len(samples_only_gr)}"
)

print()

print(
    "Haplotypes only in CHM13     : "
    f"{len(haps_only_chm)}"
)

print(
    "Haplotypes only in GRCh38    : "
    f"{len(haps_only_gr)}"
)

print()

print(
    "CHM13 hap labels             : "
    + ",".join(
        sorted(
            chm["hap_labels"]
        )
    )
)

print(
    "GRCh38 hap labels            : "
    + ",".join(
        sorted(
            gr["hap_labels"]
        )
    )
)

print()

print(
    "============================================================"
)

print(
    f"FINAL VERDICT: {overall}"
)

print(
    "============================================================"
)

print()


if failed_checks:

    print(
        "FAILED CHECKS:"
    )

    for check in failed_checks:

        print(
            f"  {check[0]}: "
            f"observed={check[1]}, "
            f"expected={check[2]}"
        )

    print()

    sys.exit(1)

PY


# ============================================================
# FINAL
# ============================================================

echo
echo "============================================================"
echo "DONE"
echo "============================================================"
echo

echo "Output directory:"
echo "$OUT"
echo

echo "Summary:"
echo "$OUT/cohort_summary.tsv"
echo

echo "Checks:"
echo "$OUT/cohort_equivalence_checks.tsv"
echo

echo "Final verdict:"
cat "$OUT/FINAL_VERDICT.txt"
echo

date
