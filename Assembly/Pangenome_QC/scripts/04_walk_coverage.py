#!/usr/bin/env python3

import argparse
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path


# ============================================================
# COMPARE REPRESENTED HAPLOTYPE SPAN IN PRIMARY GRAPHS
#
# Inputs:
#
#   CHM13.primary.normalized.gfa.gz
#   GRCh38.primary.normalized.gfa.gz
#
# Scope:
#
#   chr1-22, chrX, chrY
#
# Cohort:
#
#   RWGS-* samples only
#
# Core measurement:
#
# For each:
#
#   sample + haplotype + source contig
#
# collect W-record source-coordinate intervals:
#
#   [start, end)
#
# merge overlapping OR adjacent intervals,
# then sum the unioned represented source-coordinate span.
#
#
# IMPORTANT
# ---------
#
# "represented_bp" means:
#
#   union of source assembly coordinate intervals represented
#   by W records in the graph.
#
# It is NOT automatically equivalent to the complete original
# assembly size unless independently verified against the source
# assembly FASTAs.
#
#
# Outputs:
#
#   CHM13.walk_coverage.tsv
#   GRCh38.walk_coverage.tsv
#
#   CHM13.contig_coverage.tsv
#   GRCh38.contig_coverage.tsv
#
#   walk_coverage_comparison.tsv
#   walk_coverage_summary.tsv
#   walk_coverage_global_summary.tsv
#   walk_coverage_checks.tsv
#
# ============================================================


# ============================================================
# ARGUMENTS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Compare unioned cohort source-coordinate span "
            "represented by W records in two normalized primary GFAs."
        )
    )

    parser.add_argument(
        "--chm13",
        required=True,
        help="CHM13 primary normalized GFA(.gz)"
    )

    parser.add_argument(
        "--grch38",
        required=True,
        help="GRCh38 primary normalized GFA(.gz)"
    )

    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory"
    )

    parser.add_argument(
        "--expected-samples",
        type=int,
        default=22,
        help="Expected number of cohort samples"
    )

    parser.add_argument(
        "--expected-haplotypes",
        type=int,
        default=44,
        help="Expected number of sample/haplotype pairs"
    )

    return parser.parse_args()


# ============================================================
# OPEN TEXT
# ============================================================

def open_text(filename):

    filename = str(filename)

    if filename.endswith(".gz"):

        return gzip.open(
            filename,
            "rt",
            encoding="utf-8",
            errors="replace"
        )

    return open(
        filename,
        "rt",
        encoding="utf-8",
        errors="replace"
    )


# ============================================================
# MERGE INTERVALS
#
# W coordinates are treated as half-open:
#
#   [start, end)
#
# Adjacent intervals are merged:
#
#   [0, 100)
#   [100, 200)
#
# becomes:
#
#   [0, 200)
#
# ============================================================

def merge_intervals(intervals):

    if not intervals:
        return [], 0

    intervals = sorted(
        intervals
    )

    merged = []

    current_start, current_end = intervals[0]

    for start, end in intervals[1:]:

        if start <= current_end:

            if end > current_end:
                current_end = end

        else:

            merged.append(
                (
                    current_start,
                    current_end
                )
            )

            current_start = start
            current_end = end

    merged.append(
        (
            current_start,
            current_end
        )
    )

    total = sum(
        end - start
        for start, end in merged
    )

    return merged, total


# ============================================================
# PARSE GRAPH
# ============================================================

def parse_graph(
    label,
    filename,
    outdir
):

    # --------------------------------------------------------
    # Raw intervals:
    #
    #   (sample, hap, seqid)
    #       -> [(start,end), ...]
    # --------------------------------------------------------

    intervals = defaultdict(list)

    raw_span = defaultdict(int)

    w_records_per_contig = defaultdict(int)

    samples = set()

    sample_haps = set()

    hap_labels = set()

    total_w_records = 0

    cohort_w_records = 0

    invalid_w_records = 0


    print(
        f"[{label}] reading {filename}",
        file=sys.stderr
    )


    with open_text(
        filename
    ) as handle:

        for line_number, line in enumerate(
            handle,
            1
        ):

            if not line.startswith("W\t"):
                continue

            total_w_records += 1

            fields = line.rstrip(
                "\n"
            ).split(
                "\t"
            )

            if len(fields) < 7:

                invalid_w_records += 1
                continue


            sample = fields[1]
            hap = fields[2]
            seqid = fields[3]


            # Only cohort assembly W records.
            if not sample.startswith("RWGS-"):
                continue


            try:

                start = int(
                    fields[4]
                )

                end = int(
                    fields[5]
                )

            except ValueError:

                invalid_w_records += 1
                continue


            if start < 0 or end <= start:

                # Invalid intervals are excluded and reported in QC.
                invalid_w_records += 1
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


            key = (
                sample,
                hap,
                seqid
            )


            intervals[
                key
            ].append(
                (
                    start,
                    end
                )
            )


            raw_span[
                key
            ] += (
                end -
                start
            )


            w_records_per_contig[
                key
            ] += 1


    # ========================================================
    # MERGE AT SOURCE-CONTIG LEVEL
    # ========================================================

    contig_rows = []


    # Haplotype totals.
    represented_bp = defaultdict(int)

    raw_haplotype_span = defaultdict(int)

    contig_count = defaultdict(int)

    w_record_count = defaultdict(int)

    merged_interval_count = defaultdict(int)


    for key in sorted(intervals):

        sample, hap, seqid = key

        merged, union_bp = merge_intervals(
            intervals[key]
        )


        n_raw_records = (
            w_records_per_contig[
                key
            ]
        )

        raw_bp = (
            raw_span[
                key
            ]
        )


        overlap_or_duplicate_bp = (
            raw_bp -
            union_bp
        )


        contig_rows.append(
            {
                "sample":
                    sample,

                "haplotype":
                    hap,

                "source_contig":
                    seqid,

                "W_records":
                    n_raw_records,

                "merged_intervals":
                    len(merged),

                "raw_W_span_bp":
                    raw_bp,

                "represented_bp":
                    union_bp,

                "overlap_or_duplicate_bp":
                    overlap_or_duplicate_bp
            }
        )


        hap_key = (
            sample,
            hap
        )


        represented_bp[
            hap_key
        ] += union_bp


        raw_haplotype_span[
            hap_key
        ] += raw_bp


        contig_count[
            hap_key
        ] += 1


        w_record_count[
            hap_key
        ] += n_raw_records


        merged_interval_count[
            hap_key
        ] += len(
            merged
        )


    # ========================================================
    # WRITE CONTIG TABLE
    # ========================================================

    contig_out = (
        outdir /
        f"{label}.contig_coverage.tsv"
    )


    with open(
        contig_out,
        "w",
        newline=""
    ) as handle:

        fields = [
            "sample",
            "haplotype",
            "source_contig",
            "W_records",
            "merged_intervals",
            "raw_W_span_bp",
            "represented_bp",
            "overlap_or_duplicate_bp"
        ]

        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields
        )

        writer.writeheader()

        writer.writerows(
            contig_rows
        )


    # ========================================================
    # WRITE PER-HAPLOTYPE TABLE
    # ========================================================

    hap_rows = []


    for sample, hap in sorted(
        sample_haps
    ):

        key = (
            sample,
            hap
        )


        union_bp = (
            represented_bp[
                key
            ]
        )


        raw_bp = (
            raw_haplotype_span[
                key
            ]
        )


        hap_rows.append(
            {
                "sample":
                    sample,

                "haplotype":
                    hap,

                "represented_bp":
                    union_bp,

                "raw_W_span_bp":
                    raw_bp,

                "overlap_or_duplicate_bp":
                    raw_bp - union_bp,

                "source_contigs":
                    contig_count[
                        key
                    ],

                "W_records":
                    w_record_count[
                        key
                    ],

                "merged_intervals":
                    merged_interval_count[
                        key
                    ]
            }
        )


    hap_out = (
        outdir /
        f"{label}.walk_coverage.tsv"
    )


    with open(
        hap_out,
        "w",
        newline=""
    ) as handle:

        fields = [
            "sample",
            "haplotype",
            "represented_bp",
            "raw_W_span_bp",
            "overlap_or_duplicate_bp",
            "source_contigs",
            "W_records",
            "merged_intervals"
        ]

        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields
        )

        writer.writeheader()

        writer.writerows(
            hap_rows
        )


    # ========================================================
    # RETURN
    # ========================================================

    return {
        "label":
            label,

        "samples":
            samples,

        "sample_haps":
            sample_haps,

        "hap_labels":
            hap_labels,

        "represented_bp":
            represented_bp,

        "raw_haplotype_span":
            raw_haplotype_span,

        "contig_count":
            contig_count,

        "w_record_count":
            w_record_count,

        "merged_interval_count":
            merged_interval_count,

        "total_w_records":
            total_w_records,

        "cohort_w_records":
            cohort_w_records,

        "invalid_w_records":
            invalid_w_records,

        "hap_rows":
            hap_rows
    }


# ============================================================
# SAFE RATIO
# ============================================================

def ratio(
    numerator,
    denominator
):

    if denominator == 0:
        return "NA"

    return (
        numerator /
        denominator
    )


# ============================================================
# MEDIAN
# ============================================================

def median(values):

    values = sorted(
        values
    )

    n = len(
        values
    )

    if n == 0:
        return float("nan")

    middle = n // 2

    if n % 2:
        return values[middle]

    return (
        values[
            middle - 1
        ]
        +
        values[
            middle
        ]
    ) / 2.0


# ============================================================
# WRITE CHECK
# ============================================================

def add_check(
    checks,
    name,
    observed,
    expected,
    status
):

    checks.append(
        {
            "check":
                name,

            "observed":
                observed,

            "expected":
                expected,

            "status":
                "PASS"
                if status
                else "FAIL"
        }
    )


# ============================================================
# MAIN
# ============================================================

def main():

    args = parse_args()


    outdir = Path(
        args.outdir
    )

    outdir.mkdir(
        parents=True,
        exist_ok=True
    )


    # ========================================================
    # PARSE BOTH PRIMARY GRAPHS
    # ========================================================

    chm = parse_graph(
        "CHM13",
        args.chm13,
        outdir
    )


    gr = parse_graph(
        "GRCh38",
        args.grch38,
        outdir
    )


    # ========================================================
    # QC
    # ========================================================

    checks = []


    add_check(
        checks,
        "CHM13_sample_count",
        len(
            chm["samples"]
        ),
        args.expected_samples,
        len(
            chm["samples"]
        ) == args.expected_samples
    )


    add_check(
        checks,
        "GRCh38_sample_count",
        len(
            gr["samples"]
        ),
        args.expected_samples,
        len(
            gr["samples"]
        ) == args.expected_samples
    )


    add_check(
        checks,
        "CHM13_sample_haplotype_count",
        len(
            chm["sample_haps"]
        ),
        args.expected_haplotypes,
        len(
            chm["sample_haps"]
        ) == args.expected_haplotypes
    )


    add_check(
        checks,
        "GRCh38_sample_haplotype_count",
        len(
            gr["sample_haps"]
        ),
        args.expected_haplotypes,
        len(
            gr["sample_haps"]
        ) == args.expected_haplotypes
    )


    add_check(
        checks,
        "sample_sets_identical",
        len(
            chm["samples"]
            &
            gr["samples"]
        ),
        args.expected_samples,
        chm["samples"] == gr["samples"]
    )


    add_check(
        checks,
        "sample_haplotype_sets_identical",
        len(
            chm["sample_haps"]
            &
            gr["sample_haps"]
        ),
        args.expected_haplotypes,
        (
            chm["sample_haps"]
            ==
            gr["sample_haps"]
        )
    )


    add_check(
        checks,
        "CHM13_haplotype_labels",
        ",".join(
            sorted(
                chm["hap_labels"]
            )
        ),
        "1,2",
        chm["hap_labels"] == {
            "1",
            "2"
        }
    )


    add_check(
        checks,
        "GRCh38_haplotype_labels",
        ",".join(
            sorted(
                gr["hap_labels"]
            )
        ),
        "1,2",
        gr["hap_labels"] == {
            "1",
            "2"
        }
    )


    add_check(
        checks,
        "CHM13_invalid_W_records",
        chm[
            "invalid_w_records"
        ],
        0,
        chm[
            "invalid_w_records"
        ] == 0
    )


    add_check(
        checks,
        "GRCh38_invalid_W_records",
        gr[
            "invalid_w_records"
        ],
        0,
        gr[
            "invalid_w_records"
        ] == 0
    )


    # ========================================================
    # WRITE QC TABLE
    # ========================================================

    checks_file = (
        outdir /
        "walk_coverage_checks.tsv"
    )


    with open(
        checks_file,
        "w",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "check",
                "observed",
                "expected",
                "status"
            ]
        )

        writer.writeheader()

        writer.writerows(
            checks
        )


    failed = [
        row
        for row in checks
        if row["status"] == "FAIL"
    ]


    if failed:

        print(
            "\nERROR: cohort/W validation failed.",
            file=sys.stderr
        )

        for row in failed:

            print(
                f"  {row['check']}: "
                f"observed={row['observed']} "
                f"expected={row['expected']}",
                file=sys.stderr
            )

        sys.exit(1)


    # ========================================================
    # PER-HAPLOTYPE COMPARISON
    # ========================================================

    comparison_file = (
        outdir /
        "walk_coverage_comparison.tsv"
    )


    comparison_rows = []


    ratios = []
    percent_differences = []
    deltas = []


    gr_higher = 0
    chm_higher = 0
    equal = 0


    for sample, hap in sorted(
        chm["sample_haps"]
    ):

        key = (
            sample,
            hap
        )


        chm_bp = (
            chm[
                "represented_bp"
            ][key]
        )


        gr_bp = (
            gr[
                "represented_bp"
            ][key]
        )


        delta = (
            gr_bp -
            chm_bp
        )


        if chm_bp > 0:

            ratio_value = (
                gr_bp /
                chm_bp
            )

            percent_difference = (
                100.0 *
                delta /
                chm_bp
            )

        else:

            ratio_value = math.nan

            percent_difference = math.nan


        if gr_bp > chm_bp:

            gr_higher += 1

        elif chm_bp > gr_bp:

            chm_higher += 1

        else:

            equal += 1


        if not math.isnan(
            ratio_value
        ):
            ratios.append(
                ratio_value
            )


        if not math.isnan(
            percent_difference
        ):
            percent_differences.append(
                percent_difference
            )


        deltas.append(
            delta
        )


        comparison_rows.append(
            {
                "sample":
                    sample,

                "haplotype":
                    hap,

                "CHM13_represented_bp":
                    chm_bp,

                "GRCh38_represented_bp":
                    gr_bp,

                "delta_bp_GRCh38_minus_CHM13":
                    delta,

                "GRCh38_over_CHM13":
                    (
                        f"{ratio_value:.8f}"
                        if not math.isnan(
                            ratio_value
                        )
                        else "NA"
                    ),

                "percent_difference":
                    (
                        f"{percent_difference:.6f}"
                        if not math.isnan(
                            percent_difference
                        )
                        else "NA"
                    ),

                "CHM13_source_contigs":
                    chm[
                        "contig_count"
                    ][key],

                "GRCh38_source_contigs":
                    gr[
                        "contig_count"
                    ][key],

                "CHM13_W_records":
                    chm[
                        "w_record_count"
                    ][key],

                "GRCh38_W_records":
                    gr[
                        "w_record_count"
                    ][key],

                "CHM13_merged_intervals":
                    chm[
                        "merged_interval_count"
                    ][key],

                "GRCh38_merged_intervals":
                    gr[
                        "merged_interval_count"
                    ][key]
            }
        )


    with open(
        comparison_file,
        "w",
        newline=""
    ) as handle:

        fields = [
            "sample",
            "haplotype",
            "CHM13_represented_bp",
            "GRCh38_represented_bp",
            "delta_bp_GRCh38_minus_CHM13",
            "GRCh38_over_CHM13",
            "percent_difference",
            "CHM13_source_contigs",
            "GRCh38_source_contigs",
            "CHM13_W_records",
            "GRCh38_W_records",
            "CHM13_merged_intervals",
            "GRCh38_merged_intervals"
        ]

        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields
        )

        writer.writeheader()

        writer.writerows(
            comparison_rows
        )


    # ========================================================
    # GLOBAL TOTALS
    # ========================================================

    total_chm = sum(
        chm[
            "represented_bp"
        ].values()
    )


    total_gr = sum(
        gr[
            "represented_bp"
        ].values()
    )


    total_delta = (
        total_gr -
        total_chm
    )


    total_ratio = (
        total_gr /
        total_chm
        if total_chm
        else math.nan
    )


    total_percent_difference = (
        100.0 *
        total_delta /
        total_chm
        if total_chm
        else math.nan
    )


    # ========================================================
    # SUMMARY TABLE
    # ========================================================

    summary_file = (
        outdir /
        "walk_coverage_summary.tsv"
    )


    with open(
        summary_file,
        "w"
    ) as handle:

        print(
            "metric",
            "CHM13",
            "GRCh38",
            sep="\t",
            file=handle
        )


        print(
            "total_represented_bp",
            total_chm,
            total_gr,
            sep="\t",
            file=handle
        )


        print(
            "total_cohort_W_records",
            chm[
                "cohort_w_records"
            ],
            gr[
                "cohort_w_records"
            ],
            sep="\t",
            file=handle
        )


        print(
            "unique_samples",
            len(
                chm["samples"]
            ),
            len(
                gr["samples"]
            ),
            sep="\t",
            file=handle
        )


        print(
            "unique_sample_haplotypes",
            len(
                chm["sample_haps"]
            ),
            len(
                gr["sample_haps"]
            ),
            sep="\t",
            file=handle
        )


        print(
            "source_contig_entries",
            len(
                chm[
                    "contig_count"
                ]
            ),
            len(
                gr[
                    "contig_count"
                ]
            ),
            sep="\t",
            file=handle
        )


    # ========================================================
    # GLOBAL COMPARISON SUMMARY
    # ========================================================

    global_file = (
        outdir /
        "walk_coverage_global_summary.tsv"
    )


    global_metrics = [
        (
            "CHM13_total_represented_bp",
            total_chm
        ),
        (
            "GRCh38_total_represented_bp",
            total_gr
        ),
        (
            "delta_bp_GRCh38_minus_CHM13",
            total_delta
        ),
        (
            "GRCh38_over_CHM13",
            f"{total_ratio:.8f}"
        ),
        (
            "percent_difference_GRCh38_vs_CHM13",
            f"{total_percent_difference:.6f}"
        ),
        (
            "median_per_haplotype_ratio_GRCh38_over_CHM13",
            f"{median(ratios):.8f}"
        ),
        (
            "median_per_haplotype_percent_difference",
            f"{median(percent_differences):.6f}"
        ),
        (
            "min_per_haplotype_ratio_GRCh38_over_CHM13",
            f"{min(ratios):.8f}"
        ),
        (
            "max_per_haplotype_ratio_GRCh38_over_CHM13",
            f"{max(ratios):.8f}"
        ),
        (
            "GRCh38_higher_haplotypes",
            gr_higher
        ),
        (
            "CHM13_higher_haplotypes",
            chm_higher
        ),
        (
            "equal_haplotypes",
            equal
        )
    ]


    with open(
        global_file,
        "w"
    ) as handle:

        print(
            "metric",
            "value",
            sep="\t",
            file=handle
        )

        for metric, value in global_metrics:

            print(
                metric,
                value,
                sep="\t",
                file=handle
            )


    # ========================================================
    # CONSOLE SUMMARY
    # ========================================================

    print()
    print(
        "============================================================"
    )
    print(
        "PRIMARY GRAPH REPRESENTED HAPLOTYPE SPAN"
    )
    print(
        "============================================================"
    )

    print()

    print(
        f"CHM13 represented bp : {total_chm:,}"
    )

    print(
        f"GRCh38 represented bp: {total_gr:,}"
    )

    print()

    print(
        "GRCh38 - CHM13       : "
        f"{total_delta:+,} bp"
    )

    print(
        "GRCh38 / CHM13       : "
        f"{total_ratio:.8f}"
    )

    print(
        "Percent difference   : "
        f"{total_percent_difference:+.6f}%"
    )

    print()

    print(
        "Median hap ratio      : "
        f"{median(ratios):.8f}"
    )

    print(
        "Minimum hap ratio     : "
        f"{min(ratios):.8f}"
    )

    print(
        "Maximum hap ratio     : "
        f"{max(ratios):.8f}"
    )

    print()

    print(
        f"GRCh38 higher         : {gr_higher}/"
        f"{len(comparison_rows)}"
    )

    print(
        f"CHM13 higher          : {chm_higher}/"
        f"{len(comparison_rows)}"
    )

    print(
        f"Equal                 : {equal}/"
        f"{len(comparison_rows)}"
    )

    print()

    print(
        "Cohort equivalence    : PASS"
    )

    print(
        "============================================================"
    )


if __name__ == "__main__":
    main()
