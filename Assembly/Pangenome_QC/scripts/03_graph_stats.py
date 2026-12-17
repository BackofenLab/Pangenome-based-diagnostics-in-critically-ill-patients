#!/usr/bin/env python3

import argparse
import gzip
import math
import re
import sys
from collections import Counter


# ============================================================
# PRIMARY PANGENOME GRAPH SEQUENCE STATISTICS
#
# Intended inputs:
#
#   CHM13.primary.normalized.gfa.gz
#   GRCh38.primary.normalized.gfa.gz
#
# Expected graph scope:
#
#   chr1-chr22
#   chrX
#   chrY
#
# Output:
#
#   two-column TSV:
#
#       metric    value
#
# Output metric names are shared with the chromosome-level analysis.
#
# ============================================================


PRIMARY_CHROM_RE = re.compile(
    r"^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)$"
)


# ============================================================
# COMMAND LINE
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Calculate sequence, topology, segment-length and "
            "walk statistics from a normalized GFA/GFA.gz."
        )
    )

    parser.add_argument(
        "--input",
        "-i",
        required=True,
        help="Input GFA or GFA.gz"
    )

    parser.add_argument(
        "--output",
        "-o",
        required=True,
        help="Output metric/value TSV"
    )

    parser.add_argument(
        "--label",
        default="graph",
        help="Graph label, e.g. CHM13 or GRCh38"
    )

    parser.add_argument(
        "--reference-sample",
        default=None,
        help=(
            "Reference sample name in W records, e.g. CHM13 "
            "or GRCh38. Enables primary-reference-path QC."
        )
    )

    return parser.parse_args()


# ============================================================
# INPUT OPENING
# ============================================================

def open_text(filename):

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
# HISTOGRAM MEDIAN
# ============================================================

def histogram_median(hist, n_items):

    if n_items == 0:
        return 0

    if n_items % 2 == 1:

        target = (
            n_items // 2
        ) + 1

        cumulative = 0

        for length in sorted(hist):

            cumulative += hist[length]

            if cumulative >= target:
                return length

    else:

        target1 = n_items // 2
        target2 = target1 + 1

        cumulative = 0

        value1 = None
        value2 = None

        for length in sorted(hist):

            cumulative += hist[length]

            if (
                value1 is None
                and cumulative >= target1
            ):
                value1 = length

            if cumulative >= target2:
                value2 = length
                break

        if value1 == value2:
            return value1

        return (
            value1 + value2
        ) / 2.0


# ============================================================
# HISTOGRAM NXX / LXX
#
# N50:
#   segment length at which cumulative sequence reaches >=50%.
#
# L50:
#   minimum number of segments required to reach >=50%.
#
# Same for N90/L90.
# ============================================================

def histogram_nxx(hist, total_bp, fraction):

    if (
        not hist
        or total_bp <= 0
    ):
        return 0, 0

    target_bp = (
        total_bp *
        fraction
    )

    cumulative_bp = 0
    cumulative_items = 0

    for length in sorted(
        hist,
        reverse=True
    ):

        count = hist[length]

        contribution = (
            length *
            count
        )

        if (
            cumulative_bp + contribution
            >= target_bp
        ):

            remaining = (
                target_bp -
                cumulative_bp
            )

            if remaining <= 0:

                needed = 0

            else:

                needed = math.ceil(
                    remaining /
                    length
                )

            lxx = (
                cumulative_items +
                needed
            )

            return (
                length,
                lxx
            )

        cumulative_bp += contribution
        cumulative_items += count

    return 0, 0


# ============================================================
# FORMAT VALUES
# ============================================================

def fmt(value):

    if isinstance(value, float):

        # Keep exact-looking integer values clean.
        if value.is_integer():
            return str(
                int(value)
            )

        return f"{value:.8f}".rstrip(
            "0"
        ).rstrip(
            "."
        )

    return str(value)


# ============================================================
# MAIN
# ============================================================

def main():

    args = parse_args()


    # --------------------------------------------------------
    # GFA record counters
    # --------------------------------------------------------

    headers = 0

    segments = 0
    links = 0
    walks = 0
    paths = 0

    other_records = 0


    # --------------------------------------------------------
    # Sequence content
    # --------------------------------------------------------

    graph_bp = 0

    acgt_bp = 0
    n_bp = 0
    other_bp = 0

    all_n_segments = 0
    n_rich_segments = 0

    star_sequence_segments = 0


    # --------------------------------------------------------
    # Segment lengths
    #
    # Counter is substantially more memory-efficient than
    # storing tens of millions of individual Python integers.
    # --------------------------------------------------------

    segment_length_hist = Counter()


    # --------------------------------------------------------
    # W record statistics
    # --------------------------------------------------------

    samples_in_w = set()
    sample_haps_in_w = set()

    cohort_samples = set()
    cohort_sample_haps = set()

    cohort_w_records = 0
    reference_w_records = 0

    reference_seqids = set()
    reference_samples = set()

    walk_span_hist = Counter()
    walk_span_total_bp = 0

    invalid_walk_coordinates = 0


    # --------------------------------------------------------
    # Read GFA once
    # --------------------------------------------------------

    print(
        f"[{args.label}] Reading:",
        args.input,
        file=sys.stderr
    )


    with open_text(
        args.input
    ) as handle:

        for line_number, line in enumerate(
            handle,
            1
        ):

            if not line:
                continue


            # =================================================
            # HEADER
            # =================================================

            if line.startswith("H\t"):

                headers += 1
                continue


            # =================================================
            # SEGMENT
            # =================================================

            if line.startswith("S\t"):

                fields = line.rstrip(
                    "\n"
                ).split(
                    "\t"
                )

                if len(fields) < 3:
                    continue


                seq = fields[2]


                if seq == "*":

                    star_sequence_segments += 1
                    continue


                seq = seq.upper()

                length = len(seq)


                segments += 1

                graph_bp += length

                segment_length_hist[
                    length
                ] += 1


                a = seq.count("A")
                c = seq.count("C")
                g = seq.count("G")
                t = seq.count("T")
                n = seq.count("N")


                acgt = (
                    a +
                    c +
                    g +
                    t
                )


                acgt_bp += acgt

                n_bp += n

                other_bp += (
                    length -
                    acgt -
                    n
                )


                if (
                    length > 0
                    and n == length
                ):
                    all_n_segments += 1


                if (
                    length > 0
                    and (
                        n / length
                    ) >= 0.50
                ):
                    n_rich_segments += 1


                continue


            # =================================================
            # LINK
            # =================================================

            if line.startswith("L\t"):

                links += 1
                continue


            # =================================================
            # WALK
            # =================================================

            if line.startswith("W\t"):

                fields = line.rstrip(
                    "\n"
                ).split(
                    "\t"
                )

                if len(fields) < 7:
                    continue


                walks += 1


                sample = fields[1]
                hap = fields[2]
                seqid = fields[3]


                samples_in_w.add(
                    sample
                )

                sample_haps_in_w.add(
                    (
                        sample,
                        hap
                    )
                )


                # ---------------------------------------------
                # Cohort versus reference W records
                # ---------------------------------------------

                if sample.startswith(
                    "RWGS-"
                ):

                    cohort_w_records += 1

                    cohort_samples.add(
                        sample
                    )

                    cohort_sample_haps.add(
                        (
                            sample,
                            hap
                        )
                    )

                else:

                    reference_w_records += 1

                    reference_samples.add(
                        sample
                    )

                    reference_seqids.add(
                        seqid
                    )


                # ---------------------------------------------
                # Walk source-coordinate span
                # ---------------------------------------------

                try:

                    start = int(
                        fields[4]
                    )

                    end = int(
                        fields[5]
                    )

                except ValueError:

                    invalid_walk_coordinates += 1
                    continue


                if start < 0 or end <= start:
                    invalid_walk_coordinates += 1
                    continue


                span = (
                    end -
                    start
                )


                if span < 0:

                    invalid_walk_coordinates += 1
                    continue


                walk_span_hist[
                    span
                ] += 1

                walk_span_total_bp += span


                continue


            # =================================================
            # PATH
            # =================================================

            if line.startswith("P\t"):

                paths += 1
                continue


            # =================================================
            # OTHER
            # =================================================

            other_records += 1


    # ========================================================
    # SEGMENT STATISTICS
    # ========================================================

    if segments:

        mean_segment_bp = (
            graph_bp /
            segments
        )

        median_segment_bp = histogram_median(
            segment_length_hist,
            segments
        )

    else:

        mean_segment_bp = 0
        median_segment_bp = 0


    segment_N50, segment_L50 = histogram_nxx(
        segment_length_hist,
        graph_bp,
        0.50
    )


    segment_N90, segment_L90 = histogram_nxx(
        segment_length_hist,
        graph_bp,
        0.90
    )


    # ========================================================
    # WALK SPAN STATISTICS
    # ========================================================

    valid_walks = sum(
        walk_span_hist.values()
    )


    walk_span_N50, walk_span_L50 = histogram_nxx(
        walk_span_hist,
        walk_span_total_bp,
        0.50
    )


    walk_span_N90, walk_span_L90 = histogram_nxx(
        walk_span_hist,
        walk_span_total_bp,
        0.90
    )


    # ========================================================
    # PRIMARY REFERENCE PATH QC
    # ========================================================

    nonprimary_reference_seqids = sorted(
        seqid
        for seqid in reference_seqids
        if not PRIMARY_CHROM_RE.fullmatch(
            seqid
        )
    )


    primary_reference_seqids = sorted(
        seqid
        for seqid in reference_seqids
        if PRIMARY_CHROM_RE.fullmatch(
            seqid
        )
    )


    expected_primary = {
        *(
            f"chr{i}"
            for i in range(
                1,
                23
            )
        ),
        "chrX",
        "chrY"
    }


    missing_primary_reference_seqids = sorted(
        expected_primary -
        set(
            primary_reference_seqids
        )
    )


    if args.reference_sample is not None:

        observed_reference_sample = (
            args.reference_sample
            in reference_samples
        )

    else:

        observed_reference_sample = "NA"


    primary_scope_pass = (
        len(
            nonprimary_reference_seqids
        ) == 0
        and
        set(
            primary_reference_seqids
        ) == expected_primary
    )


    # ========================================================
    # METRICS
    #
    # Define graph-level output metrics.
    # ========================================================

    metrics = [

        # ----------------------------------------------------
        # GFA topology / records
        # ----------------------------------------------------

        (
            "headers",
            headers
        ),

        (
            "segments",
            segments
        ),

        (
            "links",
            links
        ),

        (
            "walks",
            walks
        ),

        (
            "paths",
            paths
        ),


        # ----------------------------------------------------
        # Sequence content
        # ----------------------------------------------------

        (
            "graph_bp",
            graph_bp
        ),

        (
            "ACGT_bp",
            acgt_bp
        ),

        (
            "N_bp",
            n_bp
        ),

        (
            "other_bp",
            other_bp
        ),

        (
            "N_fraction",
            (
                n_bp /
                graph_bp
                if graph_bp
                else 0
            )
        ),

        (
            "ACGT_fraction",
            (
                acgt_bp /
                graph_bp
                if graph_bp
                else 0
            )
        ),

        (
            "all_N_segments",
            all_n_segments
        ),

        (
            "N_rich_segments_ge50pct",
            n_rich_segments
        ),

        (
            "star_sequence_segments",
            star_sequence_segments
        ),


        # ----------------------------------------------------
        # Segment granularity
        # ----------------------------------------------------

        (
            "mean_segment_bp",
            mean_segment_bp
        ),

        (
            "median_segment_bp",
            median_segment_bp
        ),

        (
            "segment_N50",
            segment_N50
        ),

        (
            "segment_L50",
            segment_L50
        ),

        (
            "segment_N90",
            segment_N90
        ),

        (
            "segment_L90",
            segment_L90
        ),


        # ----------------------------------------------------
        # Walk coordinate-span distribution
        #
        # This is NOT assembly N50.
        # ----------------------------------------------------

        (
            "walk_span_total_bp",
            walk_span_total_bp
        ),

        (
            "walk_span_N50",
            walk_span_N50
        ),

        (
            "walk_span_L50",
            walk_span_L50
        ),

        (
            "walk_span_N90",
            walk_span_N90
        ),

        (
            "walk_span_L90",
            walk_span_L90
        ),

        (
            "invalid_walk_coordinates",
            invalid_walk_coordinates
        ),


        # ----------------------------------------------------
        # W metadata
        # ----------------------------------------------------

        (
            "unique_samples_in_W",
            len(
                samples_in_w
            )
        ),

        (
            "unique_sample_haplotypes_in_W",
            len(
                sample_haps_in_w
            )
        ),

        (
            "cohort_W_records",
            cohort_w_records
        ),

        (
            "reference_W_records",
            reference_w_records
        ),

        (
            "unique_cohort_samples_in_W",
            len(
                cohort_samples
            )
        ),

        (
            "unique_cohort_sample_haplotypes_in_W",
            len(
                cohort_sample_haps
            )
        ),

        (
            "unique_reference_samples_in_W",
            len(
                reference_samples
            )
        ),

        (
            "unique_reference_seqids_in_W",
            len(
                reference_seqids
            )
        ),


        # ----------------------------------------------------
        # Primary graph QC
        # ----------------------------------------------------

        (
            "primary_reference_seqids",
            ",".join(
                sorted(
                    primary_reference_seqids
                )
            )
        ),

        (
            "n_primary_reference_seqids",
            len(
                primary_reference_seqids
            )
        ),

        (
            "nonprimary_reference_seqids",
            (
                ",".join(
                    nonprimary_reference_seqids
                )
                if nonprimary_reference_seqids
                else "NONE"
            )
        ),

        (
            "n_nonprimary_reference_seqids",
            len(
                nonprimary_reference_seqids
            )
        ),

        (
            "missing_primary_reference_seqids",
            (
                ",".join(
                    missing_primary_reference_seqids
                )
                if missing_primary_reference_seqids
                else "NONE"
            )
        ),

        (
            "n_missing_primary_reference_seqids",
            len(
                missing_primary_reference_seqids
            )
        ),

        (
            "primary_reference_scope_status",
            (
                "PASS"
                if primary_scope_pass
                else "FAIL"
            )
        ),

        (
            "requested_reference_sample_present",
            observed_reference_sample
        )
    ]


    # ========================================================
    # WRITE OUTPUT
    # ========================================================

    with open(
        args.output,
        "w"
    ) as out:

        print(
            "metric",
            "value",
            sep="\t",
            file=out
        )

        for metric, value in metrics:

            print(
                metric,
                fmt(value),
                sep="\t",
                file=out
            )


    # ========================================================
    # CONSOLE SUMMARY
    # ========================================================

    print(
        file=sys.stderr
    )

    print(
        "============================================================",
        file=sys.stderr
    )

    print(
        f"{args.label} PRIMARY GRAPH STATISTICS",
        file=sys.stderr
    )

    print(
        "============================================================",
        file=sys.stderr
    )

    print(
        f"Segments                    : {segments:,}",
        file=sys.stderr
    )

    print(
        f"Links                       : {links:,}",
        file=sys.stderr
    )

    print(
        f"Walks                       : {walks:,}",
        file=sys.stderr
    )

    print(
        f"Graph bp                    : {graph_bp:,}",
        file=sys.stderr
    )

    print(
        f"ACGT bp                     : {acgt_bp:,}",
        file=sys.stderr
    )

    print(
        f"N bp                        : {n_bp:,}",
        file=sys.stderr
    )

    print(
        f"N fraction                  : "
        f"{(n_bp / graph_bp if graph_bp else 0):.8f}",
        file=sys.stderr
    )

    print(
        f"Mean segment bp             : {mean_segment_bp:.3f}",
        file=sys.stderr
    )

    print(
        f"Median segment bp           : {median_segment_bp}",
        file=sys.stderr
    )

    print(
        f"Segment N50                 : {segment_N50:,}",
        file=sys.stderr
    )

    print(
        f"Segment L50                 : {segment_L50:,}",
        file=sys.stderr
    )

    print(
        f"Walk span N50               : {walk_span_N50:,}",
        file=sys.stderr
    )

    print(
        f"Walk span L50               : {walk_span_L50:,}",
        file=sys.stderr
    )

    print(
        f"Unique W samples            : {len(samples_in_w)}",
        file=sys.stderr
    )

    print(
        f"Unique W sample/hap pairs   : {len(sample_haps_in_w)}",
        file=sys.stderr
    )

    print(
        f"Cohort samples              : {len(cohort_samples)}",
        file=sys.stderr
    )

    print(
        f"Cohort sample/hap pairs     : {len(cohort_sample_haps)}",
        file=sys.stderr
    )

    print(
        f"Reference W records         : {reference_w_records}",
        file=sys.stderr
    )

    print(
        f"Reference seqids            : {len(reference_seqids)}",
        file=sys.stderr
    )

    print(
        f"Primary reference scope     : "
        f"{'PASS' if primary_scope_pass else 'FAIL'}",
        file=sys.stderr
    )

    print(
        "============================================================",
        file=sys.stderr
    )


    # ========================================================
    # FATAL PRIMARY-SCOPE QC
    # ========================================================

    if not primary_scope_pass:

        print(
            "\nERROR: primary reference scope validation failed.",
            file=sys.stderr
        )

        if nonprimary_reference_seqids:

            print(
                "Non-primary reference seqids:",
                file=sys.stderr
            )

            for x in nonprimary_reference_seqids:

                print(
                    f"  {x}",
                    file=sys.stderr
                )

        if missing_primary_reference_seqids:

            print(
                "Missing primary reference seqids:",
                file=sys.stderr
            )

            for x in missing_primary_reference_seqids:

                print(
                    f"  {x}",
                    file=sys.stderr
                )

        sys.exit(1)


    # ========================================================
    # COHORT QC
    # ========================================================

    if len(cohort_samples) != 22:

        raise SystemExit(
            f"ERROR: expected 22 cohort samples, "
            f"observed {len(cohort_samples)}"
        )


    if len(cohort_sample_haps) != 44:

        raise SystemExit(
            f"ERROR: expected 44 cohort sample/haplotype pairs, "
            f"observed {len(cohort_sample_haps)}"
        )


    if invalid_walk_coordinates != 0:
        raise SystemExit("ERROR: invalid W-record coordinates detected.")

    if args.reference_sample is not None and not observed_reference_sample:
        raise SystemExit("ERROR: requested reference sample not found in W records.")

    if star_sequence_segments != 0:

        raise SystemExit(
            "ERROR: one or more S records contain '*' instead "
            "of explicit sequence. graph_bp would therefore "
            "not represent the complete graph sequence."
        )


    print(
        f"[{args.label}] DONE",
        file=sys.stderr
    )


if __name__ == "__main__":
    main()
