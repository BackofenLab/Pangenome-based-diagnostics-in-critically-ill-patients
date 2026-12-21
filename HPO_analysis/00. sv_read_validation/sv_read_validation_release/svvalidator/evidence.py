from pathlib import Path
import numpy as np
import pysam

from .cigar import (
    extract_indel_events, match_indel_event, parse_sa_tag,
    read_spans_interval, read_spans_breakpoint,
)
from .config import (
    BP_TOLERANCE, LENGTH_RELATIVE_TOLERANCE, MAX_READS_PER_LOCUS,
    MIN_CIGAR_SV, REF_SPAN_MARGIN, WINDOW,
)
from .utils import mad, median_or_nan, normalize_chrom, strand_balance


def get_tag(read, tag, default=np.nan):
    try:
        return read.get_tag(tag)
    except Exception:
        return default


def aligned_identity_proxy(read):
    nm = get_tag(read, "NM", np.nan)
    if not np.isfinite(nm):
        return np.nan
    qlen = read.query_alignment_length or 0
    if qlen <= 0:
        return np.nan
    return max(0.0, 1.0 - float(nm) / float(qlen))


def split_support_generic(read, svtype, chrom, start0, end0, bp_tol):
    sas = parse_sa_tag(read)
    if not sas:
        return False, None, None

    primary_strand = "-" if read.is_reverse else "+"
    chrom = normalize_chrom(chrom)

    for sa in sas:
        sa_chrom = normalize_chrom(sa["chrom"])
        sa_pos0 = sa["pos1"] - 1

        if svtype == "INV":
            if sa_chrom == chrom and sa["strand"] != primary_strand:
                if (
                    abs(sa_pos0 - start0) <= max(1000, bp_tol * 5)
                    or abs(sa_pos0 - end0) <= max(1000, bp_tol * 5)
                ):
                    return True, start0, end0

        elif svtype in {"DUP", "CNV"}:
            if sa_chrom == chrom and sa["strand"] == primary_strand:
                if start0 - 2000 <= sa_pos0 <= end0 + 2000:
                    return True, start0, end0

        elif svtype in {"BND", "TRA", "TRANSLOCATION"}:
            if sa_chrom != chrom:
                return True, start0, sa_pos0

        else:
            if sa_chrom == chrom and start0 - 2000 <= sa_pos0 <= end0 + 2000:
                return True, start0, end0

    return False, None, None


def mean_depth(bam, chrom, s, e):
    if e <= s:
        return np.nan
    width = e - s
    if width <= 20000:
        cov = bam.count_coverage(
            chrom, s, e, quality_threshold=0, read_callback="all"
        )
        arr = np.sum(np.asarray(cov, dtype=np.int32), axis=0)
        return float(np.mean(arr)) if len(arr) else np.nan

    points = np.linspace(s, e - 1, 2000, dtype=int)
    vals = []
    for p in points:
        try:
            vals.append(bam.count(chrom, p, p + 1, read_callback="all"))
        except Exception:
            pass
    return float(np.mean(vals)) if vals else np.nan


def local_depth_ratios(bam, chrom, start0, end0, flank=1000):
    chrom = normalize_chrom(chrom)
    contig_len = bam.get_reference_length(chrom)

    start0 = max(0, start0)
    end0 = min(contig_len, max(start0 + 1, end0))

    inside = mean_depth(bam, chrom, start0, end0)
    left = mean_depth(bam, chrom, max(0, start0 - flank), start0)
    right = mean_depth(bam, chrom, end0, min(contig_len, end0 + flank))
    flank_vals = [x for x in (left, right) if np.isfinite(x)]
    flank_mean = float(np.mean(flank_vals)) if flank_vals else np.nan

    ratio = (
        inside / flank_mean
        if np.isfinite(inside) and np.isfinite(flank_mean) and flank_mean > 0
        else np.nan
    )
    return inside, flank_mean, ratio


def empty_result(sample, sv, caller_carrier, status):
    return {
        "sv_uid": sv["sv_uid"],
        "AnnotSV_ID": sv["AnnotSV_ID"],
        "sample": sample,
        "SV_chrom": sv["SV_chrom"],
        "SV_start": sv["SV_start"],
        "SV_end": sv["SV_end"],
        "SV_type": sv["SV_type"],
        "SV_length": sv["SV_length"],
        "caller_carrier": bool(caller_carrier),
        "fetched_alignments": 0,
        "unique_reads_seen": 0,
        "alt_reads": 0,
        "ref_reads": 0,
        "informative_reads": 0,
        "read_vaf": np.nan,
        "median_mapq": np.nan,
        "median_AS": np.nan,
        "median_NM": np.nan,
        "median_identity_proxy": np.nan,
        "bp1_consensus": np.nan,
        "bp2_consensus": np.nan,
        "bp1_mad": np.nan,
        "bp2_mad": np.nan,
        "svlen_consensus": np.nan,
        "svlen_mad": np.nan,
        "median_left_anchor": np.nan,
        "median_right_anchor": np.nan,
        "strand_balance": np.nan,
        "depth_inside": np.nan,
        "depth_flank": np.nan,
        "depth_ratio": np.nan,
        "analysis_status": status,
    }


def analyze_sv_in_bam(
    bam_path: Path, sample: str, sv: dict, caller_carrier: bool,
    bp_tolerance=BP_TOLERANCE,
    length_relative_tolerance=LENGTH_RELATIVE_TOLERANCE,
    window=WINDOW,
):
    chrom = normalize_chrom(sv["SV_chrom"])
    svtype = str(sv["SV_type"]).upper()
    start1 = int(sv["SV_start"])
    end1 = int(sv["SV_end"])
    svlen = abs(int(sv["SV_length"]))

    start0 = max(0, start1 - 1)
    end0 = max(start0 + 1, end1)
    query_s = max(0, start0 - window)
    query_e = end0 + window

    support_records = []
    ref_reads = set()
    seen_reads = set()
    fetched = 0

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        try:
            iterator = bam.fetch(chrom, query_s, query_e)
        except ValueError:
            return empty_result(
                sample, sv, caller_carrier, "contig_not_in_bam"
            ), []

        for read in iterator:
            if fetched >= MAX_READS_PER_LOCUS:
                break
            fetched += 1

            if read.is_unmapped or read.is_secondary:
                continue

            qname = read.query_name
            seen_reads.add(qname)

            direct_support = False
            bp1 = np.nan
            bp2 = np.nan
            ev_len = np.nan
            left_anchor = np.nan
            right_anchor = np.nan
            support_mode = ""

            if svtype in {"DEL", "INS"}:
                for ev in extract_indel_events(read, min_size=MIN_CIGAR_SV):
                    if match_indel_event(
                        ev, svtype, start0, end0, svlen,
                        bp_tolerance, length_relative_tolerance,
                    ):
                        direct_support = True
                        bp1 = ev.ref_start0 + 1
                        bp2 = (
                            ev.ref_end0 if svtype == "DEL"
                            else ev.ref_start0 + 1
                        )
                        ev_len = ev.length
                        left_anchor = ev.left_anchor
                        right_anchor = ev.right_anchor
                        support_mode = "CIGAR"
                        break

            if not direct_support and svtype not in {"DEL", "INS"}:
                ok, sbp1, sbp2 = split_support_generic(
                    read, svtype, chrom, start0, end0, bp_tolerance
                )
                if ok:
                    direct_support = True
                    bp1 = sbp1 + 1 if sbp1 is not None else np.nan
                    bp2 = sbp2 + 1 if sbp2 is not None else np.nan
                    ev_len = svlen
                    left_anchor = read.query_alignment_length or np.nan
                    right_anchor = read.query_alignment_length or np.nan
                    support_mode = "SPLIT_SA"

            if direct_support:
                support_records.append({
                    "sv_uid": sv["sv_uid"],
                    "AnnotSV_ID": sv["AnnotSV_ID"],
                    "sample": sample,
                    "read_id": qname,
                    "support_mode": support_mode,
                    "mapq": read.mapping_quality,
                    "AS": get_tag(read, "AS", np.nan),
                    "NM": get_tag(read, "NM", np.nan),
                    "identity_proxy": aligned_identity_proxy(read),
                    "strand": "-" if read.is_reverse else "+",
                    "is_supplementary": bool(read.is_supplementary),
                    "bp1_read": bp1,
                    "bp2_read": bp2,
                    "svlen_read": ev_len,
                    "left_anchor": left_anchor,
                    "right_anchor": right_anchor,
                    "cigar": read.cigarstring or "",
                })
            else:
                if svtype == "INS":
                    if read_spans_breakpoint(
                        read, start0, REF_SPAN_MARGIN
                    ):
                        ref_reads.add(qname)
                elif read_spans_interval(
                    read, start0, end0, REF_SPAN_MARGIN
                ):
                    ref_reads.add(qname)

        best_support = {}
        for r in support_records:
            q = r["read_id"]
            if q not in best_support or r["mapq"] > best_support[q]["mapq"]:
                best_support[q] = r
        support_records = list(best_support.values())
        support_qnames = set(best_support)
        ref_reads -= support_qnames

        alt_n = len(support_qnames)
        ref_n = len(ref_reads)
        informative = alt_n + ref_n
        vaf = alt_n / informative if informative else np.nan

        bps1 = [r["bp1_read"] for r in support_records]
        bps2 = [r["bp2_read"] for r in support_records]
        lens = [r["svlen_read"] for r in support_records]
        lanchors = [r["left_anchor"] for r in support_records]
        ranchors = [r["right_anchor"] for r in support_records]
        smapq = [r["mapq"] for r in support_records]
        sas = [r["AS"] for r in support_records]
        snm = [r["NM"] for r in support_records]
        identities = [r["identity_proxy"] for r in support_records]
        strands = [r["strand"] for r in support_records]

        depth_inside = depth_flank = depth_ratio = np.nan
        if svtype in {"DEL", "DUP", "CNV"}:
            try:
                depth_inside, depth_flank, depth_ratio = local_depth_ratios(
                    bam, chrom, start0, end0
                )
            except Exception:
                pass

    result = {
        "sv_uid": sv["sv_uid"],
        "AnnotSV_ID": sv["AnnotSV_ID"],
        "sample": sample,
        "SV_chrom": chrom,
        "SV_start": start1,
        "SV_end": end1,
        "SV_type": svtype,
        "SV_length": svlen,
        "caller_carrier": bool(caller_carrier),
        "fetched_alignments": int(fetched),
        "unique_reads_seen": int(len(seen_reads)),
        "alt_reads": int(alt_n),
        "ref_reads": int(ref_n),
        "informative_reads": int(informative),
        "read_vaf": float(vaf) if np.isfinite(vaf) else np.nan,
        "median_mapq": median_or_nan(smapq),
        "median_AS": median_or_nan(sas),
        "median_NM": median_or_nan(snm),
        "median_identity_proxy": median_or_nan(identities),
        "bp1_consensus": median_or_nan(bps1),
        "bp2_consensus": median_or_nan(bps2),
        "bp1_mad": mad(bps1),
        "bp2_mad": mad(bps2),
        "svlen_consensus": median_or_nan(lens),
        "svlen_mad": mad(lens),
        "median_left_anchor": median_or_nan(lanchors),
        "median_right_anchor": median_or_nan(ranchors),
        "strand_balance": strand_balance(strands),
        "depth_inside": float(depth_inside) if np.isfinite(depth_inside) else np.nan,
        "depth_flank": float(depth_flank) if np.isfinite(depth_flank) else np.nan,
        "depth_ratio": float(depth_ratio) if np.isfinite(depth_ratio) else np.nan,
        "analysis_status": "ok",
    }
    return result, support_records
