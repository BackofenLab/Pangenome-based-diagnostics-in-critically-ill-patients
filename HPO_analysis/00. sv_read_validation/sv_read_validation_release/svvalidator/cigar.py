from dataclasses import dataclass
from typing import List

import pysam


REF_CONSUME = {0, 2, 3, 7, 8}


@dataclass
class CigarEvent:
    svtype: str
    ref_start0: int
    ref_end0: int
    length: int
    left_anchor: int
    right_anchor: int


def _anchor_left(cigartuples, idx):
    total = 0
    j = idx - 1
    while j >= 0:
        op, n = cigartuples[j]
        if op in {0, 7, 8}:
            total += n
        else:
            break
        j -= 1
    return total


def _anchor_right(cigartuples, idx):
    total = 0
    j = idx + 1
    while j < len(cigartuples):
        op, n = cigartuples[j]
        if op in {0, 7, 8}:
            total += n
        else:
            break
        j += 1
    return total


def extract_indel_events(read: pysam.AlignedSegment, min_size=30) -> List[CigarEvent]:
    if read.cigartuples is None:
        return []

    ref_pos = read.reference_start
    events = []

    for i, (op, n) in enumerate(read.cigartuples):
        if op == 1 and n >= min_size:
            events.append(CigarEvent(
                "INS", ref_pos, ref_pos, n,
                _anchor_left(read.cigartuples, i),
                _anchor_right(read.cigartuples, i),
            ))
        elif op == 2 and n >= min_size:
            events.append(CigarEvent(
                "DEL", ref_pos, ref_pos + n, n,
                _anchor_left(read.cigartuples, i),
                _anchor_right(read.cigartuples, i),
            ))

        if op in REF_CONSUME:
            ref_pos += n

    return events


def parse_sa_tag(read):
    if not read.has_tag("SA"):
        return []
    out = []
    raw = read.get_tag("SA")
    for item in raw.rstrip(";").split(";"):
        f = item.split(",")
        if len(f) < 6:
            continue
        try:
            out.append({
                "chrom": f[0],
                "pos1": int(f[1]),
                "strand": f[2],
                "cigar": f[3],
                "mapq": int(f[4]),
                "nm": int(f[5]),
            })
        except Exception:
            pass
    return out


def read_spans_interval(read, start0, end0, margin=50):
    if read.is_unmapped or read.reference_start is None or read.reference_end is None:
        return False
    return (
        read.reference_start <= max(0, start0 - margin)
        and read.reference_end >= end0 + margin
    )


def read_spans_breakpoint(read, bp0, margin=50):
    if read.is_unmapped or read.reference_start is None or read.reference_end is None:
        return False
    return (
        read.reference_start <= max(0, bp0 - margin)
        and read.reference_end >= bp0 + margin
    )


def match_indel_event(
    event, svtype, caller_start0, caller_end0, svlen,
    bp_tolerance, length_relative_tolerance
):
    if event.svtype != svtype:
        return False

    length_tol = max(20, int(abs(svlen) * length_relative_tolerance))
    if abs(event.length - abs(svlen)) > length_tol:
        return False

    if svtype == "INS":
        return abs(event.ref_start0 - caller_start0) <= bp_tolerance

    if svtype == "DEL":
        return (
            abs(event.ref_start0 - caller_start0) <= bp_tolerance
            and abs(event.ref_end0 - caller_end0) <= max(bp_tolerance, length_tol)
        )

    return False
