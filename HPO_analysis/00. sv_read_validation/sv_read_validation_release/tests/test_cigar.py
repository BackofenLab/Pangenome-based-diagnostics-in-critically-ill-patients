import pysam

from svvalidator.cigar import (
    extract_indel_events,
    match_indel_event,
)


def make_read(cigar, start0=1000):
    r = pysam.AlignedSegment()
    r.query_name = "test"
    r.query_sequence = "A" * 5000
    r.flag = 0
    r.reference_id = 0
    r.reference_start = start0
    r.mapping_quality = 60
    r.cigarstring = cigar
    return r


def test_deletion_event():
    r = make_read("500M150D1000M")
    evs = extract_indel_events(r, min_size=30)
    assert len(evs) == 1
    e = evs[0]
    assert e.svtype == "DEL"
    assert e.ref_start0 == 1500
    assert e.ref_end0 == 1650
    assert e.length == 150
    assert match_indel_event(
        e, "DEL", 1500, 1650, 150, 10, 0.2
    )


def test_insertion_event():
    r = make_read("500M271I1000M")
    evs = extract_indel_events(r, min_size=30)
    assert len(evs) == 1
    e = evs[0]
    assert e.svtype == "INS"
    assert e.ref_start0 == 1500
    assert e.length == 271
    assert match_indel_event(
        e, "INS", 1500, 1501, 271, 10, 0.2
    )
