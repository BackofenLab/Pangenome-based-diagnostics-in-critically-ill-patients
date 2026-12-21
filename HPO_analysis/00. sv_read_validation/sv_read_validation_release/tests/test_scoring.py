import pandas as pd
from svvalidator.scoring import add_sample_scores


def test_good_indel_scores_higher():
    rows = pd.DataFrame([
        {
            "alt_reads": 12,
            "informative_reads": 22,
            "read_vaf": 0.545,
            "median_mapq": 60,
            "bp1_mad": 1,
            "bp2_mad": 1,
            "svlen_mad": 1,
            "SV_length": 150,
            "median_left_anchor": 800,
            "median_right_anchor": 900,
            "strand_balance": 0.9,
            "depth_ratio": 0.5,
            "SV_type": "DEL",
        },
        {
            "alt_reads": 2,
            "informative_reads": 22,
            "read_vaf": 0.09,
            "median_mapq": 10,
            "bp1_mad": 80,
            "bp2_mad": 90,
            "svlen_mad": 50,
            "SV_length": 150,
            "median_left_anchor": 40,
            "median_right_anchor": 55,
            "strand_balance": 0.0,
            "depth_ratio": 0.95,
            "SV_type": "DEL",
        },
    ])
    x = add_sample_scores(rows)
    assert (
        x.loc[0, "sample_validity_score"]
        > x.loc[1, "sample_validity_score"]
    )
