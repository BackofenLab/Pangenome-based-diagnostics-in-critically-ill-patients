import math
import numpy as np
import pandas as pd

from .config import (
    MIN_MAPQ_FOR_STRONG, MIN_SUPPORT_READS, MODERATE_SAMPLE_SCORE,
    STRONG_SAMPLE_SCORE, TARGET_ANCHOR_BP, WEAK_SIGNAL_MIN_ALT_READS,
)
from .utils import clip01, exp_consistency, mad


def depth_support_score(svtype, depth_ratio):
    if depth_ratio is None or not np.isfinite(depth_ratio):
        return 0.5

    svtype = str(svtype).upper()
    if svtype == "DEL":
        return clip01((1.0 - depth_ratio) / 0.5)
    if svtype in {"DUP", "CNV"}:
        return clip01((depth_ratio - 1.0) / 0.5)
    return 0.5


def score_sample_row(row):
    alt = float(row.get("alt_reads", 0) or 0)
    vaf = row.get("read_vaf", np.nan)
    mapq = row.get("median_mapq", np.nan)
    bp1_mad = row.get("bp1_mad", np.nan)
    bp2_mad = row.get("bp2_mad", np.nan)
    len_mad = row.get("svlen_mad", np.nan)
    svlen = max(1.0, float(row.get("SV_length", 1) or 1))
    la = row.get("median_left_anchor", np.nan)
    ra = row.get("median_right_anchor", np.nan)
    sb = row.get("strand_balance", np.nan)
    depth_ratio = row.get("depth_ratio", np.nan)
    svtype = str(row.get("SV_type", "")).upper()

    support_strength = 1.0 - math.exp(-alt / 4.0)
    vaf_strength = clip01((vaf if np.isfinite(vaf) else 0.0) / 0.45)
    mapq_strength = clip01((mapq if np.isfinite(mapq) else 0.0) / 60.0)

    bpmads = [x for x in (bp1_mad, bp2_mad) if np.isfinite(x)]
    bpmad = float(np.mean(bpmads)) if bpmads else np.nan
    bp_consistency = exp_consistency(bpmad, 20.0)
    len_consistency = exp_consistency(
        len_mad, max(5.0, svlen * 0.05)
    )

    if np.isfinite(la) and np.isfinite(ra):
        anchor_strength = clip01(min(la, ra) / TARGET_ANCHOR_BP)
    else:
        anchor_strength = 0.0

    strand_strength = clip01(sb) if np.isfinite(sb) else 0.5
    depth_strength = depth_support_score(svtype, depth_ratio)

    if svtype in {"DEL", "INS"}:
        weights = {
            "support": 0.20, "vaf": 0.10, "mapq": 0.15,
            "bp": 0.20, "len": 0.10, "anchor": 0.15,
            "strand": 0.05, "depth": 0.05,
        }
    else:
        weights = {
            "support": 0.18, "vaf": 0.08, "mapq": 0.17,
            "bp": 0.16, "len": 0.06, "anchor": 0.18,
            "strand": 0.07, "depth": 0.10,
        }

    score = 100.0 * (
        weights["support"] * support_strength
        + weights["vaf"] * vaf_strength
        + weights["mapq"] * mapq_strength
        + weights["bp"] * bp_consistency
        + weights["len"] * len_consistency
        + weights["anchor"] * anchor_strength
        + weights["strand"] * strand_strength
        + weights["depth"] * depth_strength
    )

    if alt == 0:
        score = 0.0
    elif alt == 1:
        score = min(score, 39.0)
    elif alt == 2:
        score = min(score, 54.0)

    if svtype not in {"DEL", "INS"} and alt < 4:
        score = min(score, 59.0)

    if (
        alt >= MIN_SUPPORT_READS
        and score >= STRONG_SAMPLE_SCORE
        and mapq >= MIN_MAPQ_FOR_STRONG
    ):
        evidence_class = "STRONG"
    elif alt >= 2 and score >= MODERATE_SAMPLE_SCORE:
        evidence_class = "MODERATE"
    elif alt >= WEAK_SIGNAL_MIN_ALT_READS:
        evidence_class = "WEAK"
    elif alt == 1:
        evidence_class = "SINGLE_READ"
    else:
        evidence_class = "REFERENCE_OR_NO_SIGNAL"

    if score >= 85:
        conf = "VERY_HIGH"
    elif score >= 70:
        conf = "HIGH"
    elif score >= 50:
        conf = "MODERATE"
    elif score > 0:
        conf = "LOW"
    else:
        conf = "NO_SUPPORT"

    return pd.Series({
        "support_strength_component": support_strength,
        "vaf_component": vaf_strength,
        "mapq_component": mapq_strength,
        "bp_consistency_component": bp_consistency,
        "svlen_consistency_component": len_consistency,
        "anchor_component": anchor_strength,
        "strand_component": strand_strength,
        "depth_component": depth_strength,
        "sample_validity_score": round(score, 2),
        "sample_confidence": conf,
        "evidence_class": evidence_class,
    })


def add_sample_scores(sample_df):
    scored = sample_df.apply(score_sample_row, axis=1)
    return pd.concat(
        [sample_df.reset_index(drop=True), scored.reset_index(drop=True)],
        axis=1,
    )


def summarize_cohort(sample_df, repeat_df):
    rows = []
    rep_lookup = repeat_df.set_index("sv_uid").to_dict("index")

    for sv_uid, g in sample_df.groupby("sv_uid", sort=False):
        first = g.iloc[0]
        rep = rep_lookup.get(sv_uid, {})

        n = len(g)
        caller_n = int(g["caller_carrier"].fillna(False).astype(bool).sum())

        strong = g["evidence_class"].eq("STRONG")
        moderate = g["evidence_class"].isin(["STRONG", "MODERATE"])
        any_signal = g["evidence_class"].isin([
            "STRONG", "MODERATE", "WEAK", "SINGLE_READ"
        ])

        strong_n = int(strong.sum())
        moderate_n = int(moderate.sum())
        signal_n = int(any_signal.sum())
        weak_n = int(
            g["evidence_class"].isin(["WEAK", "SINGLE_READ"]).sum()
        )

        strong_af = strong_n / n if n else np.nan
        signal_af = signal_n / n if n else np.nan
        caller_af = caller_n / n if n else np.nan
        weak_af = weak_n / n if n else np.nan

        carrier_scores = g.loc[moderate, "sample_validity_score"]
        if carrier_scores.empty:
            carrier_scores = g.loc[
                g["alt_reads"] > 0, "sample_validity_score"
            ]
        validity = (
            float(carrier_scores.median())
            if not carrier_scores.empty else 0.0
        )

        supported = g[g["alt_reads"] >= 2]
        bp1s = supported["bp1_consensus"].dropna().astype(float).tolist()
        bp2s = supported["bp2_consensus"].dropna().astype(float).tolist()
        lens = supported["svlen_consensus"].dropna().astype(float).tolist()

        cohort_bp_mads = [
            x for x in (mad(bp1s), mad(bp2s)) if np.isfinite(x)
        ]
        cohort_bp_mad = (
            float(np.mean(cohort_bp_mads))
            if cohort_bp_mads else np.nan
        )
        cohort_len_mad = mad(lens)

        supported_mask = g["alt_reads"] > 0

        def med_component(col):
            if not supported_mask.any():
                return 0.0
            x = pd.to_numeric(
                g.loc[supported_mask, col], errors="coerce"
            ).dropna()
            return float(x.median()) if not x.empty else 0.0

        med_bp_comp = med_component("bp_consistency_component")
        med_len_comp = med_component("svlen_consistency_component")
        med_mapq_comp = med_component("mapq_component")
        med_anchor_comp = med_component("anchor_component")

        repeat_fraction = float(rep.get("repeat_fraction", 0.0) or 0.0)
        if rep.get("bp1_repeat", False) and rep.get("bp2_repeat", False):
            bp_repeat_factor = 1.0
        elif rep.get("bp1_repeat", False) or rep.get("bp2_repeat", False):
            bp_repeat_factor = 0.65
        else:
            bp_repeat_factor = 0.0

        repeat_factor = max(repeat_fraction, bp_repeat_factor)

        ambiguity = np.mean([
            1.0 - med_bp_comp,
            1.0 - med_len_comp,
            1.0 - med_mapq_comp,
            1.0 - med_anchor_comp,
        ])
        ambiguity = max(0.0, min(1.0, float(ambiguity)))

        widespread_ambiguity = max(weak_af, signal_af - strong_af)
        caller_discordance = (
            abs(signal_af - caller_af)
            if np.isfinite(signal_af) and np.isfinite(caller_af)
            else 0.0
        )

        artifact_risk = 100.0 * (
            0.35 * repeat_factor * ambiguity
            + 0.30 * repeat_factor * widespread_ambiguity
            + 0.20 * repeat_factor * signal_af * ambiguity
            + 0.10 * caller_discordance * ambiguity
            + 0.05 * (1.0 - med_mapq_comp)
        )
        artifact_risk = max(0.0, min(100.0, artifact_risk))

        rarity = max(0.0, 1.0 - strong_af) ** 2
        disease_priority = (
            validity * rarity * (1.0 - artifact_risk / 100.0)
        )
        disease_priority = max(0.0, min(100.0, disease_priority))

        if validity >= 80 and artifact_risk < 25:
            technical_conf = "VERY_HIGH"
        elif validity >= 70 and artifact_risk < 40:
            technical_conf = "HIGH"
        elif validity >= 50 and artifact_risk < 60:
            technical_conf = "MODERATE"
        else:
            technical_conf = "LOW"

        reason_bits = [
            f"validity={validity:.1f}",
            f"artifact_risk={artifact_risk:.1f}",
            f"strong_BAM_AF={strong_af:.3f}",
            f"any_signal_AF={signal_af:.3f}",
            f"caller_AF={caller_af:.3f}",
            f"repeat_fraction={repeat_fraction:.3f}",
        ]
        if np.isfinite(cohort_bp_mad):
            reason_bits.append(
                f"cohort_BP_MAD={cohort_bp_mad:.1f}bp"
            )
        if (
            repeat_factor >= 0.5
            and signal_af >= 0.5
            and ambiguity >= 0.35
        ):
            reason_bits.append("repeat+recurrent+ambiguous_pattern")
        elif (
            repeat_factor >= 0.5
            and strong_af >= 0.5
            and ambiguity < 0.2
        ):
            reason_bits.append(
                "repeat_but_stable_recurrent_event_possible_common_polymorphism"
            )
        if strong_af >= 0.5:
            reason_bits.append("low_cohort_rarity")

        supported_mapq = pd.to_numeric(
            g.loc[supported_mask, "median_mapq"], errors="coerce"
        ).dropna()
        supported_la = pd.to_numeric(
            g.loc[supported_mask, "median_left_anchor"], errors="coerce"
        ).dropna()
        supported_ra = pd.to_numeric(
            g.loc[supported_mask, "median_right_anchor"], errors="coerce"
        ).dropna()

        rows.append({
            "sv_uid": sv_uid,
            "AnnotSV_ID": first["AnnotSV_ID"],
            "SV_chrom": first["SV_chrom"],
            "SV_start": int(first["SV_start"]),
            "SV_end": int(first["SV_end"]),
            "SV_type": first["SV_type"],
            "SV_length": int(first["SV_length"]),
            "cohort_n": n,
            "caller_carriers_n": caller_n,
            "caller_carrier_af": caller_af,
            "bam_strong_carriers_n": strong_n,
            "bam_strong_carrier_af": strong_af,
            "bam_moderate_or_strong_n": moderate_n,
            "bam_any_signal_n": signal_n,
            "bam_any_signal_af": signal_af,
            "bam_weak_signal_n": weak_n,
            "bam_weak_signal_af": weak_af,
            "cohort_bp_mad": cohort_bp_mad,
            "cohort_svlen_mad": cohort_len_mad,
            "median_supported_mapq": (
                float(supported_mapq.median())
                if not supported_mapq.empty else np.nan
            ),
            "median_supported_left_anchor": (
                float(supported_la.median())
                if not supported_la.empty else np.nan
            ),
            "median_supported_right_anchor": (
                float(supported_ra.median())
                if not supported_ra.empty else np.nan
            ),
            **rep,
            "SV_VALIDITY_SCORE": round(validity, 2),
            "ARTIFACT_RISK_SCORE": round(artifact_risk, 2),
            "COHORT_RARITY_COMPONENT": round(rarity, 4),
            "DISEASE_PRIORITY_SCORE": round(disease_priority, 2),
            "TECHNICAL_CONFIDENCE": technical_conf,
            "REVIEW_REASON": "; ".join(reason_bits),
        })

    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(
            ["DISEASE_PRIORITY_SCORE", "SV_VALIDITY_SCORE"],
            ascending=[False, False],
        ).reset_index(drop=True)
    return out
