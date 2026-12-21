                      
"""SV locus normalization and BAM-aware rarity retained for SV-HPO Standalone v6p2.

The module solves a common long-read SV problem: one polymorphic or complex
locus can be represented by several nearby insertions/deletions with different
breakpoints and lengths across samples. Treating each representation as an
independent rare event can create false rare-disease recurrence.

v5p3 therefore distinguishes:
  * exact event identity (_event_key_v4)
  * normalized nearby SV locus (SV_LOCUS_ID_V5P3)
  * GT-based event rarity
  * BAM-aware event rarity
  * locus-level union rarity across nearby representations

BAM "any signal" is intentionally warning-only by default. Strong and
moderate-or-strong support can be used in the effective AF gate because a
supposed singleton with strong support in half the cohort is not a convincing
rare-disease event even if the GT matrix calls only one ALT carrier.
"""
from __future__ import annotations

from dataclasses import dataclass
from collections import defaultdict
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple
import math
import re

import numpy as np
import pandas as pd

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def clean(x, default=""):
    if x is None:
        return default
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def _num_series(df: pd.DataFrame, col: str, default=np.nan) -> pd.Series:
    if col not in df.columns:
        return pd.Series(default, index=df.index, dtype=float)
    return pd.to_numeric(df[col], errors="coerce")


def _canon_svtype(x: object) -> str:
    s = clean(x, "OTHER").upper()
    if "+" in s:
        return "COMPLEX"
    aliases = {
        "INSERTION": "INS", "DELETION": "DEL", "DUPLICATION": "DUP",
        "INVERSION": "INV", "TRANSLOCATION": "TRA", "BREAKEND": "BND",
    }
    return aliases.get(s, s)


def _norm_chrom(x: object) -> str:
    s = clean(x, ".")
    if s.lower().startswith("chr"):
        s = s[3:]
    return s


def _event_table(carriers: pd.DataFrame, cohort_n: int) -> pd.DataFrame:
    """One row per event with carrier sets and event-level BAM frequencies."""
    if "_event_key_v4" not in carriers.columns:
        raise KeyError("_event_key_v4 is required for v5p3 locus normalization")

    x = carriers.copy()
    x["_chrom_norm_v5p3"] = x.get("chrom", x.get("SV_chrom", ".")).map(_norm_chrom)
    x["_svtype_norm_v5p3"] = x.get("raw_svtype", x.get("SV_type", "OTHER")).map(_canon_svtype)
    x["_start_num_v5p3"] = pd.to_numeric(x.get("pos", x.get("SV_start", np.nan)), errors="coerce")
    x["_end_num_v5p3"] = pd.to_numeric(x.get("end", x.get("SV_end", np.nan)), errors="coerce")
    x["_len_num_v5p3"] = pd.to_numeric(x.get("svlen_abs", x.get("SV_length", np.nan)), errors="coerce").abs()
                                                                                    
    x["_end_num_v5p3"] = x["_end_num_v5p3"].fillna(x["_start_num_v5p3"])

    keep_col = "TECHNICAL_KEEP_V5" if "TECHNICAL_KEEP_V5" in x.columns else "TECHNICAL_KEEP_V4"
    if keep_col in x.columns:
        keep = x[keep_col].fillna(False).astype(bool)
    else:
        keep = pd.Series(True, index=x.index)

                                                                             
                                                             
    retained = x[keep].copy()
    carrier_sets = (
        retained.groupby("_event_key_v4")["sample_base"]
        .agg(lambda s: set(map(str, s.dropna().unique())))
        .to_dict()
    )

                                                                             
                                                     
    first = x.sort_index().drop_duplicates("_event_key_v4", keep="first").copy()
    first["_gt_carrier_set_v5p3"] = first["_event_key_v4"].map(lambda k: carrier_sets.get(k, set()))
    first["event_gt_carriers_n_v5p3"] = first["_gt_carrier_set_v5p3"].map(len)
    first["event_gt_carrier_af_v5p3"] = first["event_gt_carriers_n_v5p3"] / max(int(cohort_n), 1)

                                                                              
                                                    
    validated_af = _num_series(first, "validated_carrier_af")
    first["event_validated_gt_af_v5p3"] = validated_af.where(
        validated_af.notna(), first["event_gt_carrier_af_v5p3"]
    )

    for outc, inc in [
        ("event_bam_strong_af_v5p3", "bam_strong_carriers_n"),
        ("event_bam_confirm_af_v5p3", "bam_moderate_or_strong_n"),
        ("event_bam_any_af_v5p3", "bam_any_signal_n"),
    ]:
        n = _num_series(first, inc)
        first[outc] = n / max(int(cohort_n), 1)

    return first


def _reciprocal_overlap(a0: float, a1: float, b0: float, b1: float) -> float:
    if any(pd.isna(v) for v in [a0, a1, b0, b1]):
        return 0.0
    a0, a1 = min(a0, a1), max(a0, a1)
    b0, b1 = min(b0, b1), max(b0, b1)
    inter = max(0.0, min(a1, b1) - max(a0, b0) + 1.0)
    la = max(a1 - a0 + 1.0, 1.0)
    lb = max(b1 - b0 + 1.0, 1.0)
    return min(inter / la, inter / lb)


def _length_ratio(a: float, b: float) -> float:
    if pd.isna(a) or pd.isna(b) or a <= 0 or b <= 0:
        return 1.0
    return max(a, b) / min(a, b)


def _compatible_non_ins(a: pd.Series, b: pd.Series, cfg: Mapping) -> bool:
    bpw = float(cfg.get("non_ins_breakpoint_window_bp", 250))
    ro_min = float(cfg.get("reciprocal_overlap_min", 0.80))
    len_ratio_max = float(cfg.get("length_ratio_max", 2.0))
    a0, a1 = a["_start_num_v5p3"], a["_end_num_v5p3"]
    b0, b1 = b["_start_num_v5p3"], b["_end_num_v5p3"]
    if pd.isna(a0) or pd.isna(b0):
        return False
    close_breakpoints = abs(a0 - b0) <= bpw and abs(a1 - b1) <= bpw
    if close_breakpoints:
        return True
    ro = _reciprocal_overlap(a0, a1, b0, b1)
    lr = _length_ratio(a["_len_num_v5p3"], b["_len_num_v5p3"])
    return ro >= ro_min and lr <= len_ratio_max


def _cluster_events(events: pd.DataFrame, cfg: Mapping) -> Dict[str, str]:
    """Assign a normalized locus ID to each event.

    The algorithm is deliberately conservative:
      * INS: same chromosome/type and breakpoint range within configured window.
      * DEL/DUP/INV/CNV: compatible breakpoints or high reciprocal overlap.
      * BND/TRA: exact event only because remote mate coordinates are not
        guaranteed to be normalized in the input table.
    """
    ins_window = float(cfg.get("insertion_breakpoint_window_bp", 100))
    locus_map: Dict[str, str] = {}
    clusters: List[Tuple[str, str, float, float, List[str]]] = []

                                                                              
    for (chrom, svtype), sub in events.groupby(["_chrom_norm_v5p3", "_svtype_norm_v5p3"], dropna=False):
        sub = sub.sort_values(["_start_num_v5p3", "_end_num_v5p3", "_event_key_v4"], kind="stable")
        if svtype in {"BND", "TRA"}:
            for _, r in sub.iterrows():
                key = str(r["_event_key_v4"])
                start = r["_start_num_v5p3"]
                end = r["_end_num_v5p3"]
                loc = f"LOCUS_{chrom}_{svtype}_{int(start) if pd.notna(start) else 'NA'}_{int(end) if pd.notna(end) else 'NA'}_N1"
                locus_map[key] = loc
            continue

        current: List[pd.Series] = []
        cur_min = cur_max = None

        def flush_current():
            nonlocal current, cur_min, cur_max
            if not current:
                return
            starts = [r["_start_num_v5p3"] for r in current if pd.notna(r["_start_num_v5p3"])]
            ends = [r["_end_num_v5p3"] for r in current if pd.notna(r["_end_num_v5p3"])]
            lo = int(min(starts)) if starts else "NA"
            hi = int(max(ends if svtype != "INS" else starts)) if (ends or starts) else "NA"
            loc = f"LOCUS_{chrom}_{svtype}_{lo}_{hi}_N{len(current)}"
            for rr in current:
                locus_map[str(rr["_event_key_v4"])] = loc
            current = []
            cur_min = cur_max = None

        for _, r in sub.iterrows():
            start = r["_start_num_v5p3"]
            if not current:
                current = [r]
                cur_min = cur_max = start
                continue

            if svtype == "INS":
                                                                         
                                                                              
                                            
                candidate_min = min(cur_min, start) if pd.notna(start) and pd.notna(cur_min) else cur_min
                candidate_max = max(cur_max, start) if pd.notna(start) and pd.notna(cur_max) else cur_max
                compatible = (
                    pd.notna(start) and pd.notna(candidate_min) and pd.notna(candidate_max)
                    and (candidate_max - candidate_min) <= ins_window
                )
            else:
                                                                             
                                                                               
                compatible = _compatible_non_ins(current[0], r, cfg) and _compatible_non_ins(current[-1], r, cfg)

            if compatible:
                current.append(r)
                if pd.notna(start):
                    cur_min = start if pd.isna(cur_min) else min(cur_min, start)
                    cur_max = start if pd.isna(cur_max) else max(cur_max, start)
            else:
                flush_current()
                current = [r]
                cur_min = cur_max = start
        flush_current()

    return locus_map


def annotate_locus_and_effective_rarity(
    carriers: pd.DataFrame,
    cohort_n: int,
    cfg: Optional[Mapping] = None,
    rare_af_max: float = 0.10,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Add v5p3 locus normalization and effective-rarity annotations.

    Returns
    -------
    annotated_carriers, event_summary, locus_summary
    """
    cfg = dict(cfg or {})
    out = carriers.copy()
    if not bool(cfg.get("enabled", True)):
        out["SV_LOCUS_ID_V5P3"] = out["_event_key_v4"].astype(str)
        out["effective_carrier_af_v5p3"] = pd.to_numeric(out.get("validated_carrier_af"), errors="coerce")
        out["locus_effective_af_v5p3"] = out["effective_carrier_af_v5p3"]
        out["causal_rarity_eligible_v5p3"] = out["locus_effective_af_v5p3"].le(float(rare_af_max)).fillna(False)
        return out, pd.DataFrame(), pd.DataFrame()

    events = _event_table(out, cohort_n)
    locus_map = _cluster_events(events, cfg)
    events["SV_LOCUS_ID_V5P3"] = events["_event_key_v4"].map(locus_map)

    use_strong = bool(cfg.get("use_bam_strong_for_effective_af", True))
    use_confirm = bool(cfg.get("use_bam_moderate_or_strong_for_effective_af", True))
    components = [events["event_validated_gt_af_v5p3"]]
    if use_strong:
        components.append(events["event_bam_strong_af_v5p3"])
    if use_confirm:
        components.append(events["event_bam_confirm_af_v5p3"])
    events["effective_carrier_af_v5p3"] = pd.concat(components, axis=1).max(axis=1, skipna=True)
    events["event_bam_any_excess_warning_v5p3"] = (
        events["event_bam_any_af_v5p3"]
        - events["event_validated_gt_af_v5p3"]
    ) >= float(cfg.get("bam_excess_warning_delta", 0.10))

                                                                                
                                                                              
                                                                            
    locus_rows = []
    event_by_key = events.set_index("_event_key_v4", drop=False)
    for locus_id, sub in events.groupby("SV_LOCUS_ID_V5P3", sort=False):
        event_keys = list(sub["_event_key_v4"].astype(str).unique())
        gt_union: Set[str] = set()
        for s in sub["_gt_carrier_set_v5p3"]:
            gt_union |= set(s or set())
        starts = pd.to_numeric(sub["_start_num_v5p3"], errors="coerce")
        lens = pd.to_numeric(sub["_len_num_v5p3"], errors="coerce")
        nrep = len(event_keys)
        locus_gt_af = len(gt_union) / max(int(cohort_n), 1)
        max_strong = pd.to_numeric(sub["event_bam_strong_af_v5p3"], errors="coerce").max(skipna=True)
        max_confirm = pd.to_numeric(sub["event_bam_confirm_af_v5p3"], errors="coerce").max(skipna=True)
        max_any = pd.to_numeric(sub["event_bam_any_af_v5p3"], errors="coerce").max(skipna=True)
        eff_parts = [locus_gt_af]
        if use_strong and pd.notna(max_strong): eff_parts.append(float(max_strong))
        if use_confirm and pd.notna(max_confirm): eff_parts.append(float(max_confirm))
        locus_eff = max(eff_parts) if eff_parts else np.nan
        min_rep_complex = int(cfg.get("min_representations_for_complex_flag", 2))
        is_complex = nrep >= min_rep_complex
        locus_rows.append({
            "SV_LOCUS_ID_V5P3": locus_id,
            "locus_chrom_v5p3": clean(sub["_chrom_norm_v5p3"].iloc[0], "."),
            "locus_svtype_v5p3": clean(sub["_svtype_norm_v5p3"].iloc[0], "."),
            "locus_event_representations_n_v5p3": nrep,
            "locus_event_keys_v5p3": ";".join(event_keys),
            "locus_gt_carriers_n_v5p3": len(gt_union),
            "locus_gt_carriers_v5p3": ",".join(sorted(gt_union)),
            "locus_gt_carrier_af_v5p3": locus_gt_af,
            "locus_max_bam_strong_af_v5p3": max_strong,
            "locus_max_bam_confirm_af_v5p3": max_confirm,
            "locus_max_bam_any_af_v5p3": max_any,
            "locus_effective_af_v5p3": locus_eff,
            "locus_breakpoint_min_v5p3": starts.min(skipna=True),
            "locus_breakpoint_max_v5p3": starts.max(skipna=True),
            "locus_breakpoint_span_bp_v5p3": (starts.max(skipna=True) - starts.min(skipna=True)) if starts.notna().any() else np.nan,
            "locus_svlen_min_v5p3": lens.min(skipna=True),
            "locus_svlen_max_v5p3": lens.max(skipna=True),
            "locus_complex_representation_flag_v5p3": bool(is_complex),
            "locus_common_or_complex_background_v5p3": bool(locus_eff > float(rare_af_max)),
        })
    locus_summary = pd.DataFrame(locus_rows)

    events = events.merge(locus_summary, on="SV_LOCUS_ID_V5P3", how="left", validate="many_to_one")
    events["event_effective_rare_v5p3"] = events["effective_carrier_af_v5p3"].le(float(rare_af_max)).fillna(False)
    events["locus_effective_rare_v5p3"] = events["locus_effective_af_v5p3"].le(float(rare_af_max)).fillna(False)
    events["causal_rarity_eligible_v5p3"] = events["event_effective_rare_v5p3"] & events["locus_effective_rare_v5p3"]
    events["causal_priority_class_v5p3"] = np.select(
        [
            events["causal_rarity_eligible_v5p3"] & events["locus_gt_carriers_n_v5p3"].eq(1),
            events["causal_rarity_eligible_v5p3"],
        ],
        ["RARE_SINGLETON_LOCUS", "RARE_RECURRENT_LOCUS"],
        default="COMMON_OR_COMPLEX_BACKGROUND",
    )
    events["effective_rarity_reason_v5p3"] = np.where(
        ~events["event_effective_rare_v5p3"],
        "event_effective_AF_above_threshold",
        np.where(
            ~events["locus_effective_rare_v5p3"],
            "normalized_locus_effective_AF_above_threshold",
            "PASS_effective_rarity",
        ),
    )

                                                                                 
    event_cols = [
        "_event_key_v4", "SV_LOCUS_ID_V5P3",
        "event_gt_carriers_n_v5p3", "event_gt_carrier_af_v5p3",
        "event_validated_gt_af_v5p3", "event_bam_strong_af_v5p3",
        "event_bam_confirm_af_v5p3", "event_bam_any_af_v5p3",
        "effective_carrier_af_v5p3", "event_bam_any_excess_warning_v5p3",
        "locus_event_representations_n_v5p3", "locus_event_keys_v5p3",
        "locus_gt_carriers_n_v5p3", "locus_gt_carriers_v5p3",
        "locus_gt_carrier_af_v5p3", "locus_max_bam_strong_af_v5p3",
        "locus_max_bam_confirm_af_v5p3", "locus_max_bam_any_af_v5p3",
        "locus_effective_af_v5p3", "locus_breakpoint_min_v5p3",
        "locus_breakpoint_max_v5p3", "locus_breakpoint_span_bp_v5p3",
        "locus_svlen_min_v5p3", "locus_svlen_max_v5p3",
        "locus_complex_representation_flag_v5p3",
        "locus_common_or_complex_background_v5p3",
        "event_effective_rare_v5p3", "locus_effective_rare_v5p3",
        "causal_rarity_eligible_v5p3", "causal_priority_class_v5p3",
        "effective_rarity_reason_v5p3",
    ]
    merge_ev = events[event_cols].drop_duplicates("_event_key_v4")
                                                                                  
    stale = [c for c in event_cols if c != "_event_key_v4" and c in out.columns]
    out = out.drop(columns=stale, errors="ignore")
    out = out.merge(merge_ev, on="_event_key_v4", how="left", validate="many_to_one")

                                                                              
                                                         
    out["causal_rarity_eligible_v5p2"] = out["causal_rarity_eligible_v5p3"]
    out["causal_priority_class_v5p2"] = out["causal_priority_class_v5p3"]

                                                    
    public_event_cols = [c for c in event_cols if c in events.columns]
    event_summary = events[public_event_cols].drop_duplicates("_event_key_v4").copy()
    return out, event_summary, locus_summary
