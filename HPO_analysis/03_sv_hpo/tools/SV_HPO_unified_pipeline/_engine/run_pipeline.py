                      
"""SV + HPO Standalone Pipeline v6p2.

Main design principles
----------------------
1. Technical evidence is evaluated before HPO phenotype ranking.
2. Event-level and carrier-level confidence are kept separate.
3. HPO ranking cannot rescue a technically unsupported carrier observation.
4. All SV classes are retained (DEL/DUP/INS/INV/BND/TRA/CNV/other).
5. Gene-aligned AnnotSV locations are split after ranking into exonic, intronic,
   transcript-boundary, mixed-spanning, and other-region outputs.
6. Raw Clinical_Presentation text is retained and can be converted to auditable
   HPO mappings from hp.obo when no curated patient-HPO table is supplied.
7. Patients sharing exact or ontology-similar HPO phenotypes receive dedicated
   shared-phenotype SV panel outputs.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import sys
from collections import defaultdict, deque
from difflib import SequenceMatcher
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import hpo_core as core
from plot_suite import generate_plot_suite
import precomputed_hpo_groups as ph_precomputed
import phenotype_postprocess_v6p2 as phv6p2
import hierarchy_gene_recurrence_v6p2 as hgr6p2
import sv_locus as svl
import split_annotations as spa
from genomic_stratification import generate_genomic_stratification
import warnings

VERSION = "6p2-precomputed-hpo-v3p2.1-core-schema-bridge-2026-08-26"

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def clean(x, default=""):
    if x is None:
        return default
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def num(x, default=np.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def truthy(x):
    return clean(x).lower() in {"1", "true", "yes", "y", "t", "pass"}


def nonref_gt(gt):
    gt = clean(gt).split(":", 1)[0]
    if not gt:
        return False
    alleles = re.split(r"[|/]", gt)
    return any(a not in {"", ".", "0"} for a in alleles)


def resolve_path(value, base_dir: Path, required=False):
    if value is None or clean(value) == "":
        if required:
            raise ValueError("A required path is missing from the config")
        return None
    p = Path(os.path.expandvars(os.path.expanduser(str(value))))
    if not p.is_absolute():
        p = (base_dir / p).resolve()
    if required and not p.exists():
        raise FileNotFoundError(p)
    return p


def mkdir(p: Path):
    p.mkdir(parents=True, exist_ok=True)
    return p


def write_tsv(df: pd.DataFrame, path: Path):
    mkdir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def read_tsv(path: Path, dtype=None):
    return pd.read_csv(path, sep="\t", dtype=dtype, low_memory=False)


def load_config(path: Path):
    with open(path, "r", encoding="utf-8") as f:
        cfg = json.load(f)
    return cfg


def validate_metadata(path: Path):
    md = read_tsv(path, dtype=str).fillna("")
    required = {
        "sample_base", "patient_id", "Gender", "Age_at_Presentation_days",
        "Nationality", "Ancestry", "Clinical_Presentation",
    }
    missing = sorted(required - set(md.columns))
    if missing:
        raise ValueError(f"Metadata missing required columns: {missing}")
    if md["sample_base"].duplicated().any():
        dups = md.loc[md["sample_base"].duplicated(), "sample_base"].tolist()
        raise ValueError(f"Duplicate sample_base values in metadata: {dups}")
    if md["patient_id"].duplicated().any():
        dups = md.loc[md["patient_id"].duplicated(), "patient_id"].tolist()
        raise ValueError(f"Duplicate patient_id values in metadata: {dups}")
    return md


def parse_info(text):
    out = {}
    for item in str(text).split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        else:
            out[item] = "true"
    return out


def open_text(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def standardize_sv_columns(df: pd.DataFrame):
    """Create canonical columns while retaining all original input columns."""
    out = df.copy()
    aliases = {
        "chrom": ["SV_chrom", "CHROM", "#CHROM", "chrom", "chr"],
        "pos": ["SV_start", "POS", "pos", "start"],
        "end": ["SV_end", "END", "end", "stop"],
        "raw_svtype": ["SV_type", "SVTYPE", "raw_svtype", "svtype", "type"],
        "svlen_abs": ["SV_length", "SVLEN", "svlen_abs", "length"],
    }
    for target, choices in aliases.items():
        if target in out.columns:
            continue
        for c in choices:
            if c in out.columns:
                out[target] = out[c]
                break
        if target not in out.columns:
            out[target] = "."
                                                                           
                                                                             
                                                                  
    if "raw_svtype_original" not in out.columns:
        out["raw_svtype_original"] = out["raw_svtype"].astype(str)
    if "SV_type_original" not in out.columns and "SV_type" in out.columns:
        out["SV_type_original"] = out["SV_type"].astype(str)
    normalized_svtype = out["raw_svtype"].astype(str).str.upper().replace({"NAN": "."})
    complex_mask = normalized_svtype.str.contains("+", regex=False, na=False)
    normalized_svtype = normalized_svtype.mask(complex_mask, "COMPLEX")
    out["raw_svtype"] = normalized_svtype
    out["SV_type"] = normalized_svtype
    out["collapsed_svclass"] = normalized_svtype
    out["SV_TYPE_NORMALIZATION"] = np.where(
        complex_mask, "PLUS_COMPOSITE_TO_COMPLEX",
        out.get("SV_TYPE_NORMALIZATION", pd.Series("UNCHANGED", index=out.index))
    )
    out["svlen_abs"] = pd.to_numeric(out["svlen_abs"], errors="coerce").abs()
    if "Gene_name" not in out.columns:
        out["Gene_name"] = "."
    if "Location" not in out.columns:
        out["Location"] = "."
    if "Location2" not in out.columns:
        out["Location2"] = "."
    if "AnnotSV_ID" not in out.columns:
        out["AnnotSV_ID"] = "."
    return out


def make_event_key_row(r):
    for c in ["sv_uid", "_sv_key", "AnnotSV_ID", "ID", "sv_id"]:
        v = clean(r.get(c, ""))
        if v and v != ".":
            return v
    return "|".join([
        clean(r.get("chrom", "."), "."),
        clean(r.get("pos", "."), "."),
        clean(r.get("end", "."), "."),
        clean(r.get("raw_svtype", "."), "."),
        clean(r.get("svlen_abs", "."), "."),
    ])


def merge_metadata(carriers: pd.DataFrame, metadata: pd.DataFrame):
    meta_cols = [
        "sample_base", "patient_id", "Gender", "Age_at_Presentation_days",
        "Nationality", "Ancestry", "Clinical_Presentation",
    ]
    carriers = carriers.drop(
        columns=[c for c in meta_cols[1:] if c in carriers.columns], errors="ignore"
    )
    carriers = carriers.merge(metadata[meta_cols], on="sample_base", how="left", validate="many_to_one")
    if carriers["patient_id"].isna().any():
        bad = carriers.loc[carriers["patient_id"].isna(), "sample_base"].drop_duplicates().tolist()
        raise ValueError(f"SV carriers missing from metadata: {bad[:20]}")
    return carriers


def carriers_from_wide_df(df: pd.DataFrame, metadata: pd.DataFrame):
    """Expand a wide genotype table to non-reference carrier rows."""
    df = standardize_sv_columns(df.copy())
    sample_cols = [s for s in metadata["sample_base"] if s in df.columns]
    if not sample_cols:
        raise ValueError(
            "wide_tsv mode could not find genotype columns matching metadata sample_base values"
        )
    rows = []
    for _, r in df.iterrows():
        base = r.to_dict()
        for sample in sample_cols:
            gt = clean(r.get(sample, "."), ".")
            if nonref_gt(gt):
                item = dict(base)
                item["sample_base"] = sample
                item["GT"] = gt.split(":", 1)[0]
                item["carrier_validation_mode"] = "event_level_only"
                rows.append(item)
    out = pd.DataFrame(rows)
    if out.empty:
        raise ValueError("No non-reference carrier genotypes found in wide TSV")
    out = standardize_sv_columns(out)
    out["_event_key_v4"] = out.apply(make_event_key_row, axis=1)
    out["_input_analyzed_cohort_n"] = int(len(sample_cols))
    return merge_metadata(out, metadata)


def carriers_from_wide_tsv(path: Path, metadata: pd.DataFrame):
    return carriers_from_wide_df(read_tsv(path), metadata)


def carriers_from_carrier_tsv(path: Path, metadata: pd.DataFrame):
    df = standardize_sv_columns(read_tsv(path))
    sample_col = next((c for c in ["sample_base", "sample_id", "Sample_ID", "sample"] if c in df.columns), None)
    if sample_col is None:
        raise ValueError("carrier_tsv mode requires sample_base/sample_id/sample column")
    if sample_col != "sample_base":
        df["sample_base"] = df[sample_col].astype(str)
    if "GT" in df.columns:
        df = df[df["GT"].map(nonref_gt)].copy()
    df["carrier_validation_mode"] = "carrier_level" if "BAM_SVQ" in df.columns else "event_level_only"
    df["_event_key_v4"] = df.apply(make_event_key_row, axis=1)
                                                                             
                                                                                 
    df["_input_analyzed_cohort_n"] = int(metadata["sample_base"].nunique())
    return merge_metadata(df, metadata)


def carriers_from_vcf(path: Path, metadata: pd.DataFrame):
    rows = []
    samples = []
    with open_text(path) as h:
        for line in h:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                continue
            chrom, pos, vid, ref, alt, qual, filt, info_text, fmt = f[:9]
            info = parse_info(info_text)
            keys = fmt.split(":") if fmt else []
            svtype = clean(info.get("SVTYPE", "")) or (alt.strip("<>") if alt.startswith("<") else "OTHER")
            end = info.get("END", pos)
            svlen = abs(num(info.get("SVLEN", 0), 0))
            base = dict(info)
            base.update({
                "chrom": chrom, "pos": pos, "end": end, "ID": vid, "REF": ref,
                "ALT": alt, "QUAL": qual, "FILTER": filt, "raw_svtype": svtype,
                "collapsed_svclass": svtype, "svlen_abs": svlen,
                "AnnotSV_ID": info.get("AnnotSV_ID", vid),
                "Gene_name": info.get("Gene_name", "."),
                "Location": info.get("Location", "."),
                "Location2": info.get("Location2", "."),
            })
            for sample_name, sample_text in zip(samples, f[9:]):
                vals = sample_text.split(":")
                sd = dict(zip(keys, vals))
                gt = sd.get("GT", ".")
                if not nonref_gt(gt):
                    continue
                item = dict(base)
                item.update(sd)
                item["sample_base"] = sample_name
                item["GT"] = gt
                item["carrier_validation_mode"] = "carrier_level" if clean(sd.get("BAM_SVQ", "")) else "event_level_only"
                rows.append(item)
    out = pd.DataFrame(rows)
    if out.empty:
        raise ValueError("No carrier rows found in VCF")
    out = standardize_sv_columns(out)
    out["_event_key_v4"] = out.apply(make_event_key_row, axis=1)
    out["_input_analyzed_cohort_n"] = int(len(samples))
    return merge_metadata(out, metadata)


def prepare_carriers(input_cfg, metadata):
    mode = clean(input_cfg.get("type", "wide_tsv")).lower()
    path = Path(input_cfg["path"])
    if mode == "wide_tsv":
        return carriers_from_wide_tsv(path, metadata)
    if mode == "carrier_tsv":
        return carriers_from_carrier_tsv(path, metadata)
    if mode == "vcf":
        return carriers_from_vcf(path, metadata)
    raise ValueError(f"Unknown input.type={mode}; expected wide_tsv, carrier_tsv, or vcf")


def add_event_technical_metrics(carriers: pd.DataFrame, cfg):
    df = carriers.copy()
    numeric = [
        "SV_VALIDITY_SCORE", "ARTIFACT_RISK_SCORE", "caller_carriers_n",
        "caller_carrier_af", "bam_strong_carriers_n", "bam_moderate_or_strong_n",
        "bam_any_signal_n", "cohort_bp_mad", "cohort_svlen_mad",
        "median_supported_mapq", "median_supported_left_anchor",
        "median_supported_right_anchor", "repeat_fraction", "BAM_SVQ",
    ]
    for c in numeric:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

                                                                            
     
                                                                                  
                                                                             
                                                                               
                                                                               
                                                                                 
                                         
    event_carriers = (
        df.groupby("_event_key_v4")["sample_base"]
        .agg(lambda x: ",".join(sorted(set(map(str, x)))))
        .rename("caller_carriers_gt_derived")
    )
    event_counts = (
        df.groupby("_event_key_v4")["sample_base"]
        .nunique()
        .rename("_derived_caller_n")
    )
    df = df.merge(event_counts, on="_event_key_v4", how="left")
    df = df.merge(event_carriers, on="_event_key_v4", how="left")

                                                                                
                                        
    for c in ["Samples_ID", "caller_carriers", "caller_carriers_n", "caller_carrier_af"]:
        if c in df.columns and f"{c}_input" not in df.columns:
            df[f"{c}_input"] = df[c]

                                                            
    df["caller_carriers_n"] = pd.to_numeric(df["_derived_caller_n"], errors="coerce").fillna(0).astype(int)
    df["caller_carriers"] = df["caller_carriers_gt_derived"]
    if "Samples_ID" in df.columns:
        df["Samples_ID"] = df["caller_carriers_gt_derived"]

    metadata_cohort_n = int(cfg.get("_metadata_cohort_n") or df["sample_base"].nunique())
    observed_input_n = pd.to_numeric(df.get("_input_analyzed_cohort_n"), errors="coerce")
    if isinstance(observed_input_n, pd.Series) and observed_input_n.notna().any():
        analyzed_cohort_n = int(observed_input_n.dropna().iloc[0])
    else:
        analyzed_cohort_n = int(cfg.get("_input_cohort_n") or metadata_cohort_n)

    configured_cohort_n = cfg.get("cohort_n", "auto")
    if configured_cohort_n not in (None, "", "auto", "AUTO"):
        try:
            configured_cohort_n = int(configured_cohort_n)
        except Exception:
            configured_cohort_n = analyzed_cohort_n
        if configured_cohort_n != analyzed_cohort_n:
            warnings.warn(
                f"technical_qc.cohort_n={configured_cohort_n} disagrees with "
                f"analyzed SV callset size={analyzed_cohort_n}; v6 uses the "
                "analyzed genotype-callset size for carrier frequency."
            )

    if metadata_cohort_n != analyzed_cohort_n:
        warnings.warn(
            f"Metadata contains {metadata_cohort_n} patients but the SV input contains "
            f"{analyzed_cohort_n} analyzed genotype samples. Carrier AF/recurrence "
            "uses the analyzed SV callset denominator; metadata-only patients are not "
            "assumed reference unless explicitly genotyped/callable."
        )
    cohort_n = analyzed_cohort_n
    df["metadata_cohort_n_v5"] = metadata_cohort_n
    df["analyzed_sv_cohort_n_v5"] = analyzed_cohort_n
                                                                                  
                                                                         
    df["caller_carrier_af"] = df["caller_carriers_n"] / max(cohort_n, 1)

                                                                                 
    if "caller_carriers_n_input" in df.columns:
        upstream_n = pd.to_numeric(df["caller_carriers_n_input"], errors="coerce")
        df["caller_carrier_count_discordant_v5"] = upstream_n.notna() & (upstream_n != df["caller_carriers_n"])
        df["caller_carrier_n_input_minus_gt_v5"] = upstream_n - df["caller_carriers_n"]
    else:
        df["caller_carrier_count_discordant_v5"] = False
        df["caller_carrier_n_input_minus_gt_v5"] = np.nan

    def ratio(n, d):
        n = pd.to_numeric(n, errors="coerce")
        d = pd.to_numeric(d, errors="coerce")
        return np.where((d > 0) & n.notna(), n / d, np.nan)

    for outc, inc in [
        ("bam_strong_ratio", "bam_strong_carriers_n"),
        ("bam_confirm_ratio", "bam_moderate_or_strong_n"),
        ("bam_any_ratio", "bam_any_signal_n"),
    ]:
        if inc in df.columns:
            df[outc] = ratio(df[inc], df["caller_carriers_n"])
        else:
            df[outc] = np.nan

    if "bam_any_signal_n" in df.columns:
        df["unsupported_callers_n"] = (df["caller_carriers_n"] - df["bam_any_signal_n"]).clip(lower=0)
        df["bp_stability_informative"] = df["bam_any_signal_n"] >= 2
    else:
        df["unsupported_callers_n"] = np.nan
        df["bp_stability_informative"] = False

    def event_tier(r):
        validity = num(r.get("SV_VALIDITY_SCORE"))
        artifact = num(r.get("ARTIFACT_RISK_SCORE"))
        caller = num(r.get("caller_carriers_n"), 0)
        strong = num(r.get("bam_strong_carriers_n"))
        anyn = num(r.get("bam_any_signal_n"))
        any_ratio = num(r.get("bam_any_ratio"))
        confirm_ratio = num(r.get("bam_confirm_ratio"))
        mapq = num(r.get("median_supported_mapq"))
        left = num(r.get("median_supported_left_anchor"))
        right = num(r.get("median_supported_right_anchor"))
        repeat = num(r.get("repeat_fraction"), 0)

        supplied = clean(r.get("TECHNICAL_CONFIDENCE", "")).upper()
        supplied_is_informative = supplied in {"VERY_HIGH", "HIGH", "MODERATE", "REVIEW", "LOW", "FAIL"}
        has_event_qc = any(pd.notna(x) for x in [validity, artifact, any_ratio, confirm_ratio, mapq, left, right]) or supplied_is_informative
        if not has_event_qc:
            return "UNASSESSED"
                                                                             
                                                                                  
        if pd.isna(any_ratio) and pd.isna(confirm_ratio):
            if supplied in {"LOW", "FAIL"}:
                return "LOW"
            if supplied in {"VERY_HIGH", "HIGH", "MODERATE", "REVIEW"}:
                return "REVIEW"
            return "UNASSESSED"
        if pd.notna(anyn) and anyn == 0:
            return "FAIL"
        if pd.notna(validity) and validity < cfg.get("fail_validity_below", 30):
            return "FAIL"
        if pd.notna(artifact) and artifact >= cfg.get("fail_artifact_at_or_above", 60):
            return "FAIL"
        if caller >= 4 and pd.notna(any_ratio) and any_ratio < 0.25:
            return "LOW"

        very_high = (
            (pd.isna(any_ratio) or any_ratio >= cfg.get("very_high_any_ratio", 0.80)) and
            (pd.isna(confirm_ratio) or confirm_ratio >= cfg.get("very_high_confirm_ratio", 0.80)) and
            (pd.isna(strong) or strong >= 1) and
            (pd.isna(mapq) or mapq >= cfg.get("very_high_mapq", 30)) and
            (pd.isna(left) or left >= cfg.get("very_high_anchor", 50)) and
            (pd.isna(right) or right >= cfg.get("very_high_anchor", 50)) and
            (pd.isna(artifact) or artifact <= cfg.get("very_high_artifact_max", 10))
        )
        if very_high:
            return "HIGH" if pd.notna(repeat) and repeat >= cfg.get("extreme_repeat_fraction", 0.90) else "VERY_HIGH"

        high = (
            (pd.isna(any_ratio) or any_ratio >= cfg.get("high_any_ratio", 0.50)) and
            (pd.isna(confirm_ratio) or confirm_ratio >= cfg.get("high_confirm_ratio", 0.50)) and
            (pd.isna(mapq) or mapq >= cfg.get("high_mapq", 20)) and
            (pd.isna(left) or left >= cfg.get("high_anchor", 30)) and
            (pd.isna(right) or right >= cfg.get("high_anchor", 30)) and
            (pd.isna(artifact) or artifact < cfg.get("high_artifact_max", 35))
        )
        if high:
            return "HIGH"
        if pd.notna(any_ratio) and any_ratio >= 0.25 and (pd.isna(artifact) or artifact < 60):
            return "REVIEW"
        return "LOW"

                                                                                      
    df["EVENT_TECHNICAL_TIER_V4"] = df.apply(event_tier, axis=1)

                                                                                   
    min_bam_svq = float(cfg.get("min_carrier_bam_svq", 90))
    if "BAM_SVQ" in df.columns:
        bam = pd.to_numeric(df["BAM_SVQ"], errors="coerce")
        df["CARRIER_BAM_PASS"] = np.where(bam.notna(), bam >= min_bam_svq, pd.NA)
    else:
        df["CARRIER_BAM_PASS"] = pd.NA

    allowed = set(cfg.get("allowed_event_tiers", ["VERY_HIGH", "HIGH", "REVIEW"]))
    allow_unassessed = bool(cfg.get("allow_event_unassessed_if_carrier_validated", True))
    event_ok = df["EVENT_TECHNICAL_TIER_V4"].isin(allowed)
    carrier_flag = pd.Series(df["CARRIER_BAM_PASS"], index=df.index)
    carrier_has = carrier_flag.notna()
    carrier_ok = (~carrier_has) | carrier_flag.eq(True)

                                                                             
                                                                              
                                                                              
    event_evidence = pd.Series(False, index=df.index, dtype=bool)
    for c in [
        "SV_VALIDITY_SCORE", "ARTIFACT_RISK_SCORE", "bam_strong_carriers_n",
        "bam_moderate_or_strong_n", "bam_any_signal_n", "cohort_bp_mad",
        "cohort_svlen_mad", "median_supported_mapq", "median_supported_left_anchor",
        "median_supported_right_anchor", "repeat_fraction",
    ]:
        if c in df.columns:
            event_evidence |= pd.to_numeric(df[c], errors="coerce").notna()
    if "TECHNICAL_CONFIDENCE" in df.columns:
        supplied = df["TECHNICAL_CONFIDENCE"].astype(str).str.strip().str.upper()
        event_evidence |= supplied.isin({"VERY_HIGH", "HIGH", "MODERATE", "REVIEW", "LOW", "FAIL"})

    df["EVENT_TECHNICAL_EVIDENCE_AVAILABLE_V6"] = event_evidence
    df["CARRIER_TECHNICAL_EVIDENCE_AVAILABLE_V6"] = carrier_has
    df["ANY_TECHNICAL_EVIDENCE_AVAILABLE_V6"] = event_evidence | carrier_has
    df["TECHNICAL_EVIDENCE_MODE_V6"] = np.select(
        [event_evidence & carrier_has, event_evidence, carrier_has],
        ["EVENT_AND_CARRIER", "EVENT_ONLY", "CARRIER_ONLY"],
        default="NONE",
    )

    policy = clean(cfg.get("policy", "auto"), "auto").lower()
    if policy not in {"auto", "strict", "retain_unassessed"}:
        warnings.warn(
            f"Unknown technical_qc.policy={policy!r}; using 'auto'. "
            "Allowed values: auto, strict, retain_unassessed."
        )
        policy = "auto"
    global_has_technical_evidence = bool(df["ANY_TECHNICAL_EVIDENCE_AVAILABLE_V6"].any())
    allow_no_evidence_cfg = bool(cfg.get("allow_unassessed_without_technical_evidence", True))
    if policy == "strict":
        allow_no_evidence = False
        effective_policy = "strict"
    elif policy == "retain_unassessed":
        allow_no_evidence = allow_no_evidence_cfg
        effective_policy = "retain_unassessed"
    else:
                                                                                 
                                                                         
        allow_no_evidence = allow_no_evidence_cfg and (not global_has_technical_evidence)
        effective_policy = "auto_gt_only_fallback" if allow_no_evidence else "auto_strict_evidence_present"

    unassessed_carrier_rescue = (
        (df["EVENT_TECHNICAL_TIER_V4"] == "UNASSESSED") &
        carrier_has & carrier_ok & allow_unassessed
    )
    unassessed_no_evidence_rescue = (
        (df["EVENT_TECHNICAL_TIER_V4"] == "UNASSESSED") &
        (~df["ANY_TECHNICAL_EVIDENCE_AVAILABLE_V6"]) &
        allow_no_evidence
    )

    df["TECHNICAL_QC_POLICY_EFFECTIVE_V6"] = effective_policy
    df["TECHNICAL_KEEP_V4"] = (
        event_ok | unassessed_carrier_rescue | unassessed_no_evidence_rescue
    ) & carrier_ok
    df["ANALYSIS_RETENTION_MODE_V6"] = np.select(
        [
            df["TECHNICAL_KEEP_V4"] & unassessed_no_evidence_rescue,
            df["TECHNICAL_KEEP_V4"] & unassessed_carrier_rescue,
            df["TECHNICAL_KEEP_V4"] & event_ok,
        ],
        [
            "GT_ONLY_TECHNICAL_UNASSESSED",
            "CARRIER_VALIDATED_EVENT_UNASSESSED",
            "TECHNICAL_QC_PASS",
        ],
        default="REJECTED",
    )
    df["TECHNICAL_FILTER_REASON_V4"] = np.select(
        [
            ~carrier_ok,
            df["EVENT_TECHNICAL_TIER_V4"].eq("FAIL"),
            df["EVENT_TECHNICAL_TIER_V4"].eq("LOW"),
            unassessed_no_evidence_rescue,
            unassessed_carrier_rescue,
            df["EVENT_TECHNICAL_TIER_V4"].eq("UNASSESSED"),
        ],
        [
            "carrier_BAM_below_threshold",
            "event_FAIL",
            "event_LOW",
            "PASS_GT_ONLY_TECHNICAL_UNASSESSED",
            "PASS_carrier_validated_event_UNASSESSED",
            "event_UNASSESSED_without_technical_validation",
        ],
        default="PASS",
    )
    return df, cohort_n


def add_validated_recurrence(df: pd.DataFrame, cohort_n: int, rare_af=0.10):
    out = df.copy()
    kept = out[out["TECHNICAL_KEEP_V4"]].copy()
    counts = kept.groupby("_event_key_v4")["sample_base"].nunique().rename("validated_carriers_n")
    out = out.merge(counts, on="_event_key_v4", how="left")
    out["validated_carriers_n"] = out["validated_carriers_n"].fillna(0).astype(int)
    out["validated_carrier_af"] = out["validated_carriers_n"] / max(cohort_n, 1)

                                                                               
                                                                              
                                                                            
                                
    if "ANY_TECHNICAL_EVIDENCE_AVAILABLE_V6" in kept.columns:
        tech_kept = kept[kept["ANY_TECHNICAL_EVIDENCE_AVAILABLE_V6"].fillna(False).astype(bool)]
        tech_counts = tech_kept.groupby("_event_key_v4")["sample_base"].nunique().rename(
            "technically_evidenced_carriers_n_v6"
        )
        out = out.merge(tech_counts, on="_event_key_v4", how="left")
    else:
        out["technically_evidenced_carriers_n_v6"] = 0
    out["technically_evidenced_carriers_n_v6"] = pd.to_numeric(
        out["technically_evidenced_carriers_n_v6"], errors="coerce"
    ).fillna(0).astype(int)
    out["retained_carriers_n_v6"] = out["validated_carriers_n"]
    out["RECURRENCE_EVIDENCE_MODE_V6"] = np.select(
        [
            (out["retained_carriers_n_v6"] > 0) &
            (out["technically_evidenced_carriers_n_v6"] == out["retained_carriers_n_v6"]),
            out["technically_evidenced_carriers_n_v6"] > 0,
            out["retained_carriers_n_v6"] > 0,
        ],
        ["TECHNICALLY_EVIDENCED", "MIXED", "GT_ONLY_TECHNICAL_UNASSESSED"],
        default="NONE",
    )
    out["is_recurrent_validated"] = out["validated_carriers_n"] >= 2
    out["is_rare_validated"] = out["validated_carrier_af"] <= rare_af
    out["RARITY_CLASS_V4"] = np.select(
        [
            out["validated_carriers_n"] == 0,
            out["validated_carriers_n"] == 1,
            (out["validated_carriers_n"] >= 2) & (out["validated_carrier_af"] <= rare_af),
        ],
        ["not_validated", "singleton", "rare_recurrent"],
        default="common_recurrent",
    )
    return out


def parse_obo_labels(path: Path):
    """Return HPO id->name and lexical label/synonym index for raw clinical mapping."""
    id_to_name = {}
    exact = defaultdict(set)
    token_index = defaultdict(set)
    current_id = None
    current_name = None
    labels = []

    def norm(s):
        s = str(s).lower()
        s = re.sub(r"[^a-z0-9]+", " ", s)
        return re.sub(r"\s+", " ", s).strip()

    def flush():
        nonlocal current_id, current_name, labels
        if not current_id or not current_name:
            return
        id_to_name[current_id] = current_name
        for lab in [current_name] + labels:
            nl = norm(lab)
            if not nl:
                continue
            exact[nl].add(current_id)
            for tok in set(nl.split()):
                if len(tok) >= 4:
                    token_index[tok].add((nl, current_id))

    with open(path, "r", encoding="utf-8", errors="replace") as h:
        in_term = False
        for raw in h:
            line = raw.rstrip("\n")
            if line == "[Term]":
                if in_term:
                    flush()
                in_term = True
                current_id = None
                current_name = None
                labels = []
                continue
            if line.startswith("[") and line != "[Term]":
                if in_term:
                    flush()
                in_term = False
                continue
            if not in_term:
                continue
            if line.startswith("id: HP:"):
                current_id = line.split("id:", 1)[1].strip()
            elif line.startswith("name:"):
                current_name = line.split("name:", 1)[1].strip()
            elif line.startswith("synonym:"):
                m = re.search(r'"([^"]+)"', line)
                if m:
                    labels.append(m.group(1))
        if in_term:
            flush()
    return id_to_name, exact, token_index


def map_raw_clinical_to_hpo(metadata: pd.DataFrame, hpo_obo: Path, cfg):
    names, exact, token_index = parse_obo_labels(hpo_obo)
    min_sim = float(cfg.get("min_similarity", 0.84))
    separators = cfg.get("phrase_split_regex", r"\s*[,;|]\s*")

    def norm(s):
        s = str(s).lower()
        s = re.sub(r"[^a-z0-9]+", " ", s)
        return re.sub(r"\s+", " ", s).strip()

    def token_jaccard(a, b):
        A, B = set(a.split()), set(b.split())
        return len(A & B) / len(A | B) if A and B else 0.0

    rows = []
    for r in metadata.itertuples(index=False):
        raw = clean(getattr(r, "Clinical_Presentation", ""))
        phrases = [p.strip() for p in re.split(separators, raw) if p.strip()]
        for phrase in phrases:
            np_ = norm(phrase)
            ids = sorted(exact.get(np_, []))
            if ids:
                hpo_id = ids[0]
                score = 1.0
                method = "exact_label_or_synonym"
            else:
                candidates = set()
                for tok in set(np_.split()):
                    if len(tok) >= 4:
                        candidates.update(token_index.get(tok, set()))
                best = (0.0, None, None)
                for lab, hid in candidates:
                    jac = token_jaccard(np_, lab)
                    if jac == 0:
                        continue
                    seq = SequenceMatcher(None, np_, lab).ratio()
                    score_ = 0.60 * seq + 0.40 * jac
                    if score_ > best[0]:
                        best = (score_, hid, lab)
                score, hpo_id, matched_label = best
                method = "fuzzy_obo_lexical"
                if hpo_id is None or score < min_sim:
                    rows.append({
                        "patient_id": str(r.patient_id), "phrase": phrase,
                        "hpo_id": ".", "hpo_term": ".", "similarity": score or 0.0,
                        "mapping_method": "unmapped", "best_for_phrase": True,
                        "clinical_phenotype": raw,
                    })
                    continue
            rows.append({
                "patient_id": str(r.patient_id), "phrase": phrase,
                "hpo_id": hpo_id, "hpo_term": names.get(hpo_id, "."),
                "similarity": score, "mapping_method": method,
                "best_for_phrase": True, "clinical_phenotype": raw,
            })
    return pd.DataFrame(rows)


def prepare_patient_hpo(cfg, config_dir, metadata, hpo_obo, qc_dir):
    """Prepare patient HPO with direct support for patient_hpo_long.csv.

    v5 can promote the first entry of `top_hpo_candidates` into an auditable,
    normalized provided-HPO table when explicit hpo_id/hpo_term columns are
    empty. The original file is never overwritten.
    """
    phpo_cfg = cfg.get("patient_hpo", {})
    supplied = resolve_path(phpo_cfg.get("path"), config_dir, required=False)
    mode = clean(phpo_cfg.get("mode", "provided_or_raw")).lower()
    if supplied is not None and not supplied.exists():
        if mode == "provided_or_raw":
            supplied = None
        else:
            raise FileNotFoundError(f"Configured patient HPO table not found: {supplied}")

    raw_map = map_raw_clinical_to_hpo(metadata, hpo_obo, phpo_cfg.get("raw_clinical_mapping", {}))
    write_tsv(raw_map, qc_dir / "raw_clinical_to_hpo_audit.tsv")
    mapped_raw = raw_map[raw_map["hpo_id"].astype(str).str.match(r"HP:\d{7}")].copy()

    normalized_provided = None
    if supplied is not None and mode in {"provided", "provided_or_raw", "provided_plus_raw"}:
        cand_cfg = phpo_cfg.get("provided_candidate_mapping", {})
        min_candidate_similarity = float(cand_cfg.get("min_similarity", 0.0))
        normalized_provided, audit = phv6p2.normalize_provided_patient_hpo(
            supplied, min_candidate_similarity=min_candidate_similarity
        )
        write_tsv(audit, qc_dir / "provided_patient_hpo_mapping_audit_v6.tsv")
        if not normalized_provided.empty:
            provided_out = qc_dir / "patient_hpo.provided_normalized_v6.tsv"
            write_tsv(normalized_provided, provided_out)
        else:
            provided_out = None
    else:
        provided_out = None

    if mode == "provided":
        if provided_out is None:
            raise ValueError("patient_hpo.mode=provided but no valid provided HPO mappings were resolved")
        return provided_out

    if mode == "provided_or_raw":
        if provided_out is not None:
            return provided_out
        if mapped_raw.empty:
            raise ValueError("No patient HPO mappings available from supplied table or raw Clinical_Presentation")
        out = qc_dir / "patient_hpo.from_raw_clinical.tsv"
        write_tsv(mapped_raw, out)
        return out

    if mode == "provided_plus_raw":
        parts = []
        if normalized_provided is not None and not normalized_provided.empty:
            parts.append(normalized_provided.copy())
        if not mapped_raw.empty:
            raw = mapped_raw.copy()
            raw["provided_mapping_source_v6"] = "raw_clinical_obo"
            parts.append(raw)
        if not parts:
            raise ValueError("No patient HPO mappings available for provided_plus_raw")
        comb = pd.concat(parts, ignore_index=True, sort=False)
        for c, default in [("phrase", "."), ("clinical_phenotype", "."), ("best_for_phrase", True)]:
            if c not in comb.columns:
                comb[c] = default
        comb["similarity"] = pd.to_numeric(comb.get("similarity", 1.0), errors="coerce").fillna(0)
        comb = comb.sort_values("similarity", ascending=False).drop_duplicates(["patient_id", "hpo_id"])
        out = qc_dir / "patient_hpo.combined_provided_plus_raw_v6.tsv"
        write_tsv(comb, out)
        return out

    if mode == "raw":
        if mapped_raw.empty:
            raise ValueError("No patient HPO mappings could be generated from raw Clinical_Presentation")
        out = qc_dir / "patient_hpo.from_raw_clinical.tsv"
        write_tsv(mapped_raw, out)
        return out

    raise ValueError(f"Unknown patient_hpo.mode={mode}")

def classify_region(row):
                                                                    
                                                                              
                                                                               
    low = clean(row.get('Location', '.')).lower()
    has_exon = bool(re.search(r"\bexon\d*\b", low))
    has_intron = bool(re.search(r"\bintron\d*\b", low))
    has_tx = "txstart" in low or "txend" in low
    classes = sum([has_exon, has_intron, has_tx])
    if classes > 1:
        return "mixed_spanning"
    if has_exon:
        return "exonic"
    if has_intron:
        return "intronic"
    if has_tx:
        return "transcript_boundary"
                                                                         
                                                               
                                                                     
                                                                          
                                                   
    gtf_region = clean(row.get("gtf_region_class", ".")).lower()
    if gtf_region in {"exonic", "intronic", "intergenic"}:
        return gtf_region
    return "other_region"


def apply_v4_priority(df: pd.DataFrame, cfg):
    out = df.copy()
    if out.empty:
        return out
    out["priority_label_core"] = out.get("priority_label", "NO_MATCH")
    for c in [
        "total_match_score", "n_matched_hpo_terms", "n_exact_hpo_matches",
        "n_hpo_direct_hierarchy_matches", "n_hpo_shared_ancestor_matches",
        "n_similar_term_matches", "n_same_system_matches", "coverage_fraction",
        "final_patient_hpo_score", "base_hpo_score",
    ]:
        out[c] = pd.to_numeric(out.get(c, 0), errors="coerce").fillna(0)
    out["mean_used_match_score"] = out["total_match_score"] / out["n_matched_hpo_terms"].replace(0, np.nan)
    out["mean_used_match_score"] = out["mean_used_match_score"].fillna(0)
    t = cfg.get("label_thresholds", {})

    def label(r):
        core_label = clean(r.get("priority_label_core", "NO_MATCH"), "NO_MATCH")
        if core_label in {"NO_MATCH", "BROAD_HPO_ONLY", "GENE_NOT_IN_HPO_DB", "NO_PATIENT_HPO", "NO_PATIENT_OR_GENE_HPO"}:
            return core_label
        e = int(r["n_exact_hpo_matches"])
        d = int(r["n_hpo_direct_hierarchy_matches"])
        s = int(r["n_hpo_shared_ancestor_matches"])
        sim = int(r["n_similar_term_matches"])
        sysn = int(r["n_same_system_matches"])
        cov = float(r["coverage_fraction"])
        mean = float(r["mean_used_match_score"])
        if e >= 2 and cov >= t.get("high_coverage", 0.15) and mean >= t.get("high_mean_match", 0.20):
            return "HIGH"
        if e >= 1 and (d + s) >= 1 and cov >= t.get("high_hierarchy_coverage", 0.15) and mean >= t.get("high_hierarchy_mean_match", 0.15):
            return "HIGH_HIERARCHY"
        if e >= 1 and mean >= t.get("moderate_high_mean_match", 0.10):
            return "MODERATE_HIGH"
        if d >= 3 and cov >= 0.25 and mean >= 0.10:
            return "MODERATE_HIGH_HIERARCHY_ONLY"
        if d >= 1 or s >= 2:
            return "MODERATE"
        if sim >= 1:
            return "LOW_SIMILAR_TERM"
        if sysn >= 2:
            return "LOW_ORGAN_SYSTEM_MATCH"
        return "LOW"

    out["priority_label"] = out.apply(label, axis=1)
    return out


def prune_patient_terms_df(patient_hpo, ancestor_lookup):
    rows = []
    for pid, sub in patient_hpo.groupby("patient_id"):
        pruned, _ = core.prune_redundant_patient_hpo_terms(sub, ancestor_lookup)
        rows.append(pruned)
    return pd.concat(rows, ignore_index=True) if rows else patient_hpo.copy()


def patient_pair_similarity(patient_hpo, gene_hpo, parents, names):
    ancestor_lookup = core.make_ancestor_distance_lookup(parents)
    depth = core.make_term_depth_lookup(ancestor_lookup)
    ic = core.build_hpo_information_content(gene_hpo, ancestor_lookup)
    ph = prune_patient_terms_df(patient_hpo, ancestor_lookup)
    by = {pid: sub for pid, sub in ph.groupby("patient_id")}

    def term_score(a, b):
        rel = core.classify_relaxed_match(
            patient_term=a.get("patient_hpo_term", "."),
            gene_term=b.get("patient_hpo_term", "."),
            patient_hpo_id=a["patient_hpo_id"],
            gene_hpo_id=b["patient_hpo_id"],
            ancestor_distances=ancestor_lookup,
            term_depth=depth,
            hpo_names=names,
        )
        w = max(float(rel.get("relationship_weight", 0)), 0)
        if w <= 0:
            return 0.0
        sw, _ = core.hpo_information_content_weight(
            rel, a["patient_hpo_id"], b["patient_hpo_id"], ic
        )
        return w * sw

    def directional(A, B):
        if A.empty or B.empty:
            return 0.0
        vals = []
        b_rows = [r for _, r in B.iterrows()]
        for _, a in A.iterrows():
            vals.append(max([term_score(a, b) for b in b_rows], default=0.0))
        return float(np.mean(vals)) if vals else 0.0

    rows = []
    pids = sorted(by, key=str)
    for i, a in enumerate(pids):
        for b in pids[i + 1:]:
            A, B = by[a], by[b]
            sab = directional(A, B)
            sba = directional(B, A)
            exact = sorted(set(A["patient_hpo_id"]) & set(B["patient_hpo_id"]))
            rows.append({
                "patient_a": a, "patient_b": b,
                "hpo_similarity_bma": (sab + sba) / 2,
                "a_to_b": sab, "b_to_a": sba,
                "n_exact_shared_hpo": len(exact),
                "exact_shared_hpo_ids": ";".join(exact) if exact else ".",
            })
    return pd.DataFrame(rows), ph, ancestor_lookup


def connected_components(pairs: pd.DataFrame, threshold: float):
    graph = defaultdict(set)
    for r in pairs.itertuples():
        if r.hpo_similarity_bma >= threshold:
            a, b = str(r.patient_a), str(r.patient_b)
            graph[a].add(b); graph[b].add(a)
    seen = set(); groups = []
    for start in sorted(graph):
        if start in seen:
            continue
        q = deque([start]); seen.add(start); comp = []
        while q:
            x = q.popleft(); comp.append(x)
            for y in graph[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        if len(comp) >= 2:
            groups.append(sorted(comp))
    return groups


def build_phenotype_sv_panels(final_merged, patient_hpo, gene_hpo, hpo_obo, cfg, outdir):
    parents, names = core.load_hpo_obo_graph(hpo_obo)
    pairs, pruned, ancestor_lookup = patient_pair_similarity(patient_hpo, gene_hpo, parents, names)
    threshold = float(cfg.get("similarity_threshold", 0.35))
    pairs["similar_enough_for_panel"] = pairs["hpo_similarity_bma"] >= threshold
    write_tsv(pairs, outdir / "20_patient_hpo_similarity_pairs.tsv")

                       
    exact_rows = []
    for hid, sub in pruned.groupby("patient_hpo_id"):
        patients = sorted(sub["patient_id"].astype(str).unique())
        if len(patients) < 2:
            continue
        term = clean(sub["patient_hpo_term"].iloc[0], names.get(hid, "."))
        sv = final_merged[final_merged["patient_id"].astype(str).isin(patients)].copy()
        if sv.empty:
            continue
        for (event, gene), g in sv.groupby(["_event_key_v4", "Gene_name"], dropna=False):
            carriers = sorted(g["patient_id"].astype(str).unique())
            exact_rows.append({
                "panel_type": "exact_shared_HPO", "panel_id": hid,
                "panel_hpo_term": term, "panel_patients": ";".join(patients),
                "panel_patient_n": len(patients), "sv_uid": event, "Gene_name": gene,
                "SV_type": clean(g["raw_svtype"].iloc[0], "."),
                "region_class": clean(g["region_class"].iloc[0], "."),
                "patients_with_sv": ";".join(carriers), "n_patients_with_sv": len(carriers),
                "panel_sv_fraction": len(carriers) / len(patients),
                "rarity_class": clean(g["RARITY_CLASS_V4"].iloc[0], "."),
                "technical_tiers": ";".join(sorted(set(g["EVENT_TECHNICAL_TIER_V4"].astype(str)))),
                "max_hpo_score": pd.to_numeric(g["final_patient_hpo_score"], errors="coerce").max(),
            })
    exact_panel = pd.DataFrame(exact_rows)
    write_tsv(exact_panel, outdir / "21_exact_shared_hpo_sv_panel.tsv")

    groups = connected_components(pairs, threshold)
    group_summary = []
    similar_rows = []
    for i, patients in enumerate(groups, start=1):
        gid = f"HPO_SIM_GROUP_{i:03d}"
        group_pairs = pairs[
            pairs["patient_a"].astype(str).isin(patients) & pairs["patient_b"].astype(str).isin(patients)
        ]
        group_summary.append({
            "panel_id": gid, "patients": ";".join(patients), "patient_n": len(patients),
            "mean_pair_similarity": group_pairs["hpo_similarity_bma"].mean() if not group_pairs.empty else np.nan,
            "min_pair_similarity": group_pairs["hpo_similarity_bma"].min() if not group_pairs.empty else np.nan,
        })
        sv = final_merged[final_merged["patient_id"].astype(str).isin(patients)].copy()
        for (event, gene), g in sv.groupby(["_event_key_v4", "Gene_name"], dropna=False):
            carriers = sorted(g["patient_id"].astype(str).unique())
            similar_rows.append({
                "panel_type": "ontology_similar_patients", "panel_id": gid,
                "panel_patients": ";".join(patients), "panel_patient_n": len(patients),
                "sv_uid": event, "Gene_name": gene,
                "SV_type": clean(g["raw_svtype"].iloc[0], "."),
                "region_class": clean(g["region_class"].iloc[0], "."),
                "patients_with_sv": ";".join(carriers), "n_patients_with_sv": len(carriers),
                "panel_sv_fraction": len(carriers) / len(patients),
                "rarity_class": clean(g["RARITY_CLASS_V4"].iloc[0], "."),
                "max_hpo_score": pd.to_numeric(g["final_patient_hpo_score"], errors="coerce").max(),
            })
    group_df = pd.DataFrame(group_summary)
    similar_panel = pd.DataFrame(similar_rows)
    write_tsv(group_df, outdir / "22_similar_hpo_patient_groups.tsv")
    write_tsv(similar_panel, outdir / "23_similar_hpo_group_sv_panel.tsv")

                                                                                   
    if not similar_panel.empty:
        recurrent = similar_panel[similar_panel["n_patients_with_sv"] >= 2].copy()
    else:
        recurrent = similar_panel.copy()
    write_tsv(recurrent, outdir / "24_recurrent_sv_within_similar_hpo_groups.tsv")
    return pairs, exact_panel, group_df, similar_panel, recurrent


def split_region_outputs(final_merged, outdir):
                                                                          
                                                                       
    classes = ["exonic", "intronic", "transcript_boundary", "mixed_spanning", "intergenic", "other_region"]
    summary = []
    for cls in classes:
        sub = final_merged[final_merged["region_class"] == cls].copy()
        write_tsv(sub, outdir / cls / f"{cls}.all.tsv")
        write_tsv(sub[sub["is_rare_validated"]], outdir / cls / f"{cls}.rare.tsv")
        write_tsv(sub[sub["is_recurrent_validated"]], outdir / cls / f"{cls}.recurrent.tsv")
        summary.append({
            "region_class": cls, "sv_gene_rows": len(sub),
            "unique_svs": sub["_event_key_v4"].nunique() if not sub.empty else 0,
            "unique_genes": sub["Gene_name"].nunique() if not sub.empty else 0,
            "unique_patients": sub["patient_id"].nunique() if not sub.empty else 0,
        })
    summary = pd.DataFrame(summary)
    write_tsv(summary, outdir / "region_class_summary.tsv")
    return summary


def build_core_args(carrier_tsv, patient_hpo_tsv, gene_hpo_tsv, sample_map, hpo_obo, core_out, cfg):
    return SimpleNamespace(
        sv_tsv=str(carrier_tsv), patient_hpo_json=None, patient_hpo_tsv=str(patient_hpo_tsv),
        gene_hpo_json=None, gene_hpo_tsv=str(gene_hpo_tsv), hpo_obo=str(hpo_obo),
        disable_hierarchy=False,
        min_patient_similarity=float(cfg.get("min_patient_similarity", 0.2)),
        min_gene_similarity=float(cfg.get("min_gene_similarity", 0.5)),
        include_nonbest_hpo_candidates=bool(cfg.get("include_nonbest_hpo_candidates", False)),
        sv_sample_col="sample_base", sv_gene_col="Gene_name",
        patient_id_col="patient_id", patient_hpo_id_col="hpo_id", patient_hpo_term_col="hpo_term",
        patient_similarity_col="similarity", gene_hpo_gene_col="Gene_name",
        gene_hpo_id_col="hpo_id", gene_hpo_term_col="hpo_term", gene_similarity_col="similarity",
        sample_map=str(sample_map), map_sample_col="sample_base", map_patient_col="patient_id",
        patient=None, hpo_outdir=str(core_out), no_plots=True, plot_top_n=int(cfg.get("plot_top_n", 30)),
    )


def run(config_path: Path):
    cfg = load_config(config_path)
    config_dir = config_path.resolve().parent
    paths = cfg.setdefault("paths", {})
    metadata_path = resolve_path(paths.get("sample_metadata"), config_dir, required=True)
    gene_hpo_tsv = resolve_path(paths.get("gene_hpo_tsv"), config_dir, required=True)
    hpo_obo = resolve_path(paths.get("hpo_obo"), config_dir, required=True)
    output_dir = resolve_path(paths.get("output_dir", "results_v6"), config_dir, required=False)
    output_dir = mkdir(output_dir)

    input_cfg = cfg.get("input", {})
    input_cfg = dict(input_cfg)
    input_cfg["path"] = str(resolve_path(input_cfg.get("path"), config_dir, required=True))

    annotation_cfg = dict(cfg.get("split_annotations", {}))
    split_aware = bool(annotation_cfg.get("enabled", False))
    annotation_master_path = None
    if split_aware:
        annotation_master_path = resolve_path(
            annotation_cfg.get("full_split_path"), config_dir, required=True
        )

    qc_dir = mkdir(output_dir / "00_input_qc")
    core_out = mkdir(output_dir / "01_hpo_core")
    final_dir = mkdir(output_dir / "02_final_tables")
    region_dir = mkdir(output_dir / "03_region_splits")
    panel_dir = mkdir(output_dir / "04_phenotype_panels")
    group_dir = mkdir(output_dir / "05_hierarchy_grouping")
    hierarchy_gene_dir = mkdir(output_dir / "05b_hierarchy_gene_recurrence")
    integrated_dir = mkdir(output_dir / "06_integrated_analysis")
    stratified_dir = mkdir(output_dir / "07_stratified_summaries")
    genomic_dir = mkdir(output_dir / "08_genomic_stratification")
    plots_dir = mkdir(output_dir / "plots")

    metadata = validate_metadata(metadata_path)
    write_tsv(metadata, qc_dir / "sample_metadata.normalized.tsv")
    sample_map = qc_dir / "sample_to_patient_map.tsv"
    write_tsv(metadata[["sample_base", "patient_id"]], sample_map)

    carriers = prepare_carriers(input_cfg, metadata)
    technical_cfg = dict(cfg.get("technical_qc", {}))
    technical_cfg["_metadata_cohort_n"] = int(metadata["sample_base"].nunique())
    carriers, cohort_n = add_event_technical_metrics(carriers, technical_cfg)
                                                                    
    carriers["EVENT_TECHNICAL_TIER_V5"] = carriers["EVENT_TECHNICAL_TIER_V4"]
    carriers["TECHNICAL_KEEP_V5"] = carriers["TECHNICAL_KEEP_V4"]
    carriers["TECHNICAL_FILTER_REASON_V5"] = carriers["TECHNICAL_FILTER_REASON_V4"]
    rare_af = float(cfg.get("rarity", {}).get("rare_carrier_af_max", 0.10))
    carriers = add_validated_recurrence(carriers, cohort_n, rare_af=rare_af)
    carriers["RARITY_CLASS_V5"] = carriers["RARITY_CLASS_V4"]

                                                                           
                                                                              
    carriers, locus_event_summary, locus_summary = svl.annotate_locus_and_effective_rarity(
        carriers, cohort_n=cohort_n, cfg=cfg.get("locus_normalization", {}),
        rare_af_max=rare_af,
    )
    write_tsv(locus_event_summary, qc_dir / "locus_event_effective_rarity_v5p3.tsv")
    write_tsv(locus_summary, qc_dir / "locus_normalization_summary_v5p3.tsv")
    write_tsv(carriers, qc_dir / "all_carrier_observations_with_technical_qc.tsv")

                                                                            
    qc_summary_rows = []
    for col in [
        "EVENT_TECHNICAL_TIER_V4", "TECHNICAL_EVIDENCE_MODE_V6",
        "TECHNICAL_QC_POLICY_EFFECTIVE_V6", "ANALYSIS_RETENTION_MODE_V6",
        "TECHNICAL_FILTER_REASON_V4", "RECURRENCE_EVIDENCE_MODE_V6",
    ]:
        if col in carriers.columns:
            for value, n in carriers[col].astype(str).value_counts(dropna=False).items():
                qc_summary_rows.append({"metric": col, "value": value, "carrier_rows": int(n)})
    qc_summary = pd.DataFrame(qc_summary_rows)
    write_tsv(qc_summary, qc_dir / "technical_qc_summary_v6.tsv")
    print("      Technical-QC tier counts:", carriers["EVENT_TECHNICAL_TIER_V4"].value_counts().to_dict())
    if "TECHNICAL_EVIDENCE_MODE_V6" in carriers.columns:
        print("      Technical-evidence modes:", carriers["TECHNICAL_EVIDENCE_MODE_V6"].value_counts().to_dict())
    if "ANALYSIS_RETENTION_MODE_V6" in carriers.columns:
        print("      Analysis-retention modes:", carriers["ANALYSIS_RETENTION_MODE_V6"].value_counts().to_dict())

    retained = carriers[carriers["TECHNICAL_KEEP_V4"]].copy()
    if retained.empty:
        reasons = carriers["TECHNICAL_FILTER_REASON_V4"].value_counts().to_dict()
        raise ValueError(
            "No SV carrier observations survived technical QC. "
            f"Filter reasons: {reasons}. See 00_input_qc/technical_qc_summary_v6.tsv."
        )
    write_tsv(retained, qc_dir / "retained_carrier_observations.tsv")
    write_tsv(carriers[~carriers["TECHNICAL_KEEP_V4"]], qc_dir / "rejected_carrier_observations.tsv")
                                                                    
                                        
                                                                    
    annotation_catalog = None
    annotation_audit = pd.DataFrame()
    core_carriers = retained.copy()

    if split_aware:
        annotation_catalog, annotation_audit = spa.build_full_split_catalog(
            annotation_path=annotation_master_path,
            confirmation_path=Path(input_cfg["path"]),
            event_id_col=annotation_cfg.get("event_id_col", "AnnotSV_ID"),
        )
        write_tsv(annotation_audit, qc_dir / "full_split_annotation_audit.tsv")
        write_tsv(
            annotation_catalog,
            qc_dir / "full_split_annotation_master_with_confirmation.tsv",
        )

        selected_annotations = spa.select_gene_analysis_annotations(
            annotation_catalog,
            event_id_col=annotation_cfg.get("event_id_col", "AnnotSV_ID"),
            prefer_split_when_available=bool(
                annotation_cfg.get("prefer_split_when_available", True)
            ),
        )
        write_tsv(
            selected_annotations,
            qc_dir / "full_split_annotations_selected_for_hpo.tsv",
        )

        annotation_carriers = carriers_from_wide_df(selected_annotations, metadata)

                                                                          
                                                                              
                                                                              
        retained_keys = retained[["sample_base", "_event_key_v4"]].drop_duplicates()
        before = len(annotation_carriers)
        annotation_carriers = annotation_carriers.merge(
            retained_keys.assign(_technical_retained_match=True),
            on=["sample_base", "_event_key_v4"],
            how="left",
            validate="many_to_one",
        )
                                                                               
                                                                                
                                                                               
                                                                             
                                                                 
        retained_mask = (
            annotation_carriers["_technical_retained_match"]
            .eq(True)
            .fillna(False)
            .astype(bool)
        )
        unmatched = annotation_carriers.loc[~retained_mask].copy()
        if not unmatched.empty:
            write_tsv(unmatched, qc_dir / "split_annotation_carriers_not_retained.tsv")
        core_carriers = (
            annotation_carriers.loc[retained_mask]
            .drop(columns=["_technical_retained_match"])
            .copy()
        )
        if core_carriers.empty:
            raise ValueError(
                "Split-aware annotation restoration produced no technically retained "
                "carrier annotations. Check AnnotSV_ID/sv_uid consistency between files."
            )
        write_tsv(
            core_carriers,
            qc_dir / "retained_carrier_annotations_splitaware.tsv",
        )
        pd.DataFrame([
            {"metric": "selected_annotation_carrier_rows_before_technical_filter", "value": before},
            {"metric": "selected_annotation_carrier_rows_retained", "value": len(core_carriers)},
            {"metric": "selected_annotation_carrier_rows_unmatched_or_rejected", "value": len(unmatched)},
            {"metric": "selected_annotation_modes", "value": ";".join(sorted(set(core_carriers.get("Annotation_mode", pd.Series(dtype=str)).astype(str))))},
        ]).to_csv(qc_dir / "split_aware_carrier_summary.tsv", sep="\t", index=False)

                                                                         
                                                                               
                                                  
    core_input = core_carriers.drop(columns=["patient_id"], errors="ignore").copy()
    core_input_path = qc_dir / "retained_carrier_observations.for_hpo_core.tsv"
    write_tsv(core_input, core_input_path)

    patient_hpo_path = prepare_patient_hpo(cfg, config_dir, metadata, hpo_obo, qc_dir)

    core_args = build_core_args(
        core_input_path, patient_hpo_path, gene_hpo_tsv,
        sample_map, hpo_obo, core_out, cfg.get("hpo", {}),
    )
    core.run_hpo_analysis(core_args)

    ranked = read_tsv(core_out / "05_patient_gene_hpo_ranked.tsv")
    merged = read_tsv(core_out / "06_sv_gene_patient_hpo_ranked_merged.tsv")
    patient_hpo = read_tsv(core_out / "02_patient_hpo.normalized.tsv")
    gene_hpo = read_tsv(core_out / "03_gene_hpo.normalized.tsv")
                                                                                 
    for frame in (ranked, merged, patient_hpo):
        if "patient_id" in frame.columns:
            frame["patient_id"] = frame["patient_id"].astype(str).str.replace(r"\.0$", "", regex=True)
    metadata["patient_id"] = metadata["patient_id"].astype(str).str.replace(r"\.0$", "", regex=True)

                                                                    
                                                                      
                                                                    
                                                                                 
                                                                               
                                                                            
    hierarchy_cfg = dict(cfg.get("phenotype_hierarchy", {}))
    hierarchy_cfg.setdefault("dpi", int(cfg.get("plots", {}).get("dpi", 300)))
    grouping_mode = str(hierarchy_cfg.get("mode", "")).strip().lower()
    if grouping_mode != "precomputed_bundle":
        raise ValueError(
            "This extracted pipeline only accepts phenotype_hierarchy.mode=precomputed_bundle; "
            "patient clustering/group discovery has been removed."
        )
    print("      Using authoritative PRECOMPUTED HPO clustering bundle; clustering is NOT recomputed")
    group_summary, group_membership, group_definitions, group_hpo_long, hierarchy_pairs, cluster_summary, hierarchy_enrichment = ph_precomputed.load_precomputed_hpo_grouping(
        patient_hpo=patient_hpo, metadata=metadata, outdir=group_dir, cfg=hierarchy_cfg,
    )
    write_tsv(group_summary, group_dir / "30_patient_hierarchy_summary_v6p2.tsv")
    write_tsv(group_membership, group_dir / "31_patient_phenotype_system_membership_v6p2.tsv")
    write_tsv(group_definitions, group_dir / "32_v6p2_grouping_definitions.tsv")
    write_tsv(group_hpo_long, group_dir / "33_phenotype_system_hpo_terms_v6p2.tsv")

    ranked = apply_v4_priority(ranked, cfg.get("hpo", {}))
                                                                        
    replacement = ranked[["patient_id", "Gene_name", "priority_label", "priority_label_core", "mean_used_match_score"]].copy()
    merged = merged.drop(columns=[c for c in ["priority_label", "priority_label_core", "mean_used_match_score"] if c in merged.columns], errors="ignore")
    merged = merged.merge(replacement, on=["patient_id", "Gene_name"], how="left")

                                                                            
    v4_cols = [
        "sample_base", "_event_key_v4", "EVENT_TECHNICAL_TIER_V4", "CARRIER_BAM_PASS",
        "TECHNICAL_KEEP_V4", "TECHNICAL_FILTER_REASON_V4", "validated_carriers_n",
        "validated_carrier_af", "is_recurrent_validated", "is_rare_validated", "RARITY_CLASS_V4",
        "bam_any_ratio", "bam_confirm_ratio", "bam_strong_ratio", "unsupported_callers_n",
        "bp_stability_informative", "carrier_validation_mode",
        "SV_LOCUS_ID_V5P3", "event_gt_carriers_n_v5p3", "event_gt_carrier_af_v5p3",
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
    v4_cols = [c for c in v4_cols if c in retained.columns]
    join = retained[v4_cols].drop_duplicates(["sample_base", "_event_key_v4"])
                                                                                
                                                                   
    if "_event_key_v4" not in merged.columns:
        raise ValueError("Core output lost _event_key_v4; cannot merge technical QC")
    replace_cols = [c for c in v4_cols if c not in {"sample_base", "_event_key_v4"} and c in merged.columns]
    merged = merged.drop(columns=replace_cols, errors="ignore")
    if "sample_base" in merged.columns:
        merged = merged.drop(columns=["sample_base"], errors="ignore")
    merged = merged.merge(join, left_on=["sample_id", "_event_key_v4"], right_on=["sample_base", "_event_key_v4"], how="left")
                                                                           
                                                                          
                                                             
    merged = merged.copy()
    merged["region_class"] = merged.apply(classify_region, axis=1)

                                                                          
    meta_by_patient = metadata[["patient_id", "Gender", "Age_at_Presentation_days", "Nationality", "Ancestry", "Clinical_Presentation"]].copy()
    for frame_name, frame in [("ranked", ranked), ("merged", merged)]:
        for c in ["Gender", "Age_at_Presentation_days", "Nationality", "Ancestry", "Clinical_Presentation"]:
            if c in frame.columns:
                frame.drop(columns=[c], inplace=True)
        if frame_name == "ranked":
            ranked = frame.merge(meta_by_patient, on="patient_id", how="left", validate="many_to_one")
        else:
            merged = frame.merge(meta_by_patient, on="patient_id", how="left", validate="many_to_one")

                                                                           
                                                                  
    transcript_merged = merged.copy()
    write_tsv(
        transcript_merged,
        final_dir / "sv_transcript_patient_hpo_pre_gene_collapse_v6p2.tsv",
    )
    merged = spa.collapse_transcripts_to_gene_level(transcript_merged)
    write_tsv(
        merged,
        final_dir / "sv_gene_patient_hpo_gene_collapsed_pre_recurrence_v6p2.tsv",
    )

                                                                               
    ranked = phv6p2.merge_hierarchy_summary(ranked, group_summary)
    merged = phv6p2.merge_hierarchy_summary(merged, group_summary)

                                                                    
                                                           
                                                                    
                                                                          
                                                                                
                                                                                
                                                                                  
    rare_af_max = float(cfg.get("rarity", {}).get("rare_carrier_af_max", 0.10))
    hgr_cfg = dict(cfg.get("hierarchy_gene_learning", {}))
    for k, v in cfg.get("plots", {}).items():
        hgr_cfg.setdefault(k, v)
    merged, group_gene_summary, hierarchy_recurrent_genes, global_gene_recurrence, hierarchy_top_tables, hierarchy_consensus_hpo, hierarchy_gene_plot_manifest = hgr6p2.analyze_hierarchy_gene_recurrence(
        merged=merged, patient_summary=group_summary, pair_df=hierarchy_pairs,
        patient_hpo=patient_hpo, gene_hpo=gene_hpo, hpo_obo=hpo_obo,
        outdir=hierarchy_gene_dir, cfg=hgr_cfg,
    )
    write_tsv(group_gene_summary, hierarchy_gene_dir / "01_hierarchy_group_gene_focus.tsv")
    write_tsv(hierarchy_recurrent_genes, hierarchy_gene_dir / "02_hierarchy_recurrent_genes.tsv")
    write_tsv(global_gene_recurrence, hierarchy_gene_dir / "04_global_gene_recurrence.tsv")

                                                                            
                                                                              
    if "locus_complex_representation_flag_v5p3" in merged.columns:
        locus_review = merged[
            merged["locus_complex_representation_flag_v5p3"].fillna(False)
            | merged["event_bam_any_excess_warning_v5p3"].fillna(False)
        ].copy()
        write_tsv(locus_review, group_dir / "37_complex_locus_review_v6p2.tsv")

                                                                    
                                             
                                                                    
                                                                             
                                                                              
                                                                       
                                                       
    merged = phv6p2.apply_v6p2_integrated_ranking(merged, rare_af_max=rare_af_max)
    final_top_tables, final_recurrence_table, final_hierarchy_gene_plot_manifest = hgr6p2.export_final_ranked_top_genes(
        merged, hierarchy_gene_dir / "final_ranked_top_genes", hgr_cfg
    )
    ranked = ranked.sort_values(["patient_id", "final_patient_hpo_score", "Gene_name"], ascending=[True, False, True])
    ranked["hpo_rank_within_patient_v5"] = ranked.groupby("patient_id").cumcount() + 1

    write_tsv(ranked, final_dir / "patient_gene_hpo_ranked_v6p2.tsv")
    write_tsv(merged, final_dir / "sv_gene_patient_hpo_final_v6p2.tsv")
    write_tsv(ranked, final_dir / "patient_gene_hpo_ranked_v6.tsv")
    write_tsv(merged, final_dir / "sv_gene_patient_hpo_final_v6.tsv")
                                                                      
    write_tsv(ranked, final_dir / "patient_gene_hpo_ranked_v5p3.tsv")
    write_tsv(merged, final_dir / "sv_gene_patient_hpo_final_v5p3.tsv")

    write_tsv(merged, integrated_dir / "40_all_integrated_ranked_candidates.tsv")

                                                                                  
                                                                                 
                                                               
    transcript_keys = [c for c in ["patient_id", "sample_id", "_event_key_v4", "Gene_name"] if c in transcript_merged.columns and c in merged.columns]
    derived_cols = [c for c in merged.columns if c not in transcript_merged.columns]
    derived_cols = [c for c in derived_cols if c not in transcript_keys]
    transcript_rank_join = merged[transcript_keys + derived_cols].drop_duplicates(transcript_keys)
    transcript_final = transcript_merged.merge(
        transcript_rank_join, on=transcript_keys, how="left", validate="many_to_one"
    )
    write_tsv(
        transcript_final,
        final_dir / "sv_transcript_patient_hpo_final_splitaware_v6p2.tsv",
    )

                                                                              
                                                                         
    top20_causal = merged[
        merged["causal_rank_within_patient_v6p2"].notna()
        & merged["causal_rank_within_patient_v6p2"].le(20)
    ].copy()
    write_tsv(top20_causal, integrated_dir / "41_top20_per_patient.tsv")
    write_tsv(top20_causal, integrated_dir / "41_top20_rare_causal_per_patient.tsv")

                                                                               
                                              
    top20_gene_biology = (
        merged.sort_values(
            ["patient_id", "gene_biology_rank_within_patient_v6p2"],
            kind="stable",
        ).groupby("patient_id", group_keys=False).head(20)
    )
    write_tsv(top20_gene_biology, integrated_dir / "42_top20_gene_biology_per_patient.tsv")

                                                                   
    common_background = merged.loc[~merged["causal_rarity_eligible_v6p2"].eq(True).fillna(False).astype(bool)].copy()
    common_top20 = common_background.groupby("patient_id", group_keys=False).head(20)
    write_tsv(common_top20, integrated_dir / "43_common_or_complex_background_top20_per_patient.tsv")
    write_tsv(common_top20, integrated_dir / "43_common_background_top20_per_patient.tsv")
    if "locus_complex_representation_flag_v5p3" in merged.columns:
        locus_rank_review = merged.loc[merged["locus_complex_representation_flag_v5p3"].eq(True).fillna(False).astype(bool)].copy()
        write_tsv(locus_rank_review, integrated_dir / "44_normalized_locus_review_v6p2.tsv")
    stratifiers = cfg.get("plots", {}).get("stratify_by", ["hierarchy_group", "primary_system", "Ancestry", "Nationality"])
    level_summary = phv6p2.build_stratified_level_summary(merged, ranked, group_summary, stratifiers=stratifiers)
    write_tsv(level_summary, stratified_dir / "50_stratified_level_summary_v6p2.tsv")
    for st in stratifiers:
        if st in group_summary.columns and st != "primary_system" and "primary_system" in group_summary.columns:
            ct = pd.crosstab(group_summary["primary_system"], group_summary[st])
            write_tsv(ct.reset_index(), stratified_dir / f"51_primary_system_by_{st}.tsv")
    write_tsv(merged[merged["causal_rarity_eligible_v6p2"].eq(True).fillna(False).astype(bool)], final_dir / "rare_sv_candidates_v6p2.tsv")
    write_tsv(merged[merged["causal_rarity_eligible_v6p2"].eq(True).fillna(False).astype(bool)], final_dir / "rare_sv_candidates_v5p3_compat.tsv")
    write_tsv(merged[merged["is_recurrent_validated"]], final_dir / "recurrent_sv_candidates_v6p2.tsv")
    rare_recurrent = merged[merged["causal_rarity_eligible_v6p2"].eq(True).fillna(False).astype(bool) & merged["is_recurrent_validated"].eq(True).fillna(False).astype(bool)]
    write_tsv(rare_recurrent, final_dir / "rare_recurrent_sv_candidates_v6p2.tsv")

    region_summary = split_region_outputs(merged, region_dir)
    panels = build_phenotype_sv_panels(
        merged, patient_hpo, gene_hpo, hpo_obo,
        cfg.get("phenotype_panels", {}), panel_dir,
    )

    genomic_manifest = pd.DataFrame()
    if bool(cfg.get("genomic_analysis", {}).get("enabled", True)):
        genomic_cfg = dict(cfg.get("genomic_analysis", {}))
                                                                       
        for k, v in cfg.get("plots", {}).items():
            genomic_cfg.setdefault(k, v)
        genomic_manifest = generate_genomic_stratification(
            merged=merged,
            group_membership=group_membership,
            outdir=genomic_dir,
            cfg=genomic_cfg,
        )

    plot_manifest = generate_plot_suite(
        merged=merged, ranked=ranked, metadata=metadata, patient_hpo=patient_hpo,
        phenotype_pairs=hierarchy_pairs, exact_panel=panels[1], similar_panel=panels[3],
        region_summary=region_summary, group_summary=group_summary,
        group_membership=group_membership, group_hpo_long=group_hpo_long,
        outdir=plots_dir, plot_cfg=cfg.get("plots", {}),
        top_n=int(cfg.get("plots", {}).get("top_n", 30)),
    )
    write_tsv(plot_manifest, plots_dir / "plot_manifest.tsv")

    summary = pd.DataFrame([
        {"metric": "pipeline_version", "value": VERSION},
        {"metric": "cohort_n", "value": cohort_n},
        {"metric": "input_carrier_rows", "value": len(carriers)},
        {"metric": "retained_carrier_rows", "value": len(retained)},
        {"metric": "retained_unique_svs", "value": retained["_event_key_v4"].nunique()},
        {"metric": "represented_sv_types", "value": ";".join(sorted(set(retained["raw_svtype"].astype(str))))},
        {"metric": "final_sv_gene_rows", "value": len(merged)},
        {"metric": "final_unique_genes", "value": merged["Gene_name"].nunique()},
        {"metric": "effective_rare_sv_gene_rows_v6p2", "value": int(merged["causal_rarity_eligible_v6p2"].sum())},
        {"metric": "gt_rare_sv_gene_rows_legacy", "value": int(merged["is_rare_validated"].sum())},
        {"metric": "normalized_sv_loci_v5p3", "value": int(merged["SV_LOCUS_ID_V5P3"].nunique()) if "SV_LOCUS_ID_V5P3" in merged.columns else 0},
        {"metric": "complex_multi_rep_loci_rows_v5p3", "value": int(merged.get("locus_complex_representation_flag_v5p3", pd.Series(False,index=merged.index)).fillna(False).sum())},
        {"metric": "recurrent_sv_gene_rows", "value": int(merged["is_recurrent_validated"].sum())},
        {"metric": "ancestry_available", "value": bool(metadata["Ancestry"].astype(str).str.strip().ne("").any())},
        {"metric": "raw_clinical_available", "value": bool(metadata["Clinical_Presentation"].astype(str).str.strip().ne("").any())},
                {"metric": "hierarchy_similarity_pairs", "value": len(hierarchy_pairs)},
        {"metric": "hierarchy_primary_systems", "value": group_summary["primary_system"].nunique() if "primary_system" in group_summary.columns else 0},
        {"metric": "hierarchy_groups", "value": group_summary["hierarchy_group"].nunique() if "hierarchy_group" in group_summary.columns else 0},
        {"metric": "best_hierarchy_silhouette", "value": float(pd.to_numeric(group_summary.get("best_silhouette"), errors="coerce").dropna().iloc[0]) if "best_silhouette" in group_summary.columns and pd.to_numeric(group_summary["best_silhouette"], errors="coerce").notna().any() else np.nan},
        {"metric": "hierarchy_recurrent_gene_focus_enabled", "value": True},
        {"metric": "hierarchy_recurrent_genes", "value": len(hierarchy_recurrent_genes)},
        {"metric": "hierarchy_group_gene_models", "value": len(group_gene_summary)},
        {"metric": "final_hierarchy_top_gene_plots", "value": len(final_hierarchy_gene_plot_manifest)},
        {"metric": "split_aware_enabled", "value": split_aware},
        {"metric": "split_annotation_rows_in_catalog", "value": int(annotation_catalog["Annotation_mode"].eq("split").sum()) if annotation_catalog is not None and "Annotation_mode" in annotation_catalog.columns else 0},
        {"metric": "full_annotation_rows_in_catalog", "value": int(annotation_catalog["Annotation_mode"].eq("full").sum()) if annotation_catalog is not None and "Annotation_mode" in annotation_catalog.columns else 0},
        {"metric": "transcript_level_rows_preserved", "value": len(transcript_final)},
        {"metric": "gene_level_rows_after_transcript_collapse", "value": len(merged)},
        {"metric": "genomic_stratification_plots", "value": len(genomic_manifest)},
        {"metric": "hierarchy_gene_peer_supported_rows_v6p2", "value": int((pd.to_numeric(merged.get("hierarchy_gene_peer_n_v6p2", 0), errors="coerce").fillna(0) > 0).sum())},
        {"metric": "max_hierarchy_gene_focus_score_v6p2", "value": float(pd.to_numeric(merged.get("hierarchy_group_gene_focus_score_v6p2", 0), errors="coerce").fillna(0).max())},
    ])
    write_tsv(summary, output_dir / "RUN_SUMMARY_V6P2.tsv")
    write_tsv(summary, output_dir / "RUN_SUMMARY_V5P3_COMPAT.tsv")

    print("\nSV + HPO Standalone v6p2 completed")
    print(f"Output: {output_dir}")
    print(f"Carrier observations: {len(carriers):,} -> retained {len(retained):,}")
    print(f"Final SV-gene rows: {len(merged):,}")
    if split_aware:
        print(f"Preserved split/transcript rows: {len(transcript_final):,}")
    print(f"SV types: {', '.join(sorted(set(retained['raw_svtype'].astype(str))))}")
    print(f"Plots: {len(plot_manifest):,}")


def main():
    ap = argparse.ArgumentParser(description="Standalone all-SV HPO prioritization pipeline v6")
    ap.add_argument("--config", required=True, help="JSON config file")
    args = ap.parse_args()
    run(Path(args.config))


if __name__ == "__main__":
    main()
