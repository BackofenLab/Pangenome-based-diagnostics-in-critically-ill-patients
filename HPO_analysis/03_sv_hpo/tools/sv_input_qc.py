                      
"""QC for the deduplicated, GT-corrected, HPRC-filtered SV + BAM-QC table."""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def clean(x, default=""):
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def split_set(x):
    s = clean(x)
    if not s:
        return set()
    return {z.strip() for z in re.split(r"[,;|]+", s) if z.strip()}


def as_bool(x):
    return clean(x).lower() in {"true", "1", "yes", "y", "t"}


def extract_gt(value, fmt="GT"):
    v = clean(value, ".")
    f = clean(fmt, "GT")
    if ":" not in v:
        return v
    vals = v.split(":")
    keys = f.split(":")
    try:
        i = keys.index("GT")
    except ValueError:
        i = 0
    return vals[i] if i < len(vals) else "."


def classify_gt(gt):
    g = clean(gt, ".")
    alleles = re.split(r"[|/]", g)
    nums = []
    has_missing = False
    for a in alleles:
        if a in {"", "."}:
            has_missing = True
            continue
        try:
            nums.append(int(a))
        except Exception:
            return "UNKNOWN"
    has_alt = any(a > 0 for a in nums)
    if has_alt:
        return "PARTIAL_ALT" if has_missing else "STRICT_ALT"
    if has_missing:
        return "UNKNOWN"
    if nums and all(a == 0 for a in nums):
        return "REF"
    return "UNKNOWN"


def nearly(a, b, tol=1e-8):
    try:
        a, b = float(a), float(b)
        return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol
    except Exception:
        return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sv", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--fail-on-error", action="store_true")
    args = ap.parse_args()

    sv = Path(args.sv)
    mdp = Path(args.metadata)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    md = pd.read_csv(mdp, sep="\t", dtype=str, low_memory=False)
    if not {"sample_base", "patient_id"}.issubset(md.columns):
        raise KeyError("sample metadata requires sample_base and patient_id")
    samples = md["sample_base"].astype(str).tolist()

    header = pd.read_csv(sv, sep="\t", nrows=0).columns.tolist()
    genotype_samples = [s for s in samples if s in header]
    missing_samples = [s for s in samples if s not in header]

    core_cols = [
        "AnnotSV_ID", "sv_uid", "SV_chrom", "SV_start", "SV_end", "SV_length", "SV_type", "ALT",
        "Annotation_mode", "Gene_name", "Tx", "Intersect_start", "Intersect_end", "FORMAT",
        "Samples_ID", "Samples_ID_original", "caller_carriers", "caller_carriers_n", "caller_carrier_af",
        "GT_STRICT_ALT_CARRIERS", "GT_PARTIAL_ALT_CARRIERS", "GT_UNKNOWN_SAMPLES", "GT_REFERENCE_SAMPLES",
        "GT_CARRIER_COUNT", "GT_CALLABLE_N", "GT_CARRIER_AF", "GT_CARRIER_AF_CALLABLE",
        "GT_SAMPLES_ID_CHANGED", "caller_carrier_af_callable",
        "HPRC_MATCH_STATUS", "HPRC_EXCLUDE", "HPRC_COHORT_SPECIFIC", "HPRC_EXCLUSION_REASON",
        "SV_VALIDITY_SCORE", "ARTIFACT_RISK_SCORE", "COHORT_RARITY_COMPONENT", "DISEASE_PRIORITY_SCORE",
        "TECHNICAL_CONFIDENCE", "REVIEW_REASON", "cohort_n",
        "bam_strong_carriers_n", "bam_strong_carrier_af", "bam_moderate_or_strong_n",
        "bam_any_signal_n", "bam_any_signal_af", "bam_weak_signal_n", "bam_weak_signal_af",
    ]
    usecols = [c for c in core_cols + genotype_samples if c in header]
    df = pd.read_csv(sv, sep="\t", dtype=str, low_memory=False, usecols=usecols, keep_default_na=False)
    if "AnnotSV_ID" not in df.columns:
        raise KeyError("SV table requires AnnotSV_ID")
    if "FORMAT" not in df.columns:
        df["FORMAT"] = "GT"
    if "Annotation_mode" not in df.columns:
        df["Annotation_mode"] = "full"

    issues = []
    checks = []

    def issue(idx, code, severity, detail=""):
        r = df.loc[idx]
        issues.append({
            "row_index": int(idx), "AnnotSV_ID": clean(r.get("AnnotSV_ID")),
            "sv_uid": clean(r.get("sv_uid")), "issue_code": code,
            "severity": severity, "detail": detail,
        })

    def check(name, severity, failures, detail=""):
        checks.append({"check": name, "severity": severity, "n_fail": int(failures),
                       "status": "PASS" if int(failures) == 0 else ("ERROR" if severity == "ERROR" else "WARN"),
                       "detail": detail})

    check("metadata_samples_present_as_GT_columns", "WARN", len(missing_samples), "Phenotype-only metadata samples are allowed and excluded from SV convergence: " + ",".join(missing_samples))
    check("at_least_one_genotype_sample", "ERROR", int(len(genotype_samples) == 0), f"detected={len(genotype_samples)}")

                                 
    recomputed = []
    for idx, r in df.iterrows():
        strict, partial, ref, unknown = set(), set(), set(), set()
        for s in genotype_samples:
            cls = classify_gt(extract_gt(r.get(s, "."), r.get("FORMAT", "GT")))
            {"STRICT_ALT": strict, "PARTIAL_ALT": partial, "REF": ref, "UNKNOWN": unknown}[cls].add(s)
        carriers = strict | partial
        callable_n = len(genotype_samples) - len(unknown)
        recomputed.append((strict, partial, ref, unknown, carriers, callable_n))

        comparisons = [
            ("Samples_ID", carriers, "GT_SAMPLES_ID_MISMATCH", "ERROR"),
            ("caller_carriers", carriers, "CALLER_CARRIERS_MISMATCH", "ERROR"),
            ("GT_STRICT_ALT_CARRIERS", strict, "GT_STRICT_SET_MISMATCH", "ERROR"),
            ("GT_PARTIAL_ALT_CARRIERS", partial, "GT_PARTIAL_SET_MISMATCH", "ERROR"),
            ("GT_UNKNOWN_SAMPLES", unknown, "GT_UNKNOWN_SET_MISMATCH", "ERROR"),
            ("GT_REFERENCE_SAMPLES", ref, "GT_REFERENCE_SET_MISMATCH", "ERROR"),
        ]
        for col, expected, code, sev in comparisons:
            if col in df.columns and split_set(r.get(col)) != expected:
                issue(idx, code, sev, f"stored={sorted(split_set(r.get(col)))} expected={sorted(expected)}")

        ncar = len(carriers)
        for col, expected, code in [
            ("GT_CARRIER_COUNT", ncar, "GT_CARRIER_COUNT_MISMATCH"),
            ("caller_carriers_n", ncar, "CALLER_CARRIER_COUNT_MISMATCH"),
            ("GT_CALLABLE_N", callable_n, "GT_CALLABLE_N_MISMATCH"),
        ]:
            if col in df.columns:
                try:
                    if int(float(clean(r.get(col), "nan"))) != int(expected):
                        issue(idx, code, "ERROR", f"stored={r.get(col)} expected={expected}")
                except Exception:
                    issue(idx, code, "ERROR", f"non-numeric stored={r.get(col)} expected={expected}")

        af = ncar / len(genotype_samples) if genotype_samples else np.nan
        afc = ncar / callable_n if callable_n else np.nan
        for col, expected, code in [
            ("GT_CARRIER_AF", af, "GT_CARRIER_AF_MISMATCH"),
            ("caller_carrier_af", af, "CALLER_CARRIER_AF_MISMATCH"),
            ("GT_CARRIER_AF_CALLABLE", afc, "GT_CARRIER_AF_CALLABLE_MISMATCH"),
            ("caller_carrier_af_callable", afc, "CALLER_AF_CALLABLE_MISMATCH"),
        ]:
            if col in df.columns and math.isfinite(expected) and not nearly(r.get(col), expected, 1e-7):
                issue(idx, code, "ERROR", f"stored={r.get(col)} expected={expected:.12g}")

        if "GT_SAMPLES_ID_CHANGED" in df.columns and "Samples_ID_original" in df.columns:
            expected_changed = split_set(r.get("Samples_ID_original")) != carriers
            if as_bool(r.get("GT_SAMPLES_ID_CHANGED")) != expected_changed:
                issue(idx, "GT_CHANGED_FLAG_MISMATCH", "WARN", f"stored={r.get('GT_SAMPLES_ID_CHANGED')} expected={expected_changed}")

    issue_df = pd.DataFrame(issues)
    for prefix, severity in [
        ("GT_", "ERROR"), ("CALLER_", "ERROR")
    ]:
        n = int(issue_df[issue_df["issue_code"].str.startswith(prefix)].shape[0]) if not issue_df.empty else 0
        check(f"{prefix.lower()}derived_fields_consistent", severity, n)

                                                                                      
    df["_recomputed_carriers"] = [",".join(sorted(x[4])) for x in recomputed]
    event_inconsistent = df.groupby("AnnotSV_ID")["_recomputed_carriers"].nunique(dropna=False)
    bad_events = set(event_inconsistent[event_inconsistent > 1].index.astype(str))
    for idx in df.index[df["AnnotSV_ID"].astype(str).isin(bad_events)]:
        issue(idx, "FULL_SPLIT_GT_CARRIER_INCONSISTENCY", "ERROR")
    check("full_split_rows_have_identical_GT_carriers", "ERROR", len(bad_events), ",".join(sorted(bad_events)[:20]))

                                      
    mode = df["Annotation_mode"].astype(str).str.lower()
    full_counts = df.loc[mode.eq("full")].groupby("AnnotSV_ID").size()
    multi_full = set(full_counts[full_counts > 1].index.astype(str))
    split_events = set(df.loc[mode.eq("split"), "AnnotSV_ID"].astype(str))
    full_events = set(df.loc[mode.eq("full"), "AnnotSV_ID"].astype(str))
    split_without_full = split_events - full_events
    check("max_one_full_annotation_row_per_event", "ERROR", len(multi_full), ",".join(sorted(multi_full)[:20]))
    check("split_rows_have_corresponding_full_row", "ERROR", len(split_without_full), ",".join(sorted(split_without_full)[:20]))

                                                 
    ann_key = [c for c in ["AnnotSV_ID", "Annotation_mode", "Gene_name", "Tx", "Intersect_start", "Intersect_end"] if c in df.columns]
    dup_ann = df.duplicated(ann_key, keep=False) if len(ann_key) >= 2 else pd.Series(False, index=df.index)
    for idx in df.index[dup_ann]:
        issue(idx, "DUPLICATE_ANNOTATION_KEY", "ERROR", "|".join(clean(df.loc[idx].get(c)) for c in ann_key))
    check("no_duplicate_full_split_annotation_keys", "ERROR", int(dup_ann.sum()), f"key={ann_key}")

                                                                                                                                       
    event_key_cols = [c for c in ["SV_chrom", "SV_start", "SV_end", "SV_type", "SV_length", "ALT"] if c in df.columns]
    one = df.sort_values(["AnnotSV_ID"]).drop_duplicates("AnnotSV_ID")
    if len(event_key_cols) >= 5:
        dup_ev_mask = one.duplicated(event_key_cols, keep=False)
        dup_ev = one.loc[dup_ev_mask, ["AnnotSV_ID"] + event_key_cols]
                                                                                                    
        check("no_coordinate_identical_events_with_different_AnnotSV_ID", "WARN", int(dup_ev.shape[0]), "review duplicate_event_candidates.tsv")
        dup_ev.to_csv(outdir / "duplicate_event_candidates.tsv", sep="\t", index=False)

                                
    hprc_fail_idx = set()
    if "HPRC_COHORT_SPECIFIC" in df.columns:
        hprc_fail_idx |= set(df.index[~df["HPRC_COHORT_SPECIFIC"].map(as_bool)])
    if "HPRC_EXCLUDE" in df.columns:
        hprc_fail_idx |= set(df.index[df["HPRC_EXCLUDE"].map(as_bool)])
    for idx in sorted(hprc_fail_idx):
        issue(idx, "HPRC_NOT_COHORT_SPECIFIC", "ERROR", f"status={df.loc[idx].get('HPRC_MATCH_STATUS','')}")
    check("all_rows_pass_HPRC_cohort_specific_gate", "ERROR", len(hprc_fail_idx))

                                                                                          
    bam_missing = [c for c in ["SV_VALIDITY_SCORE", "ARTIFACT_RISK_SCORE", "TECHNICAL_CONFIDENCE"] if c not in df.columns]
    check("recalculated_BAM_QC_columns_present", "ERROR", len(bam_missing), ",".join(bam_missing))
    for col in ["SV_VALIDITY_SCORE", "ARTIFACT_RISK_SCORE", "COHORT_RARITY_COMPONENT", "DISEASE_PRIORITY_SCORE"]:
        if col in df.columns:
            vals = pd.to_numeric(df[col], errors="coerce")
            bad = vals.notna() & ((vals < 0) | (vals > 100))
            for idx in df.index[bad]:
                issue(idx, "BAM_QC_SCORE_OUT_OF_RANGE", "ERROR", f"{col}={df.loc[idx,col]}")
    hierarchy_bad = 0
    if all(c in df.columns for c in ["bam_strong_carriers_n", "bam_moderate_or_strong_n", "bam_any_signal_n"]):
        a = pd.to_numeric(df["bam_strong_carriers_n"], errors="coerce")
        b = pd.to_numeric(df["bam_moderate_or_strong_n"], errors="coerce")
        c = pd.to_numeric(df["bam_any_signal_n"], errors="coerce")
        bad = (a > b) | (b > c) | (c > len(genotype_samples)) | (a < 0)
        hierarchy_bad = int(bad.fillna(False).sum())
        for idx in df.index[bad.fillna(False)]:
            issue(idx, "BAM_SIGNAL_COUNT_ORDER_INVALID", "ERROR", f"strong={a[idx]} moderate+={b[idx]} any={c[idx]}")
    check("BAM_signal_counts_are_monotonic_and_within_cohort", "ERROR", hierarchy_bad)

                                      
    if "cohort_n" in df.columns:
        cn = pd.to_numeric(df["cohort_n"], errors="coerce")
        bad = cn.notna() & cn.ne(len(genotype_samples))
        check("cohort_n_matches_detected_GT_samples", "WARN", int(bad.sum()), f"detected={len(genotype_samples)}")

    issue_df = pd.DataFrame(issues)
    if issue_df.empty:
        issue_df = pd.DataFrame(columns=["row_index", "AnnotSV_ID", "sv_uid", "issue_code", "severity", "detail"])
    issue_df.to_csv(outdir / "sv_input_qc_row_issues.tsv", sep="\t", index=False)
    checks_df = pd.DataFrame(checks)
    checks_df.to_csv(outdir / "sv_input_qc_summary.tsv", sep="\t", index=False)

    metrics = {
        "sv_file": str(sv),
        "rows_read": int(len(df)),
        "unique_AnnotSV_ID": int(df["AnnotSV_ID"].nunique()),
        "genotype_samples_detected": len(genotype_samples),
        "genotype_samples": genotype_samples,
        "metadata_samples_missing_from_SV": missing_samples,
        "full_rows": int(mode.eq("full").sum()),
        "split_rows": int(mode.eq("split").sum()),
        "plus_composite_sv_rows_detected": int(df["SV_type"].astype(str).str.contains("+", regex=False, na=False).sum()) if "SV_type" in df.columns else 0,
        "plus_composite_sv_events_detected": int(df.loc[df["SV_type"].astype(str).str.contains("+", regex=False, na=False), "AnnotSV_ID"].nunique()) if "SV_type" in df.columns else 0,
        "downstream_sv_type_policy": "Any SV_type containing '+' is relabelled COMPLEX; original label retained in provenance columns",
        "error_checks_failed": int(((checks_df["severity"] == "ERROR") & (checks_df["n_fail"] > 0)).sum()),
        "warning_checks_failed": int(((checks_df["severity"] == "WARN") & (checks_df["n_fail"] > 0)).sum()),
        "row_issue_count": int(len(issue_df)),
    }
    (outdir / "sv_input_qc_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print("=" * 78)
    print("SV INPUT QC")
    print("=" * 78)
    print(checks_df.to_string(index=False))
    print(f"\nDetailed issues: {outdir / 'sv_input_qc_row_issues.tsv'}")
    print(f"Errors failed : {metrics['error_checks_failed']}")
    print(f"Warnings failed: {metrics['warning_checks_failed']}")

    if args.fail_on_error and metrics["error_checks_failed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
