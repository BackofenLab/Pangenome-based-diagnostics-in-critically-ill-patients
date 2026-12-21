                      
"""
SV + HPO analysis using an authoritative precomputed HPO-clustering bundle.

This v3-compatible launcher does not discover patient groups and does not run a
hierarchical node walk. It imports fixed patient cluster IDs and the precomputed
organ-system Jaccard matrix, then applies the retained HPO/gene recurrence,
convergence, ranking, split-aware annotation, and plotting logic inside those
fixed HPO clusters.

The input is the deduplicated, GT-corrected, HPRC-filtered
SV_annotated_with_read_confidence.tsv. Recalculated BAM/read-QC fields are read
directly from that table; no separate BAM-QC join is performed.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import traceback
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

VERSION = "1.3p2.1-PRECOMPUTED-HPO-CLUSTERS-CORE-SCHEMA-BRIDGE"


                                                                               
                 
                                                                               
def clean(x, default="") -> str:
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    s = str(x).strip()
    return default if s.lower() in {"", ".", "nan", "none", "na", "null", "<na>"} else s


def as_bool(x, default=False) -> bool:
    if isinstance(x, bool):
        return x
    s = clean(x).lower()
    if not s:
        return default
    if s in {"1", "true", "yes", "y", "t"}:
        return True
    if s in {"0", "false", "no", "n", "f"}:
        return False
    return default


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, low_memory=False, keep_default_na=False)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    ensure_dir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def resolve_config_path(value: str, config_dir: Path, package_dir: Path) -> Path:
    """Resolve absolute Windows/Linux paths or package-relative paths."""
    text = os.path.expandvars(os.path.expanduser(str(value)))
                                                                             
                                                                              
                                              
    p = Path(text)
    if p.is_absolute() or re.match(r"^[A-Za-z]:[\\/]", text):
        return p
                                                    
    c = config_dir / p
    if c.exists():
        return c.resolve()
    return (package_dir / p).resolve()


def copy_if_exists(src: Path, dst: Path) -> bool:
    if src.exists() and src.is_file():
        ensure_dir(dst.parent)
        shutil.copy2(src, dst)
        return True
    return False


def copy_glob(src_dir: Path, patterns: Sequence[str], dst_dir: Path, prefix: str = "") -> List[str]:
    copied = []
    if not src_dir.exists():
        return copied
    for pattern in patterns:
        for src in sorted(src_dir.glob(pattern)):
            if not src.is_file():
                continue
            dst = dst_dir / f"{prefix}{src.name}"
            ensure_dir(dst.parent)
            shutil.copy2(src, dst)
            copied.append(str(dst))
    return copied



def copy_plot_tree(src_dir: Path, dst_dir: Path, suffixes=(".png", ".svg", ".pdf")) -> List[str]:
    """Recursively copy plot files while preserving the source subdirectory tree."""
    copied = []
    if not src_dir.exists():
        return copied
    for src in sorted(src_dir.rglob("*")):
        if not src.is_file() or src.suffix.lower() not in suffixes:
            continue
        rel = src.relative_to(src_dir)
        dst = dst_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied.append(str(dst))
    return copied

def tee_subprocess(cmd: Sequence[str], log_path: Path, cwd: Optional[Path] = None) -> None:
    ensure_dir(log_path.parent)
    with log_path.open("a", encoding="utf-8") as log:
        log.write("\n$ " + " ".join(map(str, cmd)) + "\n")
        log.flush()
        proc = subprocess.Popen(
            list(map(str, cmd)),
            cwd=str(cwd) if cwd else None,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            print(line, end="")
            log.write(line)
        rc = proc.wait()
        log.flush()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, cmd)


                                                                               
                                              
                                                                               
def discover_sv_input(input_dir: Path, explicit_file: str = "") -> Path:
    if explicit_file:
        p = Path(explicit_file)
        if not p.is_absolute() and not re.match(r"^[A-Za-z]:[\\/]", explicit_file):
            p = input_dir / p
        if not p.exists():
            raise FileNotFoundError(f"Configured SV input not found: {p}")
        return p

    priority_patterns = [
        "*HPRC_cohort_specific*GT_fixed.carrier_only.tsv",
        "*GT_fixed.carrier_only.tsv",
        "*HPRC_cohort_specific*GT_fixed.tsv",
        "*GT_fixed.tsv",
    ]
    seen = set()
    for pat in priority_patterns:
        hits = [p for p in input_dir.glob(pat) if p.is_file() and p not in seen]
        if hits:
                                                                                  
            hits.sort(key=lambda p: p.stat().st_mtime, reverse=True)
            return hits[0]
        seen.update(hits)
    raise FileNotFoundError(
        f"No GT-fixed TSV found under {input_dir}. Expected *GT_fixed.carrier_only.tsv "
        "or *GT_fixed.tsv."
    )


def extract_gt(sample_value, format_value="GT") -> str:
    s = clean(sample_value, ".")
    fmt = clean(format_value, "GT")
    if ":" not in s:
        return s
    values = s.split(":")
    keys = fmt.split(":") if fmt else ["GT"]
    try:
        idx = keys.index("GT")
    except ValueError:
        idx = 0
    return values[idx] if idx < len(values) else "."


def classify_gt(gt: str) -> str:
    """STRICT_ALT / PARTIAL_ALT / REF / UNKNOWN."""
    g = clean(gt, ".")
    alleles = re.split(r"[|/]", g)
    if not alleles:
        return "UNKNOWN"
    has_missing = any(a in {"", "."} for a in alleles)
    nums = []
    for a in alleles:
        if a in {"", "."}:
            continue
        try:
            nums.append(int(a))
        except ValueError:
            return "UNKNOWN"
    has_alt = any(a > 0 for a in nums)
    if has_alt:
        return "PARTIAL_ALT" if has_missing else "STRICT_ALT"
    if has_missing:
        return "UNKNOWN"
    if nums and all(a == 0 for a in nums):
        return "REF"
    return "UNKNOWN"


def sample_columns_from_metadata(df: pd.DataFrame, metadata: pd.DataFrame) -> List[str]:
    samples = metadata["sample_base"].astype(str).tolist()
    found = [s for s in samples if s in df.columns]
    missing = [s for s in samples if s not in df.columns]
    if missing:
        print(f"[WARN] {len(missing)} metadata samples are absent from the SV genotype columns: {missing}")
    if not found:
        raise ValueError("No genotype columns match sample_metadata.sample_base")
    return found


def gt_carrier_set(row: pd.Series, sample_cols: Sequence[str]) -> Tuple[List[str], List[str], List[str], List[str]]:
    fmt = row.get("FORMAT", "GT")
    strict, partial, ref, unknown = [], [], [], []
    for s in sample_cols:
        cls = classify_gt(extract_gt(row.get(s, "."), fmt))
        if cls == "STRICT_ALT":
            strict.append(s)
        elif cls == "PARTIAL_ALT":
            partial.append(s)
        elif cls == "REF":
            ref.append(s)
        else:
            unknown.append(s)
    return strict, partial, ref, unknown


def normalize_complex_sv_types(df: pd.DataFrame) -> Tuple[pd.DataFrame, int]:
    """Normalize composite SV-type strings containing '+' to COMPLEX.

    The original source label is preserved in ``SV_type_original`` and
    ``raw_svtype_original``.  Downstream analysis/plots use ``SV_type`` and
    ``raw_svtype`` so DEL+INS, INS+DEL+INV, HYPERCPX_INS+DEL, etc. are all
    represented as the single class ``COMPLEX``.
    """
    out = df.copy()
    source_col = None
    for c in ("SV_type", "raw_svtype", "SVTYPE", "svtype", "type"):
        if c in out.columns:
            source_col = c
            break
    if source_col is None:
        return out, 0

    source = out[source_col].astype(str).str.strip()
    if "SV_type_original" not in out.columns:
        out["SV_type_original"] = source
    if "raw_svtype_original" not in out.columns:
        out["raw_svtype_original"] = source

    normalized = source.str.upper().replace({"NAN": "."})
    complex_mask = normalized.str.contains("+", regex=False, na=False)
    normalized = normalized.mask(complex_mask, "COMPLEX")

    out["SV_type"] = normalized
    out["raw_svtype"] = normalized
    out["SV_TYPE_NORMALIZATION"] = np.where(
        complex_mask, "PLUS_COMPOSITE_TO_COMPLEX", "UNCHANGED"
    )
    return out, int(complex_mask.sum())


def preprocess_sv_table(
    input_path: Path,
    metadata_path: Path,
    patient_hpo_path: Path,
    work_input_dir: Path,
    gtf_path: Optional[Path] = None,
    gtf_validation_cfg: Optional[Mapping] = None,
    gtf_audit_dir: Optional[Path] = None,
) -> Tuple[Path, Path, Path, Path, pd.DataFrame]:
    ensure_dir(work_input_dir)
    print(f"[1/5] Reading GT-fixed HPRC cohort-specific SV table:\n  {input_path}")
    df = read_tsv(input_path)
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, low_memory=False)
    if "sample_base" not in metadata.columns or "patient_id" not in metadata.columns:
        raise KeyError("sample metadata requires sample_base and patient_id")
    if "AnnotSV_ID" not in df.columns:
        raise KeyError("SV input requires AnnotSV_ID")
    if "Annotation_mode" not in df.columns:
        df["Annotation_mode"] = "full"

                                                                           
                                                                            
                                                                              
    df, n_complex_type_rows = normalize_complex_sv_types(df)

    sample_cols = sample_columns_from_metadata(df, metadata)
    cohort_n = len(sample_cols)

                                                                          
                                                                                
                                          
    analyzed_meta = metadata[metadata["sample_base"].astype(str).isin(sample_cols)].copy()
    excluded_meta = metadata[~metadata["sample_base"].astype(str).isin(sample_cols)].copy()
    analyzed_metadata_path = work_input_dir / "sample_patient_metadata.analyzed.tsv"
    analyzed_meta.to_csv(analyzed_metadata_path, sep="\t", index=False)

    patient_hpo_raw = pd.read_csv(patient_hpo_path, low_memory=False)
    ph_pid_col = "patient_id" if "patient_id" in patient_hpo_raw.columns else ("s" if "s" in patient_hpo_raw.columns else None)
    if ph_pid_col is None:
        raise KeyError("patient HPO file requires patient_id or s")
    analyzed_pids = set(analyzed_meta["patient_id"].astype(str).str.replace(r"\.0$", "", regex=True))
    ph_pid_norm = patient_hpo_raw[ph_pid_col].astype(str).str.replace(r"\.0$", "", regex=True)
    analyzed_hpo = patient_hpo_raw.loc[ph_pid_norm.isin(analyzed_pids)].copy()
    analyzed_patient_hpo_path = work_input_dir / "patient_hpo_long.analyzed.csv"
    analyzed_hpo.to_csv(analyzed_patient_hpo_path, index=False)

                                                                                 
                                                                   
    n_before_hprc = len(df)
    if "HPRC_COHORT_SPECIFIC" in df.columns:
        keep = df["HPRC_COHORT_SPECIFIC"].map(lambda x: as_bool(x, default=False))
        df = df.loc[keep].copy()
    elif "HPRC_EXCLUDE" in df.columns:
        exc = df["HPRC_EXCLUDE"].map(lambda x: as_bool(x, default=False))
        df = df.loc[~exc].copy()
    n_hprc_removed = n_before_hprc - len(df)

                                                                               
                                                                              
    carrier_sets, strict_sets, partial_sets, unknown_sets = [], [], [], []
    for _, row in df.iterrows():
        strict, partial, ref, unknown = gt_carrier_set(row, sample_cols)
        carriers = strict + partial
        carrier_sets.append(",".join(carriers))
        strict_sets.append(",".join(strict))
        partial_sets.append(",".join(partial))
        unknown_sets.append(",".join(unknown))

    if "Samples_ID_original_unified" not in df.columns:
        df["Samples_ID_original_unified"] = df.get("Samples_ID", "")
    df["Samples_ID"] = carrier_sets
    df["caller_carriers"] = carrier_sets
    df["caller_carriers_n"] = [0 if not x else len(x.split(",")) for x in carrier_sets]
    df["caller_carrier_af"] = pd.to_numeric(df["caller_carriers_n"], errors="coerce") / max(cohort_n, 1)
    df["GT_STRICT_ALT_CARRIERS_UNIFIED"] = strict_sets
    df["GT_PARTIAL_ALT_CARRIERS_UNIFIED"] = partial_sets
    df["GT_UNKNOWN_SAMPLES_UNIFIED"] = unknown_sets
    df["GT_CALLABLE_N_UNIFIED"] = [cohort_n - (0 if not x else len(x.split(","))) for x in unknown_sets]
    df["GT_CARRIER_AF_CALLABLE_UNIFIED"] = [
        (n / d) if d > 0 else np.nan
        for n, d in zip(
            pd.to_numeric(df["caller_carriers_n"], errors="coerce").fillna(0).astype(int),
            pd.to_numeric(df["GT_CALLABLE_N_UNIFIED"], errors="coerce").fillna(0).astype(int),
        )
    ]

    zero_mask = pd.to_numeric(df["caller_carriers_n"], errors="coerce").fillna(0).eq(0)
    n_zero_rows = int(zero_mask.sum())
    df = df.loc[~zero_mask].copy()

                                                                                
    n_pre_dedup = len(df)
    df = df.drop_duplicates().reset_index(drop=True)
    n_exact_dupes = n_pre_dedup - len(df)

                                                                                  
                                                                               
    carrier_consistency = df.groupby("AnnotSV_ID")["Samples_ID"].nunique(dropna=False)
    bad = carrier_consistency[carrier_consistency > 1]
    if len(bad):
        examples = bad.head(20).index.tolist()
        raise ValueError(
            "Genotype carrier sets disagree across full/split rows for the same AnnotSV_ID. "
            f"Examples: {examples}"
        )

                                                                          
                                                                              
                                                                           
                                      
    gtf_summary = pd.DataFrame()
    if gtf_path is not None:
        from _engine import gtf_genomic_validation as ggv
        gv = dict(gtf_validation_cfg or {})
        print(f"      Validating SV genomic positions against GTF:\n        {gtf_path}")
        df, gtf_event_table, gtf_summary = ggv.annotate_annotsv_with_gtf(
            df,
            gtf_path=gtf_path,
            event_id_col="AnnotSV_ID",
            bin_size=int(gv.get("bin_size", 100000)),
            include_cds=as_bool(gv.get("include_cds", True), default=True),
        )
        if gtf_audit_dir is not None:
            ensure_dir(gtf_audit_dir)
            write_tsv(gtf_event_table, gtf_audit_dir / "gtf_event_genomic_validation.tsv")
            write_tsv(gtf_summary, gtf_audit_dir / "gtf_genomic_validation_summary.tsv")
            split_mask_gtf = df["Annotation_mode"].astype(str).str.lower().eq("split")
            gtf_review_cols = [c for c in [
                "AnnotSV_ID", "Annotation_mode", "SV_chrom", "SV_start", "SV_end",
                "SV_length", "SV_type", "Gene_name", "Tx", "Location", "Location2",
                "Intersect_start", "Intersect_end", "gtf_region_class", "gtf_region_detail",
                "gtf_gene_names", "gtf_gene_biotypes", "gtf_gene_class_simple",
                "gtf_gene_class_detail", "gtf_gene_region_map", "gtf_row_gene_region",
                "gtf_row_gene_biotype", "annotsv_region_from_Location",
                "gtf_annotsv_gene_agreement", "gtf_annotsv_region_agreement",
                "gtf_validation_status", "gtf_nearest_gene",
                "gtf_nearest_gene_distance_bp", "gtf_nearest_gene_direction",
            ] if c in df.columns]
            write_tsv(
                df.loc[split_mask_gtf, gtf_review_cols].copy(),
                gtf_audit_dir / "gtf_vs_annotsv_split_annotation_validation.tsv",
            )

    annotation_master = work_input_dir / "SV_full_split_GT_HPRC_master.tsv"
    write_tsv(df, annotation_master)

                                                                                 
                                                                                  
    temp = df.copy()
    temp["_mode_priority_unified"] = temp["Annotation_mode"].astype(str).str.lower().map({"full": 0, "split": 1}).fillna(2)
    temp = temp.sort_values(["AnnotSV_ID", "_mode_priority_unified"], kind="stable")
    event_confirmation = temp.drop_duplicates("AnnotSV_ID", keep="first").drop(columns=["_mode_priority_unified"])
    confirmation_path = work_input_dir / "SV_event_confirmation_one_row_per_AnnotSV_ID.tsv"
    write_tsv(event_confirmation, confirmation_path)

                                  
    mode_counts = df["Annotation_mode"].astype(str).str.lower().value_counts().to_dict()
    status_counts = df["HPRC_MATCH_STATUS"].value_counts(dropna=False).to_dict() if "HPRC_MATCH_STATUS" in df.columns else {}
    audit = pd.DataFrame([
        {"metric": "source_file", "value": str(input_path)},
        {"metric": "input_rows", "value": n_before_hprc},
        {"metric": "rows_removed_by_defensive_HPRC_gate", "value": n_hprc_removed},
        {"metric": "rows_removed_zero_GT_ALT_carriers", "value": n_zero_rows},
        {"metric": "exact_duplicate_rows_removed", "value": n_exact_dupes},
        {"metric": "retained_full_split_rows", "value": len(df)},
        {"metric": "plus_composite_SV_rows_relabelled_COMPLEX", "value": n_complex_type_rows},
        {"metric": "plus_composite_SV_events_relabelled_COMPLEX", "value": int(df.loc[df.get("SV_TYPE_NORMALIZATION", "").eq("PLUS_COMPOSITE_TO_COMPLEX"), "AnnotSV_ID"].nunique()) if "SV_TYPE_NORMALIZATION" in df.columns else 0},
        {"metric": "unique_SV_events", "value": df["AnnotSV_ID"].nunique()},
        {"metric": "full_annotation_rows", "value": int(mode_counts.get("full", 0))},
        {"metric": "split_annotation_rows", "value": int(mode_counts.get("split", 0))},
        {"metric": "detected_genotype_samples", "value": cohort_n},
        {"metric": "gtf_genomic_validation_enabled", "value": bool(gtf_path is not None)},
        {"metric": "gtf_genomic_validation_path", "value": str(gtf_path) if gtf_path is not None else ""},
        {"metric": "metadata_patients_total", "value": int(metadata["patient_id"].nunique())},
        {"metric": "analyzed_patients_used_for_HPO_hierarchy", "value": int(analyzed_meta["patient_id"].nunique())},
        {"metric": "phenotype_only_patients_excluded_from_SV_hierarchy", "value": ",".join(excluded_meta["patient_id"].astype(str).tolist()) if len(excluded_meta) else ""},
        {"metric": "phenotype_only_samples_excluded_from_SV_hierarchy", "value": ",".join(excluded_meta["sample_base"].astype(str).tolist()) if len(excluded_meta) else ""},
        {"metric": "HPRC_NO_MATCH_events", "value": int(df.loc[df.get("HPRC_MATCH_STATUS", "").eq("HPRC_NO_MATCH"), "AnnotSV_ID"].nunique()) if "HPRC_MATCH_STATUS" in df.columns else np.nan},
        {"metric": "HPRC_REGION_OVERLAP_ONLY_events", "value": int(df.loc[df.get("HPRC_MATCH_STATUS", "").eq("HPRC_REGION_OVERLAP_ONLY"), "AnnotSV_ID"].nunique()) if "HPRC_MATCH_STATUS" in df.columns else np.nan},
    ])

    print(f"      Retained {df['AnnotSV_ID'].nunique():,} unique SV events")
    print(f"      Composite '+' SV rows relabelled as COMPLEX={n_complex_type_rows:,}")
    print(f"      Full rows={mode_counts.get('full',0):,}; split rows={mode_counts.get('split',0):,}")
    print(f"      GT samples={cohort_n}; zero-carrier rows removed={n_zero_rows:,}")
    return confirmation_path, annotation_master, analyzed_metadata_path, analyzed_patient_hpo_path, audit


                                                                               
                      
                                                                               
def build_core_config(
    cfg: Mapping,
    package_dir: Path,
    config_dir: Path,
    confirmation_path: Path,
    annotation_master: Path,
    analyzed_metadata_path: Path,
    analyzed_patient_hpo_path: Path,
    core_results: Path,
) -> Dict:
    paths = cfg["paths"]
    hpo_obo = resolve_config_path(paths["hpo_obo"], config_dir, package_dir)
    gene_hpo = resolve_config_path(paths["gene_hpo_tsv"], config_dir, package_dir)
    patient_hpo = analyzed_patient_hpo_path
    metadata = analyzed_metadata_path

    analysis = cfg.get("analysis", {})
    grouping = cfg.get("hpo_cluster_analysis", {})

    return {
        "paths": {
            "sample_metadata": str(metadata),
            "gene_hpo_tsv": str(gene_hpo),
            "hpo_obo": str(hpo_obo),
            "output_dir": str(core_results),
        },
        "input": {
            "type": "wide_tsv",
            "path": str(confirmation_path),
        },
        "patient_hpo": {
                                                                             
                                                                                
                                                      
            "mode": "provided",
            "path": str(patient_hpo),
            "provided_candidate_mapping": {
                "use_top_hpo_candidates_when_explicit_missing": True,
                "min_similarity": 1.0,
            },
            "raw_clinical_mapping": {
                "min_similarity": 1.0,
                "phrase_split_regex": "\\s*[,;|]\\s*",
            },
        },
        "technical_qc": {
            "cohort_n": "auto",
                                                                                
                                                                                
                                                                                
            "policy": clean(analysis.get("technical_qc_policy", "auto")).lower(),
            "allow_unassessed_without_technical_evidence": as_bool(
                analysis.get("allow_unassessed_without_technical_evidence", True), default=True
            ),
            "min_carrier_bam_svq": int(analysis.get("min_carrier_bam_svq", 90)),
            "allowed_event_tiers": analysis.get("allowed_event_tiers", ["VERY_HIGH", "HIGH", "REVIEW"]),
            "allow_event_unassessed_if_carrier_validated": True,
            "fail_validity_below": float(analysis.get("fail_validity_below", 30)),
            "fail_artifact_at_or_above": float(analysis.get("fail_artifact_at_or_above", 60)),
            "very_high_any_ratio": 0.8,
            "very_high_confirm_ratio": 0.8,
            "very_high_mapq": 30,
            "very_high_anchor": 50,
            "very_high_artifact_max": 10,
            "high_any_ratio": 0.5,
            "high_confirm_ratio": 0.5,
            "high_mapq": 20,
            "high_anchor": 30,
            "high_artifact_max": 35,
            "extreme_repeat_fraction": 0.9,
        },
        "rarity": {
            "rare_carrier_af_max": float(analysis.get("rare_carrier_af_max", 0.10)),
        },
        "hpo": {
            "min_patient_similarity": 0.2,
            "min_gene_similarity": 0.5,
            "include_nonbest_hpo_candidates": False,
            "plot_top_n": int(analysis.get("top_n", 30)),
            "label_thresholds": {
                "high_coverage": 0.15,
                "high_mean_match": 0.2,
                "high_hierarchy_coverage": 0.15,
                "high_hierarchy_mean_match": 0.15,
                "moderate_high_mean_match": 0.1,
            },
        },
        "phenotype_panels": {"similarity_threshold": 0.35},
                                                                              
                                                                             
        "plots": {
            "top_n": int(analysis.get("top_n", 30)),
            "dpi": int(analysis.get("dpi", 180)),
            "save_png": True,
            "save_svg": bool(cfg.get("visualization", {}).get("save_svg", True)),
            "stratify_by": ["hierarchy_group", "primary_system"],
            "heatmap_cmap": "RdYlBu_r",
        },
        "split_annotations": {
            "enabled": True,
            "full_split_path": str(annotation_master),
            "event_id_col": "AnnotSV_ID",
            "prefer_split_when_available": True,
            "ranking_level": "patient_event_gene",
            "preserve_transcript_rows": True,
        },
        "genomic_analysis": {"enabled": False},
        "phenotype_hierarchy": {
            "enabled": True,
            "mode": "precomputed_bundle",
            "precomputed_results_dir": str(resolve_config_path(paths["hpo_clustering_results_dir"], config_dir, package_dir)),
            "cluster_use": "fixed_precomputed_HPO_clusters_for_recurrent_gene_learning",
            "causal_rank_bonus": "secondary_within_hpo_tier_only",
            "semantic_method": "PRECOMPUTED_ORGAN_SYSTEM_JACCARD",
            "grouping_strategy": "IMPORT_ONLY_NO_RECLUSTERING",
        },
        "hierarchy_gene_learning": {
            "enabled": True,
            "use_effective_rare_for_group_learning": True,
            "group_consensus_min_fraction": float(grouping.get("group_consensus_min_fraction", 0.25)),
            "group_consensus_min_patients": int(grouping.get("group_consensus_min_patients", 2)),
            "group_gene_similarity_threshold": float(grouping.get("group_gene_similarity_threshold", 0.5)),
            "min_gene_hpo_similarity": 0.0,
            "top_genes_n": int(analysis.get("top_n", 30)),
            "top_gene_heatmap_n": int(analysis.get("top_n", 30)),
            "dpi": int(analysis.get("dpi", 180)),
            "save_png": True,
            "save_svg": False,
            "heatmap_cmap": "RdYlBu_r",
            "ranking_policy": "rarity_gate_then_individual_hpo_tier_then_hierarchy_gene_focus_then_sv_consequence_quality",
        },
    }


def build_group_visual_config(cfg: Mapping, package_dir: Path, config_dir: Path) -> Dict:
    """Config for the rich post-v6p2 group + individual visualization layer."""
    vis = cfg.get("visualization", {})
    paths = cfg["paths"]
    return {
        "output_folder": "09_hierarchy_group_layer_v1p4",
        "top_n": int(vis.get("group_top_n", 20)),
        "top_plot_n": int(vis.get("group_top_plot_n", 10)),
        "common_hpo_min_fraction": float(vis.get("common_hpo_min_fraction", 0.50)),
        "n_permutations": int(vis.get("group_permutations", 5000)),
        "n_bootstrap": int(vis.get("group_bootstraps", 1000)),
        "random_seed": int(vis.get("random_seed", 20260819)),
        "fdr_threshold": float(vis.get("fdr_threshold", 0.10)),
        "min_bootstrap_frequency": float(vis.get("min_bootstrap_frequency", 0.50)),
        "min_hpo_score": float(vis.get("min_hpo_score", 0.30)),
        "min_read_quality": float(vis.get("min_read_quality", 0.50)),
        "dpi": int(cfg.get("analysis", {}).get("dpi", 180)),
        "save_png": True,
        "save_svg": bool(vis.get("save_svg", True)),
        "heatmap_cmap": "RdYlBu_r",
        "patient_hpo_heatmap_score": "trait_weight",
        "patient_hpo_heatmap_max_terms": int(vis.get("patient_hpo_heatmap_max_terms", 40)),
        "patient_hpo_summary_top_terms": int(vis.get("patient_hpo_summary_top_terms", 8)),
        "annotate_patient_hpo_heatmap": True,
        "hpo_obo_path": str(resolve_config_path(paths["hpo_obo"], config_dir, package_dir)),
        "broad_hpo_min_depth": int(vis.get("broad_hpo_min_depth", 2)),
        "broad_hpo_min_ic": float(vis.get("broad_hpo_min_ic", 0.05)),
        "exact_hpo_heatmap_max_terms": int(vis.get("exact_hpo_heatmap_max_terms", 50)),
        "broad_hpo_heatmap_max_terms": int(vis.get("broad_hpo_heatmap_max_terms", 50)),
        "top_gene_hpo_alignment_n": int(vis.get("top_gene_hpo_alignment_n", 10)),
        "gene_alignment_max_shared_terms": int(vis.get("gene_alignment_max_shared_terms", 30)),
        "gene_alignment_max_unique_terms": int(vis.get("gene_alignment_max_unique_terms", 30)),
        "gene_hpo_alignment_threshold": float(vis.get("gene_hpo_alignment_threshold", 0.50)),
        "group_hpo_specificity_plot_n": int(vis.get("group_hpo_specificity_plot_n", 25)),
        "pathway_analysis_enabled": bool(cfg.get("pathway_analysis", {}).get("enabled", False)),
        "pathway_tsv": str(resolve_config_path(paths["gene_pathway_tsv"], config_dir, package_dir)) if cfg.get("pathway_analysis", {}).get("enabled", False) else None,
        "pathway_top_gene_n": int(cfg.get("pathway_analysis", {}).get("top_gene_n", vis.get("group_top_n", 20))),
        "pathway_min_background_genes": int(cfg.get("pathway_analysis", {}).get("min_background_genes", 2)),
        "pathway_min_query_overlap": int(cfg.get("pathway_analysis", {}).get("min_query_overlap", 2)),
        "individual_top_n": int(vis.get("individual_top_n", 20)),
        "individual_top_plot_n": int(vis.get("individual_top_plot_n", 10)),
        "individual_semantic_refine_n": int(vis.get("individual_semantic_refine_n", 100)),
        "individual_n_permutations": int(vis.get("individual_permutations", 5000)),
        "individual_same_locus_recurrence_weight": 0.60,
        "individual_axis_A_threshold": 0.40,
        "individual_axis_B_threshold": 0.40,
        "individual_axis_C_threshold": 0.30,
        "individual_axis_D_threshold": 0.45,
    }



                                                  

def copy_tree_files(src_dir: Path, dst_dir: Path, suffixes=None) -> list[str]:
    copied = []
    if not src_dir.exists():
        return copied
    for src in sorted(src_dir.rglob("*")):
        if not src.is_file():
            continue
        if suffixes is not None and src.suffix.lower() not in suffixes:
            continue
        rel = src.relative_to(src_dir)
        dst = dst_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied.append(str(dst))
    return copied


def collect_public_outputs_precomputed(
    core_results: Path,
    public_out: Path,
    preprocess_audit: pd.DataFrame,
    precomputed_results_dir: Path,
) -> Dict[str, List[str]]:
    """Publish group-only HPO/SV results. No node outputs are created."""
    hpo_out = ensure_dir(public_out / "01_HPO_patient_clustering")
    group_out = ensure_dir(public_out / "02_HPO_cluster_SV_gene_analysis")
    integrated_out = ensure_dir(public_out / "03_integrated")
    qc_out = ensure_dir(public_out / "00_run_info")
    plots_out = ensure_dir(public_out / "plots")

    manifest: Dict[str, List[str]] = {
        "hpo_clustering": [], "hpo_cluster_sv_gene": [], "integrated": [], "plots": [], "run_info": []
    }
    write_tsv(preprocess_audit, qc_out / "input_preprocessing_audit.tsv")

                                                                                       
    manifest["hpo_clustering"] += copy_tree_files(precomputed_results_dir, hpo_out)

    group_map = {
        core_results / "05_hierarchy_grouping" / "30_patient_hierarchy_summary_v6p2.tsv": group_out / "patient_HPO_clusters.used.tsv",
        core_results / "05_hierarchy_grouping" / "31_patient_phenotype_system_membership_v6p2.tsv": group_out / "patient_organ_system_membership.used.tsv",
        core_results / "05_hierarchy_grouping" / "32_v6p2_grouping_definitions.tsv": group_out / "HPO_cluster_adapter_definitions.tsv",
        core_results / "05_hierarchy_grouping" / "33_phenotype_system_hpo_terms_v6p2.tsv": group_out / "HPO_terms_by_precomputed_cluster.tsv",
        core_results / "05_hierarchy_grouping" / "19_patient_pair_hierarchy_similarity.tsv": group_out / "patient_pair_precomputed_organ_jaccard.tsv",
        core_results / "05b_hierarchy_gene_recurrence" / "01_hierarchy_group_gene_focus.tsv": group_out / "HPO_cluster_gene_focus.tsv",
        core_results / "05b_hierarchy_gene_recurrence" / "02_hierarchy_recurrent_genes.tsv": group_out / "HPO_cluster_recurrent_genes.tsv",
        core_results / "05b_hierarchy_gene_recurrence" / "04_global_gene_recurrence.tsv": group_out / "global_gene_recurrence.tsv",
        core_results / "05b_hierarchy_gene_recurrence" / "10_hierarchy_group_consensus_hpo_terms.tsv": group_out / "HPO_cluster_consensus_HPO_terms.tsv",
        core_results / "RUN_SUMMARY_V6P2.tsv": qc_out / "core_run_summary.tsv",
    }
    for src, dst in group_map.items():
        if copy_if_exists(src, dst):
            key = "run_info" if dst.parent == qc_out else "hpo_cluster_sv_gene"
            manifest[key].append(str(dst))

                                                                      
    for srcdir, dstdir in [
        (core_results / "05b_hierarchy_gene_recurrence", group_out / "details"),
        (core_results / "06_integrated_analysis", integrated_out),
    ]:
        manifest["hpo_cluster_sv_gene" if "05b_" in str(srcdir) else "integrated"] += copy_tree_files(
            srcdir, dstdir, suffixes={".tsv", ".csv", ".txt", ".json"}
        )

                             
    final_keep = [
        "patient_gene_hpo_ranked_v6p2.tsv",
        "sv_gene_patient_hpo_final_v6p2.tsv",
        "sv_transcript_patient_hpo_final_splitaware_v6p2.tsv",
        "rare_sv_candidates_v6p2.tsv",
        "recurrent_sv_candidates_v6p2.tsv",
        "rare_recurrent_sv_candidates_v6p2.tsv",
    ]
    for name in final_keep:
        src = core_results / "02_final_tables" / name
        dst = integrated_out / name
        if copy_if_exists(src, dst):
            manifest["integrated"].append(str(dst))

                                                               
                                                                                                     
    for p in copy_tree_files(precomputed_results_dir, plots_out / "00_HPO_clustering_bundle", suffixes={".png", ".svg", ".pdf"}):
        manifest["plots"].append(p)
    for p in copy_plot_tree(core_results / "plots", plots_out / "01_core_HPO_SV"):
        manifest["plots"].append(p)
    group_layer = core_results / "09_hierarchy_group_layer_v1p4"
    manifest["hpo_cluster_sv_gene"] += copy_tree_files(
        group_layer / "pathways", group_out / "pathways", suffixes={".tsv", ".csv", ".txt", ".json"}
    )
    for p in copy_plot_tree(group_layer / "plots", plots_out / "02_HPO_cluster_group_based"):
        manifest["plots"].append(p)
    for p in copy_plot_tree(group_layer / "individual_plots", plots_out / "03_individual_patient"):
        manifest["plots"].append(p)

    return manifest


def write_results_readme(public_out: Path, source_sv: Path, cfg: Mapping, manifest: Mapping) -> None:
    text = f"""SV + HPO precomputed-cluster analysis v{VERSION}

INPUT SV
--------
{source_sv}

HPO GROUPING AUTHORITY
----------------------
The patient grouping is NOT recalculated in this workflow.
The authoritative grouping is imported from:
  HPO_patient_clustering_analysis_bundle/results/patient_clusters.csv

The grouping method stored in that bundle is Organ-system Jaccard similarity
followed by average-linkage hierarchical clustering, with the bundle-selected
k used exactly as provided. The original HPO clustering tables and plots are
copied into 01_HPO_patient_clustering/ without modification.

WHAT IS RUN
-----------
1. SV input QC: GT correction/carrier consistency, full/split integrity,
   deduplication checks, HPRC cohort-specific flags, and BAM-QC field checks.
2. Patient/gene HPO matching using the authoritative HPO IDs exported by the
   precomputed bundle.
3. HPO-cluster-conditioned SV/gene recurrence and convergence analysis.
4. Existing hierarchy-group and per-patient plot logic, driven by the fixed
   precomputed HPO clusters.
5. Integrated rare-SV/gene ranking and split-aware transcript outputs.

WHAT IS NOT RUN
---------------
- No patient grouping/clustering discovery.
- No hierarchical node walk.
- No node-level convergence, node ranking, or node plots.
- No separate BAM-QC join: recalculated BAM-QC is read directly from the SV input.

OUTPUTS
-------
00_run_info/
01_HPO_patient_clustering/              authoritative precomputed HPO results
02_HPO_cluster_SV_gene_analysis/        HPO-cluster recurrence/convergence
03_integrated/                          patient/SV/gene ranked outputs
plots/00_HPO_clustering_bundle/         original HPO bundle plots
plots/01_core_HPO_SV/                   core HPO/SV plots
plots/02_HPO_cluster_group_based/       retained group plot suite
plots/03_individual_patient/            retained per-patient A-D convergence plots

INTERPRETATION
--------------
HPO-cluster recurrence/convergence is supporting evidence only. HPRC
cohort-specific status is not proof of pathogenicity or global novelty.
"""
    (public_out / "README_RESULTS.txt").write_text(text, encoding="utf-8")


def run(config_path: Path) -> None:
    config_path = config_path.resolve()
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    config_dir = config_path.parent
    package_dir = Path(__file__).resolve().parent
    engine_dir = package_dir / "_engine"

    paths = cfg.get("paths", {})
    input_dir = resolve_config_path(paths["sv_input_dir"], config_dir, package_dir)
    source_sv = discover_sv_input(input_dir, clean(paths.get("sv_input_file", "")))
    metadata_path = resolve_config_path(paths.get("sample_metadata", "data/sample_patient_metadata.tsv"), config_dir, package_dir)
    patient_hpo_path = resolve_config_path(paths.get("patient_hpo", "data/patient_hpo_long.csv"), config_dir, package_dir)
    hpo_obo_path = resolve_config_path(paths["hpo_obo"], config_dir, package_dir)
    gene_hpo_path = resolve_config_path(paths["gene_hpo_tsv"], config_dir, package_dir)
    precomputed_results_dir = resolve_config_path(paths["hpo_clustering_results_dir"], config_dir, package_dir)

    gtf_cfg = dict(cfg.get("genomic_validation", {}))
    gtf_enabled = as_bool(gtf_cfg.get("enabled", False), default=False)
    gtf_path = None
    if gtf_enabled:
        gtf_value = clean(gtf_cfg.get("gtf_path", paths.get("gencode_gtf", "")))
        if not gtf_value:
            raise ValueError("genomic_validation.enabled=true but no GTF path was configured")
        gtf_path = resolve_config_path(gtf_value, config_dir, package_dir)

    for label, required_path in [
        ("SV input", source_sv),
        ("sample metadata", metadata_path),
        ("authoritative patient HPO", patient_hpo_path),
        ("HPO OBO", hpo_obo_path),
        ("gene-HPO TSV", gene_hpo_path),
        ("precomputed HPO clustering results", precomputed_results_dir),
    ]:
        if not required_path.exists():
            raise FileNotFoundError(f"Required {label} not found: {required_path}")
    if gtf_path is not None and not gtf_path.exists():
        raise FileNotFoundError(f"Required GENCODE GTF not found: {gtf_path}")

    public_out = resolve_config_path(paths["output_dir"], config_dir, package_dir)
    ensure_dir(public_out)
    work = public_out / "_work"
    if work.exists():
        shutil.rmtree(work)
    work_input = ensure_dir(work / "input")
    core_results = work / "core_results"
    log_path = public_out / "00_run_info" / "pipeline.log"
    ensure_dir(log_path.parent)

    try:
        confirmation, annotation_master, analyzed_metadata_path, analyzed_patient_hpo_path, preprocess_audit = preprocess_sv_table(
            source_sv, metadata_path, patient_hpo_path, work_input,
            gtf_path=gtf_path,
            gtf_validation_cfg=gtf_cfg,
            gtf_audit_dir=public_out / "00_run_info" if gtf_path is not None else None,
        )
        write_tsv(preprocess_audit, public_out / "00_run_info" / "input_preprocessing_audit.tsv")

        print("[2/5] Running SV/HPO core using FIXED precomputed HPO patient clusters")
        core_cfg = build_core_config(
            cfg, package_dir, config_dir, confirmation, annotation_master,
            analyzed_metadata_path, analyzed_patient_hpo_path, core_results
        )
        core_cfg_path = work / "core_config.generated.json"
        core_cfg_path.write_text(json.dumps(core_cfg, indent=2), encoding="utf-8")
        tee_subprocess(
            [sys.executable, str(engine_dir / "run_pipeline.py"), "--config", str(core_cfg_path)],
            log_path, cwd=engine_dir,
        )

        print("[3/5] Generating retained HPO-cluster group + individual plot suite")
        if bool(cfg.get("visualization", {}).get("full_plot_suite", True)):
            group_vis_cfg = build_group_visual_config(cfg, package_dir, config_dir)
            group_vis_cfg_path = work / "group_visual_config.generated.json"
            group_vis_cfg_path.write_text(json.dumps(group_vis_cfg, indent=2), encoding="utf-8")
            tee_subprocess(
                [sys.executable, str(engine_dir / "v1p4_core.py"), "--results", str(core_results), "--config", str(group_vis_cfg_path)],
                log_path, cwd=engine_dir,
            )
        else:
            print("      full_plot_suite=false; rich HPO-cluster plot layer skipped")

        print("[4/5] Publishing HPO-cluster-only results; node analysis is disabled")
        manifest = collect_public_outputs_precomputed(core_results, public_out, preprocess_audit, precomputed_results_dir)
        (public_out / "00_run_info" / "public_output_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        write_results_readme(public_out, source_sv, cfg, manifest)
        shutil.copy2(config_path, public_out / "00_run_info" / "config.used.json")

        print("[5/5] Finalizing")
        keep_work = bool(cfg.get("runtime", {}).get("keep_internal_work", False))
        if not keep_work:
            shutil.rmtree(work)
            print("      Removed verbose internal engine outputs (_work).")
        else:
            print(f"      Internal engine outputs retained: {work}")

        print("\n============================================================")
        print("SV + PRECOMPUTED HPO-CLUSTER ANALYSIS COMPLETE")
        print("============================================================")
        print(f"SV input : {source_sv}")
        print(f"HPO groups: {precomputed_results_dir / 'patient_clusters.csv'}")
        print(f"Output   : {public_out}")
        print("Node walk: DISABLED")

    except Exception:
        ensure_dir(public_out / "00_run_info")
        with (public_out / "00_run_info" / "FAILED.txt").open("w", encoding="utf-8") as fh:
            fh.write(traceback.format_exc())
        print("\n[FAILED] Internal _work retained for debugging:")
        print(f"  {work}")
        raise


def main() -> None:
    ap = argparse.ArgumentParser(
        description="SV + HPO analysis using authoritative precomputed HPO patient clusters; no node walk"
    )
    ap.add_argument(
        "--config",
        default=str(Path(__file__).resolve().parents[2] / "config.precomputed_hpo.json"),
        help="JSON config",
    )
    args = ap.parse_args()
    run(Path(args.config))


if __name__ == "__main__":
    main()
