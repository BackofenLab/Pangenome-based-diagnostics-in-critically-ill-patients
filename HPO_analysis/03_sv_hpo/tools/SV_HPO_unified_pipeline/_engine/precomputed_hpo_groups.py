                      
"""Adapter for the frozen/precomputed HPO patient-clustering bundle.

This module NEVER recalculates patient clustering. It converts the authoritative
bundle outputs (patient_clusters.csv + organ-system similarity matrix) into the
compatibility tables expected by the SV/HPO group-analysis engine.
"""
from __future__ import annotations

from pathlib import Path
from typing import Mapping, Optional
import shutil

import numpy as np
import pandas as pd


def _clean(x, default=""):
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    s = str(x).strip()
    return default if s.lower() in {"", ".", "nan", "none", "na", "null", "<na>"} else s


def _norm_pid(x):
    s = _clean(x)
    if not s:
        return ""
    try:
        return str(int(float(s)))
    except Exception:
        return s.removeprefix("P")


def _split_semicolon(x):
    return [z.strip() for z in _clean(x).split(";") if z.strip()]


def _split_signature(x):
    return [z.strip() for z in _clean(x).split("+") if z.strip()]


def _require(path: Path, label: str) -> Path:
    if not path.exists():
        raise FileNotFoundError(f"Missing precomputed HPO {label}: {path}")
    return path


def _resolve(value, base: Path) -> Path:
    p = Path(str(value))
    if p.is_absolute():
        return p
    return (base / p).resolve()




def _first_existing(df: pd.DataFrame, names):
    return next((c for c in names if c in df.columns), None)


def _canonical_hpo_compat(patient_hpo: pd.DataFrame, pc: pd.DataFrame) -> pd.DataFrame:
    """Return the exact HPO schema required by the retained v1p4 plot layer.

    This is an adapter only: it never maps new phenotypes, traverses the ontology,
    or changes the authoritative precomputed patient-cluster assignments.
    """
    h = patient_hpo.copy()

    pid_col = _first_existing(h, ["patient_id", "patient", "s"])
    if pid_col is None:
        raise KeyError("Precomputed-HPO compatibility input requires patient_id/patient/s")
    if pid_col != "patient_id":
        h["patient_id"] = h[pid_col]
    h["patient_id"] = h["patient_id"].map(_norm_pid)

    id_col = _first_existing(h, [
                                                                   
        "patient_hpo_id",
                                     
        "hpo_id", "resolved_hpo_id", "best_hpo_id",
        "best_candidate_hpo_id", "HPO_ID",
    ])
    if id_col is None:
        raise KeyError(
            "Precomputed-HPO compatibility input has no HPO ID column. "
            "Expected hpo_core canonical patient_hpo_id or a supported source alias: "
            "hpo_id, resolved_hpo_id, best_hpo_id, best_candidate_hpo_id, HPO_ID. "
            f"Observed columns: {list(h.columns)}"
        )
    h["hpo_id"] = h[id_col].map(_clean)

    term_col = _first_existing(h, [
                                   
        "patient_hpo_term",
                                     
        "mapped_hpo_term", "hpo_term", "resolved_hpo_term",
        "best_hpo_term", "best_candidate_term", "term",
    ])
    if term_col is None:
        h["hpo_term"] = h["hpo_id"]
    else:
        h["hpo_term"] = h[term_col].map(lambda x: _clean(x, "."))
    h["mapped_hpo_term"] = h["hpo_term"]

    score_col = _first_existing(h, [
                                   
        "patient_similarity",
                                     
        "mapping_similarity", "similarity", "resolved_similarity",
        "best_similarity", "best_candidate_similarity",
    ])
    if score_col is None:
        h["mapping_similarity"] = 1.0
    else:
        h["mapping_similarity"] = pd.to_numeric(h[score_col], errors="coerce").fillna(1.0).clip(0.0, 1.0)

    if "trait_weight" not in h.columns:
        h["trait_weight"] = h["mapping_similarity"]
    else:
        h["trait_weight"] = pd.to_numeric(h["trait_weight"], errors="coerce").fillna(h["mapping_similarity"]).clip(0.0, 1.0)

    valid_hpo = h["hpo_id"].astype(str).str.fullmatch(r"HP:\d{7}", na=False)
    h = h.loc[valid_hpo].copy()

    allowed = set(pc["patient_id"].astype(str))
    h = h[h["patient_id"].isin(allowed)].copy()
    group_map = pc.set_index("patient_id")["hierarchy_group"].to_dict()
    h["hierarchy_group"] = h["patient_id"].map(group_map)
    h["analysis_trait_role"] = "OBSERVED_PRECOMPUTED_HPO"
    h["hierarchy_adapter_source"] = "PRECOMPUTED_HPO_BUNDLE_OBSERVED_TERM"

    required = [
        "patient_id", "hpo_id", "hpo_term", "mapped_hpo_term",
        "mapping_similarity", "trait_weight", "hierarchy_group",
    ]
    missing = [c for c in required if c not in h.columns]
    if missing:
        raise KeyError(f"Internal HPO compatibility adapter failed to create columns: {missing}")
    if h.empty:
        raise ValueError("HPO compatibility adapter produced zero valid HP:xxxxxxx observations")
    if h["hierarchy_group"].isna().any():
        bad = sorted(h.loc[h["hierarchy_group"].isna(), "patient_id"].astype(str).unique())
        raise ValueError(f"HPO compatibility rows lack a precomputed cluster assignment: {bad}")

    front = required + [c for c in h.columns if c not in required]
    return h[front].drop_duplicates(["patient_id", "hpo_id"], keep="first").reset_index(drop=True)


def _canonical_system_compat(pc: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for r in pc.itertuples(index=False):
        systems = _split_semicolon(getattr(r, "organ_systems", ""))
        ids = _split_semicolon(getattr(r, "organ_system_ids", ""))
        id_map = dict(zip(systems, ids)) if len(systems) == len(ids) else {}
        nsys = max(len(systems), 1)
        primary = _clean(getattr(r, "primary_system", ""))
        for system in systems:
            rows.append({
                "patient_id": str(r.patient_id),
                "hierarchy_group": int(r.hierarchy_group),
                "system_name": system,
                "phenotype_system": system,
                "system_id": id_map.get(system, ""),
                "phenotype_system_id": id_map.get(system, ""),
                "system_score": 1.0,
                "system_share": 1.0 / nsys,
                "group_weight": 1.0 / nsys,
                "system_role": "PRIMARY_SYSTEM" if system == primary else "SECONDARY_SYSTEM",
                "membership": "PRIMARY" if system == primary else "SECONDARY",
                "system_source": "PRECOMPUTED_ORGAN_SYSTEM_PRESENCE",
            })
    out = pd.DataFrame(rows)
    required = ["patient_id", "hierarchy_group", "system_name", "system_share", "system_role"]
    missing = [c for c in required if c not in out.columns]
    if missing:
        raise KeyError(f"Internal system compatibility adapter failed to create columns: {missing}")
    if out.empty:
        raise ValueError("System compatibility adapter produced zero organ-system rows")
    return out


def _write_v1p4_schema_audit(hpo_compat: pd.DataFrame, system_compat: pd.DataFrame, outdir: Path) -> None:
    rows = []
    specs = {
        "hpo_compat": (hpo_compat, ["patient_id", "hpo_id", "hpo_term", "mapped_hpo_term", "mapping_similarity", "trait_weight", "hierarchy_group"]),
        "system_compat": (system_compat, ["patient_id", "hierarchy_group", "system_name", "system_share", "system_role"]),
    }
    for name, (df, required) in specs.items():
        for col in required:
            rows.append({"table": name, "required_column": col, "present": col in df.columns, "n_rows": len(df)})
    pd.DataFrame(rows).to_csv(outdir / "V1P4_COMPATIBILITY_SCHEMA_AUDIT.tsv", sep="\t", index=False)


def _winner_metrics(results_dir: Path) -> dict:
    out = {
        "method": "Organ-system Jaccard",
        "best_k": np.nan,
        "best_silhouette": np.nan,
        "stability_mean": np.nan,
    }
    p = results_dir / "method_benchmark.csv"
    if p.exists():
        d = pd.read_csv(p)
        if not d.empty:
            if "rank" in d.columns:
                d = d.sort_values("rank")
            r = d.iloc[0]
            out["method"] = _clean(r.get("method"), out["method"])
            out["best_k"] = pd.to_numeric(pd.Series([r.get("best_k_non_singleton")]), errors="coerce").iloc[0]
            out["best_silhouette"] = pd.to_numeric(pd.Series([r.get("best_silhouette")]), errors="coerce").iloc[0]
            out["stability_mean"] = pd.to_numeric(pd.Series([r.get("stability_mean")]), errors="coerce").iloc[0]
    return out


def load_precomputed_hpo_grouping(
    patient_hpo: pd.DataFrame,
    metadata: pd.DataFrame,
    outdir: Path | str,
    cfg: Optional[Mapping] = None,
):
    """Load precomputed HPO clusters and emit group-analysis compatibility tables.

    Returns the 7 compatibility tables expected by the retained downstream HPO-cluster engine:
    patient_summary, membership, definitions, group_hpo_long, pair_df,
    cluster_summary, enrichment.
    """
    cfg = dict(cfg or {})
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    results_value = cfg.get("precomputed_results_dir") or cfg.get("results_dir")
    if not results_value:
        raise ValueError("phenotype_hierarchy.precomputed_results_dir is required in precomputed mode")
    results_dir = Path(str(results_value)).expanduser().resolve()

    patient_clusters_path = _require(results_dir / "patient_clusters.csv", "patient_clusters.csv")
    similarity_path = _require(results_dir / "similarity_organ_system_jaccard.csv", "organ-system similarity matrix")
    cluster_summary_path = _require(results_dir / "cluster_summary.csv", "cluster_summary.csv")

    pc = pd.read_csv(patient_clusters_path, dtype={"patient_id": str})
    required = {"patient_id", "cluster", "cluster_signature", "hpo_ids", "hpo_labels", "organ_systems"}
    missing = sorted(required - set(pc.columns))
    if missing:
        raise KeyError(f"Precomputed patient_clusters.csv is missing required columns: {missing}")
    pc["patient_id"] = pc["patient_id"].map(_norm_pid)
    pc["cluster"] = pd.to_numeric(pc["cluster"], errors="raise").astype(int)

    md = metadata.copy()
    md["patient_id"] = md["patient_id"].map(_norm_pid)
    analyzed = set(md["patient_id"].astype(str))
    precomp = set(pc["patient_id"].astype(str))
    missing_patients = sorted(analyzed - precomp, key=lambda x: int(x) if x.isdigit() else x)
    if missing_patients:
        raise ValueError(
            "Analyzed SV cohort contains patients absent from the precomputed HPO clustering: "
            + ",".join(missing_patients)
        )
    pc = pc[pc["patient_id"].isin(analyzed)].copy()
    if pc["patient_id"].duplicated().any():
        bad = pc.loc[pc["patient_id"].duplicated(False), "patient_id"].tolist()
        raise ValueError(f"Precomputed HPO clustering has duplicate patient assignments: {bad}")

    metrics = _winner_metrics(results_dir)
    pc["hierarchy_group"] = pc["cluster"].astype(int)
    pc["exploratory_hpo_cluster"] = pc["cluster"].astype(int)
    pc["grouping_method"] = metrics["method"]
    pc["best_silhouette"] = metrics["best_silhouette"]
    pc["cluster_evidence"] = "PRECOMPUTED_AUTHORITATIVE_HPO_BUNDLE"

                                                                                   
    pc["primary_system"] = pc["cluster_signature"].map(lambda x: (_split_signature(x) or ["Unknown"])[0])
    pc["secondary_systems"] = pc["cluster_signature"].map(lambda x: ";".join((_split_signature(x) or [])[1:]))
    pc["primary_traits"] = pc["hpo_labels"].map(lambda x: ";".join(_split_semicolon(x)[:5]))

    members = (
        pc.groupby("hierarchy_group")["patient_id"]
        .agg(lambda s: ",".join(sorted(set(map(str, s)), key=lambda z: int(z) if z.isdigit() else z)))
        .to_dict()
    )
    sizes = pc.groupby("hierarchy_group")["patient_id"].nunique().to_dict()
    pc["hierarchy_group_members"] = pc["hierarchy_group"].map(members)
    pc["hierarchy_group_size"] = pc["hierarchy_group"].map(sizes).astype("Int64")

    meta_cols = [c for c in [
        "patient_id", "sample_base", "Gender", "Age_at_Presentation_days",
        "Nationality", "Ancestry", "Clinical_Presentation",
    ] if c in md.columns]
    patient_summary = pc.merge(md[meta_cols], on="patient_id", how="left", validate="one_to_one")

                                                                                     
                                                                                   
                                                                               
                                                                                     
    membership_rows = []
    for r in pc.itertuples(index=False):
        systems = _split_semicolon(getattr(r, "organ_systems", ""))
        ids = _split_semicolon(getattr(r, "organ_system_ids", ""))
        id_map = dict(zip(systems, ids)) if len(systems) == len(ids) else {}
        for system in systems:
            membership_rows.append({
                "patient_id": str(r.patient_id),
                "phenotype_system": system,
                "phenotype_system_id": id_map.get(system, ""),
                "membership": "PRIMARY",
                "group_weight": 1.0,
                "membership_source": "PRECOMPUTED_ORGAN_SYSTEM_PRESENCE",
                "hierarchy_group": int(r.hierarchy_group),
            })
    membership = pd.DataFrame(membership_rows)

                                                                                             
                                                    
    hpo_rows = []
    for r in pc.itertuples(index=False):
        ids = _split_semicolon(getattr(r, "hpo_ids", ""))
        labels = _split_semicolon(getattr(r, "hpo_labels", ""))
        for i, hid in enumerate(ids):
            hpo_rows.append({
                "patient_id": str(r.patient_id),
                "group": f"C{int(r.hierarchy_group)}",
                "membership": "PRIMARY",
                "group_weight": 1.0,
                "membership_source": "PRECOMPUTED_CLUSTER_HPO_TERM_COMPAT",
                "hpo_id": hid,
                "hpo_term": labels[i] if i < len(labels) else hid,
                "trait_role": "PRECOMPUTED_BUNDLE_TERM",
            })
    group_hpo_long = pd.DataFrame(hpo_rows)

    sim = pd.read_csv(similarity_path, index_col=0)
    sim.index = sim.index.map(_norm_pid)
    sim.columns = [_norm_pid(c) for c in sim.columns]
    wanted = [p for p in pc["patient_id"].astype(str).tolist() if p in sim.index and p in sim.columns]
    if set(wanted) != set(pc["patient_id"].astype(str)):
        absent = sorted(set(pc["patient_id"].astype(str)) - set(wanted))
        raise ValueError(f"Precomputed organ-system similarity matrix is missing patients: {absent}")
    sim = sim.loc[wanted, wanted]
    gmap = pc.set_index("patient_id")["hierarchy_group"].to_dict()
    pair_rows = []
    for i, a in enumerate(wanted):
        for b in wanted[i + 1:]:
            v = float(pd.to_numeric(pd.Series([sim.loc[a, b]]), errors="coerce").iloc[0])
            pair_rows.append({
                "patient_a": a,
                "patient_b": b,
                                                                                 
                                                                                      
                "hpo_similarity_bma": v,
                "precomputed_organ_system_jaccard": v,
                "similarity_method": "Organ-system Jaccard (precomputed bundle)",
                "hierarchy_group_a": gmap[a],
                "hierarchy_group_b": gmap[b],
                "same_hierarchy_group": gmap[a] == gmap[b],
            })
    pair_df = pd.DataFrame(pair_rows)

    cluster_summary = pd.read_csv(cluster_summary_path)
    if "cluster" in cluster_summary.columns:
        cluster_summary["cluster"] = pd.to_numeric(cluster_summary["cluster"], errors="coerce").astype("Int64")
        cluster_summary = cluster_summary[cluster_summary["cluster"].isin(sorted(set(pc["hierarchy_group"])))].copy()
        analyzed_members = pc.groupby("hierarchy_group")["patient_id"].agg(lambda s: ",".join(sorted(set(map(str, s)), key=lambda z: int(z) if z.isdigit() else z))).to_dict()
        analyzed_sizes = pc.groupby("hierarchy_group")["patient_id"].nunique().to_dict()
        cluster_summary["n_patients_analyzed_SV_cohort"] = cluster_summary["cluster"].map(analyzed_sizes).fillna(0).astype(int)
        cluster_summary["patients_analyzed_SV_cohort"] = cluster_summary["cluster"].map(analyzed_members).fillna("")

    ep = results_dir / "cluster_organ_prevalence_and_enrichment.csv"
    enrichment = pd.read_csv(ep) if ep.exists() else pd.DataFrame()

    definitions = pd.DataFrame([
        {
            "field": "hierarchy_group",
            "meaning": "Authoritative cluster assignment imported from HPO_patient_clustering_analysis_bundle/results/patient_clusters.csv",
            "causal_rank_bonus": "secondary HPO-cluster recurrent-gene evidence only",
        },
        {
            "field": "grouping_method",
            "meaning": "Precomputed Organ-system Jaccard + average-linkage hierarchical clustering; grouping is not recomputed in this pipeline",
            "causal_rank_bonus": False,
        },
        {
            "field": "membership",
            "meaning": "PRIMARY is a compatibility token meaning organ-system PRESENT in the precomputed bundle; it does not claim a unique primary organ",
            "causal_rank_bonus": False,
        },
        {
            "field": "hpo_similarity_bma",
            "meaning": "Compatibility column containing PRECOMPUTED ORGAN-SYSTEM JACCARD for group-recurrence coherence; it is not semantic BMA",
            "causal_rank_bonus": "used only inside HPO-cluster convergence/group recurrence",
        },
        {
            "field": "node_walk",
            "meaning": "DISABLED/REMOVED. No hierarchical node discovery, node ranking, or node convergence is run.",
            "causal_rank_bonus": False,
        },
    ])


                                                                        
                                             
                                                                        
                                                                            
                                                                             
                                                                          
                                                              
    hpo_compat = _canonical_hpo_compat(patient_hpo, pc)
    system_compat = _canonical_system_compat(pc)
    _write_v1p4_schema_audit(hpo_compat, system_compat, outdir)

    hpo_compat.to_csv(outdir / "05_patient_hpo_hierarchy_annotated.tsv", sep="\t", index=False)
    system_compat.to_csv(outdir / "06_patient_hpo_system_scores_long.tsv", sep="\t", index=False)

                                                  
    patient_summary.to_csv(outdir / "16_patient_primary_secondary_trait_summary.tsv", sep="\t", index=False)
    membership.to_csv(outdir / "17_patient_phenotype_system_membership_long.tsv", sep="\t", index=False)
    group_hpo_long.to_csv(outdir / "18_phenotype_system_hpo_terms_long.tsv", sep="\t", index=False)
    pair_df.to_csv(outdir / "19_patient_pair_hierarchy_similarity.tsv", sep="\t", index=False)
    cluster_summary.to_csv(outdir / "20_exploratory_cluster_summary.tsv", sep="\t", index=False)
    enrichment.to_csv(outdir / "21_cluster_hierarchy_enrichment.tsv", sep="\t", index=False)
    definitions.to_csv(outdir / "22_v6p2_grouping_definitions.tsv", sep="\t", index=False)
    shutil.copy2(patient_clusters_path, outdir / "PRECOMPUTED_patient_clusters.authoritative.csv")
    shutil.copy2(similarity_path, outdir / "PRECOMPUTED_similarity_organ_system_jaccard.authoritative.csv")

    return patient_summary, membership, definitions, group_hpo_long, pair_df, cluster_summary, enrichment
