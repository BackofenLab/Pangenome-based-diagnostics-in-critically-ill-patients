                      
"""Hierarchy-aware recurrent-gene learning for SV-HPO v6p2.

The dendrogram-derived hierarchy_group is used as a biological neighborhood.
Within each group, v6p2 asks:
  1) does the same gene recur in multiple patients with independent SV events?
  2) how similar are those patients in HPO space?
  3) how well does the gene's HPO profile match the group's consensus phenotype?
  4) are the underlying SVs rare, technically supported and functionally relevant?

The resulting HIERARCHY_GENE_FOCUS_SCORE_V6P2 is a transparent secondary
ranking signal. It never overrides the effective-rarity gate or an entire
patient-gene HPO evidence tier.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Mapping, Optional
import math
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import hpo_hierarchy_grouping as hh

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def _clean(x, default=""):
    if x is None or (isinstance(x, float) and np.isnan(x)) or pd.isna(x):
        return default
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def _norm_pid(x):
    s = _clean(x)
    if not s:
        return ""
    try:
        return str(int(float(s)))
    except Exception:
        d = "".join(ch for ch in s if ch.isdigit())
        return str(int(d)) if d else s


def _safe(x, max_len=72):
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", _clean(x, "Unknown")).strip("._") or "Unknown"
    if len(s) <= max_len:
        return s
    import hashlib
    return s[: max_len - 11] + "_" + hashlib.md5(s.encode()).hexdigest()[:10]


def _save(fig, base: Path, cfg: Mapping):
    base.parent.mkdir(parents=True, exist_ok=True)
    files = []
    dpi = int(cfg.get("dpi", 300))
    if bool(cfg.get("save_png", True)):
        p = base.with_suffix(".png")
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        files.append(str(p))
    if bool(cfg.get("save_svg", True)):
        p = base.with_suffix(".svg")
        fig.savefig(p, bbox_inches="tight")
        files.append(str(p))
    plt.close(fig)
    return files


def _column_series(df: pd.DataFrame, column: str, default=np.nan) -> pd.Series:
    """Return a column-aligned Series even when *column* is absent.

    DataFrame.get(column, scalar_default) returns the scalar itself when the
    column is missing.  Downstream pandas methods such as .clip()/.fillna()
    then fail on GT-only inputs that legitimately lack read-validation fields.
    """
    if column in df.columns:
        return df[column]
    return pd.Series(default, index=df.index)


def _numeric_series(df: pd.DataFrame, column: str, default=np.nan) -> pd.Series:
    return pd.to_numeric(_column_series(df, column, default), errors="coerce")


def _technical_quality_score(df: pd.DataFrame) -> pd.Series:
    tech_col = next((c for c in ["EVENT_TECHNICAL_TIER_V5", "EVENT_TECHNICAL_TIER_V4", "TECHNICAL_CONFIDENCE"] if c in df.columns), None)
    tier_map = {"VERY_HIGH": 1.00, "HIGH": 0.85, "REVIEW": 0.60, "UNASSESSED": 0.45, "MODERATE": 0.55, "LOW": 0.25, "FAIL": 0.0}
    tier = (
        df[tech_col].astype(str).str.upper().map(tier_map).fillna(0.45)
        if tech_col
        else pd.Series(0.45, index=df.index, dtype=float)
    )

                                                                       
                                                                          
                                                                              
                                        
    validity = _numeric_series(df, "SV_VALIDITY_SCORE").clip(0, 100).div(100).fillna(tier)
    artifact = (1.0 - _numeric_series(df, "ARTIFACT_RISK_SCORE").clip(0, 100).div(100)).fillna(tier)
    confirm = _numeric_series(df, "bam_confirm_ratio").clip(0, 1).fillna(tier)
    return (0.45 * tier + 0.20 * validity + 0.20 * artifact + 0.15 * confirm).clip(0, 1)


def _functional_consequence_score(df: pd.DataFrame) -> pd.Series:
    scores = []
    for _, r in df.iterrows():
        region = _clean(r.get("region_class", "")).lower()
        loc2 = _clean(r.get("Location2", "")).lower()
        frames = str(r.get("any_frameshift", r.get("Frameshift", ""))).lower() in {"1", "true", "yes", "y"}
        cds = pd.to_numeric(pd.Series([r.get("Overlapped_CDS_length_max", r.get("Overlapped_CDS_length", 0))]), errors="coerce").fillna(0).iloc[0]
        splice_dist = pd.to_numeric(pd.Series([r.get("Dist_nearest_SS", np.nan)]), errors="coerce").iloc[0]
                                                                             
                                                                             
                                         
        if frames and cds > 0:
            v = 1.00
        elif pd.notna(splice_dist) and abs(float(splice_dist)) <= 2:
            v = 0.90
        elif cds > 0:
            v = 0.80
        elif region == "exonic" and "utr" in loc2:
            v = 0.40
        elif region == "exonic":
            v = 0.55
        elif region == "mixed_spanning":
            v = 0.45
        elif region == "intronic":
            v = 0.22
        else:
            v = 0.10
        scores.append(v)
    return pd.Series(scores, index=df.index, dtype=float)


def _prepare_hpo(patient_hpo: pd.DataFrame, terms, alt_to_id, children):
    x = patient_hpo.copy()
    x["patient_id"] = x["patient_id"].map(_norm_pid)
    id_col = next((c for c in ["hpo_id", "patient_hpo_id", "HPO_ID"] if c in x.columns), None)
    term_col = next((c for c in ["hpo_term", "patient_hpo_term", "mapped_hpo_term", "term"] if c in x.columns), None)
    sim_col = next((c for c in ["similarity", "patient_similarity", "mapping_similarity"] if c in x.columns), None)
    if id_col is None:
        return pd.DataFrame(), None
    out = pd.DataFrame({
        "patient_id": x["patient_id"],
        "hpo_id": x[id_col].astype(str).map(lambda z: alt_to_id.get(z, z)),
        "mapped_hpo_term": x[term_col].astype(str) if term_col else x[id_col].astype(str),
        "mapping_similarity": pd.to_numeric(x[sim_col], errors="coerce").fillna(1.0) if sim_col else 1.0,
    })
    out = out[out["hpo_id"].isin(terms)].drop_duplicates(["patient_id", "hpo_id"])
    funcs = hh.build_ontology_functions(terms, children)
    ancestors, descendants, intrinsic_ic, depth, root_branches, top_branches, lin_similarity = funcs
    out = hh.annotate_term_roles(out, terms, ancestors, intrinsic_ic, depth, top_branches)
    return out, (ancestors, intrinsic_ic, lin_similarity)


def _gene_profiles(gene_hpo: pd.DataFrame, terms, alt_to_id, min_similarity=0.0):
    if gene_hpo is None or gene_hpo.empty:
        return {}
    x = gene_hpo.copy()
    gene_col = next((c for c in ["Gene_name", "gene", "gene_symbol"] if c in x.columns), None)
    id_col = next((c for c in ["hpo_id", "HPO_ID", "gene_hpo_id"] if c in x.columns), None)
    sim_col = next((c for c in ["similarity", "gene_similarity", "mapping_similarity"] if c in x.columns), None)
    if not gene_col or not id_col:
        return {}
    x[gene_col] = x[gene_col].astype(str).str.strip()
    x[id_col] = x[id_col].astype(str).map(lambda z: alt_to_id.get(z, z))
    x = x[x[id_col].isin(terms)]
    if sim_col:
        x[sim_col] = pd.to_numeric(x[sim_col], errors="coerce").fillna(0)
        x = x[x[sim_col].ge(float(min_similarity))]
    return x.groupby(gene_col)[id_col].agg(lambda s: tuple(sorted(set(s)))).to_dict()


def _group_consensus_profiles(hpo_annot: pd.DataFrame, patient_summary: pd.DataFrame, intrinsic_ic, cfg):
    min_frac = float(cfg.get("group_consensus_min_fraction", 0.25))
    min_pat = int(cfg.get("group_consensus_min_patients", 2))
    ps = patient_summary.copy()
    ps["patient_id"] = ps["patient_id"].map(_norm_pid)
    group_col = "hierarchy_group"
    p2g = ps.set_index("patient_id")[group_col].to_dict()
    h = hpo_annot.copy()
    h["hierarchy_group"] = h["patient_id"].map(p2g)
    h = h[h["analysis_trait_role"].eq("PRIMARY_DIRECT")].copy()
    rows = []
    profiles = {}
    for group, gpatients in ps.groupby(group_col):
        members = set(gpatients["patient_id"])
        size = len(members)
        sub = h[h["patient_id"].isin(members)]
        counts = sub.groupby(["hpo_id", "mapped_hpo_term"])["patient_id"].nunique().reset_index(name="n_patients")
        threshold = 1 if size <= 1 else min(size, max(min_pat, int(math.ceil(min_frac * size))))
        counts["group_size"] = size
        counts["prevalence"] = counts["n_patients"] / max(size, 1)
        counts["intrinsic_ic"] = counts["hpo_id"].map(intrinsic_ic)
        counts["consensus_weight"] = counts["prevalence"] * counts["intrinsic_ic"].fillna(0)
        chosen = counts[counts["n_patients"].ge(threshold)].copy()
        if chosen.empty and not counts.empty:
            chosen = counts.sort_values(["n_patients", "consensus_weight"], ascending=False).head(min(10, len(counts))).copy()
        chosen["hierarchy_group"] = group
        chosen["consensus_threshold_patients"] = threshold
        chosen["is_consensus_term"] = True
        rows.append(chosen)
        profiles[group] = {r.hpo_id: float(max(r.consensus_weight, 1e-6)) for r in chosen.itertuples()}
    return profiles, (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame())


def _weighted_group_gene_similarity(profile_weights, gene_terms, lin_similarity, threshold=0.5):
    if not profile_weights or not gene_terms:
        return 0.0, 0.0, 0.0
    vals = []
    weights = []
    for h, w in profile_weights.items():
        best = max((lin_similarity(h, g) for g in gene_terms), default=0.0)
        vals.append(best)
        weights.append(float(w))
    weights = np.asarray(weights, dtype=float)
    vals = np.asarray(vals, dtype=float)
    if weights.sum() <= 0:
        weights = np.ones_like(vals)
    directional = float(np.average(vals, weights=weights))
    coverage = float(np.average((vals >= float(threshold)).astype(float), weights=weights))
                                                                  
    bma = float(hh.best_match_average(set(profile_weights), set(gene_terms), lin_similarity))
    return directional, coverage, bma


def _pair_lookup(pair_df: pd.DataFrame):
    d = {}
    if pair_df is None or pair_df.empty:
        return d
    for r in pair_df.itertuples(index=False):
        a, b = _norm_pid(getattr(r, "patient_a")), _norm_pid(getattr(r, "patient_b"))
        v = float(getattr(r, "hpo_similarity_bma"))
        d[(a, b)] = d[(b, a)] = v
    return d


def _mean_pair_similarity(patients, lookup):
    p = sorted(set(map(_norm_pid, patients)))
    if len(p) < 2:
        return 0.0
    vals = [lookup.get((p[i], p[j]), 0.0) for i in range(len(p)) for j in range(i + 1, len(p))]
    return float(np.mean(vals)) if vals else 0.0


def _aggregate_top_table(x: pd.DataFrame, stratum: str, top_n=20):
    if stratum not in x.columns or x.empty:
        return pd.DataFrame()
    keys = [c for c in ["patient_id", "_event_key_v4", "Gene_name"] if c in x.columns]
    d = x.drop_duplicates(keys).copy() if keys else x.copy()
    agg = {
        "n_patients": ("patient_id", "nunique"),
        "n_unique_svs": ("_event_key_v4", "nunique") if "_event_key_v4" in d.columns else ("Gene_name", "size"),
        "max_patient_hpo_score": ("final_patient_hpo_score", "max"),
        "mean_sv_quality": ("sv_quality_score_v6p2", "mean"),
        "max_hierarchy_focus": ("hierarchy_group_gene_focus_score_v6p2", "max"),
        "mean_hierarchy_focus": ("hierarchy_group_gene_focus_score_v6p2", "mean"),
        "max_integrated_score": ("INTEGRATED_PRIORITY_SCORE_V6P2", "max") if "INTEGRATED_PRIORITY_SCORE_V6P2" in d.columns else ("hierarchy_group_gene_focus_score_v6p2", "max"),
    }
    g = d.groupby([stratum, "Gene_name"], dropna=False).agg(**agg).reset_index()
    g = g.sort_values([stratum, "n_patients", "max_hierarchy_focus", "max_patient_hpo_score", "mean_sv_quality"], ascending=[True, False, False, False, False])
    g["gene_rank_within_stratum"] = g.groupby(stratum).cumcount() + 1
    return g[g["gene_rank_within_stratum"].le(int(top_n))].copy()


def analyze_hierarchy_gene_recurrence(
    merged: pd.DataFrame,
    patient_summary: pd.DataFrame,
    pair_df: pd.DataFrame,
    patient_hpo: pd.DataFrame,
    gene_hpo: pd.DataFrame,
    hpo_obo: Path | str,
    outdir: Path | str,
    cfg: Optional[Mapping] = None,
):
    cfg = dict(cfg or {})
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    top_n = int(cfg.get("top_genes_n", 20))

    x = merged.copy()
    x["patient_id"] = x["patient_id"].map(_norm_pid)
    ps = patient_summary.copy()
    ps["patient_id"] = ps["patient_id"].map(_norm_pid)
    if "hierarchy_group" not in ps.columns and "exploratory_hpo_cluster" in ps.columns:
        ps["hierarchy_group"] = ps["exploratory_hpo_cluster"]
    p2g = ps.set_index("patient_id")["hierarchy_group"].to_dict()
    x["hierarchy_group"] = x["patient_id"].map(p2g)

    rare_col = next((c for c in ["causal_rarity_eligible_v6", "causal_rarity_eligible_v5p3"] if c in x.columns), None)
    focus = x.copy()
    if bool(cfg.get("use_effective_rare_for_group_learning", True)) and rare_col:
        focus = focus[focus[rare_col].eq(True).fillna(False).astype(bool)].copy()
    keys = [c for c in ["patient_id", "_event_key_v4", "Gene_name"] if c in focus.columns]
    focus = focus.drop_duplicates(keys).copy()
    focus["sv_quality_score_v6p2"] = _technical_quality_score(focus)
    focus["functional_consequence_score_v6p2"] = _functional_consequence_score(focus)

    terms, alt_to_id, children = hh.parse_obo(hpo_obo)
    hpo_annot, ont = _prepare_hpo(patient_hpo, terms, alt_to_id, children)
    if ont is None:
        raise ValueError("Could not prepare patient HPO for v6p2 hierarchy-gene analysis")
    ancestors, intrinsic_ic, lin_similarity = ont
    gene_profiles = _gene_profiles(gene_hpo, terms, alt_to_id, float(cfg.get("min_gene_hpo_similarity", 0.0)))
    group_profiles, consensus_table = _group_consensus_profiles(hpo_annot, ps, intrinsic_ic, cfg)
    consensus_table.to_csv(outdir / "10_hierarchy_group_consensus_hpo_terms.tsv", sep="\t", index=False)

    lookup = _pair_lookup(pair_df)
    group_sizes = ps.groupby("hierarchy_group")["patient_id"].nunique().to_dict()
    group_members = ps.groupby("hierarchy_group")["patient_id"].agg(lambda s: sorted(set(map(str, s)))).to_dict()

    rows = []
    if not focus.empty:
        for (group, gene), sub in focus.groupby(["hierarchy_group", "Gene_name"], dropna=False):
            carriers = sorted(set(sub["patient_id"].astype(str)))
            ncar = len(carriers)
            gsize = int(group_sizes.get(group, ncar))
            peer_recurrence = (ncar - 1) / (gsize - 1) if gsize > 1 else 0.0
            pair_sim = _mean_pair_similarity(carriers, lookup)
            direction, coverage, bma = _weighted_group_gene_similarity(
                group_profiles.get(group, {}), gene_profiles.get(str(gene), ()), lin_similarity,
                threshold=float(cfg.get("group_gene_similarity_threshold", 0.5)),
            )
            locus_col = "SV_LOCUS_ID_V5P3" if "SV_LOCUS_ID_V5P3" in sub.columns else "_event_key_v4"
            n_loci = int(sub[locus_col].nunique()) if locus_col in sub.columns else int(sub["_event_key_v4"].nunique())
            independent_locus_recurrence = bool(ncar >= 2 and n_loci >= 2)
            same_locus_recurrence = bool(ncar >= 2 and n_loci == 1)
            recurrence_structure_weight = 1.0 if independent_locus_recurrence else (0.75 if same_locus_recurrence else 1.0)
            mean_q = float(pd.to_numeric(sub["sv_quality_score_v6p2"], errors="coerce").fillna(0).mean())
            max_func = float(pd.to_numeric(sub["functional_consequence_score_v6p2"], errors="coerce").fillna(0).max())
            mean_hpo_norm = float(pd.to_numeric(sub.get("normalized_match_score", 0), errors="coerce").fillna(0).clip(0,1).mean()) if "normalized_match_score" in sub.columns else 0.0
            max_hpo = float(pd.to_numeric(sub.get("final_patient_hpo_score", 0), errors="coerce").fillna(0).max())
                                                                                                
            score = 100.0 * (
                0.30 * peer_recurrence * recurrence_structure_weight
                + 0.15 * pair_sim
                + 0.25 * direction
                + 0.08 * coverage
                + 0.10 * mean_q
                + 0.07 * max_func
                + 0.05 * mean_hpo_norm
            )
            rows.append({
                "hierarchy_group": group,
                "Gene_name": gene,
                "group_size": gsize,
                "group_patient_ids": ",".join(group_members.get(group, [])),
                "n_carrier_patients": ncar,
                "carrier_patient_ids": ",".join(carriers),
                "n_unique_svs": sub["_event_key_v4"].nunique() if "_event_key_v4" in sub.columns else len(sub),
                "n_unique_loci": n_loci,
                "hierarchy_recurrent_gene": ncar >= 2,
                "independent_locus_recurrence": independent_locus_recurrence,
                "same_locus_recurrence": same_locus_recurrence,
                "recurrence_structure_weight": recurrence_structure_weight,
                "peer_recurrence_fraction": peer_recurrence,
                "carrier_pair_hpo_similarity_mean": pair_sim,
                "group_gene_hpo_similarity": direction,
                "group_gene_hpo_coverage": coverage,
                "group_gene_hpo_bma": bma,
                "mean_patient_gene_normalized_hpo": mean_hpo_norm,
                "max_patient_hpo_score": max_hpo,
                "mean_sv_quality": mean_q,
                "max_functional_consequence": max_func,
                "HIERARCHY_GENE_FOCUS_SCORE_V6P2": score,
            })
    group_gene = pd.DataFrame(rows)
    if not group_gene.empty:
        group_gene = group_gene.sort_values(
            ["hierarchy_group", "hierarchy_recurrent_gene", "HIERARCHY_GENE_FOCUS_SCORE_V6P2", "n_carrier_patients"],
            ascending=[True, False, False, False]
        )
        group_gene["group_gene_rank_v6p2"] = group_gene.groupby("hierarchy_group").cumcount() + 1
    group_gene.to_csv(outdir / "01_hierarchy_group_gene_focus.tsv", sep="\t", index=False)
    recurrent = group_gene[group_gene.get("hierarchy_recurrent_gene", False).eq(True)].copy() if not group_gene.empty else pd.DataFrame()
    recurrent.to_csv(outdir / "02_hierarchy_recurrent_genes.tsv", sep="\t", index=False)

                                                             
    support_cols = [c for c in group_gene.columns if c not in {"carrier_patient_ids", "group_patient_ids"}]
    out = x.merge(group_gene[support_cols], on=["hierarchy_group", "Gene_name"], how="left", validate="many_to_one") if not group_gene.empty else x.copy()
    for c in ["group_size", "n_carrier_patients", "n_unique_svs", "peer_recurrence_fraction", "carrier_pair_hpo_similarity_mean", "group_gene_hpo_similarity", "group_gene_hpo_coverage", "group_gene_hpo_bma", "mean_patient_gene_normalized_hpo", "mean_sv_quality", "max_functional_consequence", "HIERARCHY_GENE_FOCUS_SCORE_V6P2"]:
        if c not in out.columns:
            out[c] = 0
    out["sv_quality_score_v6p2"] = _technical_quality_score(out)
    out["functional_consequence_score_v6p2"] = _functional_consequence_score(out)
    out["hierarchy_group_gene_focus_score_v6p2"] = pd.to_numeric(out["HIERARCHY_GENE_FOCUS_SCORE_V6P2"], errors="coerce").fillna(0)
    _recurrent = _column_series(out, "hierarchy_recurrent_gene", False)
    out["hierarchy_group_gene_recurrent_v6p2"] = _recurrent.eq(True).fillna(False).astype(bool)

                                              
    carrier_map = {(r.hierarchy_group, r.Gene_name): str(r.carrier_patient_ids).split(",") if _clean(r.carrier_patient_ids) else [] for r in group_gene.itertuples()} if not group_gene.empty else {}
    peer_n=[]; peer_ids=[]; peer_mean=[]; peer_sum=[]
    for r in out.itertuples(index=False):
        pid=_norm_pid(getattr(r,"patient_id")); group=getattr(r,"hierarchy_group",np.nan); gene=getattr(r,"Gene_name","")
        peers=[p for p in carrier_map.get((group,gene),[]) if p and p != pid]
        sims=[lookup.get((pid,p),0.0) for p in peers]
        peer_n.append(len(peers)); peer_ids.append(",".join(peers)); peer_mean.append(float(np.mean(sims)) if sims else 0.0); peer_sum.append(float(np.sum(sims)) if sims else 0.0)
    out["hierarchy_gene_peer_n_v6p2"] = peer_n
    out["hierarchy_gene_peer_ids_v6p2"] = peer_ids
    out["hierarchy_gene_peer_hpo_similarity_mean_v6p2"] = peer_mean
    out["hierarchy_gene_peer_hpo_similarity_sum_v6p2"] = peer_sum

    support_export_cols = [c for c in [
        "patient_id","sample_id","hierarchy_group","Gene_name","_event_key_v4","SV_LOCUS_ID_V5P3",
        "hierarchy_gene_peer_n_v6p2","hierarchy_gene_peer_ids_v6p2","hierarchy_gene_peer_hpo_similarity_mean_v6p2",
        "hierarchy_group_gene_focus_score_v6p2","group_gene_hpo_similarity","group_gene_hpo_coverage",
        "peer_recurrence_fraction","sv_quality_score_v6p2","functional_consequence_score_v6p2",
        "final_patient_hpo_score","priority_label","region_class","raw_svtype","Nationality","Ancestry"
    ] if c in out.columns]
    out[support_export_cols].to_csv(outdir / "03_patient_candidate_hierarchy_support.tsv", sep="\t", index=False)

                                                                                  
    d = out.drop_duplicates([c for c in ["patient_id","_event_key_v4","Gene_name"] if c in out.columns]).copy()
    locus_col_global = "SV_LOCUS_ID_V5P3" if "SV_LOCUS_ID_V5P3" in d.columns else "_event_key_v4"
    global_gene = (d.groupby("Gene_name")
        .agg(n_patients=("patient_id","nunique"), n_unique_svs=("_event_key_v4","nunique"),
             n_unique_loci=(locus_col_global,"nunique"),
             n_hierarchy_groups=("hierarchy_group","nunique"),
             max_hierarchy_focus=("hierarchy_group_gene_focus_score_v6p2","max"),
             mean_hierarchy_focus=("hierarchy_group_gene_focus_score_v6p2","mean"),
             max_patient_hpo_score=("final_patient_hpo_score","max"),
             mean_sv_quality=("sv_quality_score_v6p2","mean"),
             max_functional_consequence=("functional_consequence_score_v6p2","max"))
        .reset_index().sort_values(["n_patients","max_hierarchy_focus","max_patient_hpo_score"], ascending=False))
    global_gene["recurrence_pattern"] = np.select(
        [global_gene["n_patients"].ge(2) & global_gene["n_unique_loci"].ge(2),
         global_gene["n_patients"].ge(2) & global_gene["n_unique_loci"].eq(1)],
        ["RECURRENT_INDEPENDENT_LOCI", "RECURRENT_SAME_LOCUS"],
        default="SINGLE_PATIENT",
    )
    global_gene["global_recurrence_rank_v6p2"] = np.arange(1, len(global_gene)+1)
    global_gene.to_csv(outdir / "04_global_gene_recurrence.tsv", sep="\t", index=False)

                                            
    top_tables = {}
    for name, col in [("hierarchy_group","hierarchy_group"),("patient","patient_id"),("nationality","Nationality"),("ancestry","Ancestry")]:
        t = _aggregate_top_table(out, col, top_n=top_n)
        t.to_csv(outdir / f"top_genes_by_{name}.tsv", sep="\t", index=False)
        top_tables[name] = t
    global_gene.head(top_n).to_csv(outdir / "top_genes_by_recurrence.tsv", sep="\t", index=False)

                                                                                           
    hpo_only_cols = [c for c in ["hierarchy_group","Gene_name","group_size","group_gene_hpo_similarity","group_gene_hpo_coverage","group_gene_hpo_bma","HIERARCHY_GENE_FOCUS_SCORE_V6P2"] if c in group_gene.columns]
    group_gene[hpo_only_cols].to_csv(outdir / "11_group_gene_hpo_similarity.tsv", sep="\t", index=False) if not group_gene.empty else pd.DataFrame().to_csv(outdir / "11_group_gene_hpo_similarity.tsv", sep="\t", index=False)

    plot_manifest = generate_hierarchy_gene_plots(out, group_gene, global_gene, top_tables, outdir / "plots", cfg)
    plot_manifest.to_csv(outdir / "plot_manifest_v6p2.tsv", sep="\t", index=False)
    return out, group_gene, recurrent, global_gene, top_tables, consensus_table, plot_manifest


def _plot_top_stratum(table, stratum_col, outdir, label, cfg, manifest):
    if table is None or table.empty:
        return
    pdir = outdir / f"top_by_{label}"
    for stratum, sub in table.groupby(stratum_col, dropna=False):
        sub = sub.sort_values(["max_hierarchy_focus","n_patients","max_patient_hpo_score"], ascending=True)
        fig, ax = plt.subplots(figsize=(12, max(5, 0.38*len(sub))))
        bars = ax.barh(sub["Gene_name"].astype(str), sub["max_hierarchy_focus"])
        for bar, r in zip(bars, sub.itertuples(index=False)):
            ax.text(bar.get_width()+0.4, bar.get_y()+bar.get_height()/2,
                    f"{int(r.n_patients)} pts · {int(r.n_unique_svs)} SVs · HPO {float(r.max_patient_hpo_score):.1f}",
                    va="center", fontsize=7)
        ax.set_xlabel("Maximum hierarchy gene-focus score (0–100)")
        ax.set_title(f"Top genes by {label}: {stratum}", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        files=_save(fig, pdir/_safe(stratum), cfg)
        manifest.append({"analysis":f"top_genes_by_{label}","stratum":str(stratum),"files":";".join(files)})


def generate_hierarchy_gene_plots(out, group_gene, global_gene, top_tables, outdir, cfg):
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    manifest=[]
                                    
    if group_gene is not None and not group_gene.empty:
        top_genes=(group_gene.groupby("Gene_name")["HIERARCHY_GENE_FOCUS_SCORE_V6P2"].max().sort_values(ascending=False).head(int(cfg.get("top_gene_heatmap_n",30))).index)
        mat=group_gene[group_gene["Gene_name"].isin(top_genes)].pivot_table(index="hierarchy_group",columns="Gene_name",values="HIERARCHY_GENE_FOCUS_SCORE_V6P2",aggfunc="max",fill_value=0)
        if not mat.empty:
            mat=mat.loc[:,mat.max(axis=0).sort_values(ascending=False).index]
            fig,ax=plt.subplots(figsize=(max(11,0.5*len(mat.columns)),max(5,0.48*len(mat.index))))
            im=ax.imshow(mat.values,aspect="auto",cmap=cfg.get("heatmap_cmap","RdYlBu_r"),vmin=0,vmax=100)
            ax.set_xticks(range(len(mat.columns)),mat.columns,rotation=60,ha="right",fontsize=7)
            ax.set_yticks(range(len(mat.index)),[f"HG{x}" for x in mat.index],fontsize=8)
            ax.set_xlabel("Gene");ax.set_ylabel("Hierarchy group")
            ax.set_title("Hierarchy-group gene focus: recurrence + HPO coherence + SV evidence",loc="left",weight="bold")
            fig.colorbar(im,ax=ax,label="Hierarchy gene-focus score")
            files=_save(fig,outdir/"P01_hierarchy_group_gene_focus_heatmap",cfg)
            manifest.append({"analysis":"hierarchy_group_gene_focus_heatmap","stratum":"ALL","files":";".join(files)})

                                                     
        fig,ax=plt.subplots(figsize=(8,7))
        sc=ax.scatter(group_gene["group_gene_hpo_similarity"],group_gene["peer_recurrence_fraction"],s=np.clip(group_gene["HIERARCHY_GENE_FOCUS_SCORE_V6P2"],8,120),alpha=0.65)
        lab=group_gene.sort_values("HIERARCHY_GENE_FOCUS_SCORE_V6P2",ascending=False).head(12)
        for r in lab.itertuples(): ax.text(r.group_gene_hpo_similarity,r.peer_recurrence_fraction,str(r.Gene_name),fontsize=7)
        ax.set_xlabel("Group → gene HPO semantic similarity")
        ax.set_ylabel("Within-group peer recurrence fraction")
        ax.set_title("Which recurrent genes also fit the hierarchy-group phenotype?",loc="left",weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        files=_save(fig,outdir/"P02_recurrence_vs_group_gene_hpo_similarity",cfg)
        manifest.append({"analysis":"recurrence_vs_group_gene_hpo","stratum":"ALL","files":";".join(files)})

                           
    if global_gene is not None and not global_gene.empty:
        g=global_gene.head(int(cfg.get("top_genes_n",20))).sort_values(["n_patients","max_hierarchy_focus"])
        fig,ax=plt.subplots(figsize=(12,max(6,0.38*len(g))))
        bars=ax.barh(g["Gene_name"].astype(str),g["n_patients"])
        for bar,r in zip(bars,g.itertuples()):
            ax.text(bar.get_width()+0.05,bar.get_y()+bar.get_height()/2,f"{int(r.n_unique_svs)} SVs · focus {r.max_hierarchy_focus:.1f}",va="center",fontsize=7)
        ax.set_xlabel("Patients with an SV affecting gene")
        ax.set_title("Top genes by cohort recurrence",loc="left",weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        files=_save(fig,outdir/"P03_top_genes_by_recurrence",cfg)
        manifest.append({"analysis":"top_genes_by_recurrence","stratum":"ALL","files":";".join(files)})

    for name,col in [("group","hierarchy_group"),("individual","patient_id"),("nationality","Nationality"),("ancestry","Ancestry")]:
        table=top_tables.get({"group":"hierarchy_group","individual":"patient","nationality":"nationality","ancestry":"ancestry"}[name])
        _plot_top_stratum(table,col,outdir,name,cfg,manifest)

                                                     
    if out is not None and not out.empty:
        d=out.drop_duplicates([c for c in ["patient_id","_event_key_v4","Gene_name"] if c in out.columns]).copy()
        top=(d.groupby("Gene_name")["hierarchy_group_gene_focus_score_v6p2"].max().sort_values(ascending=False).head(int(cfg.get("top_gene_heatmap_n",30))).index)
        m=d[d["Gene_name"].isin(top)].pivot_table(index="patient_id",columns="Gene_name",values="hierarchy_group_gene_focus_score_v6p2",aggfunc="max",fill_value=0)
        if not m.empty:
            def pkey(z):
                try:return int(float(z))
                except:return 9999
            m=m.loc[sorted(m.index,key=pkey),m.max(axis=0).sort_values(ascending=False).index]
            fig,ax=plt.subplots(figsize=(max(11,0.5*len(m.columns)),max(6,0.38*len(m.index))))
            im=ax.imshow(m.values,aspect="auto",cmap=cfg.get("heatmap_cmap","RdYlBu_r"),vmin=0,vmax=100)
            ax.set_xticks(range(len(m.columns)),m.columns,rotation=60,ha="right",fontsize=7)
            ax.set_yticks(range(len(m.index)),[f"P{x}" for x in m.index],fontsize=7)
            ax.set_xlabel("Gene");ax.set_ylabel("Patient")
            ax.set_title("Patient × hierarchy-supported gene focus",loc="left",weight="bold")
            fig.colorbar(im,ax=ax,label="Hierarchy gene-focus score")
            files=_save(fig,outdir/"P04_patient_hierarchy_gene_focus_heatmap",cfg)
            manifest.append({"analysis":"patient_hierarchy_gene_focus_heatmap","stratum":"ALL","files":";".join(files)})
    return pd.DataFrame(manifest)


def export_final_ranked_top_genes(merged_ranked: pd.DataFrame, outdir: Path | str, cfg: Optional[Mapping] = None):
    """Export final v6p2 top genes by group, individual, nationality, ancestry and recurrence.

    Unlike the pre-ranking focus tables, these tables include the final integrated
    v6p2 score and therefore reflect the complete hierarchy + patient HPO + SV
    quality ranking.
    """
    cfg=dict(cfg or {})
    outdir=Path(outdir); outdir.mkdir(parents=True,exist_ok=True)
    top_n=int(cfg.get("top_genes_n",20))
    x=merged_ranked.copy()
    rare_col=next((c for c in ["causal_rarity_eligible_v6p2","causal_rarity_eligible_v6","causal_rarity_eligible_v5p3"] if c in x.columns),None)
    if rare_col:
        x=x[x[rare_col].eq(True).fillna(False).astype(bool)].copy()
    tables={}
    specs=[("group","hierarchy_group"),("individual","patient_id"),("nationality","Nationality"),("ancestry","Ancestry")]
    for name,col in specs:
        t=_aggregate_top_table(x,col,top_n=top_n)
        t.to_csv(outdir/f"top_genes_by_{name}_final_v6p2.tsv",sep="\t",index=False)
        tables[name]=t
                             
    d=x.drop_duplicates([c for c in ["patient_id","_event_key_v4","Gene_name"] if c in x.columns]).copy()
    if not d.empty:
        locus_col="SV_LOCUS_ID_V5P3" if "SV_LOCUS_ID_V5P3" in d.columns else "_event_key_v4"
        rec=(d.groupby("Gene_name").agg(
            n_patients=("patient_id","nunique"),n_unique_svs=("_event_key_v4","nunique"),n_unique_loci=(locus_col,"nunique"),
            n_hierarchy_groups=("hierarchy_group","nunique"),max_hierarchy_focus=("hierarchy_group_gene_focus_score_v6p2","max"),
            max_patient_hpo_score=("final_patient_hpo_score","max"),mean_sv_quality=("sv_quality_score_v6p2","mean"),
            max_integrated_score=("INTEGRATED_PRIORITY_SCORE_V6P2","max"))
            .reset_index().sort_values(["n_patients","max_hierarchy_focus","max_integrated_score"],ascending=False))
        rec["recurrence_pattern"]=np.select(
            [rec["n_patients"].ge(2)&rec["n_unique_loci"].ge(2),rec["n_patients"].ge(2)&rec["n_unique_loci"].eq(1)],
            ["RECURRENT_INDEPENDENT_LOCI","RECURRENT_SAME_LOCUS"],default="SINGLE_PATIENT")
    else:
        rec=pd.DataFrame()
    rec.to_csv(outdir/"top_genes_by_recurrence_final_v6p2.tsv",sep="\t",index=False)

    manifest=[]
    for name,col in specs:
        _plot_top_stratum(tables[name],col,outdir,name,cfg,manifest)
    if not rec.empty:
        g=rec.head(top_n).sort_values(["n_patients","max_hierarchy_focus"])
        fig,ax=plt.subplots(figsize=(12,max(6,0.38*len(g))))
        bars=ax.barh(g["Gene_name"].astype(str),g["n_patients"])
        for bar,r in zip(bars,g.itertuples()):
            ax.text(bar.get_width()+0.05,bar.get_y()+bar.get_height()/2,
                    f"{r.n_unique_loci} loci · focus {r.max_hierarchy_focus:.1f} · {r.recurrence_pattern}",va="center",fontsize=7)
        ax.set_xlabel("Patients with effective-rare SV affecting gene")
        ax.set_title("Final v6p2 top genes by recurrence",loc="left",weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        files=_save(fig,outdir/"top_genes_by_recurrence_final_v6p2",cfg)
        manifest.append({"analysis":"final_top_genes_by_recurrence","stratum":"ALL","files":";".join(files)})
    mf=pd.DataFrame(manifest)
    mf.to_csv(outdir/"final_top_gene_plot_manifest_v6p2.tsv",sep="\t",index=False)
    return tables, rec, mf
