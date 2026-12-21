                      
"""v1p4 post-v6p2 hierarchical-group + individual-patient integrated SV/HPO analysis.

Reads ONLY an existing ``results_v6p2`` directory and creates a new analysis
layer under::

    results_v6p2/09_hierarchy_group_layer_v1p4/

The layer ranks genes separately within each dendrogram-derived
``hierarchy_group`` using transparent multimodal evidence:

  * SV/read quality
  * group->gene + patient->gene HPO similarity
  * clinical-pathology coherence inside the hierarchy branch
  * held-out one-vs-rest recurrence specificity for the hierarchy branch
  * split-annotation functional consequence

Statistical guardrails are deliberately separate from the biological score:

  * one-sided Fisher/hypergeometric enrichment of gene carriage in one group vs all other groups
  * patient-label permutation p-value preserving group size and cohort gene burden
  * leave-one-patient-out (LOO) peer recurrence so the target patient never supports its own group recurrence
  * cross-group gene prevalence and group->gene HPO specificity audits
  * Benjamini-Hochberg FDR within each hierarchy group
  * patient bootstrap top-20 selection stability + bootstrap score CI

The script NEVER claims that a top-20 gene is significant merely because it is
ranked.  Each gene receives a statistical_support_class and explicit chance-test
status.  Singleton hierarchy groups are flagged as NOT_TESTABLE_SINGLETON_GROUP.

The core analysis reads v6p2 outputs. For exhaustive broad/ancestor HPO propagation,
v1p3 optionally auto-discovers the same hp.obo used by v6p2 (from the parent config);
if it cannot be found, it falls back to the hierarchy-propagated matrix already written
inside results_v6p2.
"""
from __future__ import annotations

import argparse
import contextlib
import functools
import io
import hashlib
import json
import math
import os
import re
import warnings
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom

try:
    from adjustText import adjust_text
except Exception:                            
    adjust_text = None

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


                                                                               
                 
                                                                               
def clean(x, default="") -> str:
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def norm_pid(x) -> str:
    s = clean(x)
    if not s:
        return ""
    try:
        return str(int(float(s)))
    except Exception:
        d = "".join(ch for ch in s if ch.isdigit())
        return str(int(d)) if d else s


def natural_key(x):
    s = clean(x)
    try:
        return (0, int(float(s)))
    except Exception:
        return (1, s)


def bool_series(s: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(s):
        return s.fillna(False).astype(bool)
    return (
        s.astype(str).str.strip().str.lower()
        .isin({"true", "1", "yes", "y", "t", "pass"})
    )


def safe_name(x, max_len=72) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", clean(x, "Unknown")).strip("._") or "Unknown"
    if len(s) <= max_len:
        return s
    return s[: max_len - 11] + "_" + hashlib.md5(s.encode()).hexdigest()[:10]


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    if not valid.any():
        return out
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    tmp = np.empty_like(pv)
    tmp[order] = q
    out[valid] = tmp
    return out


def numeric(df: pd.DataFrame, col: str, default=np.nan) -> pd.Series:
    if col not in df.columns:
        return pd.Series(default, index=df.index, dtype=float)
    return pd.to_numeric(df[col], errors="coerce")


def first_existing(df: pd.DataFrame, names: Sequence[str]) -> Optional[str]:
    return next((c for c in names if c in df.columns), None)


def fmt_p(x):
    try:
        x = float(x)
    except Exception:
        return "."
    if not np.isfinite(x):
        return "."
    return f"{x:.2e}" if x < 0.001 else f"{x:.3f}"


def _io_path(path: Path | str) -> str:
    """Use Windows extended-length paths to avoid the classic MAX_PATH limit."""
    raw = os.path.abspath(os.fspath(path))
    if os.name != "nt":
        return raw
    extended = "\\\\" + "?\\"
    if raw.startswith(extended):
        return raw
    if raw.startswith("\\\\"):
        return extended + "UNC\\" + raw[2:]
    return extended + raw


def ensure_dir(path: Path | str):
    os.makedirs(_io_path(path), exist_ok=True)


def write_text_safe(path: Path | str, text: str, encoding: str = "utf-8"):
    path = Path(path)
    ensure_dir(path.parent)
    with open(_io_path(path), "w", encoding=encoding) as handle:
        handle.write(text)


def write_tsv(df: pd.DataFrame, path: Path):
    path = Path(path)
    ensure_dir(path.parent)
    df.to_csv(_io_path(path), sep="\t", index=False)


def write_matrix(df: pd.DataFrame, path: Path):
    path = Path(path)
    ensure_dir(path.parent)
    df.to_csv(_io_path(path), sep="\t", index=True)


def genomic_region_alias(region: str) -> str:
    """Compact stable folder aliases for deep Windows output trees."""
    key = clean(region, "other")
    aliases = {
        "exonic_CDS_frameshift": "cds_fs",
        "exonic_CDS": "cds",
        "splice_region": "splice",
        "exonic_UTR": "utr",
        "exonic_other": "exon",
        "intronic": "intron",
        "mixed_spanning": "mixed",
        "intergenic_other": "intergenic",
    }
    return aliases.get(key, safe_name(key, max_len=24))


def save_fig(fig, base: Path, cfg: Mapping, manifest: list, analysis: str, group=None, region=None):
    ensure_dir(base.parent)
    files = []
    dpi = int(cfg.get("dpi", 300))
    if bool(cfg.get("save_png", True)):
        p = base.with_suffix(".png")
        fig.savefig(_io_path(p), dpi=dpi, bbox_inches="tight")
        files.append(str(p))
    if bool(cfg.get("save_svg", True)):
        p = base.with_suffix(".svg")
        fig.savefig(_io_path(p), bbox_inches="tight")
        files.append(str(p))
    plt.close(fig)
    manifest.append({
        "analysis": analysis,
        "hierarchy_group": group if group is not None else ".",
        "genomic_location": region if region is not None else ".",
        "files": ";".join(files),
    })


                                                                               
                 
                                                                               
def discover_inputs(results: Path) -> Dict[str, Path]:
    choices = {
        "candidates": [
            results / "02_final_tables" / "sv_gene_patient_hpo_final_v6p2.tsv",
            results / "06_integrated_analysis" / "40_all_integrated_ranked_candidates.tsv",
        ],
        "patient_summary": [
            results / "05_hierarchy_grouping" / "30_patient_hierarchy_summary_v6p2.tsv",
            results / "05_hierarchy_grouping" / "16_patient_primary_secondary_trait_summary.tsv",
        ],
        "hpo_annotated": [
            results / "05_hierarchy_grouping" / "05_patient_hpo_hierarchy_annotated.tsv",
            results / "05_hierarchy_grouping" / "33_phenotype_system_hpo_terms_v6p2.tsv",
            results / "05_hierarchy_grouping" / "18_phenotype_system_hpo_terms_long.tsv",
        ],
        "system_long": [
            results / "05_hierarchy_grouping" / "06_patient_hpo_system_scores_long.tsv",
            results / "05_hierarchy_grouping" / "31_patient_phenotype_system_membership_v6p2.tsv",
            results / "05_hierarchy_grouping" / "17_patient_phenotype_system_membership_long.tsv",
        ],
        "hierarchy_enrichment": [
            results / "05_hierarchy_grouping" / "21_cluster_hierarchy_enrichment.tsv",
        ],
        "group_gene_focus": [
            results / "05b_hierarchy_gene_recurrence" / "01_hierarchy_group_gene_focus.tsv",
        ],
        "group_consensus_hpo": [
            results / "05b_hierarchy_gene_recurrence" / "10_hierarchy_group_consensus_hpo_terms.tsv",
        ],
        "group_gene_hpo": [
            results / "05b_hierarchy_gene_recurrence" / "11_group_gene_hpo_similarity.tsv",
        ],
        "pair_similarity": [
            results / "05_hierarchy_grouping" / "19_patient_pair_hierarchy_similarity.tsv",
        ],
        "patient_by_enriched_hierarchy": [
            results / "05_hierarchy_grouping" / "15_patient_by_enriched_hierarchy_terms.tsv",
        ],
    }
    found = {}
    for key, candidates in choices.items():
        for p in candidates:
            if p.exists():
                found[key] = p
                break
    required = ["candidates", "patient_summary", "hpo_annotated", "system_long"]
    missing = [k for k in required if k not in found]
    if missing:
        raise FileNotFoundError(
            "Missing required v6p2 outputs: " + ", ".join(missing) + "\n" +
            "Input directory: " + str(results)
        )
    return found




def normalize_precomputed_plot_schema(hpo: pd.DataFrame, systems: pd.DataFrame, ps: pd.DataFrame):
    """Canonicalize and validate the precomputed-HPO adapter schema.

    No HPO terms, clusters, or organ systems are inferred here. This only maps
    equivalent column names to the historical plotting API and fails early if
    required evidence is absent.
    """
    hpo = hpo.copy()
    systems = systems.copy()
    ps = ps.copy()

    pid = first_existing(hpo, ["patient_id", "patient", "s"])
    if pid is None:
        raise KeyError("HPO plotting input requires patient_id/patient/s")
    if pid != "patient_id":
        hpo["patient_id"] = hpo[pid]

    hid = first_existing(hpo, ["hpo_id", "patient_hpo_id", "resolved_hpo_id", "best_hpo_id", "best_candidate_hpo_id", "HPO_ID"])
    if hid is None:
        raise KeyError(
            "HPO plotting input is missing HPO IDs. Expected hpo_id or a supported alias. "
            f"Observed columns: {list(hpo.columns)}"
        )
    hpo["hpo_id"] = hpo[hid].astype(str).str.strip()

    term = first_existing(hpo, ["mapped_hpo_term", "hpo_term", "patient_hpo_term", "resolved_hpo_term", "best_hpo_term", "term"])
    hpo["hpo_term"] = hpo[term].astype(str) if term else hpo["hpo_id"]
    hpo["mapped_hpo_term"] = hpo["hpo_term"]

    score = first_existing(hpo, ["mapping_similarity", "similarity", "patient_similarity", "resolved_similarity", "best_similarity"])
    if score is None:
        hpo["mapping_similarity"] = 1.0
    else:
        hpo["mapping_similarity"] = pd.to_numeric(hpo[score], errors="coerce").fillna(1.0).clip(0.0, 1.0)
    if "trait_weight" not in hpo.columns:
        hpo["trait_weight"] = hpo["mapping_similarity"]
    else:
        hpo["trait_weight"] = pd.to_numeric(hpo["trait_weight"], errors="coerce").fillna(hpo["mapping_similarity"]).clip(0.0, 1.0)

    hpo["patient_id"] = hpo["patient_id"].map(norm_pid)
    hpo = hpo[hpo["hpo_id"].str.fullmatch(r"HP:\d{7}", na=False)].copy()
    if hpo.empty:
        raise ValueError("HPO plotting input contains zero valid HP:xxxxxxx rows after schema normalization")

    spid = first_existing(systems, ["patient_id", "patient", "s"])
    if spid is None:
        raise KeyError("Organ-system plotting input requires patient_id/patient/s")
    if spid != "patient_id":
        systems["patient_id"] = systems[spid]
    systems["patient_id"] = systems["patient_id"].map(norm_pid)
    if "system_name" not in systems.columns:
        src = first_existing(systems, ["phenotype_system", "organ_system", "organ"])
        if src is None:
            raise KeyError(f"Organ-system plotting input lacks system_name/phenotype_system. Observed columns: {list(systems.columns)}")
        systems["system_name"] = systems[src]
    if "system_share" not in systems.columns:
        src = first_existing(systems, ["group_weight", "system_score", "prevalence"])
        systems["system_share"] = pd.to_numeric(systems[src], errors="coerce").fillna(1.0) if src else 1.0
    else:
        systems["system_share"] = pd.to_numeric(systems["system_share"], errors="coerce").fillna(1.0)
    if "system_role" not in systems.columns:
        membership = systems.get("membership", pd.Series("PRIMARY", index=systems.index)).astype(str).str.upper()
        systems["system_role"] = np.where(membership.eq("PRIMARY"), "PRIMARY_SYSTEM", "SECONDARY_SYSTEM")

    if "patient_id" not in ps.columns or "hierarchy_group" not in ps.columns:
        raise KeyError(f"Patient-summary plotting input requires patient_id and hierarchy_group. Observed columns: {list(ps.columns)}")
    ps["patient_id"] = ps["patient_id"].map(norm_pid)

    required_hpo = ["patient_id", "hpo_id", "hpo_term", "mapped_hpo_term", "mapping_similarity", "trait_weight"]
    required_system = ["patient_id", "system_name", "system_share", "system_role"]
    missing_hpo = [c for c in required_hpo if c not in hpo.columns]
    missing_sys = [c for c in required_system if c not in systems.columns]
    if missing_hpo or missing_sys:
        raise KeyError(f"Precomputed-HPO plotting schema incomplete: HPO missing={missing_hpo}; systems missing={missing_sys}")

    allowed = set(ps["patient_id"].astype(str))
    hpo = hpo[hpo["patient_id"].isin(allowed)].copy()
    systems = systems[systems["patient_id"].isin(allowed)].copy()
    return hpo, systems, ps


                                                                               
                 
                                                                               
def technical_quality_score(df: pd.DataFrame) -> pd.Series:
    tech_col = first_existing(df, [
        "EVENT_TECHNICAL_TIER_V5", "EVENT_TECHNICAL_TIER_V4", "TECHNICAL_CONFIDENCE"
    ])
    tier_map = {
        "VERY_HIGH": 1.00, "HIGH": 0.88, "MODERATE": 0.65, "REVIEW": 0.58,
        "UNASSESSED": 0.45, "LOW": 0.25, "FAIL": 0.0,
    }
    if tech_col:
        tier = df[tech_col].astype(str).str.upper().map(tier_map).fillna(0.45)
    else:
        tier = pd.Series(0.45, index=df.index)

    validity = numeric(df, "SV_VALIDITY_SCORE").clip(0, 100).div(100).fillna(tier)
    artifact = (1.0 - numeric(df, "ARTIFACT_RISK_SCORE").clip(0, 100).div(100)).fillna(tier)
    confirm = numeric(df, "bam_confirm_ratio").clip(0, 1).fillna(tier)
    mapq = (numeric(df, "median_supported_mapq").clip(0, 60) / 60).fillna(tier)
    left = numeric(df, "median_supported_left_anchor").clip(0, 100) / 100
    right = numeric(df, "median_supported_right_anchor").clip(0, 100) / 100
    anchors = pd.concat([left, right], axis=1).mean(axis=1).fillna(tier)

    return (
        0.20 * tier + 0.30 * validity + 0.25 * artifact +
        0.15 * confirm + 0.05 * mapq + 0.05 * anchors
    ).clip(0, 1)


def genomic_location_class(df: pd.DataFrame) -> pd.Series:
    out = []
    for _, r in df.iterrows():
        region = clean(r.get("region_class", "")).lower()
                                                                       
                                                                          
                                                                            
                                                                            
                                                                           
        if region in {"", ".", "other_region", "other"}:
            gtf_region = clean(r.get("gtf_region_class", "")).lower()
            if gtf_region in {"exonic", "intronic", "intergenic"}:
                region = gtf_region
        loc_gene = "|".join([
            clean(r.get("Location", "")), clean(r.get("Location_all", "")),
        ]).lower()
        loc2 = "|".join([
            clean(r.get("Location2", "")), clean(r.get("Location2_all", "")),
        ]).lower()
        frames = clean(r.get("any_frameshift", r.get("Frameshift", ""))).lower() in {"1", "true", "yes", "y"}
        cds = pd.to_numeric(pd.Series([
            r.get("Overlapped_CDS_length_max", r.get("Overlapped_CDS_length", 0))
        ]), errors="coerce").fillna(0).iloc[0]
        splice = pd.to_numeric(pd.Series([r.get("Dist_nearest_SS", np.nan)]), errors="coerce").iloc[0]
                                                                        
                                                                            
                                     
        if pd.notna(splice) and abs(float(splice)) <= 2:
            cls = "splice_region"
        elif frames and cds > 0:
            cls = "exonic_CDS_frameshift"
        elif cds > 0:
            cls = "exonic_CDS"
        elif region == "exonic" and "utr" in loc2:
            cls = "exonic_UTR"
        elif region == "exonic" or "exon" in loc_gene:
            cls = "exonic_other"
        elif region == "intronic" or "intron" in loc_gene:
            cls = "intronic"
        elif region == "mixed_spanning" or "mixed" in region or "txend" in loc_gene:
            cls = "mixed_spanning"
        else:
            cls = "intergenic_other"
        out.append(cls)
    return pd.Series(out, index=df.index, dtype=object)


def functional_score(location: pd.Series) -> pd.Series:
    mp = {
        "exonic_CDS_frameshift": 1.00,
        "splice_region": 0.90,
        "exonic_CDS": 0.80,
        "exonic_other": 0.55,
        "mixed_spanning": 0.45,
        "exonic_UTR": 0.40,
        "intronic": 0.22,
        "intergenic_other": 0.10,
    }
    return location.map(mp).fillna(0.10).astype(float)


def parse_hpo_term_entries(text: str) -> List[dict]:
    """Parse strings such as HP:0001250|epilepsy|sim=1|db=HGMD."""
    out = []
    for entry in clean(text).split(";"):
        entry = entry.strip()
        if not entry:
            continue
        parts = [p.strip() for p in entry.split("|")]
        hid = parts[0] if parts and parts[0].startswith("HP:") else ""
        desc = parts[1] if len(parts) > 1 and not parts[1].startswith("sim=") else ""
        sim = np.nan
        db = ""
        for p in parts[1:]:
            if p.startswith("sim="):
                try: sim = float(p.split("=", 1)[1])
                except Exception: pass
            elif p.startswith("db="):
                db = p.split("=", 1)[1]
        if hid:
            out.append({"hpo_id": hid, "description": desc, "similarity": sim, "source": db})
    return out


def parse_hpo_sim_by_id(text: str) -> Dict[str, float]:
    out = {}
                                                          
    for entry in clean(text).split(";"):
        m = re.search(r"(HP:\d+).*?sim=([0-9.]+)", entry)
        if m:
            try:
                out[m.group(1)] = max(out.get(m.group(1), 0.0), float(m.group(2)))
            except Exception:
                pass
    return out


def best_hpo_evidence_from_rows(sub: pd.DataFrame) -> dict:
    desc_by_id = {}
    all_gene_terms = []
    matched_scores = {}
    matched_patient_terms = Counter()
    match_types = Counter()

    for _, r in sub.iterrows():
        for e in parse_hpo_term_entries(r.get("gene_hpo_terms_with_similarity_and_source", "")):
            if e["description"]:
                desc_by_id[e["hpo_id"]] = e["description"]
            all_gene_terms.append(e)
        for hid, sim in parse_hpo_sim_by_id(r.get("matched_gene_hpo_similarity_by_hpo_id", "")).items():
            matched_scores[hid] = max(matched_scores.get(hid, 0.0), sim)
        for t in clean(r.get("matched_hpo_terms", "")).split(";"):
            if t.strip(): matched_patient_terms[t.strip()] += 1
        for t in clean(r.get("match_types", "")).split(";"):
            if t.strip(): match_types[t.strip()] += 1

    if matched_scores:
        hid = max(matched_scores, key=matched_scores.get)
        return {
            "best_hpo_id": hid,
            "best_hpo_description": desc_by_id.get(hid, "."),
            "best_hpo_similarity": float(matched_scores[hid]),
            "best_hpo_evidence_type": "patient_matched_gene_hpo",
            "best_patient_matched_terms": ";".join(k for k, _ in matched_patient_terms.most_common(3)) or ".",
            "dominant_match_type": match_types.most_common(1)[0][0] if match_types else ".",
        }
    valid = [e for e in all_gene_terms if np.isfinite(e.get("similarity", np.nan))]
    if valid:
        e = max(valid, key=lambda z: z["similarity"])
        return {
            "best_hpo_id": e["hpo_id"],
            "best_hpo_description": e["description"] or ".",
            "best_hpo_similarity": float(e["similarity"]),
            "best_hpo_evidence_type": "best_gene_hpo_not_directly_matched",
            "best_patient_matched_terms": ".",
            "dominant_match_type": ".",
        }
    return {
        "best_hpo_id": ".", "best_hpo_description": ".", "best_hpo_similarity": 0.0,
        "best_hpo_evidence_type": "no_parseable_hpo_evidence",
        "best_patient_matched_terms": ".", "dominant_match_type": ".",
    }


                                                                               
                                             
                                                                               
def build_group_hpo_tables(group, patient_ids, hpo: pd.DataFrame, systems: pd.DataFrame,
                           enrich: Optional[pd.DataFrame], consensus: Optional[pd.DataFrame], cfg: Mapping):
    pset = set(map(norm_pid, patient_ids))
    hh = hpo.copy()
    hh["patient_id"] = hh["patient_id"].map(norm_pid)
    sub = hh[hh["patient_id"].isin(pset)].copy()
    group_size = len(pset)

    if sub.empty:
        exact = pd.DataFrame(columns=["hpo_id", "hpo_term", "n_patients", "prevalence", "patient_ids"])
    else:
        term_col = first_existing(sub, ["mapped_hpo_term", "hpo_term", "term"])
        exact = (
            sub.groupby(["hpo_id", term_col], dropna=False)["patient_id"]
            .agg(n_patients="nunique", patient_ids=lambda s: ",".join(sorted(set(map(str, s)), key=natural_key)))
            .reset_index().rename(columns={term_col: "hpo_term"})
        )
        exact["prevalence"] = exact["n_patients"] / max(group_size, 1)
        exact["is_common_exact_term"] = exact["prevalence"].ge(float(cfg.get("common_hpo_min_fraction", 0.50)))
        if group_size == 1:
            exact["common_term_interpretation"] = "SINGLETON_GROUP_NOT_RECURRENT"
        else:
            exact["common_term_interpretation"] = np.where(exact["is_common_exact_term"], "COMMON_IN_GROUP", "INDIVIDUAL_OR_MINOR")
        exact = exact.sort_values(["n_patients", "prevalence", "hpo_term"], ascending=[False, False, True])

    ss = systems.copy()
    ss["patient_id"] = ss["patient_id"].map(norm_pid)
    ss = ss[ss["patient_id"].isin(pset)].copy()
    if ss.empty:
        organs = pd.DataFrame(columns=["system_name", "n_patients", "mean_share", "max_share", "primary_patients", "secondary_patients"])
    else:
        organs = (
            ss.groupby("system_name")
            .agg(
                n_patients=("patient_id", "nunique"),
                mean_share=("system_share", "mean"),
                max_share=("system_share", "max"),
                primary_patients=("system_role", lambda s: int((s == "PRIMARY_SYSTEM").sum())),
                secondary_patients=("system_role", lambda s: int((s == "SECONDARY_SYSTEM").sum())),
            ).reset_index()
        )
        organs["patient_fraction"] = organs["n_patients"] / max(group_size, 1)
        organs = organs.sort_values(["mean_share", "n_patients"], ascending=False)

    broader = pd.DataFrame()
    if enrich is not None and not enrich.empty:
        e = enrich.copy()
        gcol = first_existing(e, ["hierarchy_group", "cluster", "exploratory_hpo_cluster"])
        if gcol:
            broader = e[pd.to_numeric(e[gcol], errors="coerce").eq(float(group))].copy()
            sort_cols = [c for c in ["fdr_bh", "prevalence_difference", "cluster_prevalence", "intrinsic_ic"] if c in broader.columns]
            if sort_cols:
                asc = [True if c == "fdr_bh" else False for c in sort_cols]
                broader = broader.sort_values(sort_cols, ascending=asc)
                                                                                     
    if consensus is not None and not consensus.empty:
        c = consensus.copy()
        gcol = first_existing(c, ["hierarchy_group", "cluster"])
        if gcol:
            c = c[pd.to_numeric(c[gcol], errors="coerce").eq(float(group))].copy()
            if not c.empty:
                c["broader_source"] = "v6p2_group_consensus"
                if broader.empty:
                    broader = c
                else:
                    broader["broader_source"] = "hierarchy_enrichment"
                                                                    
                    broader = pd.concat([broader, c], ignore_index=True, sort=False)
    return exact, broader, organs


                                                                               
                                                                   
                                                                               
def build_patient_hpo_score_tables(group, patients_df: pd.DataFrame, hpo: pd.DataFrame,
                                   cfg: Mapping):
    """Build auditable RWGS-sample x observed-HPO score tables for one group.

    The preferred score is ``trait_weight`` from the v6p2 hierarchy analysis
    (mapping similarity x intrinsic HPO specificity/IC).  If that column is not
    available, the function falls back to ``mapping_similarity``.  Zero in the
    matrix means that the HPO term was not observed for that patient; it is not
    interpreted as a measured similarity of zero.
    """
    ps = patients_df.copy()
    ps["patient_id"] = ps["patient_id"].map(norm_pid)
    order_col = "hierarchy_leaf_order" if "hierarchy_leaf_order" in ps.columns else "patient_id"
    ps = ps.sort_values(order_col, key=(lambda x: pd.to_numeric(x, errors="coerce") if order_col == "hierarchy_leaf_order" else x))
    patient_ids = ps["patient_id"].tolist()

    sample_map = {}
    for _, r in ps.iterrows():
        pid = norm_pid(r.get("patient_id"))
        sample = clean(r.get("sample_base", ""))
        sample_map[pid] = sample if sample else f"P{pid}"

    hh = hpo.copy()
    hh["patient_id"] = hh["patient_id"].map(norm_pid)
    hh = hh[hh["patient_id"].isin(set(patient_ids))].copy()
    if hh.empty:
        cols = ["hierarchy_group", "patient_id", "sample_base", "hpo_id", "hpo_term", "hpo_score", "hpo_score_source"]
        return pd.DataFrame(columns=cols), pd.DataFrame(), pd.DataFrame(), "NONE", 0, 0

    term_col = first_existing(hh, ["mapped_hpo_term", "hpo_term", "term"])
    if term_col is None:
        hh["_hpo_term"] = hh.get("hpo_id", pd.Series(".", index=hh.index)).astype(str)
        term_col = "_hpo_term"

    requested = clean(cfg.get("patient_hpo_heatmap_score", "trait_weight"), "trait_weight")
    if requested in hh.columns:
        score_col = requested
    elif "trait_weight" in hh.columns:
        score_col = "trait_weight"
    elif "mapping_similarity" in hh.columns:
        score_col = "mapping_similarity"
    else:
        score_col = None

    if score_col is None:
        hh["_hpo_score"] = 1.0
        score_col = "_hpo_score"
        score_source = "binary_observed_HPO_fallback"
    else:
        score_source = score_col

    hh["hpo_score"] = pd.to_numeric(hh[score_col], errors="coerce").fillna(0.0).clip(0.0, 1.0)
    hh["sample_base"] = hh["patient_id"].map(sample_map)
    hh["hpo_term"] = hh[term_col].map(lambda x: clean(x, "."))
    hh["hpo_id"] = hh.get("hpo_id", pd.Series(".", index=hh.index)).map(lambda x: clean(x, "."))
    hh["hpo_label"] = hh["hpo_id"].astype(str) + " | " + hh["hpo_term"].astype(str)
    hh["hierarchy_group"] = group
    hh["hpo_score_source"] = score_source

                                                                                 
    hh = (hh.sort_values("hpo_score", ascending=False)
            .drop_duplicates(["patient_id", "hpo_id"], keep="first"))

    keep = [c for c in [
        "hierarchy_group", "patient_id", "sample_base", "hpo_id", "hpo_term",
        "hpo_label", "hpo_score", "hpo_score_source", "mapping_similarity",
        "intrinsic_ic", "trait_weight", "analysis_trait_role",
        "hpo_root_branch_names", "depth_from_HP_0000118"
    ] if c in hh.columns]
    long = hh[keep].copy()

    term_stats = (long.groupby(["hpo_id", "hpo_term", "hpo_label"], dropna=False)
                  .agg(n_patients=("patient_id", "nunique"),
                       mean_hpo_score=("hpo_score", "mean"),
                       max_hpo_score=("hpo_score", "max"))
                  .reset_index()
                  .sort_values(["n_patients", "mean_hpo_score", "max_hpo_score", "hpo_term"],
                               ascending=[False, False, False, True]))
    n_total_terms = int(term_stats["hpo_id"].nunique())
    max_terms = max(1, int(cfg.get("patient_hpo_heatmap_max_terms", 40)))
    selected_labels = term_stats.head(max_terms)["hpo_label"].tolist()

    matrix = (long[long["hpo_label"].isin(selected_labels)]
              .pivot_table(index="sample_base", columns="hpo_label", values="hpo_score",
                           aggfunc="max", fill_value=0.0))
    sample_order = [sample_map[p] for p in patient_ids if sample_map.get(p) in matrix.index]
    col_order = [x for x in selected_labels if x in matrix.columns]
    matrix = matrix.reindex(index=sample_order, columns=col_order, fill_value=0.0)
    matrix.index.name = "RWGS_sample_id"
    n_heatmap_terms = int(len(matrix.columns))

    summary_rows = []
    top_k = max(1, int(cfg.get("patient_hpo_summary_top_terms", 8)))
    for pid in patient_ids:
        sample = sample_map.get(pid, f"P{pid}")
        q = long[long["patient_id"].eq(pid)].sort_values("hpo_score", ascending=False)
        summary_rows.append({
            "hierarchy_group": group,
            "patient_id": pid,
            "sample_base": sample,
            "n_observed_hpo_terms": int(q["hpo_id"].nunique()) if not q.empty else 0,
            "mean_hpo_score": float(q["hpo_score"].mean()) if not q.empty else np.nan,
            "max_hpo_score": float(q["hpo_score"].max()) if not q.empty else np.nan,
            "hpo_score_source": score_source,
            "top_hpo_terms_by_score": ";".join(
                f"{r.hpo_id}|{r.hpo_term}|score={float(r.hpo_score):.3f}"
                for r in q.head(top_k).itertuples(index=False)
            ) or ".",
        })
    summary = pd.DataFrame(summary_rows)
    return long, matrix, summary, score_source, n_total_terms, n_heatmap_terms


def plot_patient_hpo_score_heatmap(group, matrix: pd.DataFrame, score_source: str,
                                   n_total_terms: int, plots_dir: Path,
                                   cfg: Mapping, manifest: list):
    """Plot RWGS sample IDs by observed HPO terms using the v6p2 hierarchy score."""
    if matrix is None or matrix.empty:
        return
    nr, nc = matrix.shape
    fig_w = max(10.5, min(28.0, 0.62 * nc + 4.5))
    fig_h = max(4.2, min(18.0, 0.70 * nr + 3.0))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(matrix.values, aspect="auto", interpolation="nearest",
                   vmin=0, vmax=1, cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_yticks(np.arange(nr), matrix.index.astype(str))
    ax.set_xticks(np.arange(nc), matrix.columns.astype(str), rotation=60, ha="right", fontsize=7)
    ax.set_ylabel("Patient RWGS sample ID")
    ax.set_xlabel("Observed HPO term")
    title = f"Hierarchy group {group}: patient × HPO hierarchy score"
    if nc < n_total_terms:
        title += f" (top {nc} of {n_total_terms} terms)"
    subtitle = ("Score = mapping similarity × intrinsic HPO specificity" if score_source == "trait_weight"
                else f"Score source: {score_source}")
    ax.set_title(title + "\n" + subtitle + "; 0 = term not observed in that patient",
                 loc="left", weight="bold", fontsize=12, pad=10)
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("HPO score (0–1)")

                                                                  
    if nr <= 8 and nc <= 24 and bool(cfg.get("annotate_patient_hpo_heatmap", True)):
        for i in range(nr):
            for j in range(nc):
                v = float(matrix.iat[i, j])
                if v > 0:
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6)

    save_fig(fig, plots_dir / "13_patient_RWGS_HPO_score_heatmap", cfg, manifest,
             "patient_rwgs_hpo_score_heatmap", group)


                                                                               
                                                                             
                                                                               
PHENO_ROOT = "HP:0000118"


def _read_json_if_exists(path: Path):
    try:
        if path.exists():
            return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None
    return None


def discover_hpo_obo(results_dir: Path, cfg: Mapping) -> Optional[Path]:
    """Find the same hp.obo used by v6p2 without making it mandatory.

    Priority:
      1. explicit ``hpo_obo_path`` in this add-on config;
      2. hp.obo beside/in results_v6p2;
      3. ``paths.hpo_obo`` in the parent v6p2 config.json;
      4. ``paths.hpo_obo`` in CWD config.json.

    If not found, v1p3 falls back to the hierarchy-propagated matrix already
    written by v6p2 (15_patient_by_enriched_hierarchy_terms.tsv).
    """
    candidates = []
    explicit = clean(cfg.get("hpo_obo_path", ""))
    if explicit:
        candidates.append(Path(explicit))
    candidates += [
        results_dir / "hp.obo",
        results_dir.parent / "hp.obo",
        Path.cwd() / "hp.obo",
    ]
    for conf in [results_dir.parent / "config.json", Path.cwd() / "config.json"]:
        obj = _read_json_if_exists(conf)
        if isinstance(obj, dict):
            hp = clean((obj.get("paths") or {}).get("hpo_obo", ""))
            if hp:
                candidates.append(Path(hp))
    seen = set()
    for q in candidates:
        try:
            q = q.expanduser()
        except Exception:
            pass
        key = str(q)
        if key in seen:
            continue
        seen.add(key)
        if q.exists() and q.is_file():
            return q
    return None


def parse_obo_minimal(path: Path):
    terms = {}
    cur = None

    def store(x):
        if x and "id" in x and not x.get("obsolete", False):
            terms[x["id"]] = x

    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line == "[Term]":
                store(cur)
                cur = {"parents": [], "alt_id": [], "obsolete": False}
                continue
            if line.startswith("["):
                store(cur)
                cur = None
                continue
            if cur is None:
                continue
            if line.startswith("id: "):
                cur["id"] = line[4:]
            elif line.startswith("name: "):
                cur["name"] = line[6:]
            elif line.startswith("is_a: "):
                cur["parents"].append(line[6:].split(" ! ")[0])
            elif line.startswith("alt_id: "):
                cur["alt_id"].append(line[8:])
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
    store(cur)

    alt_to_id = {}
    children = defaultdict(set)
    for tid, rec in terms.items():
        for alt in rec.get("alt_id", []):
            alt_to_id[alt] = tid
        for parent in rec.get("parents", []):
            children[parent].add(tid)
    return terms, alt_to_id, children


def build_ontology_bundle(path: Optional[Path]):
    if path is None:
        return None
    try:
        terms, alt_to_id, children = parse_obo_minimal(path)
    except Exception as exc:
        warnings.warn(f"Could not parse HPO OBO {path}: {exc}")
        return None

    @functools.lru_cache(maxsize=None)
    def ancestors(tid):
        out = {tid}
        for parent in terms.get(tid, {}).get("parents", []):
            if parent in terms:
                out |= set(ancestors(parent))
        return frozenset(out)

    @functools.lru_cache(maxsize=None)
    def descendants(tid):
        out = {tid}
        for child in children.get(tid, ()):
            out |= set(descendants(child))
        return frozenset(out)

    root_n = len(descendants(PHENO_ROOT)) if PHENO_ROOT in terms else max(len(terms), 2)

    @functools.lru_cache(maxsize=None)
    def intrinsic_ic(tid):
        if tid not in terms or root_n <= 1:
            return 0.0
        d = max(len(descendants(tid)), 1)
        return float(np.clip(1.0 - math.log(d) / math.log(root_n), 0.0, 1.0))

    @functools.lru_cache(maxsize=None)
    def depth(tid):
        if tid == PHENO_ROOT:
            return 0
        vals = []
        for parent in terms.get(tid, {}).get("parents", []):
            dd = depth(parent)
            if dd >= 0:
                vals.append(dd)
        return max(vals) + 1 if vals else -1

    @functools.lru_cache(maxsize=None)
    def lin_similarity(a, b):
        a = alt_to_id.get(a, a); b = alt_to_id.get(b, b)
        if a not in terms or b not in terms:
            return 0.0
        common = [x for x in (set(ancestors(a)) & set(ancestors(b))) if depth(x) >= 0]
        if not common:
            return 0.0
        mica = max(common, key=intrinsic_ic)
        den = intrinsic_ic(a) + intrinsic_ic(b)
        return float(np.clip(2.0 * intrinsic_ic(mica) / den, 0.0, 1.0)) if den > 0 else 0.0

    return {
        "path": str(path), "terms": terms, "alt_to_id": alt_to_id,
        "ancestors": ancestors, "intrinsic_ic": intrinsic_ic,
        "depth": depth, "lin_similarity": lin_similarity,
    }


def _sample_map_from_patients(patients_df: pd.DataFrame) -> Dict[str, str]:
    out = {}
    for _, r in patients_df.iterrows():
        pid = norm_pid(r.get("patient_id"))
        sample = clean(r.get("sample_base", ""))
        out[pid] = sample if sample else f"P{pid}"
    return out


def _phenotype_class(n_group_carriers: int, group_size: int, level: str) -> str:
    suffix = level.upper()
    if group_size <= 1:
        return f"SINGLETON_{suffix}"
    if n_group_carriers == group_size and group_size >= 2:
        return f"SHARED_ALL_{suffix}"
    if n_group_carriers >= 2:
        return f"SHARED_SUBSET_{suffix}"
    return f"UNIQUE_{suffix}"


def _one_vs_rest_hpo_stats(group_presence: Mapping[str, set], all_presence: Mapping[str, set],
                           names: Mapping[str, str], group_patients: Sequence[str],
                           all_patients: Sequence[str], level: str,
                           sample_map: Mapping[str, str]) -> pd.DataFrame:
    group_patients = [norm_pid(x) for x in group_patients]
    all_patients = [norm_pid(x) for x in all_patients]
    gs = set(group_patients); rest = set(all_patients) - gs
    terms = sorted(set().union(*(group_presence.get(p, set()) for p in group_patients)) if group_patients else set())
    rows = []
    for hid in terms:
        gp = sorted([p for p in group_patients if hid in group_presence.get(p, set())], key=natural_key)
        rp = sorted([p for p in rest if hid in all_presence.get(p, set())], key=natural_key)
        a = len(gp); b = max(len(gs)-a, 0); c = len(rp); d = max(len(rest)-c, 0)
        try:
            odds, pval = fisher_exact([[a,b],[c,d]], alternative="greater")
        except Exception:
            odds, pval = np.nan, np.nan
        gprev = a/len(gs) if gs else np.nan
        rprev = c/len(rest) if rest else np.nan
        rows.append({
            "hpo_level": level,
            "hpo_id": hid,
            "hpo_term": names.get(hid, hid),
            "n_group_patients": len(gs),
            "n_group_carriers": a,
            "group_prevalence": gprev,
            "group_patient_ids": ",".join(gp) or ".",
            "group_RWGS_ids": ",".join(sample_map.get(p, f"P{p}") for p in gp) or ".",
            "n_outside_patients": len(rest),
            "n_outside_carriers": c,
            "outside_prevalence": rprev,
            "outside_patient_ids": ",".join(rp) or ".",
            "prevalence_difference": (gprev-rprev) if np.isfinite(gprev) and np.isfinite(rprev) else np.nan,
            "fisher_odds_ratio": odds,
            "fisher_p": pval,
            "phenotype_class": _phenotype_class(a, len(gs), level),
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["fisher_fdr_bh"] = bh_fdr(out["fisher_p"].values)
        order = {f"SHARED_ALL_{level.upper()}":0, f"SHARED_SUBSET_{level.upper()}":1,
                 f"UNIQUE_{level.upper()}":2, f"SINGLETON_{level.upper()}":3}
        out["_class_order"] = out["phenotype_class"].map(order).fillna(9)
        out = out.sort_values(["_class_order","group_prevalence","prevalence_difference","fisher_p","hpo_term"],
                              ascending=[True,False,False,True,True]).drop(columns="_class_order")
    return out


def build_v1p3_exact_architecture(patients_df: pd.DataFrame, all_hpo: pd.DataFrame,
                                  patient_hpo_long: pd.DataFrame, cfg: Mapping):
    ps = patients_df.copy(); ps["patient_id"] = ps["patient_id"].map(norm_pid)
    order_col = "hierarchy_leaf_order" if "hierarchy_leaf_order" in ps.columns else "patient_id"
    ps = ps.sort_values(order_col, key=(lambda x: pd.to_numeric(x,errors="coerce") if order_col=="hierarchy_leaf_order" else x))
    group_p = ps["patient_id"].tolist(); sample_map = _sample_map_from_patients(ps)
    hh = all_hpo.copy(); hh["patient_id"] = hh["patient_id"].map(norm_pid)
    term_col = first_existing(hh, ["mapped_hpo_term","hpo_term","term"])
    names = {}
    if term_col:
        names.update({clean(h):clean(t,h) for h,t in hh[["hpo_id",term_col]].drop_duplicates().itertuples(index=False,name=None)})
    all_presence = {pid:set(sub["hpo_id"].astype(str)) for pid,sub in hh.groupby("patient_id")}
    group_presence = {p:all_presence.get(p,set()) for p in group_p}
    stats = _one_vs_rest_hpo_stats(group_presence, all_presence, names, group_p,
                                   sorted(all_presence, key=natural_key), "EXACT", sample_map)

                                                                      
    score_lookup = {(norm_pid(r.patient_id), str(r.hpo_id)):float(r.hpo_score)
                    for r in patient_hpo_long.itertuples(index=False)}
    max_terms = max(1, int(cfg.get("exact_hpo_heatmap_max_terms", 50)))
    selected = stats.head(max_terms).copy()
    labels=[]
    class_lookup={}
    for r in selected.itertuples(index=False):
        tag = "SHARED" if str(r.phenotype_class).startswith("SHARED") else "UNIQUE"
        lab=f"[{tag}] {r.hpo_id} | {r.hpo_term}"
        labels.append((str(r.hpo_id),lab)); class_lookup[str(r.hpo_id)]=r.phenotype_class
    mat=pd.DataFrame(0.0,index=[sample_map[p] for p in group_p],columns=[x[1] for x in labels])
    for p in group_p:
        sm=sample_map[p]
        for hid,lab in labels:
            if hid in group_presence.get(p,set()):
                mat.loc[sm,lab]=score_lookup.get((p,hid),1.0)
    mat.index.name="RWGS_sample_id"
    return stats, mat


def _propagate_from_ontology(all_hpo: pd.DataFrame, ontology: Mapping, cfg: Mapping):
    hh=all_hpo.copy(); hh["patient_id"]=hh["patient_id"].map(norm_pid)
    min_depth=int(cfg.get("broad_hpo_min_depth",2)); min_ic=float(cfg.get("broad_hpo_min_ic",0.05))
    alt=ontology["alt_to_id"]; terms=ontology["terms"]; ancestors=ontology["ancestors"]
    ic=ontology["intrinsic_ic"]; depth=ontology["depth"]
    score_col="mapping_similarity" if "mapping_similarity" in hh.columns else None
    scores=defaultdict(dict); presence=defaultdict(set)
    for r in hh.itertuples(index=False):
        pid=norm_pid(getattr(r,"patient_id")); hid=alt.get(str(getattr(r,"hpo_id")),str(getattr(r,"hpo_id")))
        try: base=float(getattr(r,score_col)) if score_col else 1.0
        except Exception: base=1.0
        base=float(np.clip(base,0,1))
        if hid not in terms: continue
        for anc in ancestors(hid):
            if anc==hid or anc==PHENO_ROOT or depth(anc)<min_depth or ic(anc)<min_ic: continue
            presence[pid].add(anc)
                                                                                        
            scores[pid][anc]=max(scores[pid].get(anc,0.0), base*ic(anc))
    names={hid:rec.get("name",hid) for hid,rec in terms.items()}
    return dict(presence), dict(scores), names, "FULL_OBO_ANCESTOR_PROPAGATION"


def _propagate_from_precomputed_matrix(matrix_path: Path, all_hpo: pd.DataFrame):
    m=pd.read_csv(matrix_path,sep="\t",index_col=0)
    m.index=[norm_pid(x) for x in m.index]
    presence=defaultdict(set); scores=defaultdict(dict); names={}
    for col in m.columns:
        text=str(col); parts=[x.strip() for x in text.split(" | ",1)]
        hid=parts[0]; name=parts[1] if len(parts)>1 else hid
        names[hid]=name
        vals=pd.to_numeric(m[col],errors="coerce").fillna(0)
        for pid,v in vals.items():
            if float(v)>0:
                presence[norm_pid(pid)].add(hid); scores[norm_pid(pid)][hid]=float(v)
    return dict(presence),dict(scores),names,"V6P2_PRECOMPUTED_ENRICHED_ANCESTOR_FALLBACK"


def build_v1p3_broad_architecture(patients_df: pd.DataFrame, all_hpo: pd.DataFrame,
                                  ontology: Optional[Mapping], propagated_matrix_path: Optional[Path],
                                  cfg: Mapping):
    ps=patients_df.copy(); ps["patient_id"]=ps["patient_id"].map(norm_pid)
    order_col="hierarchy_leaf_order" if "hierarchy_leaf_order" in ps.columns else "patient_id"
    ps=ps.sort_values(order_col,key=(lambda x:pd.to_numeric(x,errors="coerce") if order_col=="hierarchy_leaf_order" else x))
    group_p=ps["patient_id"].tolist(); sample_map=_sample_map_from_patients(ps)
    if ontology is not None:
        all_presence, all_scores, names, source = _propagate_from_ontology(all_hpo, ontology, cfg)
    elif propagated_matrix_path is not None and propagated_matrix_path.exists():
        all_presence, all_scores, names, source = _propagate_from_precomputed_matrix(propagated_matrix_path, all_hpo)
    else:
        return pd.DataFrame(),pd.DataFrame(),"NO_BROAD_PROPAGATION_SOURCE"
    gp={p:all_presence.get(p,set()) for p in group_p}
    stats=_one_vs_rest_hpo_stats(gp,all_presence,names,group_p,sorted(all_presence,key=natural_key),"BROAD",sample_map)
    if not stats.empty:
        stats["broad_propagation_source"]=source
        stats["redundant_with_more_specific_broad_hpo"]="."
        stats["retain_for_plot"]=True
        if ontology is not None:
            stats["intrinsic_ic"]=stats["hpo_id"].map(ontology["intrinsic_ic"])
            stats["depth_from_HP_0000118"]=stats["hpo_id"].map(ontology["depth"])
                                                                                 
                                                                                  
            by_pattern=defaultdict(list)
            for rr in stats.itertuples(index=False):
                by_pattern[str(rr.group_patient_ids)].append(str(rr.hpo_id))
            for pattern, tids in by_pattern.items():
                tidset=set(tids)
                for tid in tids:
                    more_specific=[]
                    for other in tids:
                        if other==tid: continue
                        if tid in ontology["ancestors"](other):
                            more_specific.append(other)
                    if more_specific:
                        best=max(more_specific,key=ontology["intrinsic_ic"])
                        idx=stats["hpo_id"].astype(str).eq(tid) & stats["group_patient_ids"].astype(str).eq(pattern)
                        stats.loc[idx,"redundant_with_more_specific_broad_hpo"]=best
                        stats.loc[idx,"retain_for_plot"]=False
    max_terms=max(1,int(cfg.get("broad_hpo_heatmap_max_terms",50)))
    selected=(stats[stats.get("retain_for_plot",True).eq(True)] if not stats.empty and "retain_for_plot" in stats.columns else stats).head(max_terms).copy() if not stats.empty else stats
    labels=[]
    for r in selected.itertuples(index=False):
        tag="SHARED" if str(r.phenotype_class).startswith("SHARED") else "UNIQUE"
        labels.append((str(r.hpo_id),f"[{tag}] {r.hpo_id} | {r.hpo_term}"))
    mat=pd.DataFrame(0.0,index=[sample_map[p] for p in group_p],columns=[x[1] for x in labels])
    for p in group_p:
        sm=sample_map[p]
        for hid,lab in labels:
            if hid in gp.get(p,set()):
                mat.loc[sm,lab]=float(all_scores.get(p,{}).get(hid,1.0))
    mat.index.name="RWGS_sample_id"
    return stats,mat,source


def plot_v1p3_hpo_architecture(group, matrix: pd.DataFrame, level: str, plots_dir: Path,
                               cfg: Mapping, manifest: list, source: str=""):
    if matrix is None or matrix.empty: return
    nr,nc=matrix.shape
    fig,ax=plt.subplots(figsize=(max(11,min(30,0.62*nc+4.5)),max(4.5,min(18,0.72*nr+3))))
    im=ax.imshow(matrix.values,aspect="auto",interpolation="nearest",vmin=0,vmax=1,
                 cmap=cfg.get("heatmap_cmap","RdYlBu_r"))
    ax.set_yticks(np.arange(nr),matrix.index.astype(str))
    ax.set_xticks(np.arange(nc),matrix.columns.astype(str),rotation=60,ha="right",fontsize=7)
    ax.set_ylabel("Patient RWGS sample ID")
    ax.set_xlabel(f"{level.title()} HPO terms: shared and patient-unique")
    subtitle = "direct observed HPO" if level.lower()=="exact" else f"ancestor-propagated HPO ({source})"
    ax.set_title(f"Hierarchy group {group}: shared + unique {level.lower()} HPO architecture\n{subtitle}",loc="left",weight="bold")
    cb=fig.colorbar(im,ax=ax,fraction=0.025,pad=0.02); cb.set_label("HPO evidence score (0–1)")
    if nr<=8 and nc<=30 and bool(cfg.get("annotate_patient_hpo_heatmap",True)):
        for i in range(nr):
            for j in range(nc):
                v=float(matrix.iat[i,j])
                if v>0: ax.text(j,i,f"{v:.2f}",ha="center",va="center",fontsize=5.5)
    num="14" if level.lower()=="exact" else "15"
    save_fig(fig,plots_dir/f"{num}_patient_RWGS_{level.lower()}_shared_unique_HPO_heatmap",cfg,manifest,
             f"v1p3_{level.lower()}_shared_unique_hpo_heatmap",group)


def extract_gene_hpo_catalog(group_candidates: pd.DataFrame, genes: Sequence[str]):
    catalog={g:{} for g in genes}
    for gene in genes:
        sub=group_candidates[group_candidates["Gene_name"].astype(str).eq(str(gene))]
        for _,r in sub.iterrows():
            for e in parse_hpo_term_entries(r.get("gene_hpo_terms_with_similarity_and_source","")):
                hid=e["hpo_id"]; sim=e.get("similarity",np.nan)
                try: sim=float(sim)
                except Exception: sim=np.nan
                rec=catalog[gene].get(hid,{"description":e.get("description","") or hid,"annotation_similarity":0.0,"sources":set()})
                if np.isfinite(sim): rec["annotation_similarity"]=max(float(rec.get("annotation_similarity",0.0)),float(sim))
                else: rec["annotation_similarity"]=max(float(rec.get("annotation_similarity",0.0)),1.0)
                if e.get("source"): rec["sources"].add(str(e["source"]))
                catalog[gene][hid]=rec
    return catalog


def _phenotype_terms_for_gene_alignment(exact_stats: pd.DataFrame, broad_stats: pd.DataFrame,
                                         patients_df: pd.DataFrame, shared: bool, cfg: Mapping):
    rows=[]; seen=set(); sample_map=_sample_map_from_patients(patients_df)
    specs=[("EXACT",exact_stats),("BROAD",broad_stats)]
    for level,df in specs:
        if df is None or df.empty: continue
        dfx=df.copy()
        if "retain_for_plot" in dfx.columns:
            dfx=dfx[dfx["retain_for_plot"].eq(True)]
        for r in dfx.itertuples(index=False):
            cls=str(getattr(r,"phenotype_class",""))
            is_shared=cls.startswith("SHARED")
            if is_shared != shared: continue
            hid=str(r.hpo_id)
            if hid in seen: continue
            seen.add(hid)
            pids=clean(getattr(r,"group_patient_ids","."),".")
            rwgs=clean(getattr(r,"group_RWGS_ids","."),".")
            rows.append({
                "hpo_level":level,"hpo_id":hid,"hpo_term":str(r.hpo_term),"phenotype_class":cls,
                "group_prevalence":float(getattr(r,"group_prevalence",np.nan)),
                "outside_prevalence":float(getattr(r,"outside_prevalence",np.nan)),
                "prevalence_difference":float(getattr(r,"prevalence_difference",np.nan)),
                "fisher_fdr_bh":float(getattr(r,"fisher_fdr_bh",np.nan)),
                "group_patient_ids":pids,"group_RWGS_ids":rwgs,
            })
    out=pd.DataFrame(rows)
    if out.empty: return out
    maxn=int(cfg.get("gene_alignment_max_shared_terms",30) if shared else cfg.get("gene_alignment_max_unique_terms",30))
    out=out.sort_values(["group_prevalence","prevalence_difference","fisher_fdr_bh"],ascending=[False,False,True]).head(maxn)
    return out


def build_gene_phenotype_alignment(phenotypes: pd.DataFrame, topgenes: Sequence[str], gene_catalog: Mapping,
                                   ontology: Optional[Mapping], cfg: Mapping):
    if phenotypes is None or phenotypes.empty or not topgenes:
        return pd.DataFrame(),pd.DataFrame()
    rows=[]
    for pr in phenotypes.itertuples(index=False):
        phid=str(pr.hpo_id)
        for gene in topgenes:
            best_score=0.0; best_hid="."; best_term="."; best_lin=0.0; best_ann=0.0; best_sources="."
            for ghid,rec in gene_catalog.get(gene,{}).items():
                ann=float(rec.get("annotation_similarity",1.0) or 1.0)
                if ontology is not None:
                    lin=float(ontology["lin_similarity"](phid,ghid))
                else:
                    lin=1.0 if phid==ghid else 0.0
                score=float(np.clip(lin*ann,0,1))
                if score>best_score:
                    best_score=score; best_hid=ghid; best_term=rec.get("description",ghid); best_lin=lin; best_ann=ann
                    best_sources=";".join(sorted(rec.get("sources",set()))) or "."
            rows.append({
                "hpo_level":pr.hpo_level,"phenotype_class":pr.phenotype_class,
                "group_hpo_id":phid,"group_hpo_term":pr.hpo_term,
                "group_prevalence":pr.group_prevalence,"outside_prevalence":pr.outside_prevalence,
                "group_patient_ids":pr.group_patient_ids,"group_RWGS_ids":pr.group_RWGS_ids,
                "Gene_name":gene,"best_gene_hpo_id":best_hid,"best_gene_hpo_term":best_term,
                "lin_semantic_similarity":best_lin,"gene_hpo_annotation_similarity":best_ann,
                "group_term_to_gene_hpo_alignment_score":best_score,"gene_hpo_sources":best_sources,
                "alignment_method":"Lin_intrinsic_IC_x_gene_HPO_annotation_similarity" if ontology is not None else "exact_HPO_ID_fallback",
            })
    long=pd.DataFrame(rows)
    label_order=[]
    for r in phenotypes.itertuples(index=False):
        prefix=f"{r.hpo_level}-{('SHARED' if str(r.phenotype_class).startswith('SHARED') else 'UNIQUE')}"
        if str(r.phenotype_class).startswith("UNIQUE"):
            prefix += f"@{clean(r.group_RWGS_ids,'.')}"
        label_order.append((str(r.hpo_id),f"[{prefix}] {r.hpo_id} | {r.hpo_term}"))
    label_map={hid:lab for hid,lab in label_order}
    long["phenotype_label"]=long["group_hpo_id"].map(label_map)
    mat=long.pivot_table(index="phenotype_label",columns="Gene_name",values="group_term_to_gene_hpo_alignment_score",aggfunc="max",fill_value=0.0)
    mat=mat.reindex(index=[lab for _,lab in label_order if lab in mat.index],columns=[g for g in topgenes if g in mat.columns],fill_value=0.0)
    return long,mat


def plot_gene_phenotype_alignment(group, matrix: pd.DataFrame, shared: bool, plots_dir: Path,
                                  cfg: Mapping, manifest: list):
    if matrix is None or matrix.empty: return
    nr,nc=matrix.shape
    fig,ax=plt.subplots(figsize=(max(9,0.75*nc+5),max(6,min(22,0.42*nr+3))))
    im=ax.imshow(matrix.values,aspect="auto",interpolation="nearest",vmin=0,vmax=1,cmap=cfg.get("heatmap_cmap","RdYlBu_r"))
    ax.set_xticks(np.arange(nc),matrix.columns.astype(str),rotation=45,ha="right")
    ax.set_yticks(np.arange(nr),matrix.index.astype(str),fontsize=7)
    ax.set_xlabel("Top hierarchy-group genes")
    ax.set_ylabel("Group-defining HPO phenotype")
    kind="SHARED phenotype backbone" if shared else "patient-UNIQUE phenotype features"
    ax.set_title(f"Hierarchy group {group}: top genes vs {kind}\nCell = best HPO semantic alignment (0–1)",loc="left",weight="bold")
    fig.colorbar(im,ax=ax,fraction=0.025,pad=0.02,label="HPO alignment score")
    num="16" if shared else "17"
    save_fig(fig,plots_dir/f"{num}_top10_genes_vs_{'shared' if shared else 'unique'}_group_HPO_heatmap",cfg,manifest,
             f"v1p3_topgenes_vs_{'shared' if shared else 'unique'}_hpo",group)


def build_patient_topgene_hpo_matrix(patients_df: pd.DataFrame, group_candidates: pd.DataFrame,
                                     topgenes: Sequence[str]):
    ps=patients_df.copy(); ps["patient_id"]=ps["patient_id"].map(norm_pid)
    order_col="hierarchy_leaf_order" if "hierarchy_leaf_order" in ps.columns else "patient_id"
    ps=ps.sort_values(order_col,key=(lambda x:pd.to_numeric(x,errors="coerce") if order_col=="hierarchy_leaf_order" else x))
    smap=_sample_map_from_patients(ps)
    mat=pd.DataFrame(np.nan,index=[smap[p] for p in ps["patient_id"]],columns=list(topgenes),dtype=float)
    long=[]
    for gene in topgenes:
        sub=group_candidates[group_candidates["Gene_name"].astype(str).eq(str(gene))]
        for pid,q in sub.groupby("patient_id"):
            pid=norm_pid(pid); sample=smap.get(pid,f"P{pid}")
            if sample not in mat.index: continue
            score=float(pd.to_numeric(q.get("normalized_match_score",pd.Series(0,index=q.index)),errors="coerce").fillna(0).max())
            mat.loc[sample,gene]=float(np.clip(score,0,1))
            long.append({"patient_id":pid,"sample_base":sample,"Gene_name":gene,"patient_gene_normalized_HPO_match":score,
                         "n_SV_candidate_rows":len(q),"best_priority_label":clean(q.get("priority_label",pd.Series(["."])).iloc[0],".")})
    mat.index.name="RWGS_sample_id"
    return pd.DataFrame(long),mat


def plot_patient_topgene_hpo(group, matrix: pd.DataFrame, plots_dir: Path, cfg: Mapping, manifest: list):
    if matrix is None or matrix.empty: return
    nr,nc=matrix.shape
    cmap=plt.get_cmap(cfg.get("heatmap_cmap","RdYlBu_r")).copy()
    cmap.set_bad("lightgray")
    fig,ax=plt.subplots(figsize=(max(9,0.8*nc+4),max(4.5,0.75*nr+3)))
    im=ax.imshow(np.ma.masked_invalid(matrix.values),aspect="auto",interpolation="nearest",vmin=0,vmax=1,cmap=cmap)
    ax.set_yticks(np.arange(nr),matrix.index.astype(str)); ax.set_xticks(np.arange(nc),matrix.columns.astype(str),rotation=45,ha="right")
    ax.set_ylabel("Patient RWGS sample ID"); ax.set_xlabel("Top gene with effective-rare SV")
    ax.set_title(f"Hierarchy group {group}: patient × top-gene HPO match\nGray = no effective-rare SV candidate for that patient-gene",loc="left",weight="bold")
    fig.colorbar(im,ax=ax,fraction=0.03,pad=0.02,label="Normalized patient→gene HPO match (0–1)")
    if nr<=8 and nc<=15:
        for i in range(nr):
            for j in range(nc):
                v=matrix.iat[i,j]
                if pd.notna(v): ax.text(j,i,f"{float(v):.2f}",ha="center",va="center",fontsize=6)
    save_fig(fig,plots_dir/"18_patient_RWGS_vs_top10_gene_HPO_match_heatmap",cfg,manifest,"v1p3_patient_topgene_hpo",group)


def summarize_gene_grouping_coherence(topgenes: Sequence[str], shared_long: pd.DataFrame,
                                       unique_long: pd.DataFrame, patient_gene_long: pd.DataFrame,
                                       cfg: Mapping):
    rows=[]; thr=float(cfg.get("gene_hpo_alignment_threshold",0.5))
    for g in topgenes:
        s=shared_long[shared_long["Gene_name"].eq(g)] if shared_long is not None and not shared_long.empty else pd.DataFrame()
        u=unique_long[unique_long["Gene_name"].eq(g)] if unique_long is not None and not unique_long.empty else pd.DataFrame()
        p=patient_gene_long[patient_gene_long["Gene_name"].eq(g)] if patient_gene_long is not None and not patient_gene_long.empty else pd.DataFrame()
        rows.append({
            "Gene_name":g,
            "n_shared_group_HPO_terms_tested":len(s),
            "mean_shared_group_HPO_alignment":float(s["group_term_to_gene_hpo_alignment_score"].mean()) if len(s) else np.nan,
            "max_shared_group_HPO_alignment":float(s["group_term_to_gene_hpo_alignment_score"].max()) if len(s) else np.nan,
            "shared_group_HPO_coverage_ge_threshold":float((s["group_term_to_gene_hpo_alignment_score"]>=thr).mean()) if len(s) else np.nan,
            "n_unique_patient_HPO_terms_tested":len(u),
            "mean_unique_patient_HPO_alignment":float(u["group_term_to_gene_hpo_alignment_score"].mean()) if len(u) else np.nan,
            "max_unique_patient_HPO_alignment":float(u["group_term_to_gene_hpo_alignment_score"].max()) if len(u) else np.nan,
            "n_group_patients_with_gene_SV":int(p["patient_id"].nunique()) if len(p) else 0,
            "mean_patient_gene_HPO_match":float(p["patient_gene_normalized_HPO_match"].mean()) if len(p) else np.nan,
            "min_patient_gene_HPO_match":float(p["patient_gene_normalized_HPO_match"].min()) if len(p) else np.nan,
            "max_patient_gene_HPO_match":float(p["patient_gene_normalized_HPO_match"].max()) if len(p) else np.nan,
        })
    return pd.DataFrame(rows)


def plot_group_hpo_one_vs_rest(group, exact_stats: pd.DataFrame, broad_stats: pd.DataFrame,
                               plots_dir: Path, cfg: Mapping, manifest: list):
    d=[]
    for lev,df in [("EXACT",exact_stats),("BROAD",broad_stats)]:
        if df is None or df.empty: continue
        q=df.copy(); q["level"]=lev
        q=q[q["phenotype_class"].astype(str).str.startswith("SHARED")]
        d.append(q)
    if not d: return
    x=pd.concat(d,ignore_index=True,sort=False)
    if x.empty: return
    x=x.sort_values(["prevalence_difference","group_prevalence"],ascending=False).head(int(cfg.get("group_hpo_specificity_plot_n",25)))
    x=x.iloc[::-1].copy(); y=np.arange(len(x))
    fig,ax=plt.subplots(figsize=(11,max(6,0.40*len(x))))
    ax.scatter(x["outside_prevalence"],y,label="All other groups",s=35)
    ax.scatter(x["group_prevalence"],y,label="This group",s=35)
    for yy,a,b in zip(y,x["outside_prevalence"],x["group_prevalence"]): ax.plot([a,b],[yy,yy],linewidth=0.7,alpha=0.5)
    labels=[f"{lev} | {term}" for lev,term in zip(x["level"],x["hpo_term"])]
    ax.set_yticks(y,labels); ax.set_xlim(-0.02,1.02); ax.set_xlabel("Patient prevalence")
    ax.set_title(f"Hierarchy group {group}: shared HPO phenotype — this group vs all others",loc="left",weight="bold")
    ax.legend(frameon=False); ax.spines[["top","right"]].set_visible(False)
    save_fig(fig,plots_dir/"19_shared_HPO_this_group_vs_all_others",cfg,manifest,"v1p3_hpo_group_vs_rest",group)



                                                                               
                               
                                                                               
def _available_weighted_score(components: Mapping[str, float], weights: Mapping[str, float]) -> Tuple[float, float]:
    """Weighted mean over finite evidence components; returns score 0-1 and used weight."""
    num=0.0; den=0.0
    for k,w in weights.items():
        try: v=float(components.get(k, np.nan))
        except Exception: v=np.nan
        if np.isfinite(v):
            num += float(w)*float(np.clip(v,0,1)); den += float(w)
    return (num/den if den>0 else 0.0), den


def individual_loo_peer_statistics(patient_id: str, gene: str, group_patients: Sequence[str],
                                   all_rare: pd.DataFrame, analyzed_patients: Sequence[str],
                                   n_permutations: int=5000, seed: int=1) -> dict:
    """Held-out peer recurrence for one target patient and gene.

    The target patient is removed before any recurrence statistic is calculated.
    Hierarchy peers are compared with all analyzed patients outside the target's
    hierarchy group. A permutation null randomly draws the same number of peers
    from all analyzed non-target patients while preserving cohort gene burden.
    """
    pid=norm_pid(patient_id)
    analyzed=set(map(norm_pid, analyzed_patients))
    group=set(map(norm_pid, group_patients)) & analyzed
    peers=group-{pid}
    outside=analyzed-group
    carriers=set(all_rare.loc[all_rare["Gene_name"].astype(str).eq(str(gene)),"patient_id"].map(norm_pid)) & analyzed
    pc=len(peers & carriers); rc=len(outside & carriers)
    np_=len(peers); nr=len(outside)
    pp=pc/np_ if np_ else np.nan; rp=rc/nr if nr else np.nan
    delta=(pp-rp) if np.isfinite(pp) and np.isfinite(rp) else np.nan
    ps=(pc+0.5)/(np_+1.0) if np_ else np.nan
    rs=(rc+0.5)/(nr+1.0) if nr else np.nan
    l2=np.log2(ps/rs) if np.isfinite(ps) and np.isfinite(rs) and ps>0 and rs>0 else np.nan
    ratio_score=float(np.clip(max(l2,0.0)/3.0,0,1)) if np.isfinite(l2) else 0.0
    recurrence_score=float(np.clip(0.60*max(delta,0.0)+0.40*ratio_score,0,1)) if np.isfinite(delta) else 0.0
    if np_>0 and nr>0:
        odds,p=fisher_exact([[pc,np_-pc],[rc,nr-rc]],alternative='greater')
    else:
        odds,p=np.nan,np.nan
                                                                                                 
    perm_p=np.nan
    pool=sorted(analyzed-{pid},key=natural_key)
    if np_>0 and len(pool)>=np_ and n_permutations>0:
        rng=np.random.default_rng(seed)
        vals=0
        carr_arr=np.array([1 if x in carriers else 0 for x in pool],dtype=np.int8)
        for _ in range(int(n_permutations)):
            idx=rng.choice(len(pool),size=np_,replace=False)
            if int(carr_arr[idx].sum()) >= pc: vals+=1
        perm_p=(vals+1)/(int(n_permutations)+1)
    status='LOO_PEER_VS_REST' if np_>0 else 'NOT_TESTABLE_SINGLETON_GROUP'
    return {
        'heldout_patient_id':pid,'Gene_name':str(gene),'n_hierarchy_peers':np_,
        'n_peer_carriers':pc,'peer_carrier_fraction':pp,'n_outside_patients':nr,
        'n_outside_carriers':rc,'outside_carrier_fraction':rp,
        'peer_minus_rest_prevalence':delta,'peer_vs_rest_log2_enrichment_smoothed':l2,
        'heldout_peer_recurrence_score':recurrence_score,'heldout_peer_fisher_odds_ratio':odds,
        'heldout_peer_fisher_p':p,'heldout_peer_permutation_p':perm_p,'heldout_peer_status':status,
    }


def _individual_locus_support(pid: str, gene: str, group_patients: Sequence[str], pc: pd.DataFrame,
                              all_rare: pd.DataFrame) -> dict:
    locus_col=first_existing(all_rare,["SV_LOCUS_ID_V5P3","sv_uid","_event_key_v4","AnnotSV_ID"])
    if locus_col is None:
        return {'n_target_loci':np.nan,'n_peer_loci':np.nan,'same_locus_peer_support':False,
                'independent_locus_peer_support':False,'peer_locus_support_class':'LOCUS_UNAVAILABLE'}
    target=set(pc.loc[pc['Gene_name'].astype(str).eq(str(gene)),locus_col].dropna().astype(str))
    peers=set(map(norm_pid,group_patients))-{norm_pid(pid)}
    q=all_rare[(all_rare['patient_id'].map(norm_pid).isin(peers)) & all_rare['Gene_name'].astype(str).eq(str(gene))]
    ploci=set(q[locus_col].dropna().astype(str))
    same=bool(target & ploci); independent=bool(ploci-target)
    if independent: cls='INDEPENDENT_PEER_LOCUS'
    elif same: cls='SAME_LOCUS_PEER_REVIEW_BACKGROUND'
    elif ploci: cls='PEER_LOCUS_UNRESOLVED'
    else: cls='NO_PEER_LOCUS'
    return {'n_target_loci':len(target),'n_peer_loci':len(ploci),'same_locus_peer_support':same,
            'independent_locus_peer_support':independent,'peer_locus_support_class':cls}


def _summarize_alignment(long: pd.DataFrame, genes: Sequence[str], prefix: str, threshold: float=0.5) -> pd.DataFrame:
    rows=[]
    for g in genes:
        q=long[long['Gene_name'].astype(str).eq(str(g))] if long is not None and not long.empty else pd.DataFrame()
        vals=pd.to_numeric(q.get('group_term_to_gene_hpo_alignment_score',pd.Series(dtype=float)),errors='coerce').dropna()
        if len(vals):
            best=q.loc[pd.to_numeric(q['group_term_to_gene_hpo_alignment_score'],errors='coerce').idxmax()]
            rows.append({'Gene_name':g,f'{prefix}_HPO_mean_alignment':float(vals.mean()),
                         f'{prefix}_HPO_max_alignment':float(vals.max()),
                         f'{prefix}_HPO_coverage_ge_threshold':float((vals>=threshold).mean()),
                         f'{prefix}_best_HPO_id':clean(best.get('group_hpo_id','.'),'.'),
                         f'{prefix}_best_HPO_term':clean(best.get('group_hpo_term','.'),'.'),
                         f'{prefix}_best_gene_HPO_id':clean(best.get('best_gene_hpo_id','.'),'.'),
                         f'{prefix}_best_gene_HPO_term':clean(best.get('best_gene_hpo_term','.'),'.')})
        else:
            rows.append({'Gene_name':g,f'{prefix}_HPO_mean_alignment':np.nan,f'{prefix}_HPO_max_alignment':np.nan,
                         f'{prefix}_HPO_coverage_ge_threshold':np.nan,f'{prefix}_best_HPO_id':'.',
                         f'{prefix}_best_HPO_term':'.',f'{prefix}_best_gene_HPO_id':'.',f'{prefix}_best_gene_HPO_term':'.'})
    return pd.DataFrame(rows)


def build_individual_gene_rankings(patient_id: str, sample_id: str, group, group_patients: Sequence[str],
                                   patient_candidates: pd.DataFrame, group_candidates: pd.DataFrame,
                                   all_rare: pd.DataFrame, group_agg: pd.DataFrame,
                                   shared_pheno: pd.DataFrame, unique_pheno_all: pd.DataFrame,
                                   ontology: Optional[Mapping], analyzed_patients: Sequence[str],
                                   cfg: Mapping, seed: int):
    """Build patient-specific rankings with four convergent evidence axes.

    A = target patient's shared/unique phenotype context
    B = gene alignment to the group's shared phenotype backbone
    C = direct patient->gene HPO match
    D = held-out peer recurrence + SV/read QC
    """
    pc=patient_candidates.copy(); pc['patient_id']=pc['patient_id'].map(norm_pid)
    pid=norm_pid(patient_id)
    genes=sorted(set(pc['Gene_name'].astype(str)))
    if not genes:
        return pd.DataFrame(),pd.DataFrame(),pd.DataFrame(),pd.DataFrame(),pd.DataFrame()
    amap=group_agg.set_index('Gene_name') if group_agg is not None and not group_agg.empty else pd.DataFrame()
    rows=[]; peer_rows=[]
    event_col=first_existing(pc,['sv_uid','_event_key_v4','AnnotSV_ID'])
    for j,g in enumerate(genes):
        q=pc[pc['Gene_name'].astype(str).eq(g)]
        ar=None
        if isinstance(amap,pd.DataFrame) and not amap.empty and g in amap.index:
            ar=amap.loc[g]
            if isinstance(ar,pd.DataFrame): ar=ar.iloc[0]
        patient_hpo=float(pd.to_numeric(q.get('normalized_match_score',pd.Series(0,index=q.index)),errors='coerce').fillna(0).max())
        read_q=float(pd.to_numeric(q['read_quality_score_layer'],errors='coerce').fillna(0).mean())
        func=float(pd.to_numeric(q['functional_score_layer'],errors='coerce').fillna(0).max())
        validity=float(pd.to_numeric(q.get('SV_VALIDITY_SCORE',pd.Series(np.nan,index=q.index)),errors='coerce').median())
        artifact=float(pd.to_numeric(q.get('ARTIFACT_RISK_SCORE',pd.Series(np.nan,index=q.index)),errors='coerce').median())
        group_shared=float(ar.get('GROUP_GENE_HPO_SIMILARITY',np.nan)) if ar is not None else np.nan
        group_path=float(ar.get('CLINICAL_PATHOLOGY_SCORE',np.nan)) if ar is not None else np.nan
        group_hpo_spec=float(ar.get('GROUP_GENE_HPO_SPECIFICITY_SCORE',np.nan)) if ar is not None else np.nan
        pr=individual_loo_peer_statistics(pid,g,group_patients,all_rare,analyzed_patients,
                                          int(cfg.get('individual_n_permutations',cfg.get('n_permutations',5000))),seed+j*17+13)
        peer_rows.append(pr)
        locus=_individual_locus_support(pid,g,group_patients,pc,all_rare)
                                                                  
        recurrence=float(pr['heldout_peer_recurrence_score'])
        if locus['same_locus_peer_support'] and not locus['independent_locus_peer_support']:
            recurrence*=float(cfg.get('individual_same_locus_recurrence_weight',0.60))
        base_components={'patient_hpo':patient_hpo,'shared_hpo':group_shared,'clinical_pathology':group_path,
                         'read_quality':read_q,'heldout_recurrence':recurrence,'functional_consequence':func}
        base_score,_=_available_weighted_score(base_components,cfg['individual_weights'])
        rows.append({'patient_id':pid,'sample_base':sample_id,'hierarchy_group':group,'Gene_name':g,
                     'PATIENT_GENE_HPO_SCORE':patient_hpo,'GROUP_SHARED_HPO_SCORE_BASE':group_shared,
                     'GROUP_CLINICAL_PATHOLOGY_SCORE':group_path,'GROUP_HPO_SPECIFICITY_SCORE':group_hpo_spec,
                     'READ_QUALITY_SCORE':read_q,'FUNCTIONAL_CONSEQUENCE_SCORE':func,
                     'HELDOUT_PEER_RECURRENCE_SCORE':recurrence,'median_SV_VALIDITY_SCORE':validity,
                     'median_ARTIFACT_RISK_SCORE':artifact,'n_patient_candidate_rows':len(q),
                     'n_patient_unique_events':int(q[event_col].nunique()) if event_col else len(q),
                     'INDIVIDUAL_BASE_SCORE':100*base_score,**locus,**{k:v for k,v in pr.items() if k not in {'heldout_patient_id','Gene_name'}}})
    rank=pd.DataFrame(rows)
    peer_df=pd.DataFrame(peer_rows)
    if rank.empty: return rank,peer_df,pd.DataFrame(),pd.DataFrame(),pd.DataFrame()
                                        
    rank['heldout_peer_fisher_fdr_bh']=bh_fdr(rank['heldout_peer_fisher_p'].values)
    rank['heldout_peer_permutation_fdr_bh']=bh_fdr(rank['heldout_peer_permutation_p'].values)

                                                                                    
                                                                                  
    refine_n=max(int(cfg.get('individual_semantic_refine_n',100)),int(cfg.get('individual_top_n',20)))
    refine=rank.sort_values('INDIVIDUAL_BASE_SCORE',ascending=False).head(refine_n)['Gene_name'].astype(str).tolist()
    catalog=extract_gene_hpo_catalog(pc,refine)
    unique_target=unique_pheno_all.copy() if unique_pheno_all is not None else pd.DataFrame()
    if not unique_target.empty:
                                                                            
        unique_target=unique_target[(unique_target['group_patient_ids'].astype(str).eq(pid)) |
                                    (unique_target['group_RWGS_ids'].astype(str).eq(str(sample_id)))]
    shared_long,shared_matrix=build_gene_phenotype_alignment(shared_pheno,refine,catalog,ontology,cfg)
    unique_long,unique_matrix=build_gene_phenotype_alignment(unique_target,refine,catalog,ontology,cfg)
    thr=float(cfg.get('gene_hpo_alignment_threshold',0.50))
    sh=_summarize_alignment(shared_long,refine,'SHARED',thr)
    un=_summarize_alignment(unique_long,refine,'UNIQUE',thr)
    rank=rank.merge(sh,on='Gene_name',how='left').merge(un,on='Gene_name',how='left')
                                                                                          
    rank['SHARED_HPO_MEAN_ALIGNMENT']=pd.to_numeric(rank['SHARED_HPO_mean_alignment'],errors='coerce')
    rank['SHARED_HPO_MEAN_ALIGNMENT']=rank['SHARED_HPO_MEAN_ALIGNMENT'].fillna(rank['GROUP_SHARED_HPO_SCORE_BASE'])
    rank['UNIQUE_HPO_MEAN_ALIGNMENT']=pd.to_numeric(rank['UNIQUE_HPO_mean_alignment'],errors='coerce')
                                                                                                 
    rank['A_PATIENT_SHARED_UNIQUE_HPO_SCORE']=rank[['SHARED_HPO_MEAN_ALIGNMENT','UNIQUE_HPO_MEAN_ALIGNMENT']].mean(axis=1,skipna=True)
    rank['B_GENE_SHARED_HPO_SCORE']=rank['SHARED_HPO_MEAN_ALIGNMENT']
    rank['C_PATIENT_GENE_HPO_SCORE']=rank['PATIENT_GENE_HPO_SCORE']
    rank['D_RECURRENCE_SV_QC_SCORE']=(0.45*rank['HELDOUT_PEER_RECURRENCE_SCORE'].fillna(0)+0.55*rank['READ_QUALITY_SCORE'].fillna(0)).clip(0,1)
                                                                                             
    final=[]; used=[]
    for r in rank.itertuples(index=False):
        comp={'patient_hpo':getattr(r,'PATIENT_GENE_HPO_SCORE',np.nan),
              'shared_hpo':getattr(r,'SHARED_HPO_MEAN_ALIGNMENT',np.nan),
              'unique_hpo':getattr(r,'UNIQUE_HPO_MEAN_ALIGNMENT',np.nan),
              'clinical_pathology':getattr(r,'GROUP_CLINICAL_PATHOLOGY_SCORE',np.nan),
              'read_quality':getattr(r,'READ_QUALITY_SCORE',np.nan),
              'heldout_recurrence':getattr(r,'HELDOUT_PEER_RECURRENCE_SCORE',np.nan),
              'functional_consequence':getattr(r,'FUNCTIONAL_CONSEQUENCE_SCORE',np.nan)}
        s,w=_available_weighted_score(comp,cfg['individual_weights']); final.append(100*s); used.append(w)
    rank['INDIVIDUAL_MULTIMODAL_SCORE']=final; rank['individual_score_weight_available']=used
                                  
    a_thr=float(cfg.get('individual_axis_A_threshold',0.40)); b_thr=float(cfg.get('individual_axis_B_threshold',0.40))
    c_thr=float(cfg.get('individual_axis_C_threshold',0.30)); d_thr=float(cfg.get('individual_axis_D_threshold',0.45))
    rank['A_pass']=rank['A_PATIENT_SHARED_UNIQUE_HPO_SCORE'].ge(a_thr)
    rank['B_pass']=rank['B_GENE_SHARED_HPO_SCORE'].ge(b_thr)
    rank['C_pass']=rank['C_PATIENT_GENE_HPO_SCORE'].ge(c_thr)
    peer_testable=rank['n_hierarchy_peers'].fillna(0).gt(0)
    rank['D_applicable']=peer_testable
    rank['D_pass']=rank['D_RECURRENCE_SV_QC_SCORE'].ge(d_thr) & peer_testable
    rank['n_evidence_axes_applicable']=3+peer_testable.astype(int)
    rank['n_evidence_axes_passed']=rank[['A_pass','B_pass','C_pass']].sum(axis=1)+rank['D_pass'].astype(int)
    rank['evidence_convergence_fraction']=rank['n_evidence_axes_passed']/rank['n_evidence_axes_applicable']
                                                    
    cls=[]
    for r in rank.itertuples(index=False):
        fdrs=[getattr(r,'heldout_peer_fisher_fdr_bh',np.nan),getattr(r,'heldout_peer_permutation_fdr_bh',np.nan)]
        fdr=min([x for x in fdrs if np.isfinite(x)],default=np.nan)
        multimodal=(r.PATIENT_GENE_HPO_SCORE>=c_thr and r.READ_QUALITY_SCORE>=float(cfg.get('min_read_quality',0.5)))
        enriched=np.isfinite(fdr) and fdr<=float(cfg.get('fdr_threshold',0.10)) and getattr(r,'peer_minus_rest_prevalence',-1)>0
        if multimodal and enriched and getattr(r,'independent_locus_peer_support',False): c='HELDOUT_GROUP_SUPPORTED_INDEPENDENT_LOCUS'
        elif multimodal and enriched and getattr(r,'same_locus_peer_support',False): c='HELDOUT_GROUP_SUPPORTED_SAME_LOCUS_REVIEW'
        elif r.n_evidence_axes_passed==r.n_evidence_axes_applicable and r.INDIVIDUAL_MULTIMODAL_SCORE>=60: c='CONVERGENT_ALL_APPLICABLE_AXES'
        elif r.PATIENT_GENE_HPO_SCORE>=0.60 and r.READ_QUALITY_SCORE>=0.65 and r.FUNCTIONAL_CONSEQUENCE_SCORE>=0.55: c='PATIENT_SPECIFIC_STRONG'
        elif r.INDIVIDUAL_MULTIMODAL_SCORE>=55 and r.evidence_convergence_fraction>=0.67: c='SUGGESTIVE_MULTIMODAL'
        else: c='DESCRIPTIVE_ONLY'
        cls.append(c)
    rank['individual_support_class']=cls
    sr={'HELDOUT_GROUP_SUPPORTED_INDEPENDENT_LOCUS':6,'HELDOUT_GROUP_SUPPORTED_SAME_LOCUS_REVIEW':5,
        'CONVERGENT_ALL_APPLICABLE_AXES':4,'PATIENT_SPECIFIC_STRONG':3,'SUGGESTIVE_MULTIMODAL':2,'DESCRIPTIVE_ONLY':1}
    rank['individual_support_rank']=rank['individual_support_class'].map(sr).fillna(0)
    rank=rank.sort_values(['individual_support_rank','n_evidence_axes_passed','INDIVIDUAL_MULTIMODAL_SCORE',
                           'C_PATIENT_GENE_HPO_SCORE','READ_QUALITY_SCORE'],ascending=False).reset_index(drop=True)
    rank['individual_gene_rank']=np.arange(1,len(rank)+1)
    rank['is_individual_top20']=rank['individual_gene_rank'].le(int(cfg.get('individual_top_n',20)))
    rank['is_individual_top10']=rank['individual_gene_rank'].le(int(cfg.get('individual_top_plot_n',10)))
    return rank,peer_df,shared_long,unique_long,shared_matrix


def _plot_patient_context_matrix(matrix: pd.DataFrame, target_sample: str, title: str, base: Path,
                                 cfg: Mapping, manifest: list, patient_id: str, analysis: str):
    if matrix is None or matrix.empty: return
    m=matrix.copy()
                                                                
    nr,nc=m.shape
    fig,ax=plt.subplots(figsize=(max(10,min(28,0.55*nc+4)),max(4.5,0.75*nr+3)))
    im=ax.imshow(m.values,aspect='auto',interpolation='nearest',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r'))
    ylabels=[str(x) for x in m.index]
    ax.set_yticks(np.arange(nr),ylabels); ax.set_xticks(np.arange(nc),m.columns.astype(str),rotation=60,ha='right',fontsize=7)
    for tick,label in zip(ax.get_yticklabels(),ylabels):
        if label==str(target_sample): tick.set_fontweight('bold'); tick.set_color('darkgreen')
    ax.set_ylabel('Hierarchy-group RWGS patients'); ax.set_xlabel('Shared / unique HPO features')
    ax.set_title(title,loc='left',weight='bold'); fig.colorbar(im,ax=ax,fraction=0.025,pad=0.02,label='HPO hierarchy score (0–1)')
    save_fig(fig,base,cfg,manifest,analysis,patient_id)


def plot_individual_layer(patient_id: str, sample_id: str, group, rank: pd.DataFrame,
                          exact_matrix: pd.DataFrame, broad_matrix: pd.DataFrame,
                          shared_long: pd.DataFrame, shared_matrix: pd.DataFrame,
                          plots_dir: Path, cfg: Mapping, manifest: list):
    if rank is None or rank.empty: return
    top10=rank.head(int(cfg.get('individual_top_plot_n',10))).copy()
    top20=rank.head(int(cfg.get('individual_top_n',20))).copy()
                                                               
    _plot_patient_context_matrix(exact_matrix,sample_id,
        f'{sample_id} (HG{group}): exact shared/unique HPO context',plots_dir/'01A_exact_shared_unique_HPO_context',cfg,manifest,patient_id,'individual_A_exact_hpo')
    _plot_patient_context_matrix(broad_matrix,sample_id,
        f'{sample_id} (HG{group}): broad ancestor shared/unique HPO context',plots_dir/'01B_broad_shared_unique_HPO_context',cfg,manifest,patient_id,'individual_A_broad_hpo')
                                                                      
    if shared_long is not None and not shared_long.empty:
        q=shared_long[shared_long['Gene_name'].isin(top10['Gene_name'])].copy()
        if not q.empty:
            order=[]
            for x in q[['group_hpo_id','group_hpo_term','hpo_level']].drop_duplicates().itertuples(index=False):
                order.append((str(x.group_hpo_id),f'[{x.hpo_level}] {x.group_hpo_id} | {x.group_hpo_term}'))
            lm={a:b for a,b in order}; q['label']=q['group_hpo_id'].astype(str).map(lm)
            hm=q.pivot_table(index='label',columns='Gene_name',values='group_term_to_gene_hpo_alignment_score',aggfunc='max',fill_value=0)
            hm=hm.reindex(columns=[g for g in top10['Gene_name'] if g in hm.columns])
            if not hm.empty:
                fig,ax=plt.subplots(figsize=(max(9,0.8*hm.shape[1]+5),max(5,min(18,0.42*hm.shape[0]+3))))
                im=ax.imshow(hm.values,aspect='auto',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r'))
                ax.set_xticks(np.arange(hm.shape[1]),hm.columns,rotation=45,ha='right'); ax.set_yticks(np.arange(hm.shape[0]),hm.index,fontsize=7)
                ax.set_title(f'{sample_id}: top genes × hierarchy-group shared HPO backbone',loc='left',weight='bold')
                ax.set_xlabel('Top individual genes'); ax.set_ylabel('Shared group HPO'); fig.colorbar(im,ax=ax,fraction=0.025,pad=0.02,label='HPO alignment (0–1)')
                save_fig(fig,plots_dir/'02_gene_vs_shared_group_HPO',cfg,manifest,'individual_B_gene_shared_hpo',patient_id)
                                        
    q=top10.sort_values('C_PATIENT_GENE_HPO_SCORE',ascending=True)
    fig,ax=plt.subplots(figsize=(8.5,max(5,0.42*len(q)+2.5)))
    ax.barh(np.arange(len(q)),q['C_PATIENT_GENE_HPO_SCORE']); ax.set_yticks(np.arange(len(q)),q['Gene_name'])
    ax.set_xlim(0,1); ax.set_xlabel('Normalized patient→gene HPO match'); ax.set_title(f'{sample_id}: direct patient × gene HPO match',loc='left',weight='bold')
    ax.spines[['top','right']].set_visible(False); save_fig(fig,plots_dir/'03_patient_gene_HPO_match',cfg,manifest,'individual_C_patient_gene_hpo',patient_id)
                                
    dcols=['HELDOUT_PEER_RECURRENCE_SCORE','READ_QUALITY_SCORE','FUNCTIONAL_CONSEQUENCE_SCORE']
    dq=top10.set_index('Gene_name')[dcols].copy()
    dq['VALIDITY_0_1']=pd.to_numeric(top10.set_index('Gene_name')['median_SV_VALIDITY_SCORE'],errors='coerce').clip(0,100)/100
    dq['ONE_MINUS_ARTIFACT_0_1']=1-pd.to_numeric(top10.set_index('Gene_name')['median_ARTIFACT_RISK_SCORE'],errors='coerce').clip(0,100)/100
    dq=dq.fillna(0)
    fig,ax=plt.subplots(figsize=(8.5,max(5,0.42*len(dq)+2.8)))
    im=ax.imshow(dq.values,aspect='auto',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r'))
    ax.set_yticks(np.arange(len(dq)),dq.index); ax.set_xticks(np.arange(len(dq.columns)),['LOO recurrence','Read QC','Functional','Validity','1 − artifact'],rotation=40,ha='right')
    ax.set_title(f'{sample_id}: held-out recurrence + SV QC',loc='left',weight='bold'); fig.colorbar(im,ax=ax,fraction=0.035,pad=0.02,label='Scaled evidence (0–1)')
    save_fig(fig,plots_dir/'04_gene_recurrence_plus_SV_QC',cfg,manifest,'individual_D_recurrence_qc',patient_id)
                               
    ecols=['A_PATIENT_SHARED_UNIQUE_HPO_SCORE','B_GENE_SHARED_HPO_SCORE','C_PATIENT_GENE_HPO_SCORE','D_RECURRENCE_SV_QC_SCORE']
    eh=top10.set_index('Gene_name')[ecols].fillna(0)
    fig,ax=plt.subplots(figsize=(8.5,max(5,0.43*len(eh)+2.8)))
    im=ax.imshow(eh.values,aspect='auto',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r'))
    ax.set_yticks(np.arange(len(eh)),eh.index); ax.set_xticks(np.arange(4),['A Shared+unique HPO','B Gene×shared HPO','C Patient×gene HPO','D Recurrence+QC'],rotation=35,ha='right')
    ax.set_title(f'{sample_id}: A–D evidence convergence',loc='left',weight='bold'); fig.colorbar(im,ax=ax,fraction=0.035,pad=0.02,label='Evidence score (0–1)')
    save_fig(fig,plots_dir/'05_ABCD_evidence_convergence',cfg,manifest,'individual_ABCD_convergence',patient_id)
                                                                        
    fig,ax=plt.subplots(figsize=(8,6.5))
    ax.scatter(rank['median_SV_VALIDITY_SCORE'],rank['median_ARTIFACT_RISK_SCORE'],c='lightgray',s=24,alpha=0.5)
    ax.scatter(top10['median_SV_VALIDITY_SCORE'],top10['median_ARTIFACT_RISK_SCORE'],c='darkgreen',s=52)
    repel_labels(ax,top10['median_SV_VALIDITY_SCORE'].values,top10['median_ARTIFACT_RISK_SCORE'].values,top10['Gene_name'].values,fontsize=8)
    ax.set_xlabel('Median SV validity score'); ax.set_ylabel('Median artifact-risk score'); ax.set_title(f'{sample_id}: SV QC of top individual genes',loc='left',weight='bold')
    ax.spines[['top','right']].set_visible(False); save_fig(fig,plots_dir/'06_validity_vs_artifact_top10',cfg,manifest,'individual_validity_artifact',patient_id)
                 
    q=top20.sort_values('INDIVIDUAL_MULTIMODAL_SCORE',ascending=True)
    fig,ax=plt.subplots(figsize=(9,max(6,0.38*len(q)+2.7))); ax.barh(np.arange(len(q)),q['INDIVIDUAL_MULTIMODAL_SCORE'])
    ax.set_yticks(np.arange(len(q)),q['Gene_name']); ax.set_xlabel('Individual multimodal score (0–100)')
    ax.set_title(f'{sample_id}: top individual candidate genes',loc='left',weight='bold'); ax.spines[['top','right']].set_visible(False)
    save_fig(fig,plots_dir/'07_top20_individual_genes',cfg,manifest,'individual_top20',patient_id)
                              
    q=top20.iloc[::-1].copy(); yy=np.arange(len(q))
    fig,ax=plt.subplots(figsize=(10,max(6,0.38*len(q)+2.5)))
    ax.scatter(q['outside_carrier_fraction'],yy,label='Outside hierarchy group',s=34); ax.scatter(q['peer_carrier_fraction'],yy,label='Held-out hierarchy peers',s=34)
    for y,a,b in zip(yy,q['outside_carrier_fraction'],q['peer_carrier_fraction']):
        if np.isfinite(a) and np.isfinite(b): ax.plot([a,b],[y,y],lw=0.7,alpha=0.5)
    ax.set_yticks(yy,q['Gene_name']); ax.set_xlabel('Patient carrier fraction'); ax.set_title(f'{sample_id}: held-out peer recurrence vs cohort rest',loc='left',weight='bold')
    ax.legend(frameon=False); ax.spines[['top','right']].set_visible(False); save_fig(fig,plots_dir/'08_heldout_peer_vs_rest_prevalence',cfg,manifest,'individual_peer_vs_rest',patient_id)
                                                                        
    if 'dominant_genomic_location' in rank.columns:
        ct=rank['dominant_genomic_location'].value_counts(); fig,ax=plt.subplots(figsize=(8,5)); ax.bar(ct.index.astype(str),ct.values)
        ax.tick_params(axis='x',rotation=45); ax.set_ylabel('Ranked genes'); ax.set_title(f'{sample_id}: genomic-location composition',loc='left',weight='bold')
        ax.spines[['top','right']].set_visible(False); save_fig(fig,plots_dir/'09_genomic_location_composition',cfg,manifest,'individual_genomic_composition',patient_id)

                                                               
    fig,axs=plt.subplots(2,2,figsize=(16,12))
                                                                         
    ctx=broad_matrix if broad_matrix is not None and not broad_matrix.empty else exact_matrix
    ax=axs[0,0]
    if ctx is not None and not ctx.empty:
        cm=ctx.iloc[:,:min(14,ctx.shape[1])].copy()
        im=ax.imshow(cm.values,aspect='auto',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r'))
        ax.set_yticks(np.arange(cm.shape[0]),cm.index.astype(str),fontsize=8); ax.set_xticks(np.arange(cm.shape[1]),cm.columns.astype(str),rotation=55,ha='right',fontsize=6)
        for tick,label in zip(ax.get_yticklabels(),cm.index.astype(str)):
            if label==str(sample_id): tick.set_fontweight('bold'); tick.set_color('darkgreen')
        ax.set_title('A. Patient × shared/unique HPO context',loc='left',weight='bold')
    else: ax.text(.5,.5,'No HPO context matrix',ha='center',va='center'); ax.set_axis_off()
                                                                 
    ax=axs[0,1]
    if shared_long is not None and not shared_long.empty:
        bs=(shared_long[shared_long['Gene_name'].isin(top10['Gene_name'])].groupby('Gene_name')['group_term_to_gene_hpo_alignment_score'].mean().reindex(top10['Gene_name']).fillna(0))
        ax.barh(np.arange(len(bs)),bs.values); ax.set_yticks(np.arange(len(bs)),bs.index); ax.set_xlim(0,1); ax.invert_yaxis(); ax.set_xlabel('Mean shared-HPO alignment')
        ax.set_title('B. Gene × shared-group HPO',loc='left',weight='bold')
    else: ax.text(.5,.5,'No shared-HPO alignment',ha='center',va='center'); ax.set_axis_off()
                                         
    ax=axs[1,0]; cq=top10.copy(); ax.barh(np.arange(len(cq)),cq['C_PATIENT_GENE_HPO_SCORE']); ax.set_yticks(np.arange(len(cq)),cq['Gene_name']); ax.set_xlim(0,1); ax.invert_yaxis(); ax.set_xlabel('Patient→gene HPO match'); ax.set_title('C. Patient × gene HPO match',loc='left',weight='bold')
                                  
    ax=axs[1,1]; dd=top10.set_index('Gene_name')[['HELDOUT_PEER_RECURRENCE_SCORE','READ_QUALITY_SCORE','FUNCTIONAL_CONSEQUENCE_SCORE']].fillna(0)
    im=ax.imshow(dd.values,aspect='auto',vmin=0,vmax=1,cmap=cfg.get('heatmap_cmap','RdYlBu_r')); ax.set_yticks(np.arange(len(dd)),dd.index); ax.set_xticks(np.arange(3),['LOO recurrence','Read QC','Functional'],rotation=30,ha='right'); ax.set_title('D. Recurrence + SV QC',loc='left',weight='bold')
    fig.suptitle(f'{sample_id} | hierarchy group {group}: integrated A–D evidence summary',fontsize=16,fontweight='bold',y=.995)
    fig.tight_layout(rect=[0,0,1,.97]); save_fig(fig,plots_dir/'00_ABCD_integrated_patient_summary',cfg,manifest,'individual_ABCD_summary',patient_id)


def make_individual_report(patient_row: pd.Series, rank: pd.DataFrame, shared_pheno: pd.DataFrame,
                           unique_pheno: pd.DataFrame, path: Path):
    sample=clean(patient_row.get('sample_base',f"P{patient_row.get('patient_id','')}"),'.'); pid=norm_pid(patient_row.get('patient_id'))
    lines=[f'# Individual hierarchy-aware SV/HPO report — {sample}', '',
           f'- patient_id: {pid}',f"- hierarchy_group: {clean(patient_row.get('hierarchy_group','.'),'.')}",
           f"- clinical presentation: {clean(patient_row.get('Clinical_Presentation','.'),'.')}",
           f"- primary system: {clean(patient_row.get('primary_system','.'),'.')}",
           f"- nationality: {clean(patient_row.get('Nationality','.'),'.')}",f"- ancestry: {clean(patient_row.get('Ancestry','.'),'.')}",'']
    lines += ['## Evidence design','A = patient position in the group shared/unique HPO architecture.',
              'B = candidate gene alignment to the hierarchy-group shared HPO backbone.',
              'C = direct patient→gene HPO match.',
              'D = held-out hierarchy-peer recurrence plus SV/read QC. The target patient never supports its own recurrence.','']
    if shared_pheno is not None and not shared_pheno.empty:
        lines += ['## Shared hierarchy-group HPO backbone']+[f"- {r.hpo_id} | {r.hpo_term} ({r.phenotype_class})" for r in shared_pheno.head(15).itertuples(index=False)]+['']
    if unique_pheno is not None and not unique_pheno.empty:
        lines += ['## Patient-unique HPO context']+[f"- {r.hpo_id} | {r.hpo_term} ({r.phenotype_class})" for r in unique_pheno.head(15).itertuples(index=False)]+['']
    if rank is not None and not rank.empty:
        lines += ['## Top genes']
        for r in rank.head(20).itertuples(index=False):
            lines.append(f"- **#{int(r.individual_gene_rank)} {r.Gene_name}** — score={r.INDIVIDUAL_MULTIMODAL_SCORE:.1f}; "
                         f"A={r.A_PATIENT_SHARED_UNIQUE_HPO_SCORE:.2f}; B={r.B_GENE_SHARED_HPO_SCORE:.2f}; "
                         f"C={r.C_PATIENT_GENE_HPO_SCORE:.2f}; D={r.D_RECURRENCE_SV_QC_SCORE:.2f}; "
                         f"support={r.individual_support_class}; location={getattr(r,'dominant_genomic_location','.')}")
    write_text_safe(path, '\n'.join(lines)+'\n', encoding='utf-8')


def write_individual_patient_layer(patient_row: pd.Series, group_patients_df: pd.DataFrame, group_candidates: pd.DataFrame,
                                   all_rare: pd.DataFrame, group_agg: pd.DataFrame,
                                   exact_arch: pd.DataFrame, exact_matrix: pd.DataFrame,
                                   broad_arch: pd.DataFrame, broad_matrix: pd.DataFrame,
                                   ontology: Optional[Mapping], analyzed_patients: Sequence[str], outroot: Path,
                                   cfg: Mapping, manifest: list, seed: int):
    pid=norm_pid(patient_row['patient_id']); sample=clean(patient_row.get('sample_base',f'P{pid}'),f'P{pid}'); group=patient_row.get('hierarchy_group','.')
    pc=group_candidates[group_candidates['patient_id'].map(norm_pid).eq(pid)].copy()
    if pc.empty:
        return pd.DataFrame(),{'patient_id':pid,'sample_base':sample,'hierarchy_group':group,'n_ranked_genes':0,'top_gene':'.'}
    shared_pheno=_phenotype_terms_for_gene_alignment(exact_arch,broad_arch,group_patients_df,True,cfg)
    unique_all=_phenotype_terms_for_gene_alignment(exact_arch,broad_arch,group_patients_df,False,cfg)
    unique_target=unique_all[(unique_all['group_patient_ids'].astype(str).eq(pid)) | (unique_all['group_RWGS_ids'].astype(str).eq(sample))].copy() if not unique_all.empty else unique_all
    rank,peer,shared_long,unique_long,shared_matrix=build_individual_gene_rankings(
        pid,sample,group,group_patients_df['patient_id'].tolist(),pc,group_candidates,all_rare,group_agg,
        shared_pheno,unique_all,ontology,analyzed_patients,cfg,seed)
                                                                    
    if not rank.empty:
        loc=pc.groupby('Gene_name')['genomic_location_class'].agg(lambda s:s.value_counts().index[0] if len(s) else '.').rename('dominant_genomic_location')
        rank=rank.drop(columns=['dominant_genomic_location'],errors='ignore').merge(loc,on='Gene_name',how='left')
    idir=outroot/'individuals'/safe_name(sample); xdir=outroot/'individual_genomic_locations'/safe_name(sample); pdir=outroot/'individual_plots'/safe_name(sample)
    for p in [idir,xdir,pdir]: p.mkdir(parents=True,exist_ok=True)
    write_tsv(pd.DataFrame([patient_row]),idir/'01_patient_context.tsv')
    write_tsv(shared_pheno,idir/'02_group_SHARED_HPO_backbone.tsv'); write_tsv(unique_target,idir/'03_patient_UNIQUE_HPO_context.tsv')
    write_tsv(rank.head(int(cfg.get('individual_top_n',20))),idir/'04_top20_individual_genes.tsv'); write_tsv(rank,idir/'05_all_individual_genes_ranked.tsv')
    if not rank.empty:
        evcols=[c for c in ['Gene_name','individual_gene_rank','INDIVIDUAL_MULTIMODAL_SCORE','A_PATIENT_SHARED_UNIQUE_HPO_SCORE','B_GENE_SHARED_HPO_SCORE','C_PATIENT_GENE_HPO_SCORE','D_RECURRENCE_SV_QC_SCORE','n_evidence_axes_passed','n_evidence_axes_applicable','evidence_convergence_fraction','individual_support_class','heldout_peer_fisher_p','heldout_peer_fisher_fdr_bh','heldout_peer_permutation_p','heldout_peer_permutation_fdr_bh','independent_locus_peer_support','same_locus_peer_support','peer_locus_support_class'] if c in rank.columns]
        write_tsv(rank[evcols],idir/'06_ABCD_evidence_convergence.tsv')
    write_tsv(peer,idir/'07_heldout_peer_recurrence_raw.tsv'); write_tsv(shared_long,idir/'08_gene_SHARED_HPO_alignment_long.tsv'); write_tsv(unique_long,idir/'09_gene_UNIQUE_HPO_alignment_long.tsv')
                                    
    pg=[]
    for g,q in pc.groupby('Gene_name'):
        pg.append({'patient_id':pid,'sample_base':sample,'Gene_name':g,
                   'patient_gene_HPO_match':float(pd.to_numeric(q.get('normalized_match_score',pd.Series(0,index=q.index)),errors='coerce').fillna(0).max()),
                   'best_priority_label':clean(q.get('priority_label',pd.Series(['.'])).iloc[0],'.'),
                   'best_matched_hpo_terms':clean(q.get('matched_hpo_terms',pd.Series(['.'])).iloc[0],'.')})
    write_tsv(pd.DataFrame(pg),idir/'10_patient_gene_HPO_match.tsv')
                                                                     
    rcols=[c for c in ['Gene_name','individual_gene_rank','INDIVIDUAL_MULTIMODAL_SCORE','individual_support_class','A_PATIENT_SHARED_UNIQUE_HPO_SCORE','B_GENE_SHARED_HPO_SCORE','C_PATIENT_GENE_HPO_SCORE','D_RECURRENCE_SV_QC_SCORE'] if c in rank.columns]
    px=pc.merge(rank[rcols].drop_duplicates('Gene_name'),on='Gene_name',how='left') if not rank.empty else pc
    event_cols=[c for c in ['patient_id','sample_id','sample_base','hierarchy_group','Gene_name','individual_gene_rank','INDIVIDUAL_MULTIMODAL_SCORE','individual_support_class','AnnotSV_ID','sv_uid','_event_key_v4','SV_LOCUS_ID_V5P3','SV_chrom','SV_start','SV_end','SV_length','SV_type','raw_svtype','SV_type_original','raw_svtype_original','SV_TYPE_NORMALIZATION','region_class','genomic_location_class','Annotation_mode','Tx','Tx_version','Location','Location2','Location_all','Location2_all','Frameshift','any_frameshift','Overlapped_CDS_length','Overlapped_CDS_length_max','Intersect_start','Intersect_end','SV_VALIDITY_SCORE','ARTIFACT_RISK_SCORE','TECHNICAL_CONFIDENCE','EVENT_TECHNICAL_TIER_V4','median_supported_mapq','median_supported_left_anchor','median_supported_right_anchor','bam_confirm_ratio','effective_carrier_af_v5p3','locus_effective_af_v5p3','repeat_fraction','repeat_name','repeat_class','repeat_family','normalized_match_score','priority_label','matched_hpo_terms','match_types'] if c in px.columns]
    write_tsv(px[event_cols],xdir/'all.tsv')
    topgenes=set(rank.head(int(cfg.get('individual_top_n',20)))['Gene_name']) if not rank.empty else set()
    write_tsv(px[px['Gene_name'].isin(topgenes)][event_cols],xdir/'top20.tsv')
    region_index=[]
    for region,sub in px.groupby('genomic_location_class'):
        ralias=genomic_region_alias(region)
        rdir=xdir/ralias; ensure_dir(rdir)
        write_tsv(sub[event_cols],rdir/'all.tsv')
        write_tsv(sub[sub['Gene_name'].isin(topgenes)][event_cols],rdir/'top20.tsv')
        if not rank.empty:
            gr=rank[rank['Gene_name'].isin(set(sub['Gene_name'].astype(str)))].copy()
            write_tsv(gr,rdir/'genes.tsv')
        region_index.append({'sample_base':sample,'genomic_location_class':str(region),'folder_alias':ralias})
    write_tsv(pd.DataFrame(region_index),xdir/'location_index.tsv')
    plot_individual_layer(pid,sample,group,rank,exact_matrix,broad_matrix,shared_long,shared_matrix,pdir,cfg,manifest)
    make_individual_report(patient_row,rank,shared_pheno,unique_target,idir/'REPORT.md')
    summary={'patient_id':pid,'sample_base':sample,'hierarchy_group':group,'n_candidate_rows':len(pc),'n_ranked_genes':len(rank),
             'n_top20':min(len(rank),int(cfg.get('individual_top_n',20))),'top_gene':rank.iloc[0]['Gene_name'] if not rank.empty else '.',
             'top_gene_score':float(rank.iloc[0]['INDIVIDUAL_MULTIMODAL_SCORE']) if not rank.empty else np.nan,
             'n_heldout_supported':int(rank['individual_support_class'].astype(str).str.startswith('HELDOUT_GROUP_SUPPORTED').sum()) if not rank.empty else 0,
             'n_convergent_all_axes':int(rank['individual_support_class'].eq('CONVERGENT_ALL_APPLICABLE_AXES').sum()) if not rank.empty else 0}
    return rank,summary


                                                                               
                                   
                                                                               
def analyzed_patients_from_wide_columns(candidates: pd.DataFrame, patient_summary: pd.DataFrame) -> List[str]:
    md = patient_summary.copy()
    md["patient_id"] = md["patient_id"].map(norm_pid)
    if "sample_base" in md.columns:
        wide_samples = {c for c in candidates.columns if str(c).startswith("RWGS-")}
        if wide_samples:
            pats = md.loc[md["sample_base"].astype(str).isin(wide_samples), "patient_id"].tolist()
            if pats:
                return sorted(set(pats), key=natural_key)
    return sorted(set(candidates["patient_id"].map(norm_pid)), key=natural_key)


def build_patient_gene_matrix(rare: pd.DataFrame, patients: Sequence[str]):
    genes = sorted(set(rare["Gene_name"].astype(str)))
    pidx = {p: i for i, p in enumerate(patients)}
    gidx = {g: j for j, g in enumerate(genes)}
    mat = np.zeros((len(patients), len(genes)), dtype=np.int8)
    for p, g in rare[["patient_id", "Gene_name"]].drop_duplicates().itertuples(index=False):
        p = norm_pid(p); g = str(g)
        if p in pidx and g in gidx:
            mat[pidx[p], gidx[g]] = 1
    return mat, genes, pidx, gidx


def permutation_gene_count_pvalues(group_patients: Sequence[str], analyzed_patients: Sequence[str],
                                   mat: np.ndarray, gidx: Dict[str, int], observed_genes: Sequence[str],
                                   n_perm: int, seed: int):
    rng = np.random.default_rng(seed)
    pidx = {p: i for i, p in enumerate(analyzed_patients)}
    group = [p for p in map(norm_pid, group_patients) if p in pidx]
    n = len(group)
    if n == 0:
        return {g: np.nan for g in observed_genes}
    obs_rows = [pidx[p] for p in group]
    obs = mat[obs_rows].sum(axis=0)
    ge = np.zeros(len(observed_genes), dtype=np.int64)
    gene_cols = np.array([gidx[g] for g in observed_genes], dtype=int)
    obs_sel = obs[gene_cols]
    N = len(analyzed_patients)
                                                                
    chunk = 250
    done = 0
    while done < n_perm:
        b = min(chunk, n_perm - done)
        null_counts = np.zeros((b, len(observed_genes)), dtype=np.int16)
        for i in range(b):
            rows = rng.choice(N, size=n, replace=False)
            null_counts[i, :] = mat[rows][:, gene_cols].sum(axis=0)
        ge += (null_counts >= obs_sel[None, :]).sum(axis=0)
        done += b
    p = (ge + 1) / (n_perm + 1)
    return dict(zip(observed_genes, p))


def build_cross_group_gene_prevalence(rare: pd.DataFrame, patient_summary: pd.DataFrame,
                                      analyzed_patients: Sequence[str]) -> pd.DataFrame:
    """Gene carrier prevalence in every hierarchy group, plus one-vs-rest summaries.

    Uses one patient-gene presence indicator, so transcript multiplicity and multiple
    rows from the same event cannot inflate carrier counts.
    """
    ps = patient_summary[["patient_id", "hierarchy_group"]].copy()
    ps["patient_id"] = ps["patient_id"].map(norm_pid)
    ps = ps[ps["patient_id"].isin(set(map(norm_pid, analyzed_patients)))].drop_duplicates("patient_id")
    sizes = ps.groupby("hierarchy_group")["patient_id"].nunique().to_dict()
    pg = rare[["patient_id", "Gene_name"]].drop_duplicates().copy()
    pg["patient_id"] = pg["patient_id"].map(norm_pid)
    pg = pg.merge(ps, on="patient_id", how="inner", validate="many_to_one")
    counts = pg.groupby(["hierarchy_group", "Gene_name"])["patient_id"].nunique().rename("group_carriers").reset_index()
    all_genes = sorted(pg["Gene_name"].astype(str).unique())
    groups = sorted(ps["hierarchy_group"].dropna().unique(), key=natural_key)
    N = len(set(ps["patient_id"]))
    total_gene = pg.groupby("Gene_name")["patient_id"].nunique().to_dict()
    rows=[]
    lookup={(r.hierarchy_group, str(r.Gene_name)): int(r.group_carriers) for r in counts.itertuples(index=False)}
    for g in groups:
        ng=int(sizes.get(g,0))
        for gene in all_genes:
            a=lookup.get((g,gene),0)
            K=int(total_gene.get(gene,0))
            c=max(K-a,0)
            nr=max(N-ng,0)
            gp=a/ng if ng else np.nan
            rp=c/nr if nr else np.nan
                                                                                                
            gs=(a+0.5)/(ng+1.0) if ng>=0 else np.nan
            rs=(c+0.5)/(nr+1.0) if nr>=0 else np.nan
            l2=float(np.log2(gs/rs)) if gs>0 and rs>0 else np.nan
            rows.append({
                "hierarchy_group": g, "Gene_name": gene,
                "group_size_analyzed": ng, "group_carriers": a,
                "group_carrier_fraction": gp,
                "rest_size_analyzed": nr, "rest_carriers": c,
                "rest_carrier_fraction": rp,
                "one_vs_rest_risk_difference": (gp-rp) if np.isfinite(gp) and np.isfinite(rp) else np.nan,
                "one_vs_rest_log2_enrichment_smoothed": l2,
            })
    out=pd.DataFrame(rows)
                                                                                                            
    extras=[]
    for r in out.itertuples(index=False):
        other=out[(out["Gene_name"].eq(r.Gene_name)) & (~out["hierarchy_group"].eq(r.hierarchy_group))]
        extras.append((
            float(other["group_carrier_fraction"].max()) if len(other) else np.nan,
            float(other["group_carrier_fraction"].mean()) if len(other) else np.nan,
            int((other["group_carriers"]>0).sum()) if len(other) else 0,
        ))
    out["max_other_group_carrier_fraction"]=[x[0] for x in extras]
    out["mean_other_group_carrier_fraction"]=[x[1] for x in extras]
    out["n_other_groups_with_gene"]=[x[2] for x in extras]
    return out


def loo_peer_recurrence_specificity(group_patients: Sequence[str], gene: str,
                                    all_rare: pd.DataFrame,
                                    analyzed_patients: Sequence[str]) -> Tuple[float, float, str]:
    """Leave-one-carrier-out group support against the outside-group background.

    For each carrier in the group, remove that patient, estimate recurrence among the
    remaining peers, and compare it with prevalence in all analyzed patients outside
    the hierarchy group. The target patient can therefore never support itself.
    """
    group=set(map(norm_pid, group_patients)) & set(map(norm_pid, analyzed_patients))
    if len(group)<2:
        return np.nan, np.nan, "NOT_TESTABLE_SINGLETON_GROUP"
    carriers=set(all_rare.loc[all_rare["Gene_name"].astype(str).eq(str(gene)), "patient_id"].map(norm_pid))
    group_carriers=sorted(group & carriers, key=natural_key)
    if not group_carriers:
        return 0.0, 0.0, "NO_GROUP_CARRIERS"
    outside=set(map(norm_pid, analyzed_patients))-group
    out_count=len(outside & carriers)
    out_prev=out_count/len(outside) if outside else 0.0
    vals=[]; deltas=[]
    for heldout in group_carriers:
        peers=group-{heldout}
        peer_count=len(peers & carriers)
        peer_prev=peer_count/len(peers) if peers else 0.0
        delta=peer_prev-out_prev
                                                                        
        ps=(peer_count+0.5)/(len(peers)+1.0)
        os=(out_count+0.5)/(len(outside)+1.0) if outside else 0.5
        l2=np.log2(ps/os) if ps>0 and os>0 else 0.0
        ratio_score=float(np.clip(l2/3.0,0,1))
        vals.append(0.6*max(delta,0.0)+0.4*ratio_score)
        deltas.append(delta)
    return float(np.mean(vals)), float(np.mean(deltas)), "LOO_PEER_VS_REST"


def group_gene_hpo_cross_specificity(group_gene_focus: Optional[pd.DataFrame], group, gene: str,
                                     current_similarity: float) -> Tuple[float,float,float,int]:
    """Compare current group->gene HPO similarity with the same gene in other groups."""
    if group_gene_focus is None or group_gene_focus.empty or "hierarchy_group" not in group_gene_focus.columns:
        return np.nan, np.nan, 0.0, 0
    gg=group_gene_focus[group_gene_focus["Gene_name"].astype(str).eq(str(gene))].copy()
    if gg.empty or "group_gene_hpo_similarity" not in gg.columns:
        return np.nan, np.nan, 0.0, 0
    oth=gg[~pd.to_numeric(gg["hierarchy_group"],errors="coerce").eq(float(group))]
    sims=pd.to_numeric(oth["group_gene_hpo_similarity"],errors="coerce").dropna()
    if sims.empty:
        return np.nan, np.nan, max(float(current_similarity),0.0), 0
    mx=float(sims.max()); mn=float(sims.mean())
    delta=float(current_similarity)-mx
    return mx, mn, float(np.clip(delta,0,1)), int((sims>0).sum())


def build_heldout_patient_gene_table(group, group_patients: Sequence[str], group_candidates: pd.DataFrame,
                                     all_rare: pd.DataFrame, analyzed_patients: Sequence[str],
                                     agg: pd.DataFrame) -> pd.DataFrame:
    if group_candidates.empty or agg.empty:
        return pd.DataFrame()
    amap=agg.set_index("Gene_name")
    rows=[]
    for p,g in group_candidates[["patient_id","Gene_name"]].drop_duplicates().itertuples(index=False):
        score, delta, status=loo_peer_recurrence_specificity(group_patients, str(g), all_rare, analyzed_patients)
        ar=amap.loc[str(g)] if str(g) in amap.index else None
        if isinstance(ar,pd.DataFrame): ar=ar.iloc[0]
        rows.append({
            "hierarchy_group": group, "heldout_patient_id": norm_pid(p), "Gene_name": str(g),
            "heldout_peer_vs_rest_recurrence_score": score,
            "heldout_peer_minus_rest_prevalence": delta,
            "heldout_status": status,
            "group_carrier_fraction": ar.get("group_carrier_fraction",np.nan) if ar is not None else np.nan,
            "rest_carrier_fraction": ar.get("outside_group_carrier_fraction",np.nan) if ar is not None else np.nan,
            "MULTIMODAL_EVIDENCE_SCORE": ar.get("MULTIMODAL_EVIDENCE_SCORE",np.nan) if ar is not None else np.nan,
            "statistical_support_class": ar.get("statistical_support_class",".") if ar is not None else ".",
        })
    return pd.DataFrame(rows)


                                                                               
                         
                                                                               
def aggregate_group_genes(group: int, group_candidates: pd.DataFrame, all_rare: pd.DataFrame,
                          group_gene_focus: Optional[pd.DataFrame], analyzed_patients: Sequence[str],
                          group_patient_ids: Sequence[str], mat, genes, gidx, cross_prev: pd.DataFrame,
                          cfg: Mapping, seed: int):
    if group_candidates.empty:
        return pd.DataFrame(), pd.DataFrame()

    event_col = first_existing(group_candidates, ["_event_key_v4", "sv_uid", "AnnotSV_ID"])
    locus_col = first_existing(group_candidates, ["SV_LOCUS_ID_V5P3", "sv_uid", event_col] if event_col else ["sv_uid"])
    keys = ["patient_id", "Gene_name"] + ([event_col] if event_col else [])
    d = group_candidates.drop_duplicates(keys).copy()

    focus_lookup = None
    if group_gene_focus is not None and not group_gene_focus.empty:
        gg = group_gene_focus.copy()
        if "hierarchy_group" in gg.columns:
            gg = gg[pd.to_numeric(gg["hierarchy_group"], errors="coerce").eq(float(group))].copy()
            focus_lookup = gg.set_index("Gene_name")

    global_carriers = all_rare.groupby("Gene_name")["patient_id"].nunique().to_dict()
    group_members_analyzed = [p for p in map(norm_pid, group_patient_ids) if p in set(analyzed_patients)]
    N = len(analyzed_patients)
    n_group = len(group_members_analyzed)
    cp = cross_prev[pd.to_numeric(cross_prev["hierarchy_group"], errors="coerce").eq(float(group))].copy() if cross_prev is not None and not cross_prev.empty else pd.DataFrame()
    cp_lookup = cp.set_index("Gene_name") if not cp.empty else None

    rows = []
    hpo_rows = []
    for gene, sub in d.groupby("Gene_name", sort=False):
        carriers = sorted(set(sub["patient_id"].map(norm_pid)), key=natural_key)
        carriers_an = [p for p in carriers if p in set(analyzed_patients)]
        a = len(set(carriers_an) & set(group_members_analyzed))
        K = int(global_carriers.get(gene, a))
        b = max(n_group - a, 0)
        c = max(K - a, 0)
        d_out = max((N - n_group) - c, 0)
        if n_group > 0 and N > 0 and K <= N:
            hyper_p = float(hypergeom.sf(a - 1, N, K, n_group)) if a > 0 else 1.0
            try:
                odds, fisher_p = fisher_exact([[a, b], [c, d_out]], alternative="greater")
                odds = float(odds); fisher_p = float(fisher_p)
            except Exception:
                odds, fisher_p = np.nan, np.nan
        else:
            hyper_p, odds, fisher_p = np.nan, np.nan, np.nan

        fq = focus_lookup.loc[gene] if focus_lookup is not None and gene in focus_lookup.index else None
        if isinstance(fq, pd.DataFrame):
            fq = fq.iloc[0]
        def fv(name, default=0.0):
            if fq is not None and name in fq.index:
                try: return float(fq[name])
                except Exception: return default
            return default

        read_q = float(pd.to_numeric(sub["read_quality_score_layer"], errors="coerce").fillna(0).mean())
        validity = float(numeric(sub, "SV_VALIDITY_SCORE").median()) if "SV_VALIDITY_SCORE" in sub.columns else np.nan
        artifact = float(numeric(sub, "ARTIFACT_RISK_SCORE").median()) if "ARTIFACT_RISK_SCORE" in sub.columns else np.nan
        patient_hpo = float(numeric(sub, "normalized_match_score", 0).fillna(0).clip(0, 1).mean())
        final_hpo = float(numeric(sub, "final_patient_hpo_score", 0).fillna(0).max())
        group_sim = fv("group_gene_hpo_similarity", float(numeric(sub, "group_gene_hpo_similarity", 0).fillna(0).max()) if "group_gene_hpo_similarity" in sub.columns else 0)
        group_bma = fv("group_gene_hpo_bma", float(numeric(sub, "group_gene_hpo_bma", 0).fillna(0).max()) if "group_gene_hpo_bma" in sub.columns else 0)
        group_cov = fv("group_gene_hpo_coverage", float(numeric(sub, "group_gene_hpo_coverage", 0).fillna(0).max()) if "group_gene_hpo_coverage" in sub.columns else 0)
        pair_sim = fv("carrier_pair_hpo_similarity_mean", float(numeric(sub, "carrier_pair_hpo_similarity_mean", 0).fillna(0).max()) if "carrier_pair_hpo_similarity_mean" in sub.columns else 0)
        peer_rec = fv("peer_recurrence_fraction", (a - 1) / max(n_group - 1, 1) if a >= 1 and n_group > 1 else 0.0)
        recurrence_weight = fv("recurrence_structure_weight", 1.0)

                                                                                  
                                                             
        cr = cp_lookup.loc[str(gene)] if cp_lookup is not None and str(gene) in cp_lookup.index else None
        if isinstance(cr, pd.DataFrame): cr = cr.iloc[0]
        group_prev = float(cr.get("group_carrier_fraction", a/n_group if n_group else np.nan)) if cr is not None else (a/n_group if n_group else np.nan)
        rest_prev = float(cr.get("rest_carrier_fraction", c/max(N-n_group,1))) if cr is not None else c/max(N-n_group,1)
        risk_delta = float(cr.get("one_vs_rest_risk_difference", group_prev-rest_prev)) if cr is not None else group_prev-rest_prev
        log2_enrich = float(cr.get("one_vs_rest_log2_enrichment_smoothed", 0.0)) if cr is not None else 0.0
        max_other_group_prev = float(cr.get("max_other_group_carrier_fraction", np.nan)) if cr is not None else np.nan
        mean_other_group_prev = float(cr.get("mean_other_group_carrier_fraction", np.nan)) if cr is not None else np.nan
        n_other_groups_with_gene = int(cr.get("n_other_groups_with_gene", 0)) if cr is not None else 0
        loo_rec_score, loo_delta, loo_status = loo_peer_recurrence_specificity(
            group_members_analyzed, str(gene), all_rare, analyzed_patients
        )

                                                                                         
        max_other_hpo, mean_other_hpo, hpo_specificity_score, n_other_hpo_groups = group_gene_hpo_cross_specificity(
            group_gene_focus, group, str(gene), group_sim
        )

        shared_sys = numeric(sub, "n_shared_hpo_systems", 0).fillna(0)
        system_fit = float((shared_sys.clip(0, 3) / 3).mean()) if len(shared_sys) else 0.0
        exact = numeric(sub, "n_exact_hpo_matches", 0).fillna(0)
        direct = numeric(sub, "n_hpo_direct_hierarchy_matches", 0).fillna(0)
        matched = numeric(sub, "n_matched_hpo_terms", 0).fillna(0).replace(0, np.nan)
        specific_match = float(((exact + direct) / matched).clip(0, 1).fillna(0).mean()) if len(sub) else 0.0

                                                                                 
                                                                                  
                                                           
        hpo_score = float(np.clip(
            0.35 * group_sim + 0.10 * group_bma + 0.10 * group_cov +
            0.30 * patient_hpo + 0.15 * hpo_specificity_score,
            0, 1,
        ))
        pathology_score = float(np.clip(
            0.40 * pair_sim + 0.30 * group_cov + 0.15 * system_fit + 0.15 * specific_match,
            0, 1,
        ))
                                                                             
                                                                                
                                                                                  
        risk_score = float(np.clip(max(risk_delta, 0.0), 0, 1))
        ratio_score = float(np.clip(max(log2_enrich, 0.0) / 3.0, 0, 1))
        loo_component = 0.0 if not np.isfinite(loo_rec_score) else float(np.clip(loo_rec_score, 0, 1))
        recurrence_score = 0.0 if a < 2 else float(np.clip(
            recurrence_weight * (0.40 * loo_component + 0.35 * risk_score + 0.25 * ratio_score),
            0, 1,
        ))
        func = float(pd.to_numeric(sub["functional_score_layer"], errors="coerce").fillna(0).max())
        w = cfg["weights"]
        composite = 100.0 * (
            w["read_quality"] * read_q +
            w["hpo_similarity"] * hpo_score +
            w["clinical_pathology"] * pathology_score +
            w["recurrence"] * recurrence_score +
            w["functional_consequence"] * func
        )
        hpo_ev = best_hpo_evidence_from_rows(sub)
        n_loci = int(sub[locus_col].nunique()) if locus_col and locus_col in sub.columns else int(sub[event_col].nunique()) if event_col else len(sub)
        n_events = int(sub[event_col].nunique()) if event_col else len(sub)
        loc_counts = sub["genomic_location_class"].value_counts().to_dict()

        row = {
            "hierarchy_group": group,
            "Gene_name": gene,
            "group_size_total": len(group_patient_ids),
            "group_size_analyzed": n_group,
            "n_group_carrier_patients": a,
            "group_carrier_patient_ids": ",".join(sorted(set(carriers_an), key=natural_key)),
            "n_cohort_carrier_patients": K,
            "group_carrier_fraction": group_prev,
            "outside_group_carrier_fraction": rest_prev,
            "group_specificity_delta": risk_delta,
            "one_vs_rest_risk_difference": risk_delta,
            "one_vs_rest_log2_enrichment_smoothed": log2_enrich,
            "max_other_group_carrier_fraction": max_other_group_prev,
            "mean_other_group_carrier_fraction": mean_other_group_prev,
            "n_other_groups_with_gene": n_other_groups_with_gene,
            "heldout_peer_recurrence_specificity_score": loo_rec_score,
            "heldout_peer_minus_rest_prevalence": loo_delta,
            "heldout_recurrence_status": loo_status,
            "n_unique_events_group": n_events,
            "n_unique_loci_group": n_loci,
            "independent_locus_recurrence": bool(a >= 2 and n_loci >= 2),
            "same_locus_recurrence": bool(a >= 2 and n_loci == 1),
            "median_SV_VALIDITY_SCORE": validity,
            "median_ARTIFACT_RISK_SCORE": artifact,
            "READ_QUALITY_SCORE": read_q,
            "GROUP_GENE_HPO_SIMILARITY": group_sim,
            "GROUP_GENE_HPO_BMA": group_bma,
            "GROUP_GENE_HPO_COVERAGE": group_cov,
            "MAX_OTHER_GROUP_GENE_HPO_SIMILARITY": max_other_hpo,
            "MEAN_OTHER_GROUP_GENE_HPO_SIMILARITY": mean_other_hpo,
            "GROUP_GENE_HPO_SPECIFICITY_SCORE": hpo_specificity_score,
            "N_OTHER_GROUPS_WITH_GENE_HPO_SIGNAL": n_other_hpo_groups,
            "MEAN_PATIENT_GENE_HPO_SIMILARITY": patient_hpo,
            "MAX_PATIENT_HPO_SCORE": final_hpo,
            "HPO_SIMILARITY_SCORE": hpo_score,
            "CARRIER_PAIR_HPO_SIMILARITY": pair_sim,
            "ORGAN_SYSTEM_FIT": system_fit,
            "SPECIFIC_HPO_MATCH_FRACTION": specific_match,
            "CLINICAL_PATHOLOGY_SCORE": pathology_score,
            "WITHIN_GROUP_RECURRENCE_RAW": float(np.clip(peer_rec * recurrence_weight, 0, 1)),
            "ONE_VS_REST_RECURRENCE_SCORE": recurrence_score,
            "RECURRENCE_SCORE": recurrence_score,
            "FUNCTIONAL_CONSEQUENCE_SCORE": func,
            "MULTIMODAL_EVIDENCE_SCORE": composite,
            "fisher_odds_ratio": odds,
            "fisher_enrichment_p": fisher_p,
            "hypergeom_enrichment_p": hyper_p,
            "dominant_genomic_location": max(loc_counts, key=loc_counts.get) if loc_counts else ".",
            "genomic_location_counts": ";".join(f"{k}:{v}" for k, v in sorted(loc_counts.items())),
            **hpo_ev,
        }
        rows.append(row)
        hpo_rows.append({"hierarchy_group": group, "Gene_name": gene, **hpo_ev})

    agg = pd.DataFrame(rows)
    if agg.empty:
        return agg, pd.DataFrame(hpo_rows)

                                                                                                   
    observed_genes = agg["Gene_name"].astype(str).tolist()
    if n_group >= 2:
        perm = permutation_gene_count_pvalues(
            group_members_analyzed, analyzed_patients, mat, gidx, observed_genes,
            int(cfg.get("n_permutations", 5000)), seed,
        )
    else:
        perm = {g: np.nan for g in observed_genes}
    agg["permutation_recurrence_p"] = agg["Gene_name"].map(perm)
    agg["fisher_fdr_bh"] = bh_fdr(agg["fisher_enrichment_p"].values)
    agg["hypergeom_fdr_bh"] = bh_fdr(agg["hypergeom_enrichment_p"].values)
    agg["permutation_fdr_bh"] = bh_fdr(agg["permutation_recurrence_p"].values)

                                               
    if n_group >= 2:
        boot_freq, boot_lo, boot_hi = bootstrap_group_top20(
            group_candidates, agg, group_members_analyzed, cfg, seed + 104729
        )
    else:
        obs_sorted = agg.sort_values("MULTIMODAL_EVIDENCE_SCORE", ascending=False)
        top_obs = set(obs_sorted.head(int(cfg.get("top_n", 20)))["Gene_name"].astype(str))
        boot_freq = {str(r.Gene_name): (1.0 if str(r.Gene_name) in top_obs else 0.0) for r in agg.itertuples()}
        boot_lo = {str(r.Gene_name): float(r.MULTIMODAL_EVIDENCE_SCORE) for r in agg.itertuples()}
        boot_hi = dict(boot_lo)
    agg["bootstrap_top20_frequency"] = agg["Gene_name"].map(boot_freq).fillna(0)
    agg["bootstrap_score_ci_low"] = agg["Gene_name"].map(boot_lo)
    agg["bootstrap_score_ci_high"] = agg["Gene_name"].map(boot_hi)
    bootstrap_informative = len(agg) > int(cfg.get("top_n", 20))
    agg["bootstrap_selection_informative"] = bootstrap_informative
    agg["bootstrap_interpretation"] = (
        "INFORMATIVE_TOP20_SELECTION" if bootstrap_informative
        else "NONDISCRIMINATORY_ALL_GENES_FIT_WITHIN_TOP20"
    )

                                                                        
    support = []
    pass_guard = []
    for r in agg.itertuples(index=False):
        if n_group < 2:
            cls = "NOT_TESTABLE_SINGLETON_GROUP"
            pg = False
        else:
            fdr = np.nanmin([r.hypergeom_fdr_bh, r.permutation_fdr_bh]) if np.isfinite(r.hypergeom_fdr_bh) or np.isfinite(r.permutation_fdr_bh) else np.nan
            multimodal_ok = (r.HPO_SIMILARITY_SCORE >= float(cfg.get("min_hpo_score", 0.30)) and
                             r.READ_QUALITY_SCORE >= float(cfg.get("min_read_quality", 0.50)))
            stable = (r.bootstrap_top20_frequency >= float(cfg.get("min_bootstrap_frequency", 0.50))) if bootstrap_informative else True
            recurrent = r.n_group_carrier_patients >= 2
            enriched = np.isfinite(fdr) and fdr <= float(cfg.get("fdr_threshold", 0.10)) and r.group_specificity_delta > 0
            if multimodal_ok and stable and recurrent and enriched and r.independent_locus_recurrence:
                cls = "SUPPORTED_INDEPENDENT_LOCI"
                pg = True
            elif multimodal_ok and stable and recurrent and enriched and r.same_locus_recurrence:
                cls = "SUPPORTED_SAME_LOCUS_REVIEW_BACKGROUND"
                pg = True
            elif multimodal_ok and stable and (recurrent or r.MULTIMODAL_EVIDENCE_SCORE >= 60):
                cls = "SUGGESTIVE_MULTIMODAL"
                pg = False
            else:
                cls = "DESCRIPTIVE_ONLY"
                pg = False
        support.append(cls); pass_guard.append(pg)
    agg["statistical_support_class"] = support
    agg["passes_statistical_guardrail"] = pass_guard
    support_rank = {
        "SUPPORTED_INDEPENDENT_LOCI": 4,
        "SUPPORTED_SAME_LOCUS_REVIEW_BACKGROUND": 3,
        "SUGGESTIVE_MULTIMODAL": 2,
        "DESCRIPTIVE_ONLY": 1,
        "NOT_TESTABLE_SINGLETON_GROUP": 0,
    }
    agg["statistical_support_rank"] = agg["statistical_support_class"].map(support_rank).fillna(0)
    agg = agg.sort_values(
        ["statistical_support_rank", "MULTIMODAL_EVIDENCE_SCORE", "bootstrap_top20_frequency", "HPO_SIMILARITY_SCORE", "READ_QUALITY_SCORE"],
        ascending=False,
    ).reset_index(drop=True)
    agg["group_gene_rank"] = np.arange(1, len(agg) + 1)
    agg["is_top20"] = agg["group_gene_rank"].le(int(cfg.get("top_n", 20)))
    agg["is_top10"] = agg["group_gene_rank"].le(int(cfg.get("top_plot_n", 10)))
    return agg, pd.DataFrame(hpo_rows)


def load_reactome_pathways(path: Optional[str]) -> pd.DataFrame:
    """Load a simple HGNC-symbol to Reactome-pathway mapping.

    This mapping is used only for post-ranking exploratory enrichment.  It
    never contributes to the primary multimodal gene score.
    """
    if not path:
        return pd.DataFrame(columns=["Gene_name", "pathway_id", "pathway_name", "source"])
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Configured pathway TSV was not found: {p}")
    tab = pd.read_csv(p, sep="\t", dtype=str, low_memory=False)
    required = {"Gene_name", "pathway_id", "pathway_name"}
    missing = required - set(tab.columns)
    if missing:
        raise ValueError(f"Pathway TSV is missing required columns: {sorted(missing)}")
    tab = tab[[c for c in ["Gene_name", "pathway_id", "pathway_name", "source"] if c in tab.columns]].copy()
    if "source" not in tab.columns:
        tab["source"] = "unspecified"
    for col in ["Gene_name", "pathway_id", "pathway_name", "source"]:
        tab[col] = tab[col].map(lambda x: clean(x, ""))
    tab["Gene_name"] = tab["Gene_name"].str.upper()
    tab = tab[(tab["Gene_name"] != "") & (tab["pathway_id"] != "") & (tab["pathway_name"] != "")]
    return tab.drop_duplicates().reset_index(drop=True)


def pathway_overrepresentation(query_genes: Sequence[str], background_genes: Sequence[str], pathways: pd.DataFrame,
                               group, cfg: Mapping) -> pd.DataFrame:
    """One-sided hypergeometric Reactome ORA with within-group BH FDR.

    The universe is genes observed in this SV analysis that are also mapped in
    Reactome; this avoids using an unattainable genome-wide background.
    """
    cols = ["hierarchy_group", "pathway_id", "pathway_name", "source", "pathway_background_genes",
            "query_genes_n", "pathway_query_overlap_n", "pathway_query_overlap_genes",
            "hypergeom_enrichment_p", "hypergeom_fdr_bh", "enrichment_fold", "selection_basis",
            "background_definition", "interpretation"]
    if pathways.empty:
        return pd.DataFrame(columns=cols)
    bg = {clean(g, "").upper() for g in background_genes if clean(g, "")}
    universe = bg & set(pathways["Gene_name"])
    query = {clean(g, "").upper() for g in query_genes if clean(g, "")} & universe
    if not universe or not query:
        return pd.DataFrame(columns=cols)
    min_members = int(cfg.get("pathway_min_background_genes", 2))
    min_overlap = int(cfg.get("pathway_min_query_overlap", 2))
    rows = []
    for (pid, pname, source), sub in pathways[pathways["Gene_name"].isin(universe)].groupby(["pathway_id", "pathway_name", "source"], sort=False):
        members = set(sub["Gene_name"])
        M, n, N = len(universe), len(query), len(members)
        overlap = sorted(query & members)
        k = len(overlap)
        if N < min_members or k < min_overlap:
            continue
        p = float(hypergeom.sf(k - 1, M, n, N))
        expected = n * N / M
        rows.append({
            "hierarchy_group": group, "pathway_id": pid, "pathway_name": pname, "source": source,
            "pathway_background_genes": N, "query_genes_n": n, "pathway_query_overlap_n": k,
            "pathway_query_overlap_genes": ";".join(overlap), "hypergeom_enrichment_p": p,
            "enrichment_fold": (k / expected) if expected else np.nan,
            "selection_basis": f"top_{int(cfg.get('pathway_top_gene_n', cfg.get('top_n', 20)))}_group_ranked_genes",
            "background_definition": "unique_gene_symbols_observed_in_SV_candidate_table_and_mapped_to_Reactome",
            "interpretation": "EXPLORATORY_ONLY; pathway results do not modify gene ranks",
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=cols)
    out["hypergeom_fdr_bh"] = bh_fdr(out["hypergeom_enrichment_p"])
    out = out.reindex(columns=cols)
    return out.sort_values(["hypergeom_fdr_bh", "hypergeom_enrichment_p", "pathway_query_overlap_n"], ascending=[True, True, False]).reset_index(drop=True)


def bootstrap_group_top20(group_candidates: pd.DataFrame, agg: pd.DataFrame, group_patient_ids: Sequence[str],
                          cfg: Mapping, seed: int):
    B = int(cfg.get("n_bootstrap", 1000))
    top_n = int(cfg.get("top_n", 20))
    rng = np.random.default_rng(seed)
    genes = agg["Gene_name"].astype(str).tolist()
    patients = [norm_pid(p) for p in group_patient_ids]
    n = len(patients)
    if B <= 0 or n == 0 or not genes:
        return {}, {}, {}

                                                                                     
                                                                                      
    d = group_candidates.copy()
    d["patient_id"] = d["patient_id"].map(norm_pid)
    gene_to_i = {g: i for i, g in enumerate(genes)}
    patient_to_i = {p: i for i, p in enumerate(patients)}
    pres = np.zeros((n, len(genes)), dtype=float)
    read = np.zeros_like(pres)
    phpo = np.zeros_like(pres)
    func = np.zeros_like(pres)
    for (p, g), sub in d.groupby(["patient_id", "Gene_name"]):
        if p not in patient_to_i or g not in gene_to_i:
            continue
        i, j = patient_to_i[p], gene_to_i[g]
        pres[i, j] = 1
        read[i, j] = float(pd.to_numeric(sub["read_quality_score_layer"], errors="coerce").fillna(0).mean())
        phpo[i, j] = float(numeric(sub, "normalized_match_score", 0).fillna(0).clip(0, 1).mean())
        func[i, j] = float(pd.to_numeric(sub["functional_score_layer"], errors="coerce").fillna(0).max())

    fixed = agg.set_index("Gene_name")
    group_sim = fixed["GROUP_GENE_HPO_SIMILARITY"].reindex(genes).fillna(0).values
    group_bma = fixed["GROUP_GENE_HPO_BMA"].reindex(genes).fillna(0).values
    group_cov = fixed["GROUP_GENE_HPO_COVERAGE"].reindex(genes).fillna(0).values
    pathology_fixed = fixed["CLINICAL_PATHOLOGY_SCORE"].reindex(genes).fillna(0).values
    recurrence_structure = np.where(fixed["independent_locus_recurrence"].reindex(genes).fillna(False).values, 1.0,
                                    np.where(fixed["same_locus_recurrence"].reindex(genes).fillna(False).values, 0.75, 1.0))
    outside_prev = fixed["outside_group_carrier_fraction"].reindex(genes).fillna(0).values
    observed_recurrent = fixed["n_group_carrier_patients"].reindex(genes).fillna(0).values >= 2
    hpo_specificity = fixed["GROUP_GENE_HPO_SPECIFICITY_SCORE"].reindex(genes).fillna(0).values if "GROUP_GENE_HPO_SPECIFICITY_SCORE" in fixed.columns else np.zeros(len(genes))
    w = cfg["weights"]
    selected = np.zeros(len(genes), dtype=int)
    score_store = np.zeros((B, len(genes)), dtype=np.float32)
    for boot_i in range(B):
        idx = rng.integers(0, n, size=n)
        mult = np.bincount(idx, minlength=n).astype(float)
        denom_presence = np.maximum((mult[:, None] * pres).sum(axis=0), 1.0)
        read_b = (mult[:, None] * read).sum(axis=0) / denom_presence
        phpo_b = (mult[:, None] * phpo).sum(axis=0) / denom_presence
        func_b = (mult[:, None] * func).max(axis=0)
        carrier_slot_fraction = (mult[:, None] * pres).sum(axis=0) / max(float(n), 1.0)
        hpo_b = np.clip(0.35*group_sim + 0.10*group_bma + 0.10*group_cov + 0.30*phpo_b + 0.15*hpo_specificity, 0, 1)
                                                                                       
                                                                                   
        risk_b = np.clip(carrier_slot_fraction - outside_prev, 0, 1)
                                                                                          
                                                                             
        loo_fixed = fixed["heldout_peer_recurrence_specificity_score"].reindex(genes).fillna(0).values if "heldout_peer_recurrence_specificity_score" in fixed.columns else np.zeros(len(genes))
        ratio_b = np.clip(np.log2(((carrier_slot_fraction + 0.5/(n+1)) + 1e-9) / (outside_prev + 0.5/(max(n,1)+1) + 1e-9)) / 3.0, 0, 1)
        rec_b = np.where(observed_recurrent, np.clip(recurrence_structure * (0.40*loo_fixed + 0.35*risk_b + 0.25*ratio_b), 0, 1), 0.0)
        score = 100*(w["read_quality"]*read_b + w["hpo_similarity"]*hpo_b +
                     w["clinical_pathology"]*pathology_fixed + w["recurrence"]*rec_b +
                     w["functional_consequence"]*func_b)
        order = np.argsort(score)[::-1][:min(top_n, len(genes))]
        selected[order] += 1
        score_store[boot_i, :] = score.astype(np.float32)
    freq = {g: selected[j]/B for j, g in enumerate(genes)}
    qlo = np.quantile(score_store, 0.025, axis=0)
    qhi = np.quantile(score_store, 0.975, axis=0)
    lo = {g: float(qlo[j]) for j, g in enumerate(genes)}
    hi = {g: float(qhi[j]) for j, g in enumerate(genes)}
    return freq, lo, hi


                                                                               
       
                                                                               
def repel_labels(ax, xs, ys, labels, fontsize=8):
    """Repel labels safely; fallback offsets are in display points, not data units."""
    texts = [ax.text(x, y, str(l), fontsize=fontsize, clip_on=True) for x, y, l in zip(xs, ys, labels)]
    if adjust_text is not None and texts:
        try:
                                                                                    
                                                                        
            with contextlib.redirect_stdout(io.StringIO()):
                adjust_text(
                    texts, ax=ax, ensure_inside_axes=True, expand_axes=False,
                    force_text=(0.08, 0.12), force_static=(0.05, 0.08),
                    force_pull=(0.02, 0.02), expand=(1.05, 1.10), max_move=(12, 12),
                    arrowprops=dict(arrowstyle="-", lw=0.5, alpha=0.6),
                )
            return
        except Exception as exc:
            warnings.warn(f"adjustText failed; using safe point-offset fallback: {exc}")
                                                                              
    for t in texts:
        t.remove()
    offsets=[(4,4),(4,-6),(-6,4),(-6,-6),(7,0),(0,7),(0,-7)]
    for i,(x,y,l) in enumerate(zip(xs,ys,labels)):
        dx,dy=offsets[i%len(offsets)]
        ax.annotate(str(l),xy=(x,y),xytext=(dx,dy),textcoords="offset points",
                    fontsize=fontsize,ha="left" if dx>=0 else "right",
                    va="bottom" if dy>=0 else "top",clip_on=True)


def plot_group(group, agg, group_candidates, exact_hpo, broader_hpo, organs, hpo_ev,
               plots_dir: Path, cfg: Mapping, manifest: list):
    if agg.empty:
        return
    top20 = agg.head(int(cfg.get("top_n", 20))).copy()
    top10 = agg.head(int(cfg.get("top_plot_n", 10))).copy()

                                                
    p = top20.sort_values("MULTIMODAL_EVIDENCE_SCORE")
    fig, ax = plt.subplots(figsize=(12, max(6, 0.40*len(p))))
    y = np.arange(len(p))
    x = p["MULTIMODAL_EVIDENCE_SCORE"].values
    lo = p["bootstrap_score_ci_low"].fillna(p["MULTIMODAL_EVIDENCE_SCORE"]).values
    hi = p["bootstrap_score_ci_high"].fillna(p["MULTIMODAL_EVIDENCE_SCORE"]).values
    xerr = np.vstack([np.maximum(0, x-lo), np.maximum(0, hi-x)])
    ax.barh(y, x)
    ax.errorbar(x, y, xerr=xerr, fmt="none", capsize=2, linewidth=0.8)
    ax.set_yticks(y, p["Gene_name"].astype(str))
    ax.set_xlabel("Multimodal evidence score (0–100)")
    ax.set_title(f"Hierarchy group {group}: top-20 genes with bootstrap 95% CI", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "01_top20_multimodal_evidence", cfg, manifest, "top20_multimodal", group)

                           
    cols = ["READ_QUALITY_SCORE", "HPO_SIMILARITY_SCORE", "CLINICAL_PATHOLOGY_SCORE", "ONE_VS_REST_RECURRENCE_SCORE", "FUNCTIONAL_CONSEQUENCE_SCORE", "bootstrap_top20_frequency"]
    mat = top20.set_index("Gene_name")[cols].copy()
    fig, ax = plt.subplots(figsize=(10, max(6, 0.38*len(mat))))
    im = ax.imshow(mat.values, aspect="auto", vmin=0, vmax=1, cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_yticks(np.arange(len(mat)), mat.index)
    ax.set_xticks(np.arange(len(cols)), [c.replace("_", " ") for c in cols], rotation=45, ha="right")
    ax.set_title(f"Hierarchy group {group}: evidence components", loc="left", weight="bold")
    fig.colorbar(im, ax=ax, label="Scaled evidence (0–1)")
    save_fig(fig, plots_dir / "02_top20_evidence_component_heatmap", cfg, manifest, "component_heatmap", group)

                                                                                        
    allg = agg.copy()
    fig, ax = plt.subplots(figsize=(9, 7))
    ax.scatter(allg["median_SV_VALIDITY_SCORE"], allg["median_ARTIFACT_RISK_SCORE"], c="lightgray", s=24, alpha=0.55, label="Other genes")
    ax.scatter(top10["median_SV_VALIDITY_SCORE"], top10["median_ARTIFACT_RISK_SCORE"], c="darkgreen", s=52, alpha=0.95, label="Top 10")
    repel_labels(ax, top10["median_SV_VALIDITY_SCORE"].values, top10["median_ARTIFACT_RISK_SCORE"].values, top10["Gene_name"].values, fontsize=8)
    ax.set_xlabel("Median SV validity score (higher is better)")
    ax.set_ylabel("Median artifact-risk score (lower is better)")
    ax.set_title(f"Hierarchy group {group}: SV validity vs artifact risk", loc="left", weight="bold")
    ax.legend(frameon=False)
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "03_top10_validity_vs_artifact", cfg, manifest, "validity_vs_artifact", group)

                                             
    hp = top10.copy()
    labels = [f"{r.Gene_name} — {r.best_hpo_id} — {r.best_hpo_description}" for r in hp.itertuples()]
    fig, ax = plt.subplots(figsize=(12, max(6, 0.52*len(hp))))
    yy = np.arange(len(hp))[::-1]
    sizes = 50 + 160 * hp["n_group_carrier_patients"].clip(lower=1) / max(hp["n_group_carrier_patients"].max(), 1)
    sc = ax.scatter(hp["best_hpo_similarity"], yy, s=sizes, c=hp["MULTIMODAL_EVIDENCE_SCORE"], cmap=cfg.get("heatmap_cmap", "RdYlBu_r"), vmin=0, vmax=100)
    ax.set_yticks(yy, labels)
    ax.set_xlim(-0.02, 1.02)
    ax.set_xlabel("Best associated HPO similarity")
    ax.set_title(f"Hierarchy group {group}: top-gene HPO evidence", loc="left", weight="bold")
    fig.colorbar(sc, ax=ax, label="Multimodal evidence score")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "04_top10_best_hpo_dotplot", cfg, manifest, "top10_hpo_dotplot", group)

                             
    q = top20.copy()
    q["minus_log10_perm_fdr"] = -np.log10(q["permutation_fdr_bh"].clip(lower=1e-6).fillna(1.0))
    fig, ax = plt.subplots(figsize=(9,7))
    ax.scatter(q["minus_log10_perm_fdr"], q["MULTIMODAL_EVIDENCE_SCORE"], s=45)
    repel_labels(ax, q["minus_log10_perm_fdr"].values[:10], q["MULTIMODAL_EVIDENCE_SCORE"].values[:10], q["Gene_name"].values[:10], fontsize=8)
    ax.axvline(-math.log10(float(cfg.get("fdr_threshold",0.10))), linestyle="--", linewidth=1)
    ax.set_xlabel("−log10 permutation FDR")
    ax.set_ylabel("Multimodal evidence score")
    ax.set_title(f"Hierarchy group {group}: one-vs-rest evidence vs chance enrichment", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "05_evidence_vs_permutation_fdr", cfg, manifest, "chance_control", group)

                             
    p = top20.sort_values("bootstrap_top20_frequency")
    fig, ax = plt.subplots(figsize=(10, max(6,0.38*len(p))))
    ax.barh(p["Gene_name"], p["bootstrap_top20_frequency"])
    ax.axvline(float(cfg.get("min_bootstrap_frequency",0.50)), linestyle="--", linewidth=1)
    ax.set_xlim(0,1)
    ax.set_xlabel("Bootstrap probability of remaining in top 20")
    ax.set_title(f"Hierarchy group {group}: top-gene selection stability", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "06_bootstrap_selection_stability", cfg, manifest, "bootstrap_stability", group)

                                           
    fig, ax = plt.subplots(figsize=(9,7))
    ax.scatter(agg["GROUP_GENE_HPO_SIMILARITY"], agg["group_carrier_fraction"], c="lightgray", s=24, alpha=0.5)
    ax.scatter(top10["GROUP_GENE_HPO_SIMILARITY"], top10["group_carrier_fraction"], c="darkgreen", s=52)
    repel_labels(ax, top10["GROUP_GENE_HPO_SIMILARITY"].values, top10["group_carrier_fraction"].values, top10["Gene_name"].values, fontsize=8)
    ax.set_xlabel("Hierarchy-group → gene HPO similarity")
    ax.set_ylabel("Within-group carrier fraction")
    ax.set_title(f"Hierarchy group {group}: within-group recurrence × phenotype fit", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "07_recurrence_vs_group_gene_hpo", cfg, manifest, "recurrence_vs_hpo", group)


                                                                                        
                                                                     
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    ax.scatter(agg["outside_group_carrier_fraction"], agg["group_carrier_fraction"], c="lightgray", s=24, alpha=0.5)
    ax.scatter(top10["outside_group_carrier_fraction"], top10["group_carrier_fraction"], c="darkgreen", s=52)
    mx=max(0.05, float(np.nanmax([agg["outside_group_carrier_fraction"].max(), agg["group_carrier_fraction"].max()])))
    ax.plot([0,mx],[0,mx], linestyle="--", linewidth=1)
    ax.set_xlim(-0.01,mx*1.05); ax.set_ylim(-0.01,mx*1.05)
    repel_labels(ax, top10["outside_group_carrier_fraction"].values, top10["group_carrier_fraction"].values, top10["Gene_name"].values, fontsize=8)
    ax.set_xlabel("Carrier fraction in all other hierarchy groups")
    ax.set_ylabel("Carrier fraction in this hierarchy group")
    ax.set_title(f"Hierarchy group {group}: gene recurrence specificity vs all other groups", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "08_group_vs_rest_gene_prevalence", cfg, manifest, "group_vs_rest_prevalence", group)

                                                              
    if "MAX_OTHER_GROUP_GENE_HPO_SIMILARITY" in agg.columns:
        qh=agg[np.isfinite(pd.to_numeric(agg["MAX_OTHER_GROUP_GENE_HPO_SIMILARITY"],errors="coerce"))].copy()
        if not qh.empty:
            th=top10[top10["Gene_name"].isin(qh["Gene_name"])].copy()
            fig, ax = plt.subplots(figsize=(8.5,7.5))
            ax.scatter(qh["MAX_OTHER_GROUP_GENE_HPO_SIMILARITY"], qh["GROUP_GENE_HPO_SIMILARITY"], c="lightgray", s=24, alpha=0.5)
            if not th.empty:
                ax.scatter(th["MAX_OTHER_GROUP_GENE_HPO_SIMILARITY"], th["GROUP_GENE_HPO_SIMILARITY"], c="darkgreen", s=52)
            ax.plot([0,1],[0,1], linestyle="--", linewidth=1)
            ax.set_xlim(-0.02,1.02); ax.set_ylim(-0.02,1.02)
            if not th.empty:
                repel_labels(ax, th["MAX_OTHER_GROUP_GENE_HPO_SIMILARITY"].values, th["GROUP_GENE_HPO_SIMILARITY"].values, th["Gene_name"].values, fontsize=8)
            ax.set_xlabel("Best group→gene HPO similarity in any other hierarchy group")
            ax.set_ylabel("Group→gene HPO similarity in this hierarchy group")
            ax.set_title(f"Hierarchy group {group}: HPO specificity vs other groups", loc="left", weight="bold")
            ax.spines[["top","right"]].set_visible(False)
            save_fig(fig, plots_dir / "09_group_hpo_specificity_vs_other_groups", cfg, manifest, "group_hpo_specificity", group)

                                                                                          
    if "heldout_peer_recurrence_specificity_score" in agg.columns:
        ql=agg[np.isfinite(pd.to_numeric(agg["heldout_peer_recurrence_specificity_score"],errors="coerce"))].copy()
        if not ql.empty:
            tl=top10[top10["Gene_name"].isin(ql["Gene_name"])].copy()
            fig, ax = plt.subplots(figsize=(8.5,7.0))
            ax.scatter(ql["heldout_peer_recurrence_specificity_score"], ql["MULTIMODAL_EVIDENCE_SCORE"], c="lightgray", s=24, alpha=0.5)
            if not tl.empty:
                ax.scatter(tl["heldout_peer_recurrence_specificity_score"], tl["MULTIMODAL_EVIDENCE_SCORE"], c="darkgreen", s=52)
                repel_labels(ax, tl["heldout_peer_recurrence_specificity_score"].values, tl["MULTIMODAL_EVIDENCE_SCORE"].values, tl["Gene_name"].values, fontsize=8)
            ax.set_xlabel("Leave-one-patient-out peer recurrence specificity (0–1)")
            ax.set_ylabel("Multimodal evidence score")
            ax.set_title(f"Hierarchy group {group}: held-out peer support", loc="left", weight="bold")
            ax.spines[["top","right"]].set_visible(False)
            save_fig(fig, plots_dir / "10_heldout_peer_recurrence_support", cfg, manifest, "heldout_peer_support", group)

                                                                        
    pp=top20.sort_values("group_carrier_fraction")
    fig, ax=plt.subplots(figsize=(11,max(6,0.38*len(pp))))
    yy=np.arange(len(pp))
    ax.scatter(pp["outside_group_carrier_fraction"],yy,label="All other groups",s=40)
    ax.scatter(pp["group_carrier_fraction"],yy,label="This group",s=40)
    for y0,a0,b0 in zip(yy,pp["outside_group_carrier_fraction"],pp["group_carrier_fraction"]):
        ax.plot([a0,b0],[y0,y0],linewidth=0.8,alpha=0.6)
    ax.set_yticks(yy,pp["Gene_name"])
    ax.set_xlabel("Patient carrier fraction")
    ax.set_title(f"Hierarchy group {group}: top genes — this group vs all other groups",loc="left",weight="bold")
    ax.legend(frameon=False)
    ax.spines[["top","right"]].set_visible(False)
    save_fig(fig, plots_dir / "11_top20_this_group_vs_all_others", cfg, manifest, "top20_group_vs_rest", group)

                                                   
    gl = group_candidates[group_candidates["Gene_name"].isin(top20["Gene_name"])].drop_duplicates([c for c in ["patient_id", "Gene_name", "_event_key_v4"] if c in group_candidates.columns])
    if not gl.empty:
        ct = pd.crosstab(gl["Gene_name"], gl["genomic_location_class"])
        ct = ct.reindex(top20["Gene_name"], fill_value=0)
        fig, ax = plt.subplots(figsize=(12, max(6,0.36*len(ct))))
        left = np.zeros(len(ct))
        for col in ct.columns:
            ax.barh(ct.index, ct[col].values, left=left, label=col)
            left += ct[col].values
        ax.set_xlabel("SV events / patient-gene observations")
        ax.set_title(f"Hierarchy group {group}: genomic-location composition of top genes", loc="left", weight="bold")
        ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.02,1), loc="upper left")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, plots_dir / "12_top20_genomic_location_composition", cfg, manifest, "genomic_location_composition", group)

                                                        
    if exact_hpo is not None and not exact_hpo.empty:
        ep = exact_hpo.head(20).sort_values("prevalence")
        fig, ax = plt.subplots(figsize=(11,max(5,0.35*len(ep))))
        ax.barh(ep["hpo_term"], ep["prevalence"])
        ax.set_xlim(0,1)
        ax.set_xlabel("Fraction of hierarchy-group patients")
        ax.set_title(f"Hierarchy group {group}: exact HPO prevalence", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, plots_dir / "09_group_common_hpo_prevalence", cfg, manifest, "group_hpo_prevalence", group)
    if organs is not None and not organs.empty:
        op = organs.head(15).sort_values("mean_share")
        fig, ax = plt.subplots(figsize=(11,max(5,0.35*len(op))))
        ax.barh(op["system_name"], op["mean_share"])
        ax.set_xlabel("Mean within-patient HPO system share")
        ax.set_title(f"Hierarchy group {group}: organ/system phenotype composition", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, plots_dir / "10_group_organ_systems", cfg, manifest, "group_organ_systems", group)

                                    
    for region, sub in group_candidates.groupby("genomic_location_class"):
        genes_region = agg[agg["Gene_name"].isin(sub["Gene_name"].astype(str).unique())].copy()
        if genes_region.empty:
            continue
        top_region = genes_region.head(min(int(cfg.get("top_plot_n",10)), len(genes_region)))
        fig, ax = plt.subplots(figsize=(8,6))
        ax.scatter(genes_region["median_SV_VALIDITY_SCORE"], genes_region["median_ARTIFACT_RISK_SCORE"], c="lightgray", s=22, alpha=0.55)
        ax.scatter(top_region["median_SV_VALIDITY_SCORE"], top_region["median_ARTIFACT_RISK_SCORE"], c="darkgreen", s=48)
        repel_labels(ax, top_region["median_SV_VALIDITY_SCORE"].values, top_region["median_ARTIFACT_RISK_SCORE"].values, top_region["Gene_name"].values, fontsize=7)
        ax.set_xlabel("Median SV validity score")
        ax.set_ylabel("Median artifact-risk score")
        ax.set_title(f"Group {group} — {region}: QC", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, plots_dir / "genomic_locations" / safe_name(region) / "QC_validity_vs_artifact", cfg, manifest, "region_qc", group, region)


def plot_top_gene_hpo_per_gene(group, top10, group_candidates, plots_dir, cfg, manifest):
    pdir = plots_dir / "top10_gene_hpo"
    for r in top10.itertuples(index=False):
        gene = str(r.Gene_name)
        sub = group_candidates[group_candidates["Gene_name"].eq(gene)]
        entries = {}
        for _, row in sub.iterrows():
            for e in parse_hpo_term_entries(row.get("gene_hpo_terms_with_similarity_and_source", "")):
                if np.isfinite(e.get("similarity", np.nan)):
                    key = (e["hpo_id"], e["description"] or ".")
                    entries[key] = max(entries.get(key, 0), float(e["similarity"]))
        if not entries:
            entries[(r.best_hpo_id, r.best_hpo_description)] = float(r.best_hpo_similarity)
        vals = sorted([(hid, desc, sim) for (hid,desc),sim in entries.items()], key=lambda x:x[2], reverse=True)[:5]
        fig, ax = plt.subplots(figsize=(10, max(3.2, 0.6*len(vals))))
        yy = np.arange(len(vals))[::-1]
        ax.scatter([v[2] for v in vals], yy, s=70)
        ax.set_yticks(yy, [f"{v[0]} — {v[1]}" for v in vals])
        ax.set_xlim(-0.02,1.02)
        ax.set_xlabel("Gene-HPO mapping similarity")
        ax.set_title(f"Group {group} — {gene}: strongest available HPO associations", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, pdir / safe_name(gene, max_len=40), cfg, manifest, "per_gene_hpo", group)


                                                                               
                             
                                                                               
def make_group_report(group, patients_df, exact_hpo, broader_hpo, organs, agg, path: Path, cfg: Mapping,
                      patient_hpo_summary=None, hpo_score_source=".", exact_arch=None, broad_arch=None,
                      broad_source=".", gene_grouping_coherence=None):
    lines = []
    lines.append(f"# Hierarchy group {group} integrated report\n")
    lines.append(f"Patients in group: **{len(patients_df)}**\n")
    lines.append("## Patients\n")
    for r in patients_df.sort_values("hierarchy_leaf_order" if "hierarchy_leaf_order" in patients_df.columns else "patient_id").itertuples(index=False):
        pres = clean(getattr(r, "Clinical_Presentation", "."), ".")
        primary = clean(getattr(r, "primary_system", "."), ".")
        lines.append(f"- P{getattr(r,'patient_id')} ({clean(getattr(r,'sample_base','.'),'.')}): **{primary}** — {pres}")
    lines.append("\n## Patient × HPO hierarchy-score summary (direct terms)\n")
    lines.append(f"Heatmap score source: **{hpo_score_source}**. When `trait_weight` is available this is mapping similarity × intrinsic HPO specificity. Zero in the heatmap means the term was not observed for that patient.")
    if patient_hpo_summary is not None and not patient_hpo_summary.empty:
        for r in patient_hpo_summary.itertuples(index=False):
            lines.append(f"- {clean(getattr(r,'sample_base','.'),'.')} (P{getattr(r,'patient_id')}): n={int(getattr(r,'n_observed_hpo_terms',0))}; mean score={getattr(r,'mean_hpo_score',np.nan):.3f}; max score={getattr(r,'max_hpo_score',np.nan):.3f}; top terms: {clean(getattr(r,'top_hpo_terms_by_score','.'),'.')}")
    lines.append("Files: `11_patient_RWGS_HPO_scores_long.tsv`, `12_patient_RWGS_HPO_score_matrix.tsv`, `13_patient_RWGS_HPO_summary.tsv`; plot: `13_patient_RWGS_HPO_score_heatmap`.")

    lines.append("\n## v1p3 phenotype architecture: shared vs patient-unique HPO\n")
    lines.append("The v1p3 layer separates direct exact phenotypes from broader HPO ancestors, and labels each concept as shared by all patients, shared by a subset, or unique to one patient in the hierarchy group. Exact and broad terms are also tested one-vs-rest against all other analyzed patients.")
    if exact_arch is not None and not exact_arch.empty:
        shared = exact_arch[exact_arch["phenotype_class"].astype(str).str.startswith("SHARED")].head(15)
        unique = exact_arch[exact_arch["phenotype_class"].astype(str).str.startswith("UNIQUE")].head(15)
        lines.append("### Shared exact HPO terms")
        if shared.empty: lines.append("- No exact HPO term is shared by ≥2 patients in this branch.")
        for r in shared.itertuples(index=False):
            lines.append(f"- {r.hpo_id} — {r.hpo_term}: {int(r.n_group_carriers)}/{int(r.n_group_patients)} patients; outside={r.outside_prevalence:.2f}; FDR={fmt_p(r.fisher_fdr_bh)}")
        lines.append("### Patient-unique exact HPO terms")
        if unique.empty: lines.append("- None.")
        for r in unique.itertuples(index=False):
            lines.append(f"- {r.group_RWGS_ids}: {r.hpo_id} — {r.hpo_term}")
    if broad_arch is not None and not broad_arch.empty:
        sharedb = broad_arch[broad_arch["phenotype_class"].astype(str).str.startswith("SHARED")].head(15)
        uniqueb = broad_arch[broad_arch["phenotype_class"].astype(str).str.startswith("UNIQUE")].head(15)
        lines.append(f"### Shared broad/ancestor HPO terms (source: {broad_source})")
        if sharedb.empty: lines.append("- No propagated broad HPO concept is shared by ≥2 patients in this branch.")
        for r in sharedb.itertuples(index=False):
            lines.append(f"- {r.hpo_id} — {r.hpo_term}: {int(r.n_group_carriers)}/{int(r.n_group_patients)} patients; outside={r.outside_prevalence:.2f}; FDR={fmt_p(r.fisher_fdr_bh)}")
        lines.append("### Patient-unique broad/ancestor HPO concepts")
        if uniqueb.empty: lines.append("- None among the retained broad concepts.")
        for r in uniqueb.itertuples(index=False):
            lines.append(f"- {r.group_RWGS_ids}: {r.hpo_id} — {r.hpo_term}")
    lines.append("v1p3 phenotype files: `14_exact_HPO_shared_unique_summary.tsv`, `15_broad_HPO_shared_unique_summary.tsv`, `16_patient_RWGS_exact_HPO_shared_unique_matrix.tsv`, `17_patient_RWGS_broad_HPO_shared_unique_matrix.tsv`.")

    if gene_grouping_coherence is not None and not gene_grouping_coherence.empty:
        lines.append("\n## v1p3 top-gene ↔ group-phenotype coherence\n")
        lines.append("This is diagnostic and does not change the established multimodal ranking. It asks whether each top gene explains the shared phenotype backbone, patient-unique features, and the actual patient→gene HPO matches among carriers.")
        for r in gene_grouping_coherence.head(int(cfg.get("top_gene_hpo_alignment_n",10))).itertuples(index=False):
            lines.append(f"- **{r.Gene_name}**: shared-HPO mean={getattr(r,'mean_shared_group_HPO_alignment',np.nan):.3f}, shared coverage={getattr(r,'shared_group_HPO_coverage_ge_threshold',np.nan):.2f}, unique-HPO mean={getattr(r,'mean_unique_patient_HPO_alignment',np.nan):.3f}, carrier patient-HPO mean={getattr(r,'mean_patient_gene_HPO_match',np.nan):.3f}")
        lines.append("Files: `18_top10_genes_SHARED_group_HPO_alignment_long.tsv`, `19_top10_genes_UNIQUE_patient_HPO_alignment_long.tsv`, `20_patient_RWGS_top10_gene_HPO_match_matrix.tsv`, `21_top10_gene_grouping_phenotype_coherence_summary.tsv`.")

    lines.append("\n## Legacy threshold-based exact HPO table (retained from v1p2)\n")
    lines.append("This legacy section uses `common_hpo_min_fraction`; use the v1p3 shared/unique section above when interpreting actual shared patient phenotypes.")
    common = exact_hpo[exact_hpo.get("is_common_exact_term", False).eq(True)] if not exact_hpo.empty and "is_common_exact_term" in exact_hpo.columns else exact_hpo.head(10)
    if common is None or common.empty:
        lines.append("No recurrent exact HPO terms met the configured threshold.")
    else:
        for r in common.head(20).itertuples(index=False):
            lines.append(f"- {r.hpo_id} — {r.hpo_term}: {int(r.n_patients)}/{len(patients_df)} patients ({r.prevalence:.1%})")
    lines.append("\n## Broader hierarchy HPO/pathology terms\n")
    if broader_hpo is None or broader_hpo.empty:
        lines.append("No broader hierarchy-enrichment/consensus table was available for this branch.")
    else:
        term_col = first_existing(broader_hpo, ["hpo_term", "mapped_hpo_term"])
        id_col = first_existing(broader_hpo, ["hpo_id"])
        for _, r in broader_hpo.head(15).iterrows():
            term = clean(r.get(term_col, "."), ".") if term_col else "."
            hid = clean(r.get(id_col, "."), ".") if id_col else "."
            prev = r.get("cluster_prevalence", r.get("prevalence", np.nan))
            fdr = r.get("fdr_bh", np.nan)
            suffix = []
            if pd.notna(prev): suffix.append(f"prevalence={float(prev):.2f}")
            if pd.notna(fdr): suffix.append(f"FDR={fmt_p(fdr)}")
            lines.append(f"- {hid} — {term}" + (" (" + ", ".join(suffix) + ")" if suffix else ""))
    lines.append("\n## Organ / phenotype systems\n")
    if organs is None or organs.empty:
        lines.append("No HPO organ-system composition available.")
    else:
        for r in organs.head(12).itertuples(index=False):
            lines.append(f"- {r.system_name}: mean share {r.mean_share:.3f}; present in {int(r.n_patients)}/{len(patients_df)} patients")
    lines.append("\n## Top genes\n")
    lines.append("Top genes are ranked by statistical-support class first and multimodal evidence score second. A top-20 rank is **not** itself a significance claim.")
    for r in agg.head(int(cfg.get("top_n",20))).itertuples(index=False):
        lines.append(
            f"- **#{int(r.group_gene_rank)} {r.Gene_name}** — score={r.MULTIMODAL_EVIDENCE_SCORE:.1f}; "
            f"read={r.READ_QUALITY_SCORE:.2f}; HPO={r.HPO_SIMILARITY_SCORE:.2f}; pathology={r.CLINICAL_PATHOLOGY_SCORE:.2f}; "
            f"carriers={int(r.n_group_carrier_patients)}; perm-FDR={fmt_p(r.permutation_fdr_bh)}; "
            f"bootstrap={r.bootstrap_top20_frequency:.2f}; **{r.statistical_support_class}**"
        )
    lines.append("\n## Statistical interpretation\n")
    lines.append("- Recurrence enrichment is tested against the analyzed cohort, not all metadata-only patients.")
    lines.append("- Patient-label permutations preserve hierarchy-group size and cohort-wide gene burden.")
    lines.append("- BH-FDR is applied within each hierarchy group.")
    lines.append("- Bootstrap selection frequency measures whether a gene remains in the top-20 after patient resampling.")
    lines.append("- Same-locus recurrence is explicitly separated from independent-locus recurrence.")
    if len(patients_df) < 2:
        lines.append("- **This is a singleton branch: group enrichment cannot be statistically tested; rankings are descriptive multimodal prioritization only.**")
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text_safe(path, "\n".join(lines) + "\n", encoding="utf-8")



def build_global_views(rare: pd.DataFrame, allrank: pd.DataFrame, outroot: Path, plot_root: Path, cfg: Mapping, manifest: list):
    """Descriptive top-gene views analogous to the earlier v6p2 plots.

    Nationality/ancestry are labels only; they never enter MULTIMODAL_EVIDENCE_SCORE.
    """
    if rare.empty or allrank.empty:
        return
    cols = [c for c in [
        "hierarchy_group", "Gene_name", "MULTIMODAL_EVIDENCE_SCORE",
        "statistical_support_rank", "statistical_support_class", "passes_statistical_guardrail",
        "READ_QUALITY_SCORE", "HPO_SIMILARITY_SCORE", "CLINICAL_PATHOLOGY_SCORE",
        "RECURRENCE_SCORE", "FUNCTIONAL_CONSEQUENCE_SCORE",
    ] if c in allrank.columns]
    ar = allrank[cols].drop_duplicates(["hierarchy_group", "Gene_name"])
    x = rare.merge(ar, on=["hierarchy_group", "Gene_name"], how="left", validate="many_to_one")
    gv = outroot / "groupings" / "global_views"
    pv = plot_root / "global_views"
    gv.mkdir(parents=True, exist_ok=True); pv.mkdir(parents=True, exist_ok=True)
    event_col = first_existing(x, ["_event_key_v4", "sv_uid", "AnnotSV_ID"])

    specs = [("patient", "patient_id"), ("nationality", "Nationality"), ("ancestry", "Ancestry")]
    for label, col in specs:
        if col not in x.columns:
            continue
        keys = [c for c in ["patient_id", "Gene_name", event_col] if c]
        d = x.drop_duplicates(keys).copy()
        named = {
            "n_patients": ("patient_id", "nunique"),
            "n_events": (event_col, "nunique") if event_col else ("Gene_name", "size"),
            "max_multimodal_score": ("MULTIMODAL_EVIDENCE_SCORE", "max"),
            "max_statistical_support_rank": ("statistical_support_rank", "max"),
            "max_patient_hpo_score": ("final_patient_hpo_score", "max") if "final_patient_hpo_score" in d.columns else ("MULTIMODAL_EVIDENCE_SCORE", "max"),
            "mean_read_quality": ("read_quality_score_layer", "mean"),
        }
        t = d.groupby([col, "Gene_name"], dropna=False).agg(**named).reset_index()
        t = t.sort_values([col, "max_statistical_support_rank", "max_multimodal_score", "max_patient_hpo_score"], ascending=[True, False, False, False])
        t["rank_within_stratum"] = t.groupby(col).cumcount() + 1
        write_tsv(t[t["rank_within_stratum"].le(int(cfg.get("top_n",20)))], gv / f"top_genes_by_{label}.tsv")
        for stratum, sub in t[t["rank_within_stratum"].le(int(cfg.get("top_plot_n",10)))].groupby(col, dropna=False):
            q = sub.sort_values("max_multimodal_score")
            fig, ax = plt.subplots(figsize=(10, max(5,0.38*len(q))))
            ax.barh(q["Gene_name"], q["max_multimodal_score"])
            ax.set_xlabel("Maximum hierarchy-group multimodal evidence score")
            ax.set_title(f"Top genes by {label}: {stratum}", loc="left", weight="bold")
            if label in {"nationality","ancestry"}:
                ax.text(0, -0.14, "Descriptive only; nationality/ancestry are not scoring variables.", transform=ax.transAxes, fontsize=8)
            ax.spines[["top","right"]].set_visible(False)
            save_fig(fig, pv / f"top_by_{label}" / safe_name(stratum), cfg, manifest, f"global_top_by_{label}")

                                                        
    d = x.drop_duplicates([c for c in ["patient_id", "Gene_name", event_col] if c]).copy()
    locus_col = first_existing(d, ["SV_LOCUS_ID_V5P3", "sv_uid", event_col] if event_col else ["sv_uid"])
    rec = d.groupby("Gene_name").agg(
        n_patients=("patient_id","nunique"),
        n_hierarchy_groups=("hierarchy_group","nunique"),
        n_events=(event_col,"nunique") if event_col else ("Gene_name","size"),
        n_loci=(locus_col,"nunique") if locus_col else ("Gene_name","size"),
        max_multimodal_score=("MULTIMODAL_EVIDENCE_SCORE","max"),
        max_statistical_support_rank=("statistical_support_rank","max"),
        mean_read_quality=("read_quality_score_layer","mean"),
    ).reset_index().sort_values(["n_patients","max_statistical_support_rank","max_multimodal_score"], ascending=False)
    rec["recurrence_pattern"] = np.select(
        [rec["n_patients"].ge(2) & rec["n_loci"].ge(2), rec["n_patients"].ge(2) & rec["n_loci"].eq(1)],
        ["RECURRENT_INDEPENDENT_LOCI", "RECURRENT_SAME_LOCUS"], default="SINGLE_PATIENT")
    write_tsv(rec, gv / "top_genes_by_recurrence.tsv")
    q = rec.head(int(cfg.get("top_n",20))).sort_values(["n_patients","max_multimodal_score"])
    if not q.empty:
        fig, ax = plt.subplots(figsize=(11,max(6,0.38*len(q))))
        ax.barh(q["Gene_name"], q["n_patients"])
        for bar, r in zip(ax.patches, q.itertuples(index=False)):
            ax.text(bar.get_width()+0.05, bar.get_y()+bar.get_height()/2,
                    f"{int(r.n_loci)} loci · score {r.max_multimodal_score:.1f}", va="center", fontsize=7)
        ax.set_xlabel("Patients carrying an effective-rare SV affecting gene")
        ax.set_title("Top genes by cohort recurrence", loc="left", weight="bold")
        ax.spines[["top","right"]].set_visible(False)
        save_fig(fig, pv / "top_genes_by_recurrence", cfg, manifest, "global_top_by_recurrence")

                                                     
    top_genes = allrank.groupby("Gene_name")["MULTIMODAL_EVIDENCE_SCORE"].max().sort_values(ascending=False).head(40).index
    hm = allrank[allrank["Gene_name"].isin(top_genes)].pivot_table(index="hierarchy_group", columns="Gene_name", values="MULTIMODAL_EVIDENCE_SCORE", aggfunc="max", fill_value=0)
    if not hm.empty:
        hm = hm.loc[:, hm.max(axis=0).sort_values(ascending=False).index]
        fig, ax = plt.subplots(figsize=(max(12,0.45*len(hm.columns)),max(5,0.42*len(hm.index))))
        im=ax.imshow(hm.values,aspect="auto",vmin=0,vmax=100,cmap=cfg.get("heatmap_cmap","RdYlBu_r"))
        ax.set_yticks(np.arange(len(hm.index)),[f"HG{x}" for x in hm.index])
        ax.set_xticks(np.arange(len(hm.columns)),hm.columns,rotation=60,ha="right",fontsize=7)
        ax.set_xlabel("Gene");ax.set_ylabel("Hierarchy group")
        ax.set_title("Hierarchy-group × gene multimodal evidence",loc="left",weight="bold")
        fig.colorbar(im,ax=ax,label="Multimodal evidence score")
        save_fig(fig,pv/"group_gene_multimodal_heatmap",cfg,manifest,"global_group_gene_heatmap")

                                                                               
             
                                                                               
def run(results_dir: Path, cfg: Mapping):
    results_dir = Path(results_dir)
    inp = discover_inputs(results_dir)
    outroot = results_dir / cfg.get("output_folder", "09_hierarchy_group_layer_v1p4")
    group_root = outroot / "groupings"
    pathway_root = outroot / "pathways"
    genomic_root = outroot / "genomic_locations"
    plot_root = outroot / "plots"
    individual_root = outroot / "individuals"
    individual_genomic_root = outroot / "individual_genomic_locations"
    individual_plot_root = outroot / "individual_plots"
    for p in [group_root, pathway_root, genomic_root, plot_root, individual_root, individual_genomic_root, individual_plot_root]: p.mkdir(parents=True, exist_ok=True)

    cand = pd.read_csv(inp["candidates"], sep="\t", low_memory=False)
    ps = pd.read_csv(inp["patient_summary"], sep="\t", low_memory=False)
    hpo = pd.read_csv(inp["hpo_annotated"], sep="\t", low_memory=False)
    systems = pd.read_csv(inp["system_long"], sep="\t", low_memory=False)

                                                                            
                                                                                
    hpo, systems, ps = normalize_precomputed_plot_schema(hpo, systems, ps)

    enrich = pd.read_csv(inp["hierarchy_enrichment"], sep="\t", low_memory=False) if "hierarchy_enrichment" in inp else None
    group_focus = pd.read_csv(inp["group_gene_focus"], sep="\t", low_memory=False) if "group_gene_focus" in inp else None
    consensus = pd.read_csv(inp["group_consensus_hpo"], sep="\t", low_memory=False) if "group_consensus_hpo" in inp else None

                                                                                
                                                                          
                                                      
    hpo_obo_path = discover_hpo_obo(results_dir, cfg)
    ontology = build_ontology_bundle(hpo_obo_path)
    propagated_matrix_path = inp.get("patient_by_enriched_hierarchy")

    for df in [cand, ps, hpo, systems]:
        if "patient_id" in df.columns:
            df["patient_id"] = df["patient_id"].map(norm_pid)
    merge_cols = [c for c in ["patient_id", "hierarchy_group", "sample_base", "Nationality", "Ancestry", "Clinical_Presentation", "primary_system", "secondary_systems"] if c in ps.columns and (c == "patient_id" or c not in cand.columns)]
    if len(merge_cols) > 1:
        cand = cand.merge(ps[merge_cols], on="patient_id", how="left", validate="many_to_one")

    gene_col = first_existing(cand, ["Gene_name", "Gene_name_ranked", "Gene_name_expanded"])
    if gene_col is None:
        raise KeyError("Candidate table has no gene column")
    if gene_col != "Gene_name":
        cand["Gene_name"] = cand[gene_col].astype(str)
    cand = cand[cand["Gene_name"].notna() & ~cand["Gene_name"].astype(str).str.lower().isin(MISSING)].copy()

                                                  
    rare_col = first_existing(cand, [
        "causal_rarity_eligible_v6p2", "causal_rarity_eligible_v6", "causal_rarity_eligible_v5p3",
        "event_effective_rare_v5p3", "locus_effective_rare_v5p3"
    ])
    if rare_col:
        rare = cand[bool_series(cand[rare_col])].copy()
    else:
        warnings.warn("No effective-rarity boolean found; using all candidates. Check output audit.")
        rare = cand.copy()

    rare["read_quality_score_layer"] = technical_quality_score(rare)
    rare["genomic_location_class"] = genomic_location_class(rare)
    rare["functional_score_layer"] = functional_score(rare["genomic_location_class"])
    pathway_enabled = bool(cfg.get("pathway_analysis_enabled", False))
    pathways = load_reactome_pathways(cfg.get("pathway_tsv")) if pathway_enabled else pd.DataFrame()
    pathway_background_genes = cand["Gene_name"].astype(str).tolist()

    analyzed_patients = analyzed_patients_from_wide_columns(cand, ps)
    mat, genes, pidx, gidx = build_patient_gene_matrix(rare, analyzed_patients)
    cross_prev = build_cross_group_gene_prevalence(rare, ps, analyzed_patients)

                   
    audit = {
        "results_dir": str(results_dir),
        "candidate_input": str(inp["candidates"]),
        "effective_rare_column": rare_col or "NONE",
        "candidate_rows_total": int(len(cand)),
        "candidate_rows_effective_rare": int(len(rare)),
        "analyzed_patient_ids": analyzed_patients,
        "n_analyzed_patients": len(analyzed_patients),
        "n_metadata_patients": int(ps["patient_id"].nunique()),
        "n_hierarchy_groups": int(ps["hierarchy_group"].nunique()),
        "statistical_note": "Top-20 rank is not equivalent to statistical significance; use statistical_support_class and FDR/bootstrap fields.",
        "v1p3_hpo_obo": str(hpo_obo_path) if hpo_obo_path is not None else "NOT_FOUND_USING_PRECOMPUTED_PROPAGATED_FALLBACK",
        "v1p3_broad_hpo_fallback_matrix": str(propagated_matrix_path) if propagated_matrix_path is not None else "NONE",
        "v1p4_individual_layer": "ENABLED; target patient excluded from recurrence support",
    }
    write_text_safe(outroot / "00_RUN_AUDIT.json", json.dumps(audit, indent=2), encoding="utf-8")
    write_text_safe(outroot / "00_CONFIG_USED.json", json.dumps(cfg, indent=2), encoding="utf-8")

    manifest = []
    all_group_rankings = []
    all_supported = []
    group_summary_rows = []
    all_individual_rankings = []
    individual_summary_rows = []
    all_pathway_enrichments = []
    base_seed = int(cfg.get("random_seed", 20260819))

    for gi, (group, gp) in enumerate(ps.groupby("hierarchy_group", sort=True)):
        try: group_int = int(float(group))
        except Exception: group_int = group
        group_name = f"group_{int(group_int):02d}" if isinstance(group_int, int) else f"group_{safe_name(group_int)}"
        group_patients = sorted(set(gp["patient_id"]), key=natural_key)
        gc = rare[rare["patient_id"].isin(group_patients)].copy()
        exact, broader, organs = build_group_hpo_tables(group_int, group_patients, hpo, systems, enrich, consensus, cfg)
        agg, hpo_ev = aggregate_group_genes(
            group_int, gc, rare, group_focus, analyzed_patients, group_patients,
            mat, genes, gidx, cross_prev, cfg, base_seed + gi*1009
        )

        gdir = group_root / group_name
        xdir = genomic_root / group_name
        pdir = plot_root / group_name
        for p in [gdir, xdir, pdir]: p.mkdir(parents=True, exist_ok=True)

                                                   
        patient_hpo_long, patient_hpo_matrix, patient_hpo_summary, hpo_score_source, n_total_hpo_terms, n_heatmap_hpo_terms = build_patient_hpo_score_tables(
            group_int, gp, hpo, cfg
        )

                                                                                       
        exact_arch, exact_arch_matrix = build_v1p3_exact_architecture(gp, hpo, patient_hpo_long, cfg)
        broad_arch, broad_arch_matrix, broad_source = build_v1p3_broad_architecture(
            gp, hpo, ontology, propagated_matrix_path, cfg
        )
        topgenes_v1p3 = agg.head(int(cfg.get("top_gene_hpo_alignment_n", cfg.get("top_plot_n",10))))["Gene_name"].astype(str).tolist() if not agg.empty else []
        gene_catalog = extract_gene_hpo_catalog(gc, topgenes_v1p3) if topgenes_v1p3 else {}
        shared_pheno = _phenotype_terms_for_gene_alignment(exact_arch, broad_arch, gp, True, cfg)
        unique_pheno = _phenotype_terms_for_gene_alignment(exact_arch, broad_arch, gp, False, cfg)
        shared_gene_hpo_long, shared_gene_hpo_matrix = build_gene_phenotype_alignment(
            shared_pheno, topgenes_v1p3, gene_catalog, ontology, cfg
        )
        unique_gene_hpo_long, unique_gene_hpo_matrix = build_gene_phenotype_alignment(
            unique_pheno, topgenes_v1p3, gene_catalog, ontology, cfg
        )
        patient_gene_hpo_long, patient_gene_hpo_matrix = build_patient_topgene_hpo_matrix(
            gp, gc, topgenes_v1p3
        )
        gene_grouping_coherence = summarize_gene_grouping_coherence(
            topgenes_v1p3, shared_gene_hpo_long, unique_gene_hpo_long, patient_gene_hpo_long, cfg
        )
        if not gene_grouping_coherence.empty and not agg.empty:
            extra_cols=[c for c in ["Gene_name","MULTIMODAL_EVIDENCE_SCORE","statistical_support_class","n_group_carrier_patients",
                                    "GROUP_GENE_HPO_SIMILARITY","MAX_OTHER_GROUP_GENE_HPO_SIMILARITY","GROUP_GENE_HPO_SPECIFICITY_SCORE"] if c in agg.columns]
            gene_grouping_coherence = gene_grouping_coherence.merge(agg[extra_cols].drop_duplicates("Gene_name"),on="Gene_name",how="left")

                           
        write_tsv(gp.sort_values("hierarchy_leaf_order" if "hierarchy_leaf_order" in gp.columns else "patient_id"), gdir / "01_patients.tsv")
        write_tsv(exact, gdir / "02_common_exact_hpo_terms.tsv")
        write_tsv(broader, gdir / "03_broader_hierarchy_hpo_terms.tsv")
        write_tsv(organs, gdir / "04_organ_systems.tsv")
        write_tsv(agg.head(int(cfg.get("top_n",20))), gdir / "05_top20_genes_multimodal.tsv")
        write_tsv(agg[agg["passes_statistical_guardrail"].eq(True)] if not agg.empty else agg, gdir / "06_statistically_supported_genes.tsv")
        write_tsv(agg, gdir / "07_all_genes_ranked_with_statistics.tsv")
        write_tsv(hpo_ev, gdir / "08_gene_best_hpo_evidence.tsv")
        if not agg.empty:
            chance_cols = [c for c in ["Gene_name","n_group_carrier_patients","n_cohort_carrier_patients","group_carrier_fraction","outside_group_carrier_fraction","one_vs_rest_risk_difference","one_vs_rest_log2_enrichment_smoothed","max_other_group_carrier_fraction","n_other_groups_with_gene","heldout_peer_recurrence_specificity_score","heldout_peer_minus_rest_prevalence","GROUP_GENE_HPO_SIMILARITY","MAX_OTHER_GROUP_GENE_HPO_SIMILARITY","GROUP_GENE_HPO_SPECIFICITY_SCORE","fisher_odds_ratio","fisher_enrichment_p","fisher_fdr_bh","hypergeom_enrichment_p","hypergeom_fdr_bh","permutation_recurrence_p","permutation_fdr_bh","bootstrap_top20_frequency","statistical_support_class"] if c in agg.columns]
            write_tsv(agg[chance_cols], gdir / "09_chance_control_statistics.tsv")
            heldout = build_heldout_patient_gene_table(group_int, group_patients, gc, rare, analyzed_patients, agg)
            write_tsv(heldout, gdir / "10_heldout_patient_gene_support.tsv")
        write_tsv(patient_hpo_long, gdir / "11_patient_RWGS_HPO_scores_long.tsv")
                                                                          
        write_matrix(patient_hpo_matrix, gdir / "12_patient_RWGS_HPO_score_matrix.tsv")
        write_tsv(patient_hpo_summary, gdir / "13_patient_RWGS_HPO_summary.tsv")
        write_tsv(exact_arch, gdir / "14_exact_HPO_shared_unique_summary.tsv")
        write_tsv(broad_arch, gdir / "15_broad_HPO_shared_unique_summary.tsv")
        write_matrix(exact_arch_matrix, gdir / "16_patient_RWGS_exact_HPO_shared_unique_matrix.tsv")
        write_matrix(broad_arch_matrix, gdir / "17_patient_RWGS_broad_HPO_shared_unique_matrix.tsv")
        write_tsv(shared_gene_hpo_long, gdir / "18_top10_genes_SHARED_group_HPO_alignment_long.tsv")
        write_tsv(unique_gene_hpo_long, gdir / "19_top10_genes_UNIQUE_patient_HPO_alignment_long.tsv")
        write_matrix(patient_gene_hpo_matrix, gdir / "20_patient_RWGS_top10_gene_HPO_match_matrix.tsv")
        write_tsv(patient_gene_hpo_long, gdir / "20b_patient_RWGS_top10_gene_HPO_match_long.tsv")
        write_tsv(gene_grouping_coherence, gdir / "21_top10_gene_grouping_phenotype_coherence_summary.tsv")
        if pathway_enabled:
            top_pathway_genes = agg.head(int(cfg.get("pathway_top_gene_n", cfg.get("top_n", 20))))["Gene_name"].astype(str).tolist() if not agg.empty else []
            pathway_enrichment = pathway_overrepresentation(
                top_pathway_genes, pathway_background_genes, pathways, group_int, cfg
            )
            pgdir = pathway_root / group_name
            pgdir.mkdir(parents=True, exist_ok=True)
            write_tsv(pd.DataFrame({"Gene_name": top_pathway_genes}), pgdir / "01_query_top_ranked_genes.tsv")
            write_tsv(pathway_enrichment, pgdir / "02_reactome_overrepresentation.tsv")
            write_tsv(pathway_enrichment[pathway_enrichment["hypergeom_fdr_bh"].le(float(cfg.get("fdr_threshold", 0.10)))], pgdir / "03_reactome_fdr_supported.tsv")
            if not pathway_enrichment.empty:
                all_pathway_enrichments.append(pathway_enrichment)
        make_group_report(group_int, gp, exact, broader, organs, agg, gdir / "REPORT.md", cfg,
                          patient_hpo_summary=patient_hpo_summary, hpo_score_source=hpo_score_source,
                          exact_arch=exact_arch, broad_arch=broad_arch, broad_source=broad_source,
                          gene_grouping_coherence=gene_grouping_coherence)

                            
        event_cols = [c for c in [
            "patient_id","sample_id","sample_base","Gene_name","AnnotSV_ID","sv_uid","_event_key_v4","SV_LOCUS_ID_V5P3",
            "SV_chrom","SV_start","SV_end","SV_length","SV_type","raw_svtype","SV_type_original","raw_svtype_original","SV_TYPE_NORMALIZATION","region_class","genomic_location_class",
            "Annotation_mode","Tx","Tx_version","Location","Location2","Location_all","Location2_all","Frameshift","any_frameshift",
            "Overlapped_CDS_length","Overlapped_CDS_length_max","Intersect_start","Intersect_end",
            "SV_VALIDITY_SCORE","ARTIFACT_RISK_SCORE","TECHNICAL_CONFIDENCE","EVENT_TECHNICAL_TIER_V4",
            "median_supported_mapq","median_supported_left_anchor","median_supported_right_anchor","bam_confirm_ratio",
            "effective_carrier_af_v5p3","locus_effective_af_v5p3","repeat_fraction","repeat_name","repeat_class","repeat_family",
            "final_patient_hpo_score","normalized_match_score","priority_label","matched_hpo_terms","match_types",
        ] if c in gc.columns]
        write_tsv(gc[event_cols], xdir / "all.tsv")
        topgenes = set(agg.head(int(cfg.get("top_n",20)))["Gene_name"]) if not agg.empty else set()
        write_tsv(gc[gc["Gene_name"].isin(topgenes)][event_cols], xdir / "top20.tsv")
        region_index=[]
        for region, sub in gc.groupby("genomic_location_class"):
            ralias = genomic_region_alias(region)
            rdir = xdir / ralias
            write_tsv(sub[event_cols], rdir / "all.tsv")
            write_tsv(sub[sub["Gene_name"].isin(topgenes)][event_cols], rdir / "top20.tsv")
            region_index.append({"hierarchy_group":group_int,"genomic_location_class":str(region),"folder_alias":ralias})
        write_tsv(pd.DataFrame(region_index), xdir / "location_index.tsv")

                
        plot_group(group_int, agg, gc, exact, broader, organs, hpo_ev, pdir, cfg, manifest)
        plot_patient_hpo_score_heatmap(group_int, patient_hpo_matrix, hpo_score_source,
                                       n_total_hpo_terms, pdir, cfg, manifest)
        plot_v1p3_hpo_architecture(group_int, exact_arch_matrix, "exact", pdir, cfg, manifest, "DIRECT_OBSERVED")
        plot_v1p3_hpo_architecture(group_int, broad_arch_matrix, "broad", pdir, cfg, manifest, broad_source)
        plot_gene_phenotype_alignment(group_int, shared_gene_hpo_matrix, True, pdir, cfg, manifest)
        plot_gene_phenotype_alignment(group_int, unique_gene_hpo_matrix, False, pdir, cfg, manifest)
        plot_patient_topgene_hpo(group_int, patient_gene_hpo_matrix, pdir, cfg, manifest)
        plot_group_hpo_one_vs_rest(group_int, exact_arch, broad_arch, pdir, cfg, manifest)
        if not agg.empty:
            plot_top_gene_hpo_per_gene(group_int, agg.head(int(cfg.get("top_plot_n",10))), gc, pdir, cfg, manifest)

                                                                                         
                                                                                            
        gp_sorted=gp.sort_values("hierarchy_leaf_order" if "hierarchy_leaf_order" in gp.columns else "patient_id")
        for pj,(pidx_row,prow) in enumerate(gp_sorted.iterrows()):
            irank,isum=write_individual_patient_layer(
                prow,gp,gc,rare,agg,exact_arch,exact_arch_matrix,broad_arch,broad_arch_matrix,ontology,
                analyzed_patients,outroot,cfg,manifest,base_seed + gi*100003 + pj*1009
            )
            if irank is not None and not irank.empty:
                all_individual_rankings.append(irank)
            individual_summary_rows.append(isum)

        if not agg.empty:
            all_group_rankings.append(agg)
            sup = agg[agg["passes_statistical_guardrail"].eq(True)].copy()
            if not sup.empty: all_supported.append(sup)
        group_summary_rows.append({
            "hierarchy_group": group_int,
            "patient_ids": ",".join(group_patients),
            "n_patients_total": len(group_patients),
            "n_patients_analyzed": len([p for p in group_patients if p in analyzed_patients]),
            "n_effective_rare_candidate_rows": len(gc),
            "n_ranked_genes": len(agg),
            "n_statistically_supported_genes": int(agg["passes_statistical_guardrail"].sum()) if not agg.empty else 0,
            "top_gene": agg.iloc[0]["Gene_name"] if not agg.empty else ".",
            "top_gene_score": float(agg.iloc[0]["MULTIMODAL_EVIDENCE_SCORE"]) if not agg.empty else np.nan,
            "patient_hpo_score_source": hpo_score_source,
            "n_group_hpo_terms_total": n_total_hpo_terms,
            "n_group_hpo_terms_in_heatmap": n_heatmap_hpo_terms,
        })

                   
    summary = pd.DataFrame(group_summary_rows).sort_values("hierarchy_group")
    write_tsv(summary, outroot / "01_hierarchy_group_summary.tsv")
    allrank = pd.concat(all_group_rankings, ignore_index=True) if all_group_rankings else pd.DataFrame()
    supported = pd.concat(all_supported, ignore_index=True) if all_supported else pd.DataFrame()
    write_tsv(allrank, outroot / "02_all_group_gene_rankings.tsv")
    write_tsv(supported, outroot / "03_all_statistically_supported_group_genes.tsv")
    all_pathways = (
        pd.concat(all_pathway_enrichments, ignore_index=True)
        if all_pathway_enrichments
        else pathway_overrepresentation([], [], pathways, ".", cfg)
        if pathway_enabled
        else pd.DataFrame()
    )
    write_tsv(all_pathways, pathway_root / "00_all_group_reactome_overrepresentation.tsv")
    build_global_views(rare, allrank, outroot, plot_root, cfg, manifest)

                                             
    individual_summary=pd.DataFrame(individual_summary_rows)
    if not individual_summary.empty:
        individual_summary=individual_summary.sort_values(["hierarchy_group","patient_id"],key=lambda x:pd.to_numeric(x,errors="coerce") if x.name in {"hierarchy_group","patient_id"} else x)
    all_individual=pd.concat(all_individual_rankings,ignore_index=True) if all_individual_rankings else pd.DataFrame()
    write_tsv(individual_summary,outroot/"07_individual_patient_summary.tsv")
    write_tsv(all_individual,outroot/"08_all_individual_gene_rankings.tsv")
    if not all_individual.empty:
        ind_supported=all_individual[all_individual["individual_support_class"].astype(str).isin({
            "HELDOUT_GROUP_SUPPORTED_INDEPENDENT_LOCUS","HELDOUT_GROUP_SUPPORTED_SAME_LOCUS_REVIEW",
            "CONVERGENT_ALL_APPLICABLE_AXES","PATIENT_SPECIFIC_STRONG"})].copy()
    else:
        ind_supported=all_individual
    write_tsv(ind_supported,outroot/"09_individual_supported_or_convergent_genes.tsv")

                                                      
    event_col = first_existing(rare, ["_event_key_v4", "sv_uid", "AnnotSV_ID"])
    locus_col = first_existing(rare, ["SV_LOCUS_ID_V5P3", "sv_uid", event_col] if event_col else ["sv_uid"])
    rg = rare.drop_duplicates([c for c in ["patient_id","Gene_name",event_col] if c]).groupby("Gene_name").agg(
        n_patients=("patient_id","nunique"),
        n_hierarchy_groups=("hierarchy_group","nunique"),
        n_unique_events=(event_col,"nunique") if event_col else ("Gene_name","size"),
        n_unique_loci=(locus_col,"nunique") if locus_col else ("Gene_name","size"),
        mean_read_quality=("read_quality_score_layer","mean"),
        max_functional_score=("functional_score_layer","max"),
    ).reset_index().sort_values(["n_patients","n_hierarchy_groups","mean_read_quality"], ascending=False)
    write_tsv(rg, outroot / "05_global_gene_recurrence.tsv")
    write_tsv(cross_prev, outroot / "06_group_vs_rest_gene_prevalence.tsv")

                                                                                               
    if not cross_prev.empty:
        sel=(cross_prev.groupby("Gene_name")["one_vs_rest_risk_difference"].max().sort_values(ascending=False).head(40).index)
        hm=cross_prev[cross_prev["Gene_name"].isin(sel)].pivot_table(index="hierarchy_group",columns="Gene_name",values="group_carrier_fraction",fill_value=0)
        if not hm.empty:
            fig,ax=plt.subplots(figsize=(max(12,0.45*len(hm.columns)),max(5,0.42*len(hm.index))))
            im=ax.imshow(hm.values,aspect="auto",vmin=0,vmax=max(0.01,float(hm.values.max())),cmap=cfg.get("heatmap_cmap","RdYlBu_r"))
            ax.set_yticks(np.arange(len(hm.index)),[f"HG{x}" for x in hm.index])
            ax.set_xticks(np.arange(len(hm.columns)),hm.columns,rotation=60,ha="right",fontsize=7)
            ax.set_title("Gene carrier prevalence across hierarchy groups",loc="left",weight="bold")
            ax.set_xlabel("Gene"); ax.set_ylabel("Hierarchy group")
            fig.colorbar(im,ax=ax,label="Within-group patient carrier fraction")
            save_fig(fig, plot_root / "global_views" / "group_gene_carrier_prevalence_heatmap", cfg, manifest, "global_cross_group_prevalence")

                                                                    
    write_tsv(pd.DataFrame(manifest), outroot / "04_plot_manifest.tsv")

                                   
    text = f"""# Hierarchy-group + individual-patient integrated layer v1p4\n\nGenerated from: `{results_dir}`\n\n- Metadata patients: {ps['patient_id'].nunique()}\n- Analyzed/callable patients inferred: {len(analyzed_patients)}\n- Hierarchy groups: {ps['hierarchy_group'].nunique()}\n- Effective-rare candidate rows: {len(rare):,}\n- Permutations per hierarchy group: {int(cfg.get('n_permutations',5000)):,}\n- Bootstrap replicates per hierarchy group: {int(cfg.get('n_bootstrap',1000)):,}\n\n## Important statistical rule\n\nA top-20 gene is **not automatically significant**. Recurrence is evaluated as **one hierarchy group vs all other groups**. For patient-level peer support, the target patient is left out so it cannot support its own recurrence. Use `statistical_support_class`, one-vs-rest FDR/effect sizes, held-out peer support, and bootstrap stability. Singleton groups cannot support a group-enrichment test and are explicitly marked `NOT_TESTABLE_SINGLETON_GROUP`.\n\n## Folder layout\n\n- `groupings/group_XX/`: patients, common HPO, broader HPO, organ systems, top-20 genes, chance-control tables and report.\n- `genomic_locations/group_XX/`: all effective-rare SVs and top-20 SVs split into CDS/UTR/splice/intronic/mixed/intergenic classes.\n- `plots/group_XX/`: multimodal ranking, component heatmap, validity-vs-artifact QC, HPO dot plots, FDR/chance control, bootstrap stability, recurrence-HPO plot, genomic-location composition, per-location QC, the direct RWGS-patient × HPO hierarchy-score heatmap, v1p3 exact/shared/unique and broad/ancestor HPO heatmaps, top-gene↔group-HPO alignment heatmaps, and patient×top-gene HPO match heatmap.\n"""
    write_text_safe(outroot / "README_ANALYSIS.md", text, encoding="utf-8")
    print("[OK] Hierarchy-group integrated analysis complete")
    print(f"Output: {outroot}")
    print(f"Groups: {len(summary)}")
    print(f"Statistically supported group-gene signals: {len(supported)}")
    return outroot


def load_config(path: Optional[Path]) -> dict:
    cfg = {
        "output_folder": "09_hierarchy_group_layer_v1p4",
        "top_n": 20,
        "top_plot_n": 10,
        "common_hpo_min_fraction": 0.50,
        "n_permutations": 5000,
        "n_bootstrap": 1000,
        "random_seed": 20260819,
        "fdr_threshold": 0.10,
        "min_bootstrap_frequency": 0.50,
        "min_hpo_score": 0.30,
        "min_read_quality": 0.50,
        "dpi": 300,
        "save_png": True,
        "save_svg": True,
        "heatmap_cmap": "RdYlBu_r",
        "patient_hpo_heatmap_score": "trait_weight",
        "patient_hpo_heatmap_max_terms": 40,
        "patient_hpo_summary_top_terms": 8,
        "annotate_patient_hpo_heatmap": True,
        "hpo_obo_path": None,
        "broad_hpo_min_depth": 2,
        "broad_hpo_min_ic": 0.05,
        "exact_hpo_heatmap_max_terms": 50,
        "broad_hpo_heatmap_max_terms": 50,
        "top_gene_hpo_alignment_n": 10,
        "gene_alignment_max_shared_terms": 30,
        "gene_alignment_max_unique_terms": 30,
        "gene_hpo_alignment_threshold": 0.50,
        "group_hpo_specificity_plot_n": 25,
        "pathway_analysis_enabled": False,
        "pathway_tsv": None,
        "pathway_top_gene_n": 20,
        "pathway_min_background_genes": 2,
        "pathway_min_query_overlap": 2,
        "individual_top_n": 20,
        "individual_top_plot_n": 10,
        "individual_semantic_refine_n": 100,
        "individual_n_permutations": 5000,
        "individual_same_locus_recurrence_weight": 0.60,
        "individual_axis_A_threshold": 0.40,
        "individual_axis_B_threshold": 0.40,
        "individual_axis_C_threshold": 0.30,
        "individual_axis_D_threshold": 0.45,
        "individual_weights": {
            "patient_hpo": 0.25,
            "shared_hpo": 0.15,
            "unique_hpo": 0.10,
            "clinical_pathology": 0.10,
            "read_quality": 0.20,
            "heldout_recurrence": 0.10,
            "functional_consequence": 0.10
        },
        "weights": {
            "read_quality": 0.30,
            "hpo_similarity": 0.30,
            "clinical_pathology": 0.20,
            "recurrence": 0.12,
            "functional_consequence": 0.08,
        },
    }
    if path:
        user = json.loads(Path(path).read_text(encoding="utf-8"))
                                      
        if "weights" in user:
            cfg["weights"].update(user.pop("weights"))
        if "individual_weights" in user:
            cfg["individual_weights"].update(user.pop("individual_weights"))
        cfg.update(user)
    s = sum(float(v) for v in cfg["weights"].values())
    if not np.isclose(s, 1.0):
        raise ValueError(f"Group score weights must sum to 1.0; got {s}")
    si = sum(float(v) for v in cfg["individual_weights"].values())
    if not np.isclose(si, 1.0):
        raise ValueError(f"Individual score weights must sum to 1.0; got {si}")
    return cfg


def main():
    ap = argparse.ArgumentParser(description="Post-v6p2 hierarchy-group + individual-patient multimodal gene analysis")
    ap.add_argument("--results", default="results_v6p2", help="Existing results_v6p2 directory")
    ap.add_argument("--config", default=None, help="Optional JSON config for this post-analysis layer")
    args = ap.parse_args()
    cfg = load_config(Path(args.config) if args.config else None)
    run(Path(args.results), cfg)


if __name__ == "__main__":
    main()
