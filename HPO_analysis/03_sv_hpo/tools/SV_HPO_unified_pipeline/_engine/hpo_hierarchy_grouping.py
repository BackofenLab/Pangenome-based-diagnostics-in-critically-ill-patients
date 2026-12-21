                      
"""
Data-driven HPO phenotype structure analysis.

Inputs
------
1. patient_hpo_long.csv
   Expected columns:
       patient_id
       phrase
       top_hpo_candidates
   The script uses the first top_hpo_candidates entry, matching the current
   phenotype_groups.py fallback behavior.

2. hp.obo
   Human Phenotype Ontology OBO file.

What this script does
---------------------
A. Exact phenotype sharing
   - recurrent exact HPO terms
   - patient x shared-HPO binary matrix
   - patient-patient exact overlap / Jaccard

B. HPO hierarchy-aware phenotype analysis
   - parses the is_a DAG
   - maps each phenotype to direct children of HP:0000118
   - computes intrinsic ontology information content
   - computes Lin term similarity
   - computes Best-Match-Average (BMA) patient semantic similarity
   - performs hierarchical clustering WITHOUT preassigned pathology groups
   - scans k=2..8 using silhouette score

C. Primary / secondary phenotype mapping
   Term level:
     * HPO_SECONDARY_CONSEQUENCE:
         term is explicitly in HPO subset "secondary_consequence"
     * SECONDARY_BROAD_ANCESTOR:
         observed term is an ancestor of another observed phenotype in the same patient
     * PRIMARY_DIRECT:
         neither of the above; the most direct/specific observed phenotype evidence

   Organ-system level:
     * PRIMARY_SYSTEM:
         highest weighted HPO root-branch score for the patient
     * SECONDARY_SYSTEM:
         another branch with normalized share >= --secondary-system-share
       This is an analysis label, not an HPO ontology annotation.

D. Hierarchy-propagated cluster interpretation
   - propagates observed terms to HPO ancestors
   - identifies ancestor concepts enriched within each exploratory cluster
   - reports cluster-level dominant systems and enriched hierarchy terms

Important
---------
The script ALWAYS reports the best exploratory clustering, but it also reports
whether the maximum silhouette is strong enough to justify treating those
clusters as real. A low silhouette means "do not force groups".

Example
-------
python hpo_hierarchy_grouping.py \
    --input patient_hpo_long.csv \
    --obo hp.obo \
    --outdir hpo_hierarchy_results

All heatmaps use cmap="RdYlBu_r".
"""

from __future__ import annotations

import argparse
import ast
import functools
import json
import math
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import fisher_exact
from sklearn.metrics import silhouette_score


PHENO_ROOT = "HP:0000118"


                                                                       
             
                                                                       

def parse_obo(path):
    terms = {}
    cur = None

    def store(x):
        if x and "id" in x:
            terms[x["id"]] = x

    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")

            if line == "[Term]":
                store(cur)
                cur = {
                    "parents": [],
                    "subsets": [],
                    "alt_id": [],
                    "obsolete": False,
                }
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
            elif line.startswith("subset: "):
                cur["subsets"].append(line[8:])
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


                                                                       
                        
                                                                       

def parse_first_candidate(value):
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None, None, np.nan

    txt = str(value).strip()
    if not txt:
        return None, None, np.nan

    try:
        obj = json.loads(txt)
    except Exception:
        try:
            obj = ast.literal_eval(txt)
        except Exception:
            return None, None, np.nan

    if not isinstance(obj, list) or not obj or not isinstance(obj[0], dict):
        return None, None, np.nan

    first = obj[0]
    return (
        first.get("hpo_id"),
        first.get("term"),
        first.get("similarity", np.nan),
    )


def resolve_patient_hpo(path, terms, alt_to_id, min_mapping_similarity):
    df = pd.read_csv(path, low_memory=False)

    if "patient_id" not in df.columns:
        if "s" in df.columns:
            df["patient_id"] = df["s"]
        else:
            raise ValueError("Input requires patient_id or s")

    if "top_hpo_candidates" not in df.columns:
        raise ValueError("Input requires top_hpo_candidates")

    parsed = df["top_hpo_candidates"].apply(parse_first_candidate)
    parsed = pd.DataFrame(
        parsed.tolist(),
        columns=["hpo_id", "mapped_hpo_term", "mapping_similarity"],
        index=df.index,
    )

    keep_cols = [
        c for c in [
            "patient_id",
            "phrase",
            "clinical_phenotype",
            "original_clinical_phenotypes",
            "category",
            "mapping_method",
        ]
        if c in df.columns
    ]

    out = pd.concat(
        [df[keep_cols].copy(), parsed],
        axis=1,
    )

    out["patient_id"] = pd.to_numeric(
        out["patient_id"], errors="raise"
    ).astype(int)

    out["hpo_id"] = out["hpo_id"].map(
        lambda x: alt_to_id.get(x, x)
    )

    out["mapping_similarity"] = pd.to_numeric(
        out["mapping_similarity"], errors="coerce"
    )

    out["valid_hpo"] = out["hpo_id"].isin(terms)

    audit = out.copy()

    out = out[
        out["valid_hpo"]
        & out["mapping_similarity"].ge(min_mapping_similarity)
    ].copy()

                                                                              
    out = (
        out.sort_values("mapping_similarity", ascending=False)
        .drop_duplicates(["patient_id", "hpo_id"])
        .reset_index(drop=True)
    )

    return out, audit


                                                                       
                    
                                                                       

def build_ontology_functions(terms, children):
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

    root_desc_n = len(descendants(PHENO_ROOT))

    @functools.lru_cache(maxsize=None)
    def intrinsic_ic(tid):
        """
        Seco-like intrinsic information content based only on ontology topology.

        High IC = specific/deep concept.
        Low IC  = broad concept with many descendants.
        """
        if tid not in terms:
            return 0.0
        d = len(descendants(tid))
        if d <= 0 or root_desc_n <= 1:
            return 0.0
        value = 1.0 - math.log(d) / math.log(root_desc_n)
        return max(0.0, min(1.0, value))

    @functools.lru_cache(maxsize=None)
    def depth_from_pheno_root(tid):
        """
        Maximum is_a distance from HP:0000118.
        -1 means term is not under Phenotypic abnormality.
        """
        if tid == PHENO_ROOT:
            return 0
        vals = []
        for parent in terms.get(tid, {}).get("parents", []):
            d = depth_from_pheno_root(parent)
            if d >= 0:
                vals.append(d)
        return max(vals) + 1 if vals else -1

    root_branches = sorted(children.get(PHENO_ROOT, []))

    @functools.lru_cache(maxsize=None)
    def top_level_branches(tid):
        anc = set(ancestors(tid))
        return tuple(sorted(set(root_branches) & anc))

    @functools.lru_cache(maxsize=None)
    def lin_similarity(a, b):
        """
        Lin semantic similarity using the most informative common ancestor (MICA)
        and intrinsic ontology IC.
        """
        if a not in terms or b not in terms:
            return 0.0

        common = set(ancestors(a)) & set(ancestors(b))
        common = [
            x for x in common
            if x in terms and depth_from_pheno_root(x) >= 0
        ]
        if not common:
            return 0.0

        mica = max(common, key=intrinsic_ic)
        mica_ic = intrinsic_ic(mica)
        den = intrinsic_ic(a) + intrinsic_ic(b)
        if den <= 0:
            return 0.0
        return max(0.0, min(1.0, 2.0 * mica_ic / den))

    return (
        ancestors,
        descendants,
        intrinsic_ic,
        depth_from_pheno_root,
        root_branches,
        top_level_branches,
        lin_similarity,
    )


                                                                       
                                     
                                                                       

def annotate_term_roles(
    hpo,
    terms,
    ancestors,
    intrinsic_ic,
    depth_from_pheno_root,
    top_level_branches,
):
    out = hpo.copy()

    patient_sets = {
        pid: set(sub["hpo_id"])
        for pid, sub in out.groupby("patient_id")
    }

    observed_ancestor = []
    hpo_secondary = []
    branch_ids = []
    branch_names = []

    for row in out.itertuples(index=False):
        pid = row.patient_id
        hid = row.hpo_id

        others = patient_sets[pid] - {hid}

        is_ancestor = any(
            hid in ancestors(other)
            for other in others
        )

        is_secondary = (
            "secondary_consequence"
            in terms[hid].get("subsets", [])
        )

        branches = top_level_branches(hid)

        observed_ancestor.append(is_ancestor)
        hpo_secondary.append(is_secondary)
        branch_ids.append(";".join(branches))
        branch_names.append(
            ";".join(
                terms[x]["name"]
                for x in branches
            )
        )

    out["intrinsic_ic"] = out["hpo_id"].map(intrinsic_ic)
    out["depth_from_HP_0000118"] = out["hpo_id"].map(
        depth_from_pheno_root
    )
    out["hpo_secondary_consequence"] = hpo_secondary
    out["observed_ancestor_of_another_patient_term"] = observed_ancestor
    out["hpo_root_branch_ids"] = branch_ids
    out["hpo_root_branch_names"] = branch_names

    out["analysis_trait_role"] = np.select(
        [
            out["hpo_secondary_consequence"],
            out["observed_ancestor_of_another_patient_term"],
        ],
        [
            "HPO_SECONDARY_CONSEQUENCE",
            "SECONDARY_BROAD_ANCESTOR",
        ],
        default="PRIMARY_DIRECT",
    )

    out["trait_weight"] = (
        out["mapping_similarity"].fillna(0)
        * out["intrinsic_ic"].fillna(0)
    )

    return out


                                                                       
               
                                                                       

def exact_overlap_analysis(hpo, outdir, min_shared_patients, dpi):
    term_summary = (
        hpo.groupby(
            ["hpo_id", "mapped_hpo_term"],
            as_index=False,
        )
        .agg(
            n_patients=("patient_id", "nunique"),
            patient_ids=(
                "patient_id",
                lambda x: ",".join(
                    map(str, sorted(set(x)))
                ),
            ),
        )
        .sort_values(
            ["n_patients", "mapped_hpo_term"],
            ascending=[False, True],
        )
    )

    shared = term_summary[
        term_summary["n_patients"] >= min_shared_patients
    ].copy()

    term_summary.to_csv(
        outdir / "01_all_exact_hpo_term_prevalence.tsv",
        sep="\t",
        index=False,
    )
    shared.to_csv(
        outdir / "02_shared_exact_hpo_terms.tsv",
        sep="\t",
        index=False,
    )

    if len(shared):
        p = shared.sort_values(
            ["n_patients", "mapped_hpo_term"],
            ascending=[True, False],
        )
        fig, ax = plt.subplots(
            figsize=(11, max(5, 0.38 * len(p)))
        )
        ax.barh(
            p["mapped_hpo_term"],
            p["n_patients"],
        )
        ax.set_xlabel("Number of patients")
        ax.set_ylabel("Exact mapped HPO term")
        ax.set_title(
            f"Exact HPO terms shared by ≥{min_shared_patients} patients"
        )
        ax.grid(axis="x", alpha=0.25)
        fig.tight_layout()
        fig.savefig(
            outdir / "P01_shared_exact_hpo_prevalence.png",
            dpi=dpi,
            bbox_inches="tight",
        )
        plt.close(fig)

    patients = sorted(hpo["patient_id"].unique())
    term_order = shared["hpo_id"].tolist()
    term_name = dict(
        zip(shared["hpo_id"], shared["mapped_hpo_term"])
    )

    binary = pd.DataFrame(
        0,
        index=patients,
        columns=term_order,
        dtype=int,
    )

    for pid, hid in hpo[
        ["patient_id", "hpo_id"]
    ].itertuples(index=False):
        if hid in binary.columns:
            binary.loc[pid, hid] = 1

    export = binary.copy()
    export.columns = [
        f"{x} | {term_name[x]}"
        for x in export.columns
    ]
    export.index.name = "patient_id"
    export.to_csv(
        outdir / "03_patient_by_shared_exact_hpo.tsv",
        sep="\t",
    )

    if len(term_order):
        fig, ax = plt.subplots(
            figsize=(max(12, 0.7 * len(term_order)), 8)
        )
        im = ax.imshow(
            binary.values,
            aspect="auto",
            interpolation="nearest",
            cmap="RdYlBu_r",
            vmin=0,
            vmax=1,
        )
        ax.set_yticks(np.arange(len(patients)))
        ax.set_yticklabels(
            [f"P{x}" for x in patients]
        )
        ax.set_xticks(np.arange(len(term_order)))
        ax.set_xticklabels(
            [term_name[x] for x in term_order],
            rotation=60,
            ha="right",
        )
        ax.set_xlabel("Recurring exact HPO term")
        ax.set_ylabel("Patient")
        ax.set_title(
            "Patient × recurring exact-HPO matrix"
        )
        fig.colorbar(
            im,
            ax=ax,
            label="Term present (0/1)",
            fraction=0.03,
            pad=0.02,
        )
        fig.tight_layout()
        fig.savefig(
            outdir / "P02_patient_shared_exact_hpo_heatmap.png",
            dpi=dpi,
            bbox_inches="tight",
        )
        plt.close(fig)

    profiles = {
        pid: set(
            hpo.loc[
                hpo["patient_id"].eq(pid),
                "hpo_id",
            ]
        )
        for pid in patients
    }

    count = np.zeros(
        (len(patients), len(patients)),
        dtype=int,
    )
    jacc = np.zeros(
        (len(patients), len(patients)),
        dtype=float,
    )
    pair_rows = []

    id_to_name = (
        hpo.drop_duplicates("hpo_id")
        .set_index("hpo_id")["mapped_hpo_term"]
        .to_dict()
    )

    for i, a in enumerate(patients):
        for j, b in enumerate(patients):
            inter = profiles[a] & profiles[b]
            union = profiles[a] | profiles[b]
            count[i, j] = len(inter)
            jacc[i, j] = (
                len(inter) / len(union)
                if union else 0.0
            )

    for i, a in enumerate(patients):
        for j in range(i + 1, len(patients)):
            b = patients[j]
            inter = sorted(profiles[a] & profiles[b])
            union = profiles[a] | profiles[b]
            pair_rows.append(
                {
                    "patient_1": a,
                    "patient_2": b,
                    "shared_exact_hpo_n": len(inter),
                    "jaccard_exact_hpo": (
                        len(inter) / len(union)
                        if union else 0.0
                    ),
                    "shared_hpo_ids": ";".join(inter),
                    "shared_hpo_terms": ";".join(
                        id_to_name.get(x, x)
                        for x in inter
                    ),
                }
            )

    pair_df = pd.DataFrame(pair_rows).sort_values(
        ["shared_exact_hpo_n", "jaccard_exact_hpo"],
        ascending=[False, False],
    )
    pair_df.to_csv(
        outdir / "04_patient_pair_exact_hpo_overlap.tsv",
        sep="\t",
        index=False,
    )

    for matrix, title, filename, cbar in [
        (
            count,
            "Exact HPO terms shared by each patient pair",
            "P03_patient_pair_exact_count_heatmap.png",
            "Shared exact HPO count",
        ),
        (
            jacc,
            "Patient-patient exact HPO Jaccard similarity",
            "P04_patient_pair_exact_jaccard_heatmap.png",
            "Jaccard similarity",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(10, 9))
        im = ax.imshow(
            matrix,
            interpolation="nearest",
            cmap="RdYlBu_r",
        )
        ax.set_xticks(np.arange(len(patients)))
        ax.set_xticklabels(
            [f"P{x}" for x in patients],
            rotation=90,
        )
        ax.set_yticks(np.arange(len(patients)))
        ax.set_yticklabels(
            [f"P{x}" for x in patients]
        )
        ax.set_xlabel("Patient")
        ax.set_ylabel("Patient")
        ax.set_title(title)
        fig.colorbar(
            im,
            ax=ax,
            label=cbar,
            fraction=0.046,
            pad=0.04,
        )
        fig.tight_layout()
        fig.savefig(
            outdir / filename,
            dpi=dpi,
            bbox_inches="tight",
        )
        plt.close(fig)

    return term_summary, shared, pair_df


                                                                       
                      
                                                                       

def build_system_scores(
    hpo,
    terms,
    root_branches,
    secondary_system_share,
):
    branch_names = {
        x: terms[x]["name"]
        for x in root_branches
    }

    rows = []

    for pid, sub in hpo.groupby("patient_id"):
        scores = defaultdict(float)
        evidence = defaultdict(list)

        for r in sub.itertuples(index=False):
            branch_ids = [
                x for x in str(
                    r.hpo_root_branch_ids
                ).split(";")
                if x
            ]
            if not branch_ids:
                continue

            weight = float(r.trait_weight)

                                                                        
            for b in branch_ids:
                scores[b] += weight / len(branch_ids)
                evidence[b].append(
                    f"{r.hpo_id}|{r.mapped_hpo_term}"
                )

        total = sum(scores.values())
        ordered = sorted(
            scores.items(),
            key=lambda kv: kv[1],
            reverse=True,
        )

        top_score = ordered[0][1] if ordered else 0.0

        for rank, (bid, score) in enumerate(
            ordered,
            start=1,
        ):
            share = score / total if total > 0 else 0.0

            if rank == 1:
                role = "PRIMARY_SYSTEM"
            elif share >= secondary_system_share:
                role = "SECONDARY_SYSTEM"
            else:
                role = "MINOR_SYSTEM"

            rows.append(
                {
                    "patient_id": pid,
                    "system_hpo_id": bid,
                    "system_name": branch_names[bid],
                    "system_score": score,
                    "system_share": share,
                    "system_rank": rank,
                    "system_role": role,
                    "relative_to_primary": (
                        score / top_score
                        if top_score > 0 else 0.0
                    ),
                    "supporting_terms": ";".join(
                        sorted(set(evidence[bid]))
                    ),
                }
            )

    long = pd.DataFrame(rows)

    summary_rows = []

    for pid, sub in long.groupby("patient_id"):
        sub = sub.sort_values("system_rank")

        primary = sub[
            sub["system_role"].eq("PRIMARY_SYSTEM")
        ]
        secondary = sub[
            sub["system_role"].eq("SECONDARY_SYSTEM")
        ]

        summary_rows.append(
            {
                "patient_id": pid,
                "primary_system": (
                    primary.iloc[0]["system_name"]
                    if len(primary) else "."
                ),
                "primary_system_share": (
                    primary.iloc[0]["system_share"]
                    if len(primary) else np.nan
                ),
                "secondary_systems": ";".join(
                    secondary["system_name"].tolist()
                ) or ".",
                "secondary_system_shares": ";".join(
                    f"{x:.3f}"
                    for x in secondary["system_share"]
                ) or ".",
            }
        )

    summary = pd.DataFrame(summary_rows)

    return long, summary


def plot_system_heatmaps(
    system_long,
    patient_order,
    outdir,
    dpi,
):
    patients = sorted(
        system_long["patient_id"].unique()
    )
    systems = (
        system_long.groupby("system_name")["system_score"]
        .sum()
        .sort_values(ascending=False)
        .index
        .tolist()
    )

    score_mat = (
        system_long.pivot_table(
            index="patient_id",
            columns="system_name",
            values="system_share",
            fill_value=0,
        )
        .reindex(index=patients, columns=systems, fill_value=0)
    )

    role_value = {
        "MINOR_SYSTEM": 0,
        "SECONDARY_SYSTEM": 1,
        "PRIMARY_SYSTEM": 2,
    }

    role_long = system_long.copy()
    role_long["role_value"] = (
        role_long["system_role"].map(role_value)
    )

    role_mat = (
        role_long.pivot_table(
            index="patient_id",
            columns="system_name",
            values="role_value",
            fill_value=0,
        )
        .reindex(index=patients, columns=systems, fill_value=0)
    )

    score_mat.index.name = "patient_id"
    role_mat.index.name = "patient_id"

    score_mat.to_csv(
        outdir / "07_patient_system_share_matrix.tsv",
        sep="\t",
    )
    role_mat.to_csv(
        outdir / "08_patient_primary_secondary_system_matrix.tsv",
        sep="\t",
    )

                            
    fig, ax = plt.subplots(
        figsize=(max(12, 0.65 * len(systems)), 8.5)
    )
    im = ax.imshow(
        score_mat.values,
        aspect="auto",
        interpolation="nearest",
        cmap="RdYlBu_r",
        vmin=0,
        vmax=max(0.01, float(score_mat.values.max())),
    )
    ax.set_yticks(np.arange(len(patients)))
    ax.set_yticklabels([f"P{x}" for x in patients])
    ax.set_xticks(np.arange(len(systems)))
    ax.set_xticklabels(
        systems,
        rotation=60,
        ha="right",
    )
    ax.set_xlabel("HPO top-level phenotypic system")
    ax.set_ylabel("Patient")
    ax.set_title(
        "Patient phenotype-system composition\n"
        "(mapping similarity × intrinsic HPO specificity)"
    )
    fig.colorbar(
        im,
        ax=ax,
        label="Within-patient system share",
        fraction=0.03,
        pad=0.02,
    )
    fig.tight_layout()
    fig.savefig(
        outdir / "P05_patient_system_share_heatmap.png",
        dpi=dpi,
        bbox_inches="tight",
    )
    plt.close(fig)

                              
    ordered_patients = [
        x for x in patient_order
        if x in score_mat.index
    ]
    ordered = score_mat.loc[ordered_patients]

    fig, ax = plt.subplots(
        figsize=(max(12, 0.65 * len(systems)), 8.5)
    )
    im = ax.imshow(
        ordered.values,
        aspect="auto",
        interpolation="nearest",
        cmap="RdYlBu_r",
        vmin=0,
        vmax=max(0.01, float(score_mat.values.max())),
    )
    ax.set_yticks(np.arange(len(ordered_patients)))
    ax.set_yticklabels(
        [f"P{x}" for x in ordered_patients]
    )
    ax.set_xticks(np.arange(len(systems)))
    ax.set_xticklabels(
        systems,
        rotation=60,
        ha="right",
    )
    ax.set_xlabel("HPO top-level phenotypic system")
    ax.set_ylabel("Patient (semantic-cluster order)")
    ax.set_title(
        "Phenotype-system composition ordered by HPO semantic similarity"
    )
    fig.colorbar(
        im,
        ax=ax,
        label="Within-patient system share",
        fraction=0.03,
        pad=0.02,
    )
    fig.tight_layout()
    fig.savefig(
        outdir / "P06_cluster_ordered_system_share_heatmap.png",
        dpi=dpi,
        bbox_inches="tight",
    )
    plt.close(fig)

    ordered_roles = role_mat.loc[ordered_patients]

    fig, ax = plt.subplots(
        figsize=(max(12, 0.65 * len(systems)), 8.5)
    )
    im = ax.imshow(
        ordered_roles.values,
        aspect="auto",
        interpolation="nearest",
        cmap="RdYlBu_r",
        vmin=0,
        vmax=2,
    )
    ax.set_yticks(np.arange(len(ordered_patients)))
    ax.set_yticklabels(
        [f"P{x}" for x in ordered_patients]
    )
    ax.set_xticks(np.arange(len(systems)))
    ax.set_xticklabels(
        systems,
        rotation=60,
        ha="right",
    )
    ax.set_xlabel("HPO top-level phenotypic system")
    ax.set_ylabel("Patient (semantic-cluster order)")
    ax.set_title(
        "Primary and secondary phenotype systems\n"
        "0 = minor/absent, 1 = secondary, 2 = primary"
    )
    cbar = fig.colorbar(
        im,
        ax=ax,
        ticks=[0, 1, 2],
        fraction=0.03,
        pad=0.02,
    )
    cbar.ax.set_yticklabels(
        ["minor/absent", "secondary", "primary"]
    )
    fig.tight_layout()
    fig.savefig(
        outdir / "P07_primary_secondary_system_heatmap.png",
        dpi=dpi,
        bbox_inches="tight",
    )
    plt.close(fig)


                                                                       
                                    
                                                                       

def best_match_average(profile_a, profile_b, lin_similarity):
    if not profile_a or not profile_b:
        return 0.0

    a_to_b = np.mean(
        [
            max(
                lin_similarity(a, b)
                for b in profile_b
            )
            for a in profile_a
        ]
    )

    b_to_a = np.mean(
        [
            max(
                lin_similarity(b, a)
                for a in profile_a
            )
            for b in profile_b
        ]
    )

    return float((a_to_b + b_to_a) / 2.0)


def semantic_similarity_and_clustering(
    hpo,
    lin_similarity,
    outdir,
    dpi,
    k_max,
    robust_silhouette,
    grouping_mode="best_k",
    distance_threshold_fraction=0.70,
    distance_threshold=None,
):
    """Compute patient semantic similarity and hierarchical tree structure.

    grouping_mode="best_k" preserves the original exploratory silhouette-selected
    flat clustering. grouping_mode="distance_cut" makes the visible dendrogram
    branches the actual patient groups by cutting the tree at a semantic-distance
    threshold. When ``distance_threshold`` is omitted, the threshold is
    ``distance_threshold_fraction * max(linkage height)``.  This mirrors SciPy's
    conventional dendrogram color-threshold behavior when the fraction is 0.70.

    The full tree and pairwise similarity matrix are always retained; the flat
    group labels are conveniences for recurrence summaries, not a claim that the
    phenotype landscape is truly discrete.
    """
    patients = sorted(hpo["patient_id"].unique())

                                                                     
    primary = hpo[hpo["analysis_trait_role"].eq("PRIMARY_DIRECT")].copy()
    profiles = {
        pid: set(primary.loc[primary["patient_id"].eq(pid), "hpo_id"])
        for pid in patients
    }
    for pid in patients:
        if not profiles[pid]:
            profiles[pid] = set(hpo.loc[hpo["patient_id"].eq(pid), "hpo_id"])

    n = len(patients)
    sim = np.eye(n, dtype=float)
    for i, a in enumerate(patients):
        for j in range(i + 1, n):
            b = patients[j]
            value = best_match_average(profiles[a], profiles[b], lin_similarity)
            sim[i, j] = value
            sim[j, i] = value

    dist = np.clip(1.0 - sim, 0.0, 1.0)
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")

                                                                            
    silhouette_rows = []
    max_test_k = min(k_max, n - 1)
    for k in range(2, max_test_k + 1):
        labs = fcluster(Z, t=k, criterion="maxclust")
        score = (
            np.nan if len(set(labs)) < 2
            else silhouette_score(dist, labs, metric="precomputed")
        )
        silhouette_rows.append({"k": k, "silhouette": score})
    silhouette_df = pd.DataFrame(silhouette_rows, columns=["k", "silhouette"])
    valid = silhouette_df.dropna(subset=["silhouette"])
    if len(valid):
        best = valid.sort_values("silhouette", ascending=False).iloc[0]
        best_k = int(best["k"])
        best_silhouette = float(best["silhouette"])
    else:
        best_k = 2
        best_silhouette = np.nan

    mode = str(grouping_mode or "best_k").strip().lower()
    if mode in {"distance", "distance_cut", "tree", "tree_cut", "dendrogram"}:
        max_height = float(np.max(Z[:, 2])) if len(Z) else 0.0
        cut_threshold = (
            float(distance_threshold)
            if distance_threshold is not None
            else float(distance_threshold_fraction) * max_height
        )
        labels = fcluster(Z, t=cut_threshold, criterion="distance")
        grouping_strategy = "distance_cut"
    else:
        cut_threshold = np.nan
        labels = fcluster(Z, t=best_k, criterion="maxclust")
        grouping_strategy = "best_k_silhouette"

    leaf_idx = leaves_list(Z)
    patient_order = [patients[i] for i in leaf_idx]
    cluster_map = {p: int(c) for p, c in zip(patients, labels)}

                                                                                 
                                                       
    seen = {}
    next_label = 1
    for p in patient_order:
        old = cluster_map[p]
        if old not in seen:
            seen[old] = next_label
            next_label += 1
    cluster_map = {p: seen[c] for p, c in cluster_map.items()}
    selected_k = len(set(cluster_map.values()))
    selected_labels = np.asarray([cluster_map[p] for p in patients], dtype=int)
    selected_silhouette = (
        np.nan if selected_k < 2 or selected_k >= n
        else float(silhouette_score(dist, selected_labels, metric="precomputed"))
    )

    cluster_strength = (
        "SUPPORTED"
        if pd.notna(selected_silhouette) and selected_silhouette >= robust_silhouette
        else "WEAK_EXPLORATORY"
    )

    sim_df = pd.DataFrame(sim, index=patients, columns=patients)
    sim_df.index.name = "patient_id"
    sim_df.to_csv(outdir / "09_patient_semantic_similarity_matrix.tsv", sep="\t")

    pair_rows = []
    for i, a in enumerate(patients):
        for j in range(i + 1, n):
            pair_rows.append({
                "patient_1": a,
                "patient_2": patients[j],
                "semantic_similarity_bma_lin": sim[i, j],
                "semantic_distance": dist[i, j],
                "hierarchy_group_1": cluster_map[a],
                "hierarchy_group_2": cluster_map[patients[j]],
                "same_hierarchy_group": cluster_map[a] == cluster_map[patients[j]],
            })
    pd.DataFrame(pair_rows).sort_values(
        "semantic_similarity_bma_lin", ascending=False
    ).to_csv(outdir / "10_patient_pair_semantic_similarity.tsv", sep="\t", index=False)

    silhouette_df.to_csv(outdir / "11_cluster_silhouette_scan.tsv", sep="\t", index=False)

    grouping = pd.DataFrame({
        "patient_id": patients,
        "hierarchy_group": [cluster_map[p] for p in patients],
                                                            
        "exploratory_hpo_cluster": [cluster_map[p] for p in patients],
        "grouping_strategy": grouping_strategy,
        "distance_cut_threshold": cut_threshold,
        "distance_threshold_fraction": (
            float(distance_threshold_fraction) if grouping_strategy == "distance_cut" else np.nan
        ),
        "selected_k": selected_k,
        "selected_silhouette": selected_silhouette,
        "best_k_by_silhouette": best_k,
        "best_silhouette": best_silhouette,
        "cluster_evidence": cluster_strength,
        "hierarchy_leaf_order": [patient_order.index(p) + 1 for p in patients],
    })
    grouping.to_csv(outdir / "12_patient_hierarchy_groups.tsv", sep="\t", index=False)
                            
    grouping.to_csv(outdir / "12_patient_exploratory_hpo_groups.tsv", sep="\t", index=False)

                                                              
    idx = [patients.index(p) for p in patient_order]
    ordered_sim = sim[np.ix_(idx, idx)]
    fig, ax = plt.subplots(figsize=(10, 9))
    im = ax.imshow(
        ordered_sim, interpolation="nearest", cmap="RdYlBu_r", vmin=0, vmax=1
    )
    ax.set_xticks(np.arange(n))
    ax.set_xticklabels([f"P{x}" for x in patient_order], rotation=90)
    ax.set_yticks(np.arange(n))
    ax.set_yticklabels([f"P{x}" for x in patient_order])
    ax.set_xlabel("Patient")
    ax.set_ylabel("Patient")
    ax.set_title(
        "HPO hierarchy-aware patient semantic similarity\n"
        "Lin term similarity + Best-Match-Average; dendrogram leaf order"
    )
    fig.colorbar(im, ax=ax, label="Semantic similarity", fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(outdir / "P08_hpo_semantic_similarity_heatmap.png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)

                                                                             
    fig, ax = plt.subplots(figsize=(14, 7))
    dend_kwargs = dict(
        Z=Z,
        labels=[f"P{x}" for x in patients],
        leaf_rotation=90,
        ax=ax,
    )
    if grouping_strategy == "distance_cut" and pd.notna(cut_threshold):
        dend_kwargs["color_threshold"] = float(cut_threshold)
    dendrogram(**dend_kwargs)
    if grouping_strategy == "distance_cut" and pd.notna(cut_threshold):
        ax.axhline(float(cut_threshold), linestyle="--", linewidth=1.1)
    ax.set_ylabel("Semantic distance = 1 - BMA similarity")
    subtitle = (
        f"tree-distance cut={cut_threshold:.3f}; hierarchy groups={selected_k}; "
        f"selected silhouette={selected_silhouette:.3f}"
        if grouping_strategy == "distance_cut" and pd.notna(selected_silhouette)
        else f"silhouette-selected k={selected_k}; silhouette={selected_silhouette:.3f}"
    )
    ax.set_title("Unsupervised hierarchical clustering from HPO hierarchy\n" + subtitle)
    fig.tight_layout()
    fig.savefig(outdir / "P09_hpo_semantic_dendrogram.png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)

                                                                              
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(silhouette_df["k"], silhouette_df["silhouette"], marker="o")
    ax.axhline(robust_silhouette, linestyle="--")
    if grouping_strategy == "distance_cut":
        ax.axvline(selected_k, linestyle=":", linewidth=1.1)
    ax.set_xlabel("Number of flat groups (k)")
    ax.set_ylabel("Silhouette score")
    ax.set_title("Flat-cluster silhouette is diagnostic; v6p2 uses the hierarchy tree")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(outdir / "P10_cluster_silhouette_scan.png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)

    return (
        sim_df,
        grouping,
        patient_order,
        cluster_map,
        selected_k,
        best_silhouette,
        cluster_strength,
    )


                                                                       
                                             
                                                                       

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p

    order = np.argsort(p)
    ranked = p[order]

    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)

    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def hierarchy_cluster_interpretation(
    hpo,
    grouping,
    terms,
    ancestors,
    intrinsic_ic,
    depth_from_pheno_root,
    system_summary,
    outdir,
    dpi,
    top_terms_per_cluster,
):
    patients = sorted(hpo["patient_id"].unique())

                                   
    observed = {
        pid: set(
            hpo.loc[
                hpo["patient_id"].eq(pid),
                "hpo_id",
            ]
        )
        for pid in patients
    }

                                                               
    propagated = {}

    for pid in patients:
        acc = set()
        for hid in observed[pid]:
            for anc in ancestors(hid):
                if (
                    anc in terms
                    and depth_from_pheno_root(anc) >= 1
                ):
                    acc.add(anc)
        propagated[pid] = acc

    cluster_by_patient = (
        grouping.set_index("patient_id")[
            "exploratory_hpo_cluster"
        ].to_dict()
    )

    clusters = sorted(
        grouping["exploratory_hpo_cluster"].unique()
    )

    rows = []

    candidate_terms = sorted(
        set().union(*propagated.values())
    )

    for cluster in clusters:
        members = {
            p for p in patients
            if cluster_by_patient[p] == cluster
        }
        rest = set(patients) - members

        for hid in candidate_terms:
                                                                        
            depth = depth_from_pheno_root(hid)
            if depth < 2:
                continue

            a = sum(
                hid in propagated[p]
                for p in members
            )
            b = len(members) - a
            c = sum(
                hid in propagated[p]
                for p in rest
            )
            d = len(rest) - c

            if a == 0:
                continue

            odds, pvalue = fisher_exact(
                [[a, b], [c, d]],
                alternative="greater",
            )

            prev_in = a / len(members)
            prev_out = (
                c / len(rest)
                if len(rest) else 0.0
            )

            rows.append(
                {
                    "cluster": cluster,
                    "hpo_id": hid,
                    "hpo_term": terms[hid]["name"],
                    "depth": depth,
                    "intrinsic_ic": intrinsic_ic(hid),
                    "cluster_n": len(members),
                    "cluster_carriers_n": a,
                    "cluster_prevalence": prev_in,
                    "other_carriers_n": c,
                    "other_prevalence": prev_out,
                    "prevalence_difference": prev_in - prev_out,
                    "odds_ratio": odds,
                    "fisher_p": pvalue,
                }
            )

    enrich = pd.DataFrame(rows)

    if len(enrich):
        enrich["fdr_bh"] = np.nan
        for cl in clusters:
            mask = enrich["cluster"].eq(cl)
            enrich.loc[mask, "fdr_bh"] = bh_fdr(
                enrich.loc[mask, "fisher_p"].values
            )

        enrich = enrich.sort_values(
            [
                "cluster",
                "prevalence_difference",
                "cluster_prevalence",
                "intrinsic_ic",
            ],
            ascending=[True, False, False, False],
        )

    enrich.to_csv(
        outdir / "13_cluster_hierarchy_enrichment.tsv",
        sep="\t",
        index=False,
    )

                      
    exact_by_cluster = []
    hpo_with_cluster = hpo.merge(
        grouping[
            ["patient_id", "exploratory_hpo_cluster"]
        ],
        on="patient_id",
        how="left",
    )

    for cl, sub in hpo_with_cluster.groupby(
        "exploratory_hpo_cluster"
    ):
        members = sorted(
            sub["patient_id"].unique()
        )

        counts = (
            sub.groupby(
                ["hpo_id", "mapped_hpo_term"]
            )["patient_id"]
            .nunique()
            .sort_values(ascending=False)
        )

        recurrent_exact = []
        for (hid, name), n in counts.items():
            if n >= 2:
                recurrent_exact.append(
                    f"{hid}|{name}|{n}/{len(members)}"
                )

        exact_by_cluster.append(
            {
                "cluster": cl,
                "n_patients": len(members),
                "patients": ",".join(map(str, members)),
                "recurrent_exact_hpo_terms": (
                    ";".join(recurrent_exact)
                    if recurrent_exact else "."
                ),
            }
        )

    cluster_summary = pd.DataFrame(
        exact_by_cluster
    )

                                   
    if len(system_summary):
        ss = system_summary.merge(
            grouping[
                ["patient_id", "exploratory_hpo_cluster"]
            ],
            on="patient_id",
            how="left",
        )

        dominant_rows = []

        for cl, sub in ss.groupby(
            "exploratory_hpo_cluster"
        ):
            vc = sub["primary_system"].value_counts()
            dominant_rows.append(
                {
                    "cluster": cl,
                    "dominant_primary_systems": ";".join(
                        f"{name}|{n}"
                        for name, n in vc.items()
                    ),
                }
            )

        cluster_summary = cluster_summary.merge(
            pd.DataFrame(dominant_rows),
            on="cluster",
            how="left",
        )

                                       
    if len(enrich):
        enrich_strings = []
        for cl, sub in enrich.groupby("cluster"):
            top = sub.head(top_terms_per_cluster)
            enrich_strings.append(
                {
                    "cluster": cl,
                    "top_hierarchy_terms": ";".join(
                        f"{r.hpo_id}|{r.hpo_term}|"
                        f"prev={r.cluster_prevalence:.2f}|"
                        f"delta={r.prevalence_difference:.2f}"
                        for r in top.itertuples(index=False)
                    )
                }
            )
        cluster_summary = cluster_summary.merge(
            pd.DataFrame(enrich_strings),
            on="cluster",
            how="left",
        )

    cluster_summary.to_csv(
        outdir / "14_exploratory_cluster_summary.tsv",
        sep="\t",
        index=False,
    )

                                      
    if len(enrich):
        selected = []
        for cl in clusters:
            selected.extend(
                enrich[
                    enrich["cluster"].eq(cl)
                ]
                .head(top_terms_per_cluster)["hpo_id"]
                .tolist()
            )

                                               
        selected = list(dict.fromkeys(selected))

        if selected:
            matrix = pd.DataFrame(
                0,
                index=patients,
                columns=selected,
                dtype=int,
            )

            for pid in patients:
                for hid in selected:
                    matrix.loc[pid, hid] = int(
                        hid in propagated[pid]
                    )

            if "hierarchy_leaf_order" in grouping.columns:
                cluster_order = grouping.sort_values("hierarchy_leaf_order")["patient_id"].tolist()
            else:
                cluster_order = (grouping.sort_values(["exploratory_hpo_cluster", "patient_id"])["patient_id"].tolist())

            matrix = matrix.loc[cluster_order]

            labels = [
                terms[x]["name"]
                for x in selected
            ]

            matrix_export = matrix.copy()
            matrix_export.columns = [
                f"{hid} | {terms[hid]['name']}"
                for hid in selected
            ]
            matrix_export.index.name = "patient_id"
            matrix_export.to_csv(
                outdir / "15_patient_by_enriched_hierarchy_terms.tsv",
                sep="\t",
            )

            fig, ax = plt.subplots(
                figsize=(
                    max(12, 0.65 * len(selected)),
                    8.5,
                )
            )
            im = ax.imshow(
                matrix.values,
                aspect="auto",
                interpolation="nearest",
                cmap="RdYlBu_r",
                vmin=0,
                vmax=1,
            )
            ax.set_yticks(
                np.arange(len(matrix.index))
            )
            ax.set_yticklabels(
                [f"P{x}" for x in matrix.index]
            )
            ax.set_xticks(
                np.arange(len(selected))
            )
            ax.set_xticklabels(
                labels,
                rotation=60,
                ha="right",
            )
            ax.set_xlabel(
                "Hierarchy-propagated HPO concept"
            )
            ax.set_ylabel(
                "Patient (dendrogram leaf order)"
            )
            ax.set_title(
                "Hierarchy-level phenotypes enriched in exploratory clusters"
            )
            fig.colorbar(
                im,
                ax=ax,
                label="Concept present after HPO ancestor propagation",
                fraction=0.03,
                pad=0.02,
            )
            fig.tight_layout()
            fig.savefig(
                outdir / "P11_cluster_enriched_hierarchy_heatmap.png",
                dpi=dpi,
                bbox_inches="tight",
            )
            plt.close(fig)

    return enrich, cluster_summary


                                                                       
                       
                                                                       

def build_patient_trait_summary(
    hpo,
    system_summary,
    grouping,
    top_n_primary_traits,
):
    rows = []

    for pid, sub in hpo.groupby("patient_id"):
        primary = (
            sub[
                sub["analysis_trait_role"].eq(
                    "PRIMARY_DIRECT"
                )
            ]
            .sort_values(
                [
                    "trait_weight",
                    "intrinsic_ic",
                    "mapping_similarity",
                ],
                ascending=False,
            )
        )

        secondary = (
            sub[
                ~sub["analysis_trait_role"].eq(
                    "PRIMARY_DIRECT"
                )
            ]
            .sort_values(
                [
                    "trait_weight",
                    "intrinsic_ic",
                ],
                ascending=False,
            )
        )

        rows.append(
            {
                "patient_id": pid,
                "n_hpo_terms": sub["hpo_id"].nunique(),
                "n_primary_direct_traits": (
                    primary["hpo_id"].nunique()
                ),
                "n_secondary_or_broad_traits": (
                    secondary["hpo_id"].nunique()
                ),
                "top_primary_traits": ";".join(
                    f"{r.hpo_id}|{r.mapped_hpo_term}"
                    for r in primary.head(
                        top_n_primary_traits
                    ).itertuples(index=False)
                ) or ".",
                "secondary_or_broad_traits": ";".join(
                    f"{r.hpo_id}|{r.mapped_hpo_term}|"
                    f"{r.analysis_trait_role}"
                    for r in secondary.itertuples(
                        index=False
                    )
                ) or ".",
            }
        )

    summary = pd.DataFrame(rows)

    summary = summary.merge(
        system_summary,
        on="patient_id",
        how="left",
    )

    grouping_cols = [c for c in [
        "patient_id", "hierarchy_group", "exploratory_hpo_cluster",
        "grouping_strategy", "distance_cut_threshold", "distance_threshold_fraction",
        "selected_k", "selected_silhouette", "best_k_by_silhouette",
        "best_silhouette", "cluster_evidence", "hierarchy_leaf_order",
    ] if c in grouping.columns]
    summary = summary.merge(grouping[grouping_cols], on="patient_id", how="left")

    return summary


                                                                       
      
                                                                       

def main():
    ap = argparse.ArgumentParser()

    ap.add_argument(
        "--input",
        required=True,
        help="patient_hpo_long CSV",
    )
    ap.add_argument(
        "--obo",
        required=True,
        help="hp.obo",
    )
    ap.add_argument(
        "--outdir",
        default="hpo_hierarchy_results",
    )
    ap.add_argument(
        "--min-mapping-similarity",
        type=float,
        default=0.0,
    )
    ap.add_argument(
        "--min-shared-patients",
        type=int,
        default=2,
    )
    ap.add_argument(
        "--secondary-system-share",
        type=float,
        default=0.15,
        help=(
            "Non-primary HPO root branch is called SECONDARY_SYSTEM "
            "when it contributes at least this fraction of the patient's "
            "total weighted system score."
        ),
    )
    ap.add_argument(
        "--k-max",
        type=int,
        default=8,
    )
    ap.add_argument(
        "--robust-silhouette",
        type=float,
        default=0.25,
        help=(
            "Minimum best silhouette required before discrete clusters are "
            "called SUPPORTED. Below this they remain WEAK_EXPLORATORY."
        ),
    )
    ap.add_argument(
        "--grouping-strategy",
        choices=["best_k", "distance_cut"],
        default="distance_cut",
        help="Flat-group labels from silhouette-selected k or from the visible dendrogram distance cut.",
    )
    ap.add_argument(
        "--distance-threshold-fraction",
        type=float,
        default=0.70,
        help="For distance_cut, cut at this fraction of maximum linkage height (default 0.70).",
    )
    ap.add_argument(
        "--distance-threshold",
        type=float,
        default=None,
        help="Optional absolute semantic-distance cut; overrides --distance-threshold-fraction.",
    )
    ap.add_argument(
        "--top-hierarchy-terms-per-cluster",
        type=int,
        default=4,
    )
    ap.add_argument(
        "--top-primary-traits",
        type=int,
        default=5,
    )
    ap.add_argument(
        "--dpi",
        type=int,
        default=300,
    )

    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    terms, alt_to_id, children = parse_obo(
        args.obo
    )

    (
        ancestors,
        descendants,
        intrinsic_ic,
        depth_from_pheno_root,
        root_branches,
        top_level_branches,
        lin_similarity,
    ) = build_ontology_functions(
        terms,
        children,
    )

    hpo, audit = resolve_patient_hpo(
        args.input,
        terms,
        alt_to_id,
        args.min_mapping_similarity,
    )

    if hpo.empty:
        raise RuntimeError(
            "No valid HPO mappings remained after filtering."
        )

    hpo = annotate_term_roles(
        hpo,
        terms,
        ancestors,
        intrinsic_ic,
        depth_from_pheno_root,
        top_level_branches,
    )

    audit.to_csv(
        outdir / "00_mapping_audit.tsv",
        sep="\t",
        index=False,
    )

    hpo.to_csv(
        outdir / "05_patient_hpo_hierarchy_annotated.tsv",
        sep="\t",
        index=False,
    )

    exact_overlap_analysis(
        hpo,
        outdir,
        args.min_shared_patients,
        args.dpi,
    )

    (
        sim_df,
        grouping,
        patient_order,
        cluster_map,
        best_k,
        best_silhouette,
        cluster_strength,
    ) = semantic_similarity_and_clustering(
        hpo,
        lin_similarity,
        outdir,
        args.dpi,
        args.k_max,
        args.robust_silhouette,
        grouping_mode=args.grouping_strategy,
        distance_threshold_fraction=args.distance_threshold_fraction,
        distance_threshold=args.distance_threshold,
    )

    system_long, system_summary = (
        build_system_scores(
            hpo,
            terms,
            root_branches,
            args.secondary_system_share,
        )
    )

    system_long.to_csv(
        outdir / "06_patient_hpo_system_scores_long.tsv",
        sep="\t",
        index=False,
    )

    plot_system_heatmaps(
        system_long,
        patient_order,
        outdir,
        args.dpi,
    )

    enrich, cluster_summary = (
        hierarchy_cluster_interpretation(
            hpo,
            grouping,
            terms,
            ancestors,
            intrinsic_ic,
            depth_from_pheno_root,
            system_summary,
            outdir,
            args.dpi,
            args.top_hierarchy_terms_per_cluster,
        )
    )

    patient_summary = build_patient_trait_summary(
        hpo,
        system_summary,
        grouping,
        args.top_primary_traits,
    )

    patient_summary.to_csv(
        outdir / "16_patient_primary_secondary_trait_summary.tsv",
        sep="\t",
        index=False,
    )

                                 
    n_patients = hpo["patient_id"].nunique()
    n_terms = hpo["hpo_id"].nunique()
    n_secondary_hpo = int(
        hpo["hpo_secondary_consequence"].sum()
    )
    n_broad = int(
        hpo[
            "observed_ancestor_of_another_patient_term"
        ].sum()
    )

    with open(
        outdir / "RUN_SUMMARY.txt",
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write(
            f"Patients: {n_patients}\n"
            f"Unique mapped HPO terms: {n_terms}\n"
            f"HPO secondary_consequence observations: {n_secondary_hpo}\n"
            f"Observed broad ancestor observations: {n_broad}\n"
            f"Selected hierarchy groups: {best_k}\n"
            f"Best silhouette: {best_silhouette:.6f}\n"
            f"Cluster evidence: {cluster_strength}\n"
            f"Robust-silhouette threshold: {args.robust_silhouette}\n"
            "\n"
            "Interpretation:\n"
            "SUPPORTED means the semantic profiles provide at least the requested\n"
            "silhouette evidence for discrete groups. WEAK_EXPLORATORY means the\n"
            "clusters are useful only for visualization/hypothesis generation and\n"
            "should NOT yet contribute a causal ranking bonus.\n"
        )

    print("=" * 72)
    print("HPO hierarchy analysis complete")
    print("=" * 72)
    print(f"Patients: {n_patients}")
    print(f"Unique HPO terms: {n_terms}")
    print(f"Selected hierarchy groups: {best_k}")
    print(f"Best silhouette: {best_silhouette:.4f}")
    print(f"Cluster evidence: {cluster_strength}")
    print()
    print("Hierarchy branch grouping:")
    for row in cluster_summary.itertuples(index=False):
        print(
            f"Cluster {row.cluster}: "
            f"{row.patients}"
        )
    print()
    print(
        f"Outputs written to: {outdir.resolve()}"
    )


if __name__ == "__main__":
    main()
