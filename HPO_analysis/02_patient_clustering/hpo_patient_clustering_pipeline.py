                      
"""
HPO patient clustering benchmark and analysis.

Benchmarks:
  1) Exact HPO Jaccard
  2) Broad ancestor Jaccard
  3) Ontology-semantic simGIC (ancestor closure + cohort information content)
  4) Organ/system-level Jaccard (direct children of HP:0000118)

Then selects the best non-singleton solution using silhouette score,
checks perturbation stability, and produces a complete plot/table suite.

Designed for patient_hpo_long-style tables where HPO IDs may be stored
directly in hpo_term or as the first object in top_hpo_candidates.
"""

import argparse
import ast
import json
import math
import re
import unicodedata
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, cut_tree, dendrogram, cophenet
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr, fisher_exact
from sklearn.metrics import silhouette_score, adjusted_rand_score

try:
    import networkx as nx
except Exception:
    nx = None


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--hpo-long", required=True, help="Long-format patient/HPO CSV")
    p.add_argument("--obo", required=True, help="hp.obo")
    p.add_argument("--outdir", required=True)
    p.add_argument("--mapping-overrides", default=None,
                   help="Optional TSV with columns phrase,hpo_id,reason")
    p.add_argument("--max-k", type=int, default=8)
    p.add_argument("--n-bootstrap", type=int, default=300)
    p.add_argument("--keep-prob", type=float, default=0.80,
                   help="Fraction of patient HPO terms retained in stability perturbations")
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def norm_text(s):
    s = "" if pd.isna(s) else str(s)
    s = unicodedata.normalize("NFKD", s.lower().strip())
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def parse_obo(path):
    terms = {}
    parents = defaultdict(set)
    alt_to_id = {}
    block = None
    in_term = False

    def save(b):
        if not b or not b.get("id"):
            return
        tid = b["id"]
        terms[tid] = b
        for x in b.get("is_a", []):
            parents[tid].add(x.split(" ! ")[0].strip())
        for alt in b.get("alt_id", []):
            alt_to_id[alt] = tid

    with open(path, encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line == "[Term]":
                save(block)
                block = {"is_a": [], "alt_id": [], "synonym": []}
                in_term = True
                continue
            if line.startswith("[") and line != "[Term]":
                save(block)
                block = None
                in_term = False
                continue
            if in_term and ": " in line:
                k, v = line.split(": ", 1)
                if k in {"is_a", "alt_id", "synonym"}:
                    block.setdefault(k, []).append(v)
                else:
                    block[k] = v
        save(block)

    children = defaultdict(set)
    for c, ps in parents.items():
        for p in ps:
            children[p].add(c)
    return terms, parents, children, alt_to_id


def parse_candidate_list(x):
    if pd.isna(x):
        return []
    for parser in (json.loads, ast.literal_eval):
        try:
            y = parser(x)
            if isinstance(y, list):
                return y
        except Exception:
            pass
    return []


def load_mappings(csv_path, terms, alt_to_id, overrides_path=None):
    df = pd.read_csv(csv_path)

    if "patient_id" not in df.columns:
        raise ValueError("Input must contain patient_id")

    if "phrase" not in df.columns:
        if "clinical_phenotype" in df.columns:
            df["phrase"] = df["clinical_phenotype"]
        else:
            raise ValueError("Input must contain phrase or clinical_phenotype")

    cand_col = "top_hpo_candidates" if "top_hpo_candidates" in df.columns else None

    extracted = []
    for _, r in df.iterrows():
        direct = r.get("hpo_term", np.nan)
        direct = str(direct).strip() if not pd.isna(direct) else ""
        hpo = None
        label = None
        sim = np.nan
        source = None

        if re.fullmatch(r"HP:\d{7}", direct):
            hpo = alt_to_id.get(direct, direct)
            label = terms.get(hpo, {}).get("name")
            sim = 1.0
            source = "hpo_term"
        elif cand_col:
            cands = parse_candidate_list(r.get(cand_col))
            if cands:
                hpo = cands[0].get("hpo_id")
                hpo = alt_to_id.get(hpo, hpo)
                label = cands[0].get("term") or terms.get(hpo, {}).get("name")
                sim = cands[0].get("similarity", np.nan)
                source = "top_candidate"

        extracted.append((hpo, label, sim, source))

    df[["mapped_hpo", "candidate_label", "candidate_similarity", "mapping_source"]] = pd.DataFrame(
        extracted, index=df.index
    )

    override_reason = pd.Series("", index=df.index, dtype=object)
    if overrides_path:
        ov = pd.read_csv(overrides_path, sep="\t")
        required = {"phrase", "hpo_id"}
        if not required.issubset(ov.columns):
            raise ValueError("Overrides TSV must contain phrase and hpo_id")
        omap = {norm_text(r["phrase"]): r for _, r in ov.iterrows()}
        for idx, r in df.iterrows():
            key = norm_text(r["phrase"])
            if key in omap:
                x = omap[key]
                hid = alt_to_id.get(str(x["hpo_id"]), str(x["hpo_id"]))
                df.at[idx, "mapped_hpo"] = hid
                df.at[idx, "mapping_source"] = "override"
                override_reason.at[idx] = str(x.get("reason", ""))
    df["override_reason"] = override_reason

    df["obo_label"] = df["mapped_hpo"].map(lambda x: terms.get(x, {}).get("name") if pd.notna(x) else None)
    df["valid_hpo"] = df["mapped_hpo"].map(lambda x: bool(pd.notna(x) and x in terms))
    df["needs_review"] = (
        (~df["valid_hpo"]) |
        ((df["mapping_source"] == "top_candidate") &
         (pd.to_numeric(df["candidate_similarity"], errors="coerce").fillna(0) < 0.90))
    )
    return df


def make_graph_helpers(parents, children):
    @lru_cache(None)
    def ancestors(t):
        out = {t}
        stack = [t]
        while stack:
            x = stack.pop()
            for p in parents.get(x, ()):
                if p not in out:
                    out.add(p)
                    stack.append(p)
        return frozenset(out)

    def descendants(root):
        out = {root}
        stack = [root]
        while stack:
            x = stack.pop()
            for c in children.get(x, ()):
                if c not in out:
                    out.add(c)
                    stack.append(c)
        return out

    return ancestors, descendants


def jaccard(a, b):
    u = a | b
    return len(a & b) / len(u) if u else 0.0


def similarity_matrix_from_sets(pids, sets):
    n = len(pids)
    S = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            s = jaccard(sets[pids[i]], sets[pids[j]])
            S[i, j] = S[j, i] = s
    return S


def build_representations(patient_terms, pids, root, root_children, phen_desc, ancestors):
    exact_sets = {pid: set(patient_terms[pid]) for pid in pids}

    broad_sets = {}
    for pid in pids:
        cl = set()
        for t in exact_sets[pid]:
            cl.update(set(ancestors(t)) & phen_desc)
        cl.discard(root)
        broad_sets[pid] = cl

    root_children_set = set(root_children)
    organ_sets = {}
    for pid in pids:
        x = set()
        for t in exact_sets[pid]:
            x.update(root_children_set.intersection(ancestors(t)))
        organ_sets[pid] = x

    return exact_sets, broad_sets, organ_sets


def semantic_simgic(patient_terms, pids, phen_desc, ancestors):
    closures = {}
    for pid in pids:
        cl = set()
        for t in patient_terms[pid]:
            cl.update(set(ancestors(t)) & phen_desc)
        closures[pid] = cl

    all_terms = set().union(*closures.values()) if closures else set()
    freq = {}
    for t in all_terms:
        freq[t] = sum(t in closures[pid] for pid in pids)
    n = len(pids)
    ic = {t: -math.log(freq[t] / n) if freq[t] else 0.0 for t in all_terms}

    S = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = closures[pids[i]], closures[pids[j]]
            union = a | b
            inter = a & b
            den = sum(ic.get(t, 0.0) for t in union)
            num = sum(ic.get(t, 0.0) for t in inter)
            s = num / den if den > 0 else 0.0
            S[i, j] = S[j, i] = s
    return S


def distance_from_similarity(S):
    D = 1.0 - S
    np.fill_diagonal(D, 0.0)
    return np.clip(D, 0.0, 1.0)


def cluster_eval(S, max_k):
    D = distance_from_similarity(S)
    condensed = squareform(D, checks=False)
    Z = linkage(condensed, method="average")
    coph, _ = cophenet(Z, condensed)
    rows = []
    upper_k = min(max_k, S.shape[0] - 1)
    for k in range(2, upper_k + 1):
        lab = cut_tree(Z, n_clusters=[k]).reshape(-1) + 1
        sizes = pd.Series(lab).value_counts()
        sil = silhouette_score(D, lab, metric="precomputed")
        rows.append({
            "k": k,
            "silhouette": sil,
            "min_cluster_size": int(sizes.min()),
            "max_cluster_size": int(sizes.max()),
            "singletons": int((sizes == 1).sum())
        })
    return D, Z, float(coph), pd.DataFrame(rows)


def pcoa(D):
    n = D.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1]
    vals = vals[order]
    vecs = vecs[:, order]
    pos = vals > 1e-12
    vals_pos = vals[pos]
    vecs_pos = vecs[:, pos]
    coords = vecs_pos * np.sqrt(vals_pos)
    if coords.shape[1] < 2:
        coords = np.pad(coords, ((0, 0), (0, 2 - coords.shape[1])))
    frac = vals_pos / vals_pos.sum() if vals_pos.sum() else np.zeros_like(vals_pos)
    return coords[:, :2], frac[:2] if len(frac) >= 2 else np.pad(frac, (0, 2-len(frac)))


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n)
    cur = 1.0
    for i in range(n - 1, -1, -1):
        cur = min(cur, ranked[i] * n / (i + 1))
        q[order[i]] = cur
    return np.clip(q, 0, 1)


def short_organ_name(name):
    x = name.replace("Abnormality of the ", "").replace("Abnormality of ", "")
    x = x.replace("system", "").strip()
    return x[:1].upper() + x[1:]


def save_fig(path):
    plt.tight_layout()
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()


def main():
    args = parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    terms, parents, children, alt_to_id = parse_obo(args.obo)
    root = "HP:0000118"
    if root not in terms:
        raise ValueError("HP:0000118 Phenotypic abnormality not found in OBO")

    ancestors, descendants = make_graph_helpers(parents, children)
    phen_desc = descendants(root)
    root_children = sorted(children[root])

    mapped = load_mappings(args.hpo_long, terms, alt_to_id, args.mapping_overrides)
    mapped.to_csv(out / "mapping_audit.csv", index=False)

    usable = mapped[mapped["valid_hpo"]].copy()
    patient_terms = {
        int(pid): set(g["mapped_hpo"].dropna().astype(str))
        for pid, g in usable.groupby("patient_id")
    }
    pids = sorted(patient_terms)
    if len(pids) < 4:
        raise ValueError("Need at least 4 patients with valid HPO terms")

    exact_sets, broad_sets, organ_sets = build_representations(
        patient_terms, pids, root, root_children, phen_desc, ancestors
    )

    methods = {
        "Exact Jaccard": similarity_matrix_from_sets(pids, exact_sets),
        "Broad ancestor Jaccard": similarity_matrix_from_sets(pids, broad_sets),
        "Ontology semantic simGIC": semantic_simgic(patient_terms, pids, phen_desc, ancestors),
        "Organ-system Jaccard": similarity_matrix_from_sets(pids, organ_sets),
    }

    bench_rows = []
    sil_rows = []
    method_objects = {}

    for name, S in methods.items():
        D, Z, coph, ev = cluster_eval(S, args.max_k)
        ev["method"] = name
        sil_rows.append(ev)
        eligible = ev[(ev["singletons"] == 0) & (ev["min_cluster_size"] >= 2)]
        if eligible.empty:
            best = ev.loc[ev["silhouette"].idxmax()]
        else:
            best = eligible.loc[eligible["silhouette"].idxmax()]
        vals = S[np.triu_indices_from(S, 1)]
        bench_rows.append({
            "method": name,
            "best_k_non_singleton": int(best["k"]),
            "best_silhouette": float(best["silhouette"]),
            "zero_similarity_pairs_pct": 100.0 * float(np.mean(vals <= 1e-12)),
            "mean_pairwise_similarity": float(np.mean(vals)),
            "median_pairwise_similarity": float(np.median(vals)),
            "p90_pairwise_similarity": float(np.quantile(vals, 0.90)),
            "cophenetic_correlation": coph,
            "unique_pairwise_similarity_values": int(len(np.unique(np.round(vals, 6))))
        })
        method_objects[name] = {"S": S, "D": D, "Z": Z, "eval": ev}

    benchmark = pd.DataFrame(bench_rows)
    silhouette_df = pd.concat(sil_rows, ignore_index=True)

                                                                                      
    rng = np.random.default_rng(args.seed)
    stab_rows = []
    tri = np.triu_indices(len(pids), 1)
    for r in range(args.n_bootstrap):
        perturbed = {}
        for pid in pids:
            arr = list(patient_terms[pid])
            kept = [t for t in arr if rng.random() < args.keep_prob]
            if not kept:
                kept = [arr[int(rng.integers(len(arr)))]]
            perturbed[pid] = set(kept)

        ex, br, org = build_representations(
            perturbed, pids, root, root_children, phen_desc, ancestors
        )
        perturbed_methods = {
            "Exact Jaccard": similarity_matrix_from_sets(pids, ex),
            "Broad ancestor Jaccard": similarity_matrix_from_sets(pids, br),
            "Ontology semantic simGIC": semantic_simgic(perturbed, pids, phen_desc, ancestors),
            "Organ-system Jaccard": similarity_matrix_from_sets(pids, org),
        }

        for name, S2 in perturbed_methods.items():
            base_v = methods[name][tri]
            test_v = S2[tri]
            rho = spearmanr(base_v, test_v).statistic
            stab_rows.append({"replicate": r + 1, "method": name, "spearman_rho": rho})

    stability = pd.DataFrame(stab_rows)
    stab_summary = stability.groupby("method")["spearman_rho"].agg(
        stability_mean="mean", stability_median="median",
        stability_q10=lambda x: x.quantile(.10),
        stability_q90=lambda x: x.quantile(.90)
    ).reset_index()
    benchmark = benchmark.merge(stab_summary, on="method", how="left")

                                                                     
    benchmark = benchmark.sort_values(
        ["best_silhouette", "stability_mean"], ascending=False
    ).reset_index(drop=True)
    benchmark["rank"] = np.arange(1, len(benchmark) + 1)
    winner = benchmark.iloc[0]["method"]
    best_k = int(benchmark.iloc[0]["best_k_non_singleton"])

    benchmark.to_csv(out / "method_benchmark.csv", index=False)
    silhouette_df.to_csv(out / "silhouette_by_k.csv", index=False)
    stability.to_csv(out / "perturbation_stability.csv", index=False)

                                   
    for name, S in methods.items():
        safe = re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")
        pd.DataFrame(S, index=pids, columns=pids).to_csv(out / f"similarity_{safe}.csv")

                        
    win = method_objects[winner]
    labels = cut_tree(win["Z"], n_clusters=[best_k]).reshape(-1) + 1
    cluster_map = {pid: int(lab) for pid, lab in zip(pids, labels)}

                                    
    organ_names = {o: terms[o]["name"] for o in root_children}
    patient_rows = []
    for pid in pids:
        osys = sorted(organ_sets[pid])
        patient_rows.append({
            "patient_id": pid,
            "cluster": cluster_map[pid],
            "n_hpo_terms": len(patient_terms[pid]),
            "hpo_ids": ";".join(sorted(patient_terms[pid])),
            "hpo_labels": ";".join(terms[t].get("name", t) for t in sorted(patient_terms[pid])),
            "organ_system_ids": ";".join(osys),
            "organ_systems": ";".join(organ_names[o] for o in osys),
        })
    patient_out = pd.DataFrame(patient_rows)

                               
    prev_rows = []
    for c in sorted(set(labels)):
        members = [pid for pid in pids if cluster_map[pid] == c]
        for o in root_children:
            n_in = sum(o in organ_sets[pid] for pid in members)
            n_out = sum(o in organ_sets[pid] for pid in pids if cluster_map[pid] != c)
            if n_in == 0 and n_out == 0:
                continue
            a = n_in
            b = len(members) - n_in
            c_out = n_out
            d = (len(pids) - len(members)) - n_out
            odds, pval = fisher_exact([[a, b], [c_out, d]], alternative="greater")
            prev_rows.append({
                "cluster": c,
                "cluster_size": len(members),
                "organ_id": o,
                "organ": organ_names[o],
                "n_in_cluster": n_in,
                "prevalence_in_cluster": n_in / len(members),
                "n_outside_cluster": n_out,
                "prevalence_outside_cluster": n_out / (len(pids) - len(members)),
                "odds_ratio": odds,
                "fisher_p": pval,
            })
    prev = pd.DataFrame(prev_rows)
    prev["fdr_q"] = bh_adjust(prev["fisher_p"].values)
    prev.to_csv(out / "cluster_organ_prevalence_and_enrichment.csv", index=False)

                                 
    sig = {}
    for c in sorted(set(labels)):
        x = prev[prev["cluster"] == c].sort_values(
            ["prevalence_in_cluster", "odds_ratio", "n_in_cluster"],
            ascending=[False, False, False]
        )
        top = [short_organ_name(v) for v in x.head(3)["organ"]]
        sig[c] = " + ".join(top)
    patient_out["cluster_signature"] = patient_out["cluster"].map(sig)
    patient_out.to_csv(out / "patient_clusters.csv", index=False)

                      
    cluster_summary = patient_out.groupby(["cluster", "cluster_signature"]).agg(
        n_patients=("patient_id", "size"),
        patients=("patient_id", lambda x: ",".join(map(str, sorted(x)))),
        median_hpo_terms=("n_hpo_terms", "median")
    ).reset_index()
    cluster_summary.to_csv(out / "cluster_summary.csv", index=False)

                                                                                               
    if args.mapping_overrides:
        raw_mapped = load_mappings(args.hpo_long, terms, alt_to_id, None)
        raw_usable = raw_mapped[raw_mapped["valid_hpo"]]
        raw_pt = {int(pid): set(g["mapped_hpo"].dropna().astype(str))
                  for pid, g in raw_usable.groupby("patient_id")}
        if sorted(raw_pt) == pids:
            _, _, raw_org = build_representations(
                raw_pt, pids, root, root_children, phen_desc, ancestors
            )
            rawS = similarity_matrix_from_sets(pids, raw_org)
            rawD = distance_from_similarity(rawS)
            rawZ = linkage(squareform(rawD, checks=False), method="average")
            raw_labels = cut_tree(rawZ, n_clusters=[best_k]).reshape(-1) + 1
            ari = adjusted_rand_score(labels, raw_labels)
            pd.DataFrame({
                "patient_id": pids,
                "cluster_with_overrides": labels,
                "cluster_without_overrides": raw_labels
            }).to_csv(out / "mapping_override_sensitivity.csv", index=False)
            with open(out / "mapping_override_sensitivity.txt", "w", encoding="utf-8") as f:
                f.write(f"Adjusted Rand Index: {ari:.6f}\n")

                                 
                             
    counts = patient_out.sort_values("patient_id")
    plt.figure(figsize=(10, 5))
    plt.bar(counts["patient_id"].astype(str), counts["n_hpo_terms"])
    plt.xlabel("Patient")
    plt.ylabel("Number of HPO terms")
    plt.title("Phenotype annotation depth per patient")
    save_fig(out / "01_hpo_terms_per_patient.png")

                          
    conf = pd.to_numeric(mapped["candidate_similarity"], errors="coerce").dropna()
    plt.figure(figsize=(8, 5))
    plt.hist(conf, bins=np.linspace(0.6, 1.01, 18))
    plt.axvline(0.90, linestyle="--")
    plt.xlabel("Top-candidate mapping similarity")
    plt.ylabel("Number of phenotype rows")
    plt.title("HPO mapping confidence audit")
    save_fig(out / "02_mapping_confidence_histogram.png")

                                         
    plt.figure(figsize=(9, 6))
    for name, S in methods.items():
        vals = S[tri]
        plt.hist(vals, bins=np.linspace(0, 1, 31), histtype="step",
                 linewidth=1.6, label=name)
    plt.xlabel("Patient-patient similarity")
    plt.ylabel("Pair count")
    plt.title("Pairwise HPO similarity distributions")
    plt.legend()
    save_fig(out / "03_similarity_distributions.png")

                       
    z = benchmark.sort_values("zero_similarity_pairs_pct", ascending=True)
    plt.figure(figsize=(9, 5))
    plt.barh(z["method"], z["zero_similarity_pairs_pct"])
    plt.xlabel("Patient pairs with zero similarity (%)")
    plt.title("Representation sparsity")
    save_fig(out / "04_zero_similarity_pairs.png")

                       
    plt.figure(figsize=(9, 6))
    for name in methods:
        x = silhouette_df[silhouette_df["method"] == name]
        plt.plot(x["k"], x["silhouette"], marker="o", label=name)
    plt.xlabel("Number of clusters (k)")
    plt.ylabel("Silhouette score")
    plt.title("Cluster separation across HPO representations")
    plt.legend()
    save_fig(out / "05_silhouette_vs_k.png")

                 
    order = benchmark.sort_values("stability_mean", ascending=False)["method"].tolist()
    data = [stability.loc[stability["method"] == x, "spearman_rho"].dropna().values for x in order]
    plt.figure(figsize=(10, 6))
    plt.boxplot(data, tick_labels=order, vert=False)
    plt.xlabel("Spearman correlation with original pairwise similarities")
    plt.title(f"Similarity stability after {int((1-args.keep_prob)*100)}% HPO-term dropout")
    save_fig(out / "06_perturbation_stability.png")

                         
    plt.figure(figsize=(11, 6))
    dendrogram(win["Z"], labels=[f"P{x}" for x in pids], leaf_rotation=90)
    plt.ylabel("Jaccard distance")
    plt.title(f"Winning dendrogram: {winner}, average linkage")
    save_fig(out / "07_winner_dendrogram.png")

                           
    dd = dendrogram(win["Z"], no_plot=True)
    leaf_idx = dd["leaves"]
    leaf_pids = [pids[i] for i in leaf_idx]

                                 
    Sordered = win["S"][np.ix_(leaf_idx, leaf_idx)]
    plt.figure(figsize=(9, 8))
    im = plt.imshow(Sordered, aspect="auto")
    plt.colorbar(im, label="Similarity")
    plt.xticks(range(len(leaf_pids)), [f"P{x}" for x in leaf_pids], rotation=90)
    plt.yticks(range(len(leaf_pids)), [f"P{x}" for x in leaf_pids])
    plt.title(f"Patient similarity heatmap — {winner}")
    save_fig(out / "08_winner_similarity_heatmap.png")

                               
    overall_org_freq = {o: sum(o in organ_sets[p] for p in pids) for o in root_children}
    org_order = sorted(root_children, key=lambda o: (-overall_org_freq[o], organ_names[o]))
    mat = np.array([[1 if o in organ_sets[p] else 0 for o in org_order] for p in leaf_pids])
    plt.figure(figsize=(13, 8))
    im = plt.imshow(mat, aspect="auto")
    plt.colorbar(im, label="Present")
    plt.xticks(range(len(org_order)), [short_organ_name(organ_names[o]) for o in org_order],
               rotation=70, ha="right")
    plt.yticks(range(len(leaf_pids)), [f"P{x}" for x in leaf_pids])
    plt.title("Patient × top-level HPO organ/system profile")
    save_fig(out / "09_patient_organ_heatmap.png")

             
    coords, frac = pcoa(win["D"])
    plt.figure(figsize=(8, 7))
    plt.scatter(coords[:, 0], coords[:, 1], c=labels, s=80)
    for i, pid in enumerate(pids):
        plt.annotate(f"P{pid}", (coords[i, 0], coords[i, 1]), xytext=(4, 4),
                     textcoords="offset points", fontsize=8)
    plt.xlabel(f"PCoA1 ({frac[0]*100:.1f}% positive inertia)")
    plt.ylabel(f"PCoA2 ({frac[1]*100:.1f}% positive inertia)")
    plt.title(f"PCoA of {winner} distance")
    save_fig(out / "10_winner_pcoa.png")

                                           
    clusters = sorted(set(labels))
    prevalence = np.array([
        [
            sum(o in organ_sets[p] for p in pids if cluster_map[p] == c) /
            sum(cluster_map[p] == c for p in pids)
            for o in org_order
        ]
        for c in clusters
    ])
    plt.figure(figsize=(13, 5.5))
    im = plt.imshow(prevalence, aspect="auto", vmin=0, vmax=1)
    plt.colorbar(im, label="Fraction of cluster")
    plt.xticks(range(len(org_order)), [short_organ_name(organ_names[o]) for o in org_order],
               rotation=70, ha="right")
    plt.yticks(range(len(clusters)), [f"C{x}" for x in clusters])
    plt.title("Organ/system prevalence by patient cluster")
    save_fig(out / "11_cluster_organ_prevalence.png")

                                       
    sim_rows = []
    for c in clusters:
        idx = [i for i, pid in enumerate(pids) if cluster_map[pid] == c]
        if len(idx) > 1:
            vals = win["S"][np.ix_(idx, idx)][np.triu_indices(len(idx), 1)]
            mean_s = float(np.mean(vals))
        else:
            mean_s = np.nan
        sim_rows.append((c, mean_s))
    plt.figure(figsize=(8, 5))
    plt.bar([f"C{x[0]}" for x in sim_rows], [x[1] for x in sim_rows])
    plt.xlabel("Cluster")
    plt.ylabel("Mean within-cluster similarity")
    plt.title("Phenotypic cohesion of winning clusters")
    save_fig(out / "12_within_cluster_similarity.png")

                                        
    if nx is not None:
        G = nx.Graph()
        for pid in pids:
            G.add_node(pid, cluster=cluster_map[pid])
        for i, pid in enumerate(pids):
            order = np.argsort(win["S"][i])[::-1]
            added = 0
            for j in order:
                if j == i:
                    continue
                s = float(win["S"][i, j])
                if s <= 0:
                    continue
                G.add_edge(pid, pids[j], weight=s)
                added += 1
                if added >= 2:
                    break
        pos = nx.spring_layout(G, seed=args.seed, weight="weight")
        plt.figure(figsize=(9, 8))
        weights = [1 + 4 * G[u][v]["weight"] for u, v in G.edges()]
        nx.draw_networkx_edges(G, pos, width=weights, alpha=0.45)
        nx.draw_networkx_nodes(
            G, pos,
            node_color=[cluster_map[n] for n in G.nodes()],
            node_size=650
        )
        nx.draw_networkx_labels(G, pos, labels={n: f"P{n}" for n in G.nodes()}, font_size=9)
        plt.title("Phenotype-similarity nearest-neighbor network")
        plt.axis("off")
        save_fig(out / "13_similarity_network.png")

                  
    low = mapped[mapped["needs_review"]][
        ["patient_id", "phrase", "mapped_hpo", "obo_label",
         "candidate_similarity", "mapping_source", "override_reason"]
    ].copy()
    low.to_csv(out / "mapping_rows_needing_review.csv", index=False)

    with open(out / "analysis_summary.txt", "w", encoding="utf-8") as f:
        f.write(f"Winner: {winner}\n")
        f.write(f"Selected k: {best_k}\n")
        f.write("Clustering: average-linkage hierarchical clustering\n")
        f.write(f"Best silhouette: {benchmark.iloc[0]['best_silhouette']:.6f}\n")
        f.write(f"Mean perturbation stability rho: {benchmark.iloc[0]['stability_mean']:.6f}\n")
        f.write(f"Zero-similarity patient pairs: {benchmark.iloc[0]['zero_similarity_pairs_pct']:.2f}%\n")
        f.write(f"Patients: {len(pids)}\n")
        f.write(f"Usable HPO rows: {len(usable)}\n")
        f.write(f"Rows flagged for mapping review: {int(mapped['needs_review'].sum())}\n\n")
        f.write("Cluster signatures:\n")
        for c in sorted(sig):
            mem = sorted(patient_out.loc[patient_out["cluster"] == c, "patient_id"].tolist())
            f.write(f"  C{c}: {sig[c]} | patients {mem}\n")

    print(f"Winner: {winner}")
    print(f"k={best_k}")
    print(benchmark.to_string(index=False))
    print(f"Results written to: {out}")


if __name__ == "__main__":
    main()
