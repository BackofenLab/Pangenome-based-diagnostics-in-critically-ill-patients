                      
"""Recreate clustering figures from saved CSV results in PNG and SVG formats."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["svg.fonttype"] = "none"
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform


METHODS = {
    "Exact Jaccard": "similarity_exact_jaccard.csv",
    "Broad ancestor Jaccard": "similarity_broad_ancestor_jaccard.csv",
    "Ontology semantic simGIC": "similarity_ontology_semantic_simgic.csv",
    "Organ-system Jaccard": "similarity_organ_system_jaccard.csv",
}

SAMPLE_CODES = {i: f"SAMPLE_{i:03d}" for i in range(1, 24)}


def patient_label(patient_id):
    code = SAMPLE_CODES.get(int(patient_id))
    return f"P{patient_id} ({code})" if code else f"P{patient_id}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).parent / "HPO_patient_clustering_analysis_bundle/HPO_patient_clustering_analysis/results"
    parser.add_argument("--results", type=Path, default=default, help="Folder containing pipeline CSV results")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "replotted_figures", help="Separate output folder")
    args = parser.parse_args()
    if args.results.resolve() == args.output.resolve():
        parser.error("The output folder must differ from the results folder.")
    args.output.mkdir(parents=True, exist_ok=True)

    def read(name):
        return pd.read_csv(args.results / name)

    def save(name):
        plt.tight_layout()
        for ext in ("png", "svg"):
            plt.savefig(args.output / f"{name}.{ext}", dpi=300, bbox_inches="tight")
        plt.close()

    patients = read("patient_clusters.csv").sort_values("patient_id")
    bench = read("method_benchmark.csv").sort_values("rank")
    silhouette = read("silhouette_by_k.csv")
    stability = read("perturbation_stability.csv")
    audit = read("mapping_audit.csv")
    prev = read("cluster_organ_prevalence_and_enrichment.csv")
    matrices = {name: pd.read_csv(args.results / file, index_col=0) for name, file in METHODS.items()}
    for matrix in matrices.values():
        matrix.index = matrix.index.astype(str)
        matrix.columns = matrix.columns.astype(str)
    winner = bench.iloc[0]["method"]
    matrix = matrices[winner]
    ids = matrix.index.astype(str).tolist()
    S = matrix.loc[ids, ids].to_numpy(dtype=float)
    D = np.clip(1 - S, 0, 1)
    np.fill_diagonal(D, 0)
    Z = linkage(squareform(D, checks=False), method="average")
    order = dendrogram(Z, no_plot=True)["leaves"]
    ordered_ids = [ids[i] for i in order]
    patients["patient_id"] = patients["patient_id"].astype(str)
    patients = patients.set_index("patient_id").loc[ids]
    tri = np.triu_indices(len(ids), 1)

    plt.figure(figsize=(12, 5)); plt.bar([patient_label(p) for p in ids], patients["n_hpo_terms"]); plt.xticks(rotation=90); plt.xlabel("Patient"); plt.ylabel("Number of HPO terms"); plt.title("Phenotype annotation depth per patient"); save("01_hpo_terms_per_patient")
    conf = pd.to_numeric(audit["candidate_similarity"], errors="coerce").dropna()
    plt.figure(figsize=(8, 5)); plt.hist(conf, bins=np.linspace(0.6, 1.01, 18)); plt.axvline(0.9, linestyle="--"); plt.xlabel("Top-candidate mapping similarity"); plt.ylabel("Number of phenotype rows"); plt.title("HPO mapping confidence audit"); save("02_mapping_confidence_histogram")
    plt.figure(figsize=(9, 6))
    for name, m in matrices.items():
        plt.hist(m.to_numpy()[tri], bins=np.linspace(0, 1, 31), histtype="step", linewidth=1.6, label=name)
    plt.xlabel("Patient-patient similarity"); plt.ylabel("Pair count"); plt.title("Pairwise HPO similarity distributions"); plt.legend(); save("03_similarity_distributions")
    b = bench.sort_values("zero_similarity_pairs_pct")
    plt.figure(figsize=(9, 5)); plt.barh(b["method"], b["zero_similarity_pairs_pct"]); plt.xlabel("Patient pairs with zero similarity (%)"); plt.title("Representation sparsity"); save("04_zero_similarity_pairs")
    plt.figure(figsize=(9, 6))
    for name, group in silhouette.groupby("method", sort=False):
        plt.plot(group["k"], group["silhouette"], marker="o", label=name)
    plt.xlabel("Number of clusters (k)"); plt.ylabel("Silhouette score"); plt.title("Cluster separation across HPO representations"); plt.legend(); save("05_silhouette_vs_k")
    names = bench.sort_values("stability_mean", ascending=False)["method"].tolist()
    plt.figure(figsize=(7.5, 6)); plt.boxplot([stability.loc[stability.method == n, "spearman_rho"].dropna() for n in names], vert=False, labels=names); plt.xlabel("Spearman correlation with original similarities"); plt.title("Similarity stability after HPO-term dropout"); save("06_perturbation_stability")
    plt.figure(figsize=(12, 6)); dendrogram(Z, labels=[patient_label(x) for x in ids], leaf_rotation=90); plt.ylabel("Distance (1 - similarity)"); plt.title(f"Dendrogram: {winner}, average linkage"); save("07_winner_dendrogram")
    plt.figure(figsize=(10, 9)); plt.imshow(S[np.ix_(order, order)], aspect="auto"); plt.colorbar(label="Similarity"); plt.xticks(range(len(ids)), [patient_label(x) for x in ordered_ids], rotation=90); plt.yticks(range(len(ids)), [patient_label(x) for x in ordered_ids]); plt.title(f"Patient similarity: {winner}"); save("08_winner_similarity_heatmap")

    def split(value):
        return set(str(value).split(";")) if pd.notna(value) and str(value) else set()
    organ_sets = patients["organ_systems"].map(split)
    organs = sorted(set().union(*organ_sets), key=lambda x: (-sum(x in s for s in organ_sets), x))
    short = lambda x: x.replace("Abnormality of the ", "").replace("Abnormality of ", "").replace(" system", "")
    data = np.array([[int(o in organ_sets.loc[p]) for o in organs] for p in ordered_ids])
    plt.figure(figsize=(13, 8)); plt.imshow(data, aspect="auto"); plt.colorbar(label="Present"); plt.xticks(range(len(organs)), [short(o) for o in organs], rotation=70, ha="right"); plt.yticks(range(len(ids)), [patient_label(x) for x in ordered_ids]); plt.title("Patient × top-level HPO organ/system profile"); save("09_patient_organ_heatmap")
    n = len(ids); H = np.eye(n) - np.ones((n, n)) / n
    vals, vecs = np.linalg.eigh(-0.5 * H @ (D ** 2) @ H); ix = np.argsort(vals)[::-1]; vals, vecs = vals[ix], vecs[:, ix]; positive = vals > 1e-12
    coords = vecs[:, positive] * np.sqrt(vals[positive]); coords = np.pad(coords, ((0, 0), (0, max(0, 2-coords.shape[1])))); frac = vals[positive] / vals[positive].sum() if positive.any() else np.array([]); frac = np.pad(frac, (0, max(0, 2-len(frac))))
    plt.figure(figsize=(8, 7)); plt.scatter(coords[:, 0], coords[:, 1], c=patients["cluster"], s=80)
    for i, pid in enumerate(ids): plt.annotate(patient_label(pid), (coords[i, 0], coords[i, 1]), xytext=(4, 4), textcoords="offset points", fontsize=7)
    plt.xlabel(f"PCoA1 ({frac[0]*100:.1f}% positive inertia)"); plt.ylabel(f"PCoA2 ({frac[1]*100:.1f}% positive inertia)"); plt.title(f"PCoA of {winner} distance"); save("10_winner_pcoa")
    clusters = sorted(patients["cluster"].unique())
    prevalence = np.array([[np.mean([o in organ_sets.loc[p] for p in ids if patients.loc[p, "cluster"] == c]) for o in organs] for c in clusters])
    plt.figure(figsize=(13, 5.5)); plt.imshow(prevalence, aspect="auto", vmin=0, vmax=1); plt.colorbar(label="Fraction of cluster"); plt.xticks(range(len(organs)), [short(o) for o in organs], rotation=70, ha="right"); plt.yticks(range(len(clusters)), [f"C{x}" for x in clusters]); plt.title("Organ/system prevalence by patient cluster"); save("11_cluster_organ_prevalence")
    means = []
    for c in clusters:
        ix = np.flatnonzero(patients["cluster"].to_numpy() == c); sub = S[np.ix_(ix, ix)]; means.append(np.mean(sub[np.triu_indices(len(ix), 1)]) if len(ix) > 1 else np.nan)
    plt.figure(figsize=(8, 5)); plt.bar([f"C{x}" for x in clusters], means); plt.xlabel("Cluster"); plt.ylabel("Mean within-cluster similarity"); plt.title("Phenotypic cohesion of clusters"); save("12_within_cluster_similarity")
    try:
        import networkx as nx
        graph = nx.Graph(); graph.add_nodes_from(ids)
        for i, pid in enumerate(ids):
            neighbors = [j for j in np.argsort(S[i])[::-1] if j != i and S[i, j] > 0][:2]
            for j in neighbors: graph.add_edge(pid, ids[j], weight=float(S[i, j]))
        pos = nx.spring_layout(graph, seed=42, weight="weight")
        plt.figure(figsize=(11, 9)); nx.draw_networkx_edges(graph, pos, width=[1+4*graph[u][v]["weight"] for u,v in graph.edges()], alpha=0.45); nx.draw_networkx_nodes(graph, pos, node_color=[patients.loc[p, "cluster"] for p in graph.nodes()], node_size=650); nx.draw_networkx_labels(graph, pos, labels={p:f"P{p}" for p in ids}, font_size=8); plt.title("Phenotype-similarity nearest-neighbor network"); plt.axis("off"); save("13_similarity_network")
    except ImportError:
        print("NetworkX is unavailable; skipped the nearest-neighbor network.")
    print(f"Figures saved to {args.output.resolve()}")


if __name__ == "__main__":
    main()
