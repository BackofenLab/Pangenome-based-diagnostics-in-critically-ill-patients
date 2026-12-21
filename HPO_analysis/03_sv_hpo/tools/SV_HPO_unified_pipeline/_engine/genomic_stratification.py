                      
"""Genome-position and top-gene stratification for SV-HPO v6p2 hierarchy-recurrence analysis."""
from __future__ import annotations

from pathlib import Path
from typing import Mapping, Optional, Sequence
import math
import re
import hashlib

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

GRCH38_CHROM_LENGTHS = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
}
CHROM_ORDER = list(GRCH38_CHROM_LENGTHS)


def _clean(x, default="Unknown"):
    if x is None or pd.isna(x): return default
    s = str(x).strip()
    return s if s and s.lower() not in {"nan", "none", "na", "null", "."} else default


def _safe(x, max_len=80):
    """Filesystem-safe label with a deterministic suffix when truncated.

    Windows commonly still enforces a ~260-character full-path limit.  The
    analysis can live in a deeply nested project directory, so generated
    filenames must stay compact even when a phenotype-group label is long.
    """
    raw = str(x).strip()
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", raw).strip("._-") or "Unknown"
    if len(s) <= max_len:
        return s
    digest = hashlib.sha1(raw.encode("utf-8")).hexdigest()[:8]
    keep = max(8, max_len - len(digest) - 1)
    return f"{s[:keep]}_{digest}"


_STRAT_CODES = {
    "cohort": "cohort",
    "patient_id": "pt",
    "primary_system": "psys",
    "phenotype_system": "sys",
    "exploratory_hpo_cluster": "hcl",
    "Nationality": "nat",
    "Ancestry": "anc",
}


def _strat_code(strat):
    return _STRAT_CODES.get(str(strat), _safe(strat, max_len=12))


def _value_filename(value):
                                                                         
                                                                  
    return _safe(_clean(value), max_len=40)


def _norm_chrom(x):
    s = _clean(x, "")
    if s.lower().startswith("chr"):
        s = s[3:]
    return s.upper() if s.upper() in {"X", "Y"} else s


def _save(fig, base: Path, cfg: Mapping):
    base.parent.mkdir(parents=True, exist_ok=True)
    dpi = int(cfg.get("dpi", 300))
    files = []
    if bool(cfg.get("save_png", True)):
        p = base.with_suffix(".png"); fig.savefig(p, dpi=dpi, bbox_inches="tight", facecolor="white"); files.append(str(p))
    if bool(cfg.get("save_svg", True)):
        p = base.with_suffix(".svg"); fig.savefig(p, bbox_inches="tight", facecolor="white"); files.append(str(p))
    plt.close(fig)
    return files


def _prepare(df: pd.DataFrame):
    x = df.copy()
    chrom_col = next((c for c in ["chrom", "SV_chrom"] if c in x.columns), None)
    start_col = next((c for c in ["pos", "SV_start"] if c in x.columns), None)
    end_col = next((c for c in ["end", "SV_end"] if c in x.columns), None)
    if chrom_col is None or start_col is None:
        raise KeyError("Genomic stratification needs chrom/SV_chrom and pos/SV_start")
    x["genome_chrom"] = x[chrom_col].map(_norm_chrom)
    x["genome_start"] = pd.to_numeric(x[start_col], errors="coerce")
    if end_col:
        x["genome_end"] = pd.to_numeric(x[end_col], errors="coerce").fillna(x["genome_start"])
    else:
        x["genome_end"] = x["genome_start"]
    x["genome_midpoint"] = (x["genome_start"] + x["genome_end"]) / 2.0
    x["genome_primary_chrom"] = x["genome_chrom"].isin(CHROM_ORDER)
    return x


def _offsets():
    offs = {}; cur = 0
    centers = {}; boundaries = []
    for chrom in CHROM_ORDER:
        offs[chrom] = cur
        L = GRCH38_CHROM_LENGTHS[chrom]
        centers[chrom] = cur + L / 2
        cur += L
        boundaries.append(cur)
    return offs, centers, boundaries, cur


def _dedup_events(df):
    keys = [c for c in ["patient_id", "_event_key_v4"] if c in df.columns]
    return df.drop_duplicates(keys) if keys else df.copy()


def _dedup_genes(df):
    keys = [c for c in ["patient_id", "_event_key_v4", "Gene_name"] if c in df.columns]
    return df.drop_duplicates(keys) if keys else df.copy()


def _scope_frames(df, cfg):
    frames = {"all_retained": df.copy()}
    rare_col = next((c for c in ["causal_rarity_eligible_v6p2","causal_rarity_eligible_v6","causal_rarity_eligible_v5p3"] if c in df.columns), None)
    if rare_col is not None:
        rare = df.loc[df[rare_col].eq(True).fillna(False).astype(bool)].copy()
        if not rare.empty:
            frames["effective_rare"] = rare
    return frames


def _expand_group_membership(df, membership):
    if membership is None or membership.empty or "patient_id" not in df.columns:
        return pd.DataFrame()
    x = df.copy(); m = membership.copy()
    x["patient_id"] = x["patient_id"].astype(str).str.replace(r"\.0$", "", regex=True)
    m["patient_id"] = m["patient_id"].astype(str).str.replace(r"\.0$", "", regex=True)
                                                                                
                                                                                
                                                                      
    if "phenotype_system" in m.columns:
        keep = [c for c in ["patient_id", "phenotype_system", "membership", "group_weight"] if c in m.columns]
        y = x.merge(m[keep], on="patient_id", how="inner")
        y = y.rename(columns={"membership": "phenotype_system_membership"})
    else:
        keep = [c for c in ["patient_id", "group", "membership", "group_weight"] if c in m.columns]
        y = x.merge(m[keep], on="patient_id", how="inner")
        y = y.rename(columns={"group": "phenotype_system", "membership": "phenotype_system_membership"})
    return y


def _top_gene_table(df, stratum_col, top_n):
    if df.empty or "Gene_name" not in df.columns or stratum_col not in df.columns:
        return pd.DataFrame()
    x = _dedup_genes(df).copy()
    x[stratum_col] = x[stratum_col].map(_clean)
    agg = {
        "n_unique_svs": ("_event_key_v4", "nunique") if "_event_key_v4" in x.columns else ("Gene_name", "size"),
        "n_patients": ("patient_id", "nunique") if "patient_id" in x.columns else ("Gene_name", "size"),
    }
    if "final_patient_hpo_score" in x.columns:
        agg["max_hpo_score"] = ("final_patient_hpo_score", "max")
    if "hierarchy_group_gene_focus_score_v6p2" in x.columns:
        agg["max_hierarchy_focus"] = ("hierarchy_group_gene_focus_score_v6p2", "max")
        agg["mean_hierarchy_focus"] = ("hierarchy_group_gene_focus_score_v6p2", "mean")
    if "INTEGRATED_PRIORITY_SCORE_V6P2" in x.columns:
        agg["max_integrated_score"] = ("INTEGRATED_PRIORITY_SCORE_V6P2", "max")
    elif "INTEGRATED_PRIORITY_SCORE_V6" in x.columns:
        agg["max_integrated_score"] = ("INTEGRATED_PRIORITY_SCORE_V6", "max")
    elif "INTEGRATED_PRIORITY_SCORE_V5P3" in x.columns:
        agg["max_integrated_score"] = ("INTEGRATED_PRIORITY_SCORE_V5P3", "max")
    elif "INTEGRATED_PRIORITY_SCORE_V5" in x.columns:
        agg["max_integrated_score"] = ("INTEGRATED_PRIORITY_SCORE_V5", "max")
    g = x.groupby([stratum_col, "Gene_name"], dropna=False).agg(**agg).reset_index()
    if "max_hpo_score" not in g.columns: g["max_hpo_score"] = 0.0
    if "max_integrated_score" not in g.columns: g["max_integrated_score"] = 0.0
    if "max_hierarchy_focus" not in g.columns: g["max_hierarchy_focus"] = 0.0
    if "mean_hierarchy_focus" not in g.columns: g["mean_hierarchy_focus"] = 0.0
    g = g.sort_values([stratum_col, "n_patients", "max_hierarchy_focus", "n_unique_svs", "max_hpo_score", "max_integrated_score"], ascending=[True, False, False, False, False, False])
    g["gene_rank_within_stratum"] = g.groupby(stratum_col).cumcount() + 1
    return g[g["gene_rank_within_stratum"] <= top_n].copy()


def _plot_top_gene_bars(table, stratum_col, outdir, scope, cfg, manifest):
    if table.empty: return
    pdir = outdir / scope / f"genes_{_strat_code(stratum_col)}"
    for stratum, sub in table.groupby(stratum_col, dropna=False):
        sub = sub.sort_values(["max_hierarchy_focus", "n_patients", "n_unique_svs", "max_hpo_score"], ascending=True)
        if sub.empty: continue
        fig, ax = plt.subplots(figsize=(11, max(5, len(sub)*0.36)))
        bars = ax.barh(sub["Gene_name"].astype(str), sub["max_hierarchy_focus"])
        for bar, r in zip(bars, sub.itertuples(index=False)):
            ax.text(bar.get_width()+0.03, bar.get_y()+bar.get_height()/2,
                    f"{int(r.n_patients)} pts · {int(r.n_unique_svs)} SVs · HPO {float(r.max_hpo_score):.1f}", va="center", fontsize=7)
        ax.set_title(f"Top genes — {stratum_col}: {stratum} — {scope}", loc="left", weight="bold")
        ax.set_xlabel("Maximum hierarchy gene-focus score (0–100)")
        ax.spines[["top","right"]].set_visible(False)
        files = _save(fig, pdir / _value_filename(stratum), cfg)
        manifest.append({"scope": scope, "analysis": "top_genes", "stratifier": stratum_col, "stratum": str(stratum), "files": ";".join(files)})


def _plot_top_gene_heatmap(table, stratum_col, outdir, scope, cfg, manifest, max_genes=30):
    if table.empty: return
    metric = "max_hierarchy_focus" if "max_hierarchy_focus" in table.columns else "n_unique_svs"
    top_global = (table.groupby("Gene_name")[metric].max().sort_values(ascending=False).head(max_genes).index)
    mat = table[table["Gene_name"].isin(top_global)].pivot_table(index=stratum_col, columns="Gene_name", values=metric, aggfunc="max", fill_value=0)
    if mat.empty: return
                                    
    col_order = mat.sum(axis=0).sort_values(ascending=False).index
    mat = mat.loc[:, col_order]
    fig, ax = plt.subplots(figsize=(max(10, 0.45*len(mat.columns)), max(5, 0.42*len(mat.index))))
    im = ax.imshow(mat.values, aspect="auto", cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_xticks(range(len(mat.columns)), mat.columns.astype(str), rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(mat.index)), mat.index.astype(str), fontsize=7)
    ax.set_title(f"Top-gene SV burden by {stratum_col} — {scope}", loc="left", weight="bold")
    ax.set_xlabel("Gene"); ax.set_ylabel(stratum_col)
    fig.colorbar(im, ax=ax, label="Hierarchy gene-focus score" if metric == "max_hierarchy_focus" else "Unique SV events")
    files = _save(fig, outdir / scope / f"top_gene_heatmap_by_{_safe(stratum_col)}", cfg)
    manifest.append({"scope": scope, "analysis": "top_gene_heatmap", "stratifier": stratum_col, "stratum": "ALL", "files": ";".join(files)})


def _plot_chrom_heatmap(df, stratum_col, outdir, scope, cfg, manifest):
    if df.empty or stratum_col not in df.columns: return
    x = _dedup_events(df).copy()
    x = x[x["genome_primary_chrom"]].copy()
    x[stratum_col] = x[stratum_col].map(_clean)
    ct = pd.crosstab(x[stratum_col], x["genome_chrom"]).reindex(columns=CHROM_ORDER, fill_value=0)
    if ct.empty: return
    fig, ax = plt.subplots(figsize=(14, max(5, 0.42*len(ct.index))))
    im = ax.imshow(ct.values, aspect="auto", cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_xticks(range(len(ct.columns)), ct.columns, rotation=0)
    ax.set_yticks(range(len(ct.index)), ct.index.astype(str), fontsize=7)
    ax.set_xlabel("Chromosome"); ax.set_ylabel(stratum_col)
    ax.set_title(f"SV genomic distribution by {stratum_col} — {scope}", loc="left", weight="bold")
    fig.colorbar(im, ax=ax, label="Unique patient-SV observations")
    files = _save(fig, outdir / scope / f"chromosome_heatmap_by_{_safe(stratum_col)}", cfg)
    manifest.append({"scope": scope, "analysis": "chromosome_heatmap", "stratifier": stratum_col, "stratum": "ALL", "files": ";".join(files)})


def _plot_genome_tracks(df, stratum_col, outdir, scope, cfg, manifest):
    if df.empty or stratum_col not in df.columns: return
    x = _dedup_events(df).copy()
    x = x[x["genome_primary_chrom"] & x["genome_midpoint"].notna()].copy()
    if x.empty: return
    x[stratum_col] = x[stratum_col].map(_clean)
    offs, centers, boundaries, total = _offsets()
    x["genome_cumulative"] = [offs[c] + p for c,p in zip(x["genome_chrom"], x["genome_midpoint"])]
    strata = list(x[stratum_col].value_counts().sort_values().index)
    strata = sorted(strata, key=lambda s: str(s)) if stratum_col != "patient_id" else sorted(strata, key=lambda s: int(float(s)) if str(s).replace('.','',1).isdigit() else 9999)
    ymap = {s:i for i,s in enumerate(strata)}
    y = x[stratum_col].map(ymap).astype(float)
    fig, ax = plt.subplots(figsize=(18, max(6, 0.36*len(strata))))
    ax.scatter(x["genome_cumulative"], y, s=9, alpha=0.65)
    for b in boundaries[:-1]: ax.axvline(b, linewidth=0.35, alpha=0.25)
    ax.set_xticks([centers[c] for c in CHROM_ORDER], CHROM_ORDER, fontsize=7)
    ax.set_yticks(range(len(strata)), [f"P{s}" if stratum_col=="patient_id" else str(s) for s in strata], fontsize=7)
    ax.set_xlim(0, total); ax.set_ylim(-0.8, len(strata)-0.2)
    ax.set_xlabel("GRCh38 genomic position (chromosomes concatenated)"); ax.set_ylabel(stratum_col)
    ax.set_title(f"Genome-wide SV positions by {stratum_col} — {scope}", loc="left", weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    files = _save(fig, outdir / scope / f"genome_positions_by_{_safe(stratum_col)}", cfg)
    manifest.append({"scope": scope, "analysis": "genome_positions", "stratifier": stratum_col, "stratum": "ALL", "files": ";".join(files)})


def _genomic_bin_table(df, stratum_col, bin_bp):
    if df.empty or stratum_col not in df.columns: return pd.DataFrame()
    x = _dedup_genes(df).copy()
    x = x[x["genome_primary_chrom"] & x["genome_start"].notna()].copy()
    x[stratum_col] = x[stratum_col].map(_clean)
    x["bin_start"] = (np.floor(x["genome_start"] / bin_bp) * bin_bp).astype("Int64")
    x["bin_end"] = x["bin_start"] + bin_bp - 1
    def top_genes(s):
        v = pd.Series(s).dropna().astype(str); v=v[(v!="")&(v!=".")]
        return ";".join(v.value_counts().head(10).index)
    agg = {
        "n_unique_svs": ("_event_key_v4", "nunique") if "_event_key_v4" in x.columns else ("genome_start", "size"),
        "n_patients": ("patient_id", "nunique") if "patient_id" in x.columns else ("genome_start", "size"),
        "top_genes": ("Gene_name", top_genes) if "Gene_name" in x.columns else ("genome_chrom", "size"),
    }
    return (x.groupby([stratum_col,"genome_chrom","bin_start","bin_end"], dropna=False).agg(**agg).reset_index().sort_values([stratum_col,"n_unique_svs"], ascending=[True,False]))


def generate_genomic_stratification(
    merged: pd.DataFrame,
    group_membership: Optional[pd.DataFrame],
    outdir: Path | str,
    cfg: Optional[Mapping] = None,
):
    cfg = dict(cfg or {})
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    top_n = int(cfg.get("top_genes_n", 20))
    bin_bp = int(cfg.get("bin_size_bp", 10_000_000))
    x = _prepare(merged)
    group_expanded = _expand_group_membership(x, group_membership)
    manifest = []
    file_index = []

                                      
    x["cohort"] = "ALL_PATIENTS"

    requested_scopes = set(cfg.get("include_scopes", ["all_retained", "effective_rare"]))
    for scope, frame in _scope_frames(x, cfg).items():
        if scope not in requested_scopes:
            continue
        scope_dir = outdir / scope; scope_dir.mkdir(parents=True, exist_ok=True)

        strat_frames = {
            "cohort": frame,
            "patient_id": frame,
            "primary_system": frame,
            "hierarchy_group": frame,
            "Nationality": frame,
            "Ancestry": frame,
        }
        if not group_expanded.empty:
            gf = group_expanded.copy()
            rare_col = next((c for c in ["causal_rarity_eligible_v6p2","causal_rarity_eligible_v6","causal_rarity_eligible_v5p3"] if c in gf.columns), None)
            if scope == "effective_rare" and rare_col is not None:
                gf = gf.loc[gf[rare_col].eq(True).fillna(False).astype(bool)].copy()
            strat_frames["phenotype_system"] = gf

        for strat, sf in strat_frames.items():
            if strat not in sf.columns or sf.empty: continue

                                                                       
                                                                            
                                                                    
            requested_pos_cols = [
                strat, "patient_id", "sample_id", "_event_key_v4", "SV_LOCUS_ID_V5P3",
                "genome_chrom", "genome_start", "genome_end", "genome_midpoint",
                "raw_svtype", "svlen_abs", "Gene_name", "Annotation_mode", "Tx",
                "Location", "Location2", "Intersect_start", "Intersect_end",
                "hierarchy_group", "hierarchy_group_members", "primary_system", "secondary_systems",
                "cluster_evidence", "phenotype_system", "phenotype_system_membership",
                "Nationality", "Ancestry", "causal_rarity_eligible_v6p2",
                "final_patient_hpo_score", "final_rank_within_patient_v6p2",
                "hierarchy_group_gene_focus_score_v6p2", "hierarchy_gene_peer_n_v6p2",
                "group_gene_hpo_similarity", "sv_quality_score_v6p2", "functional_consequence_score_v6p2",
            ]
            pos_cols = list(dict.fromkeys(c for c in requested_pos_cols if c in sf.columns))
            pos_long = sf[pos_cols].drop_duplicates()
            scode = _strat_code(strat)
            pos_path = scope_dir / f"genomic_positions_by_{_safe(strat)}.tsv"
            pos_long.to_csv(pos_path, sep="\t", index=False)
            file_index.append({
                "scope": scope, "stratifier": strat, "stratum": "ALL",
                "artifact": "positions_combined", "file": str(pos_path.relative_to(outdir)),
            })
            if bool(cfg.get("write_per_stratum_tsv", True)):
                split_dir = scope_dir / f"by_{scode}"
                split_dir.mkdir(parents=True, exist_ok=True)
                for value, chunk in pos_long.groupby(strat, dropna=False):
                    value_label = _clean(value)
                    chunk_path = split_dir / f"{_value_filename(value_label)}.tsv"
                    chunk.to_csv(chunk_path, sep="\t", index=False)
                    file_index.append({
                        "scope": scope, "stratifier": strat, "stratum": str(value_label),
                        "artifact": "positions_per_stratum", "file": str(chunk_path.relative_to(outdir)),
                    })

            top = _top_gene_table(sf, strat, top_n)
            top_path = scope_dir / f"top_genes_by_{_safe(strat)}.tsv"
            top.to_csv(top_path, sep="\t", index=False)
            file_index.append({
                "scope": scope, "stratifier": strat, "stratum": "ALL",
                "artifact": "top_genes", "file": str(top_path.relative_to(outdir)),
            })
            _plot_top_gene_bars(top, strat, outdir, scope, cfg, manifest)
            _plot_top_gene_heatmap(top, strat, outdir, scope, cfg, manifest, max_genes=int(cfg.get("top_gene_heatmap_n", 30)))

            bins = _genomic_bin_table(sf, strat, bin_bp)
            bins_path = scope_dir / f"genomic_bins_{bin_bp}_by_{_safe(strat)}.tsv"
            bins.to_csv(bins_path, sep="\t", index=False)
            file_index.append({
                "scope": scope, "stratifier": strat, "stratum": "ALL",
                "artifact": "genomic_bins", "file": str(bins_path.relative_to(outdir)),
            })

            _plot_chrom_heatmap(sf, strat, outdir, scope, cfg, manifest)
            _plot_genome_tracks(sf, strat, outdir, scope, cfg, manifest)

                                                                
    coord_cols = [c for c in [
        "patient_id", "sample_id", "_event_key_v4", "SV_LOCUS_ID_V5P3",
        "genome_chrom", "genome_start", "genome_end", "genome_midpoint",
        "raw_svtype", "svlen_abs", "Gene_name", "Annotation_mode", "Tx",
        "Location", "Location2", "Intersect_start", "Intersect_end",
        "hierarchy_group", "hierarchy_group_members", "primary_system", "secondary_systems", "cluster_evidence",
        "Nationality", "Ancestry", "causal_rarity_eligible_v6",
        "final_patient_hpo_score", "final_rank_within_patient_v6",
    ] if c in x.columns]
    x[coord_cols].drop_duplicates().to_csv(outdir / "genomic_position_master_long.tsv", sep="\t", index=False)

    manifest_df = pd.DataFrame(manifest)
    manifest_df.to_csv(outdir / "genomic_plot_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(file_index).to_csv(
        outdir / "genomic_file_index.tsv", sep="\t", index=False
    )
    return manifest_df
