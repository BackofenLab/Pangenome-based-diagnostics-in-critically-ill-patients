                      
"""Comprehensive level-based plotting for SV + HPO Standalone v6p2.

Ancestry and nationality are always descriptive stratifiers. They are shown to
help identify cohort composition, recurrent technical patterns, and possible
population structure, but they are never used as pathogenicity evidence.
"""
from __future__ import annotations

from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DESCRIPTIVE_NOTE = "Ancestry/nationality are descriptive only and are not used in pathogenicity ranking."


def _safe(s):
    return "".join(c if c.isalnum() or c in "-_" else "_" for c in str(s))


def _save(fig, path_base, category, description, manifest, cfg):
    path_base = Path(path_base)
    path_base.parent.mkdir(parents=True, exist_ok=True)
    dpi = int(cfg.get("dpi", 300))
    save_png = bool(cfg.get("save_png", True))
    save_svg = bool(cfg.get("save_svg", True))
    files = []
    if save_png:
        p = path_base.with_suffix(".png")
        fig.savefig(p, dpi=dpi, bbox_inches="tight", facecolor="white")
        files.append(str(p))
    if save_svg:
        p = path_base.with_suffix(".svg")
        fig.savefig(p, bbox_inches="tight", facecolor="white")
        files.append(str(p))
    plt.close(fig)
    manifest.append({"level": category, "files": ";".join(files), "description": description})


def _finish(ax, title, xlabel=None, ylabel=None, note=None):
    ax.set_title(title, loc="left", weight="bold")
    if xlabel: ax.set_xlabel(xlabel)
    if ylabel: ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    if note:
        ax.figure.text(0.01, 0.005, note, fontsize=7)


def _bar_counts(series, title, measure, path, category, manifest, cfg, top_n=30, horizontal=True, note=None):
    s = pd.Series(series).dropna().astype(str)
    s = s[(s != "") & (s != "nan")]
    counts = s.value_counts().head(top_n)
    if counts.empty: return
    if horizontal:
        counts = counts.sort_values()
        fig, ax = plt.subplots(figsize=(11, max(5, len(counts) * 0.38)))
        bars = ax.barh(counts.index, counts.values)
        ax.bar_label(bars, padding=3, fontsize=8)
        _finish(ax, title, xlabel=measure, note=note)
    else:
        fig, ax = plt.subplots(figsize=(max(10, len(counts)*0.7), 6))
        bars = ax.bar(counts.index, counts.values)
        ax.bar_label(bars, padding=3, fontsize=8)
        ax.tick_params(axis="x", rotation=40)
        _finish(ax, title, ylabel=measure, note=note)
    _save(fig, path, category, title, manifest, cfg)


def _crosstab_heatmap(df, row, col, title, path, category, manifest, cfg, normalize=None, note=None):
    if df is None or df.empty or row not in df.columns or col not in df.columns: return
    d = df[[row, col]].copy().fillna("Unknown")
    d[row] = d[row].astype(str).replace("", "Unknown")
    d[col] = d[col].astype(str).replace("", "Unknown")
    ct = pd.crosstab(d[row], d[col])
    if ct.empty: return
    if normalize == "index":
        vals = ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100
        fmt = ".0f"; cbar = "Percent within row"
    else:
        vals = ct.astype(float); fmt = ".0f"; cbar = "Count"
    fig, ax = plt.subplots(figsize=(max(8, len(vals.columns)*1.15), max(5, len(vals.index)*0.55)))
    im = ax.imshow(vals.values, aspect="auto", cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_xticks(range(len(vals.columns)), vals.columns.astype(str), rotation=45, ha="right")
    ax.set_yticks(range(len(vals.index)), vals.index.astype(str))
    ax.set_xlabel(col); ax.set_ylabel(row)
    ax.set_title(title, loc="left", weight="bold")
    fig.colorbar(im, ax=ax, label=cbar)
    if vals.size <= 180:
        vmax = np.nanmax(vals.values) if vals.size else 0
        for i in range(vals.shape[0]):
            for j in range(vals.shape[1]):
                v = vals.iat[i, j]
                txt = f"{v:{fmt}}" + ("%" if normalize == "index" else "")
                ax.text(j, i, txt, ha="center", va="center", fontsize=7,
                        color="white" if vmax and v > vmax*0.55 else "black")
    if note: fig.text(0.01, 0.005, note, fontsize=7)
    _save(fig, path, category, title, manifest, cfg)


def _median_metric(df, metric, stratum, title, path, category, manifest, cfg, note=None):
    if df is None or df.empty or metric not in df.columns or stratum not in df.columns: return
    x = df[[metric, stratum]].copy()
    x[metric] = pd.to_numeric(x[metric], errors="coerce")
    x[stratum] = x[stratum].fillna("Unknown").astype(str).replace("", "Unknown")
    med = x.dropna(subset=[metric]).groupby(stratum)[metric].median().sort_values()
    if med.empty: return
    fig, ax = plt.subplots(figsize=(11, max(5, len(med)*0.45)))
    bars = ax.barh(med.index.astype(str), med.values)
    ax.bar_label(bars, fmt="%.1f", padding=3, fontsize=8)
    _finish(ax, title, xlabel=f"Median {metric}", note=note)
    _save(fig, path, category, title, manifest, cfg)


def _patient_burden(df, title, path, category, manifest, cfg, metadata=None, note=None):
    if df is None or df.empty: return
    x = df.drop_duplicates([c for c in ["patient_id", "_event_key_v4"] if c in df.columns])
    if "_event_key_v4" not in x.columns: return
    p = x.groupby("patient_id").agg(svs=("_event_key_v4", "nunique"))
    if "Gene_name" in x.columns:
        p["genes"] = x.groupby("patient_id")["Gene_name"].nunique()
    else:
        p["genes"] = 0
    if metadata is not None and not metadata.empty:
        md = metadata.copy(); md["patient_id"] = md["patient_id"].astype(str)
        p = p.reset_index(); p["patient_id"] = p["patient_id"].astype(str)
        p = p.merge(md[[c for c in ["patient_id","Nationality","Ancestry"] if c in md.columns]], on="patient_id", how="left").set_index("patient_id")
    p = p.sort_values("svs")
    labels=[]
    for pid, r in p.iterrows():
        parts=[f"P{pid}"]
        if "Nationality" in p.columns: parts.append(str(r.get("Nationality","")))
        if "Ancestry" in p.columns: parts.append(str(r.get("Ancestry","")))
        labels.append(" | ".join(parts))
    fig, ax = plt.subplots(figsize=(12, max(6, len(p)*0.38)))
    bars=ax.barh(labels,p["svs"])
    for bar,(_,r) in zip(bars,p.iterrows()):
        ax.text(bar.get_width()+0.1, bar.get_y()+bar.get_height()/2, f"{int(r.genes)} genes", va="center", fontsize=7)
    _finish(ax,title,xlabel="Unique SVs",note=note)
    _save(fig,path,category,title,manifest,cfg)


def _top_gene_plot(df, title, path, category, manifest, cfg, top_n=30):
    if df is None or df.empty or "Gene_name" not in df.columns: return
    keys=[c for c in ["patient_id","_event_key_v4","Gene_name"] if c in df.columns]
    x=df.drop_duplicates(keys) if keys else df
    agg={"patients":("patient_id","nunique")}
    if "_event_key_v4" in x.columns: agg["unique_svs"]=("_event_key_v4","nunique")
    if "final_patient_hpo_score" in x.columns: agg["max_hpo_score"]=("final_patient_hpo_score","max")
    g=x.groupby("Gene_name").agg(**agg)
    if "unique_svs" not in g: g["unique_svs"]=0
    if "max_hpo_score" not in g: g["max_hpo_score"]=0
    g=g.sort_values(["patients","unique_svs","max_hpo_score"],ascending=False).head(top_n).sort_values(["patients","unique_svs"])
    if g.empty:return
    fig,ax=plt.subplots(figsize=(12,max(6,len(g)*0.36)))
    bars=ax.barh(g.index.astype(str),g["patients"])
    for bar,(_,r) in zip(bars,g.iterrows()):
        ax.text(bar.get_width()+0.05,bar.get_y()+bar.get_height()/2,f"{int(r.unique_svs)} SVs · max HPO {r.max_hpo_score:.1f}",va="center",fontsize=7)
    _finish(ax,title,xlabel="Patients")
    _save(fig,path,category,title,manifest,cfg)


def _top_patient_scores(ranked, group_summary, path, category, manifest, cfg):
    if ranked is None or ranked.empty:return
    top=(ranked.sort_values(["patient_id","final_patient_hpo_score"],ascending=[True,False]).groupby("patient_id").head(1).copy())
    top["patient_id"]=top["patient_id"].astype(str)
    if group_summary is not None:
        gs=group_summary.copy(); gs["patient_id"]=gs["patient_id"].astype(str)
        for c in ["hierarchy_group","primary_system","Ancestry","Nationality"]:
            if c not in top.columns and c in gs.columns:
                top=top.merge(gs[["patient_id",c]],on="patient_id",how="left")
    top=top.sort_values("final_patient_hpo_score")
    labels=[]
    for _,r in top.iterrows():
        labels.append(f"P{r.patient_id} | {r.get('primary_system','')} | HG {r.get('hierarchy_group','')} | {r.get('Ancestry','')} | {r.get('Nationality','')}")
    fig,ax=plt.subplots(figsize=(14,max(7,len(top)*0.42)))
    bars=ax.barh(labels,top["final_patient_hpo_score"])
    for bar,(_,r) in zip(bars,top.iterrows()):
        ax.text(bar.get_width()+0.2,bar.get_y()+bar.get_height()/2,f"{r.get('Gene_name','.')} · {r.get('priority_label','.')}",va="center",fontsize=7)
    _finish(ax,"Top HPO-ranked affected gene per patient",xlabel="Final HPO score",note=DESCRIPTIVE_NOTE)
    _save(fig,path,category,"Top HPO-ranked gene per patient with hierarchy/demography",manifest,cfg)


def _similarity_heatmap(pairs, group_summary, path, category, manifest, cfg):
    if pairs is None or pairs.empty:return
    patients=sorted(set(pairs["patient_a"].astype(str))|set(pairs["patient_b"].astype(str)), key=lambda x:int(float(x)) if str(x).replace('.','',1).isdigit() else str(x))
    meta={}
    if group_summary is not None and not group_summary.empty:
        for r in group_summary.itertuples(): meta[str(r.patient_id)] = r
        patients=sorted(patients,key=lambda p:(getattr(meta.get(p,None),"hierarchy_leaf_order",999) if meta.get(p,None) else 999, int(p) if p.isdigit() else 999))
    idx={p:i for i,p in enumerate(patients)}; mat=np.eye(len(patients))
    for r in pairs.itertuples():
        a,b=str(r.patient_a),str(r.patient_b)
        if a in idx and b in idx: mat[idx[a],idx[b]]=mat[idx[b],idx[a]]=float(r.hpo_similarity_bma)
    labels=[]
    for p in patients:
        m=meta.get(p)
        g=getattr(m,"primary_system","") if m else ""
        cl=getattr(m,"hierarchy_group","") if m else ""
        labels.append(f"P{p} | H{cl} | {g}")
    fig,ax=plt.subplots(figsize=(max(10,len(patients)*0.55),max(8,len(patients)*0.48)))
    im=ax.imshow(mat,vmin=0,vmax=1,aspect="auto",cmap=cfg.get("heatmap_cmap", "RdYlBu_r"))
    ax.set_xticks(range(len(patients)),[f"P{x}" for x in patients],rotation=90)
    ax.set_yticks(range(len(patients)),labels,fontsize=7)
    method = "Symmetric HPO BMA similarity"
    title = "Patient HPO similarity in clustering order"
    if "similarity_method" in pairs.columns and pairs["similarity_method"].notna().any():
        sm = str(pairs["similarity_method"].dropna().iloc[0])
        if "Jaccard" in sm:
            method = "Precomputed organ-system Jaccard"
            title = "Patient HPO organ-system similarity (precomputed clustering bundle)"
    ax.set_title(title,loc="left",weight="bold")
    fig.colorbar(im,ax=ax,label=method)
    fig.text(0.01,0.005,DESCRIPTIVE_NOTE,fontsize=7)
    _save(fig,path,category,"Patient HPO hierarchy similarity in dendrogram leaf order",manifest,cfg)


def _group_membership_counts(membership,path,category,manifest,cfg):
    if membership is None or membership.empty:return
    name_col = "phenotype_system" if "phenotype_system" in membership.columns else "group"
    ct=pd.crosstab(membership[name_col],membership["membership"])
    for c in ["PRIMARY","SECONDARY"]:
        if c not in ct.columns:ct[c]=0
    ct=ct.sort_values(["PRIMARY","SECONDARY"])
    fig,ax=plt.subplots(figsize=(12,max(6,len(ct)*0.48)))
    y=np.arange(len(ct)); h=0.38
    ax.barh(y-h/2,ct["PRIMARY"],h,label="PRIMARY")
    ax.barh(y+h/2,ct["SECONDARY"],h,label="SECONDARY")
    ax.set_yticks(y,ct.index.astype(str)); ax.legend()
    _finish(ax,"HPO-derived primary/secondary phenotype-system membership",xlabel="Patients")
    _save(fig,path,category,"Primary and secondary membership per HPO phenotype system",manifest,cfg)

def _group_hpo_top_terms(group_hpo_long,path,category,manifest,cfg,top_n=25):
    if group_hpo_long is None or group_hpo_long.empty:return
    x=group_hpo_long[group_hpo_long["membership"].eq("PRIMARY")].copy()
    if x.empty:return
    d=(x.groupby(["group","hpo_term"])["patient_id"].nunique().rename("patients").reset_index()
       .sort_values(["patients","group"],ascending=[False,True]).head(top_n).sort_values("patients"))
    if d.empty:return
    labels=[f"{r.hpo_term} | {r.group}" for r in d.itertuples()]
    fig,ax=plt.subplots(figsize=(14,max(7,len(d)*0.4)))
    bars=ax.barh(labels,d["patients"]); ax.bar_label(bars,padding=3,fontsize=7)
    _finish(ax,"Most recurrent HPO terms within primary phenotype systems",xlabel="Patients carrying HPO term")
    _save(fig,path,category,"Top HPO terms within primary HPO phenotype systems",manifest,cfg)

def _support_gene_plot(merged,path,category,manifest,cfg,top_n=30):
    if merged is None or merged.empty or "hierarchy_group_gene_focus_score_v6p2" not in merged.columns:return
    x=merged.copy()
    g=(x.drop_duplicates([c for c in ["patient_id","_event_key_v4","Gene_name"] if c in x.columns])
       .groupby(["Gene_name","hierarchy_group"])
       .agg(max_focus=("hierarchy_group_gene_focus_score_v6p2","max"),
            patients=("patient_id","nunique"),
            max_peers=("hierarchy_gene_peer_n_v6p2","max"),
            max_hpo=("final_patient_hpo_score","max"),
            mean_quality=("sv_quality_score_v6p2","mean"))
       .reset_index().sort_values(["max_focus","patients","max_hpo"],ascending=False).head(top_n).sort_values("max_focus"))
    if g.empty:return
    labels=[f"{r.Gene_name} | HG{r.hierarchy_group}" for r in g.itertuples()]
    fig,ax=plt.subplots(figsize=(14,max(7,len(g)*0.4)))
    bars=ax.barh(labels,g["max_focus"])
    for bar,r in zip(bars,g.itertuples()):ax.text(bar.get_width()+0.4,bar.get_y()+bar.get_height()/2,f"{r.patients} pts · {int(r.max_peers)} peers · HPO {r.max_hpo:.1f} · Q {r.mean_quality:.2f}",va="center",fontsize=7)
    _finish(ax,"Hierarchy-supported recurrent genes",xlabel="Hierarchy gene-focus score (0–100)")
    _save(fig,path,category,"Genes prioritized by hierarchy recurrence + HPO coherence + SV quality",manifest,cfg)


def _final_top_by_patient(merged,path,category,manifest,cfg):
    if merged is None or merged.empty:return
    x=merged.copy()
    rare_col=next((c for c in ["causal_rarity_eligible_v6p2","causal_rarity_eligible_v6","causal_rarity_eligible_v5p3"] if c in x.columns), None)
    if rare_col is not None:x=x[x[rare_col].eq(True).fillna(False).astype(bool)].copy()
    if x.empty:return
    rank_col=next((c for c in ["final_rank_within_patient_v6p2","final_rank_within_patient_v6","final_rank_within_patient_v5"] if c in x.columns), "final_rank_within_patient_v5")
    score_col=next((c for c in ["INTEGRATED_PRIORITY_SCORE_V6P2","INTEGRATED_PRIORITY_SCORE_V6","INTEGRATED_PRIORITY_SCORE_V5"] if c in x.columns), "INTEGRATED_PRIORITY_SCORE_V5")
    top=(x.sort_values(["patient_id",rank_col]).groupby("patient_id").head(1).copy())
    top=top.sort_values(score_col)
    labels=[f"P{r.patient_id} | {getattr(r,'primary_system','')} | H{getattr(r,'hierarchy_group','')} | {r.Ancestry} | {r.Nationality}" for r in top.itertuples()]
    fig,ax=plt.subplots(figsize=(15,max(7,len(top)*0.44)))
    bars=ax.barh(labels,top[score_col])
    for bar,r in zip(bars,top.itertuples()):
        ax.text(bar.get_width()+0.3,bar.get_y()+bar.get_height()/2,f"{r.Gene_name} | HPO {r.final_patient_hpo_score:.1f}",va="center",fontsize=7)
    _finish(ax,"Final v6p2 hierarchy-aware top-ranked SV-gene candidate per patient",xlabel="Integrated priority display score",note=DESCRIPTIVE_NOTE)
    _save(fig,path,category,"Final v6p2 top candidate per patient",manifest,cfg)

def _patient_dashboards(merged,outdir,manifest,cfg,top_n=15):
    if merged is None or merged.empty:return
    pdir=Path(outdir); pdir.mkdir(parents=True,exist_ok=True)
    for pid,sub in merged.groupby("patient_id"):
        rare_col=next((c for c in ["causal_rarity_eligible_v6p2","causal_rarity_eligible_v6","causal_rarity_eligible_v5p3"] if c in sub.columns), None)
        if rare_col is not None:sub=sub[sub[rare_col].eq(True).fillna(False).astype(bool)].copy()
        rank_col=next((c for c in ["final_rank_within_patient_v6p2","final_rank_within_patient_v6","final_rank_within_patient_v5"] if c in sub.columns), "final_rank_within_patient_v5")
        cand=(sub.sort_values(rank_col).drop_duplicates(["Gene_name","_event_key_v4"]).head(top_n).sort_values("final_patient_hpo_score"))
        if cand.empty:continue
        first=cand.iloc[0]
        fig,ax=plt.subplots(figsize=(14,max(6,len(cand)*0.43)))
        labels=[f"{r.Gene_name} · {r.raw_svtype} · {r.region_class}" for r in cand.itertuples()]
        bars=ax.barh(labels,cand["final_patient_hpo_score"])
        for bar,r in zip(bars,cand.itertuples()):
            rarity_label=getattr(r,"causal_priority_class_v5p3",getattr(r,"RARITY_CLASS_V4","."))
            focus=float(getattr(r,"hierarchy_group_gene_focus_score_v6p2",0) or 0)
            peers=int(getattr(r,"hierarchy_gene_peer_n_v6p2",0) or 0)
            q=float(getattr(r,"sv_quality_score_v6p2",0) or 0)
            ax.text(bar.get_width()+0.2,bar.get_y()+bar.get_height()/2,
                    f"#{int(getattr(r,rank_col))} | {r.priority_label} | {r.EVENT_TECHNICAL_TIER_V4} | {rarity_label} | HG-focus {focus:.1f} | peers {peers} | Q {q:.2f}",va="center",fontsize=6.5)
        title=f"Patient {pid}: {first.get('primary_system','')} | Hierarchy group HG{first.get('hierarchy_group','')} | {first.get('Ancestry','')} | {first.get('Nationality','')}"
        _finish(ax,title,xlabel="Patient-gene HPO score",note=DESCRIPTIVE_NOTE)
        _save(fig,pdir/f"patient_{_safe(pid)}_dashboard", "09_patients", f"Patient {pid} v6p2 candidate dashboard",manifest,cfg)

def _panel_gene_plot(panel,title,path,category,manifest,cfg,top_n=30):
    if panel is None or panel.empty or "Gene_name" not in panel.columns:return
    event_col="sv_uid" if "sv_uid" in panel.columns else "_event_key_v4" if "_event_key_v4" in panel.columns else None
    if event_col is None:return
    g=(panel.groupby("Gene_name").agg(panel_entries=(event_col,"nunique"),max_panel_fraction=("panel_sv_fraction","max"))
       .sort_values(["max_panel_fraction","panel_entries"],ascending=False).head(top_n).sort_values(["max_panel_fraction","panel_entries"]))
    if g.empty:return
    fig,ax=plt.subplots(figsize=(12,max(6,len(g)*0.36)))
    bars=ax.barh(g.index.astype(str),g["max_panel_fraction"])
    for bar,(_,r) in zip(bars,g.iterrows()):ax.text(bar.get_width()+0.01,bar.get_y()+bar.get_height()/2,f"{int(r.panel_entries)} panel SVs",va="center",fontsize=7)
    _finish(ax,title,xlabel="Maximum fraction of phenotype-panel patients carrying SV")
    _save(fig,path,category,title,manifest,cfg)


def _effective_rarity_scatter(df,path,category,manifest,cfg):
    if df is None or df.empty:return
    need={"event_validated_gt_af_v5p3","locus_effective_af_v5p3"}
    if not need.issubset(df.columns):return
    x=df.drop_duplicates("_event_key_v4").copy()
    x["event_validated_gt_af_v5p3"]=pd.to_numeric(x["event_validated_gt_af_v5p3"],errors="coerce")
    x["locus_effective_af_v5p3"]=pd.to_numeric(x["locus_effective_af_v5p3"],errors="coerce")
    x=x.dropna(subset=["event_validated_gt_af_v5p3","locus_effective_af_v5p3"])
    if x.empty:return
    fig,ax=plt.subplots(figsize=(8,7))
    ax.scatter(x["event_validated_gt_af_v5p3"],x["locus_effective_af_v5p3"],s=18,alpha=0.65)
    lim=max(float(x["event_validated_gt_af_v5p3"].max()),float(x["locus_effective_af_v5p3"].max()),0.11)
    ax.plot([0,lim],[0,lim],linestyle="--",linewidth=1)
    ax.axhline(0.10,linestyle=":",linewidth=1)
    ax.axvline(0.10,linestyle=":",linewidth=1)
    _finish(ax,"GT event AF versus normalized effective locus AF",xlabel="Validated GT carrier AF",ylabel="Effective normalized-locus AF")
    _save(fig,path,category,"Comparison of apparent GT rarity with BAM/locus-aware effective rarity",manifest,cfg)


def _locus_representation_plot(df,path,category,manifest,cfg,top_n=30):
    if df is None or df.empty or "SV_LOCUS_ID_V5P3" not in df.columns:return
    x=df.drop_duplicates("SV_LOCUS_ID_V5P3").copy()
    if "locus_event_representations_n_v5p3" not in x.columns:return
    x["locus_event_representations_n_v5p3"]=pd.to_numeric(x["locus_event_representations_n_v5p3"],errors="coerce").fillna(1)
    x=x.sort_values("locus_event_representations_n_v5p3",ascending=False).head(top_n).sort_values("locus_event_representations_n_v5p3")
    x=x[x["locus_event_representations_n_v5p3"]>1]
    if x.empty:return
    labels=[]
    for r in x.itertuples():
        gene=getattr(r,"Gene_name",".")
        labels.append(f"{gene} | {getattr(r,'SV_LOCUS_ID_V5P3')}")
    fig,ax=plt.subplots(figsize=(14,max(6,len(x)*0.38)))
    bars=ax.barh(labels,x["locus_event_representations_n_v5p3"])
    ax.bar_label(bars,padding=3,fontsize=7)
    _finish(ax,"Top normalized loci with multiple SV representations",xlabel="Distinct event representations")
    _save(fig,path,category,"Complex/alternate-representation SV loci",manifest,cfg)


def generate_plot_suite(merged, ranked, metadata, patient_hpo, phenotype_pairs,
                        exact_panel, similar_panel, region_summary, group_summary,
                        group_membership, group_hpo_long, outdir, plot_cfg=None,
                        top_n=30):
    cfg=dict(plot_cfg or {})
    outdir=Path(outdir); outdir.mkdir(parents=True,exist_ok=True)
    manifest=[]
    levels={
        "00_cohort":outdir/"00_cohort",
        "01_technical":outdir/"01_technical",
        "02_rarity":outdir/"02_rarity",
        "03_hpo":outdir/"03_hpo",
        "04_hierarchy":outdir/"04_hierarchy",
        "05_hierarchy_gene_recurrence":outdir/"05_hierarchy_gene_recurrence",
        "06_demography":outdir/"06_demography",
        "07_final":outdir/"07_final",
        "08_regions":outdir/"08_regions",
        "09_patients":outdir/"09_patients",
    }
    for p in levels.values():p.mkdir(parents=True,exist_ok=True)
    stratifiers=[x for x in cfg.get("stratify_by",["hierarchy_group","primary_system","Ancestry","Nationality"]) if x]

    md=group_summary.copy() if group_summary is not None and not group_summary.empty else metadata.copy()
                                 
    for var in ["hierarchy_group","primary_system","Ancestry","Nationality"]:
        if var in md.columns:_bar_counts(md[var],f"Cohort composition by {var}","Patients",levels["00_cohort"]/f"patients_by_{_safe(var)}","00_cohort",manifest,cfg,horizontal=True,note=DESCRIPTIVE_NOTE if var in {"Ancestry","Nationality"} else None)
    _crosstab_heatmap(md,"primary_system","Ancestry","Primary HPO system × ancestry",levels["00_cohort"]/"primary_system_by_ancestry","00_cohort",manifest,cfg,note=DESCRIPTIVE_NOTE)
    _crosstab_heatmap(md,"primary_system","Nationality","Primary HPO system × nationality",levels["00_cohort"]/"primary_system_by_nationality","00_cohort",manifest,cfg,note=DESCRIPTIVE_NOTE)

    base=merged.drop_duplicates(["patient_id","_event_key_v4","Gene_name"]) if merged is not None and not merged.empty else merged
    patient_event=merged.drop_duplicates(["patient_id","_event_key_v4"]) if merged is not None and not merged.empty else merged
    unique_event=merged.drop_duplicates(["_event_key_v4"]) if merged is not None and not merged.empty else merged

                                        
    if unique_event is not None and not unique_event.empty:
        _bar_counts(unique_event["EVENT_TECHNICAL_TIER_V4"],"Retained event technical confidence tiers","Unique SVs",levels["01_technical"]/"technical_tier_counts","01_technical",manifest,cfg,horizontal=False)
        _bar_counts(unique_event["raw_svtype"],"Retained SV classes","Unique SVs",levels["01_technical"]/"sv_type_counts","01_technical",manifest,cfg,horizontal=False)
    for st in stratifiers:
        _crosstab_heatmap(patient_event,"EVENT_TECHNICAL_TIER_V4",st,f"Technical tier × {st}",levels["01_technical"]/f"technical_tier_by_{_safe(st)}","01_technical",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)
        _crosstab_heatmap(patient_event,"raw_svtype",st,f"SV type × {st}",levels["01_technical"]/f"svtype_by_{_safe(st)}","01_technical",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)

                                
    if unique_event is not None and not unique_event.empty:_bar_counts(unique_event["RARITY_CLASS_V4"],"Validated rarity/recurrence classes","Unique SVs",levels["02_rarity"]/"rarity_class_counts","02_rarity",manifest,cfg,horizontal=False)
    if unique_event is not None and not unique_event.empty and "causal_priority_class_v5p3" in unique_event.columns:
        _bar_counts(unique_event["causal_priority_class_v5p3"],"v5p3 effective-rarity classes","Unique SVs",levels["02_rarity"]/"effective_rarity_class_counts_v5p3","02_rarity",manifest,cfg,horizontal=False)
    _effective_rarity_scatter(merged,levels["02_rarity"]/"gt_af_vs_effective_locus_af_v5p3","02_rarity",manifest,cfg)
    _locus_representation_plot(merged,levels["02_rarity"]/"multi_representation_loci_v5p3","02_rarity",manifest,cfg,top_n)
    rare=merged.loc[merged["is_rare_validated"].eq(True).fillna(False).astype(bool)] if merged is not None and not merged.empty else merged
    rec=merged.loc[merged["is_recurrent_validated"].eq(True).fillna(False).astype(bool)] if merged is not None and not merged.empty else merged
    _patient_burden(rare,"Rare SV burden by patient",levels["02_rarity"]/"rare_burden_by_patient","02_rarity",manifest,cfg,metadata=md,note=DESCRIPTIVE_NOTE)
    _top_gene_plot(rare,"Top genes affected by rare SVs",levels["02_rarity"]/"rare_top_genes","02_rarity",manifest,cfg,top_n)
    _top_gene_plot(rec,"Top genes affected by recurrent SVs",levels["02_rarity"]/"recurrent_top_genes","02_rarity",manifest,cfg,top_n)
    for st in stratifiers:_crosstab_heatmap(patient_event,"RARITY_CLASS_V4",st,f"Rarity class × {st}",levels["02_rarity"]/f"rarity_by_{_safe(st)}","02_rarity",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)

                                                   
    if ranked is not None and not ranked.empty:
        _bar_counts(ranked["priority_label"],"HPO evidence labels","Patient-gene pairs",levels["03_hpo"]/"priority_label_counts","03_hpo",manifest,cfg,horizontal=True)
        _top_patient_scores(ranked,group_summary,levels["03_hpo"]/"patient_top_hpo_score","03_hpo",manifest,cfg)
        topgene=(ranked.sort_values(["patient_id","final_patient_hpo_score"],ascending=[True,False]).groupby("patient_id").head(1))
        for st in stratifiers:
            _crosstab_heatmap(ranked,"priority_label",st,f"HPO evidence label × {st}",levels["03_hpo"]/f"hpo_label_by_{_safe(st)}","03_hpo",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)
            _median_metric(topgene,"final_patient_hpo_score",st,f"Median top HPO score by {st}",levels["03_hpo"]/f"median_top_hpo_by_{_safe(st)}","03_hpo",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)
    _similarity_heatmap(phenotype_pairs,group_summary,levels["03_hpo"]/"patient_hpo_similarity_heatmap","03_hpo",manifest,cfg)
    _panel_gene_plot(exact_panel,"Genes recurring within exact shared-HPO panels",levels["03_hpo"]/"exact_shared_hpo_panel_genes","03_hpo",manifest,cfg,top_n)
    _panel_gene_plot(similar_panel,"Genes recurring within ontology-similar patient panels",levels["03_hpo"]/"similar_hpo_panel_genes","03_hpo",manifest,cfg,top_n)

                                                      
    _group_membership_counts(group_membership,levels["04_hierarchy"]/"group_membership_counts","04_hierarchy",manifest,cfg)
    _group_hpo_top_terms(group_hpo_long,levels["04_hierarchy"]/"group_top_hpo_terms","04_hierarchy",manifest,cfg,top_n=min(top_n,35))
    _crosstab_heatmap(md,"primary_system","Ancestry","Primary HPO system × ancestry",levels["04_hierarchy"]/"primary_system_by_ancestry","04_hierarchy",manifest,cfg,note=DESCRIPTIVE_NOTE)
    _crosstab_heatmap(md,"primary_system","Nationality","Primary HPO system × nationality",levels["04_hierarchy"]/"primary_system_by_nationality","04_hierarchy",manifest,cfg,note=DESCRIPTIVE_NOTE)

                                                       
    if merged is not None and not merged.empty and "hierarchy_group_gene_focus_score_v6p2" in merged.columns:
        peer_flag=np.where(pd.to_numeric(merged.get("hierarchy_gene_peer_n_v6p2",0),errors="coerce").fillna(0)>0,"HAS_HIERARCHY_GENE_PEER","NO_HIERARCHY_GENE_PEER")
        _bar_counts(pd.Series(peer_flag),"Same-gene recurrence within HPO hierarchy groups","SV-gene rows",levels["05_hierarchy_gene_recurrence"]/"hierarchy_gene_peer_counts","05_hierarchy_gene_recurrence",manifest,cfg,horizontal=False)
        _support_gene_plot(merged,levels["05_hierarchy_gene_recurrence"]/"hierarchy_supported_recurrent_genes","05_hierarchy_gene_recurrence",manifest,cfg,top_n)

                                                       
    if ranked is not None and not ranked.empty:
        topgene=(ranked.sort_values(["patient_id","final_patient_hpo_score"],ascending=[True,False]).groupby("patient_id").head(1))
        for st in ["Ancestry","Nationality"]:
            _median_metric(topgene,"final_patient_hpo_score",st,f"Descriptive top HPO score by {st}",levels["06_demography"]/f"top_hpo_by_{_safe(st)}","06_demography",manifest,cfg,note=DESCRIPTIVE_NOTE)
    for st in ["Ancestry","Nationality"]:
        _crosstab_heatmap(patient_event,"RARITY_CLASS_V4",st,f"Validated rarity class by {st}",levels["06_demography"]/f"rarity_by_{_safe(st)}","06_demography",manifest,cfg,note=DESCRIPTIVE_NOTE)
        _crosstab_heatmap(base,"primary_system",st,f"Primary HPO systems represented across {st}",levels["06_demography"]/f"systems_by_{_safe(st)}","06_demography",manifest,cfg,note=DESCRIPTIVE_NOTE)

                                       
    _final_top_by_patient(merged,levels["07_final"]/"final_top_candidate_by_patient","07_final",manifest,cfg)
    final_for_plot=merged.copy()
    if "causal_rarity_eligible_v6p2" in final_for_plot.columns:
        final_for_plot=final_for_plot[final_for_plot["causal_rarity_eligible_v6p2"].eq(True).fillna(False).astype(bool)].copy()
    elif "causal_rarity_eligible_v5p3" in final_for_plot.columns:
        final_for_plot=final_for_plot[final_for_plot["causal_rarity_eligible_v5p3"].eq(True).fillna(False).astype(bool)].copy()
    elif "causal_rarity_eligible_v5p2" in final_for_plot.columns:
        final_for_plot=final_for_plot[final_for_plot["causal_rarity_eligible_v5p2"]].copy()
    _top_gene_plot(final_for_plot.sort_values("final_rank_within_patient_v6p2").groupby("patient_id").head(min(10,top_n)),"Genes among each patient's top v6p2 effective-rare causal candidates",levels["07_final"]/"top_final_genes","07_final",manifest,cfg,top_n)

                                           
    if base is not None and not base.empty:
        _bar_counts(base["region_class"],"Gene-aligned region classes","SV-gene observations",levels["08_regions"]/"region_class_counts","08_regions",manifest,cfg,horizontal=False)
        for st in stratifiers:_crosstab_heatmap(base,"region_class",st,f"Region class × {st}",levels["08_regions"]/f"region_by_{_safe(st)}","08_regions",manifest,cfg,note=DESCRIPTIVE_NOTE if st in {"Ancestry","Nationality"} else None)

                                 
    _patient_dashboards(merged,levels["09_patients"],manifest,cfg,top_n=min(15,top_n))
    return pd.DataFrame(manifest)
