from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import PER_SV_PLOTS_TOP_N, TOP_HEATMAP_SVS


def _save(fig, base: Path):
    base.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(str(base) + ".png", dpi=220, bbox_inches="tight")
    fig.savefig(str(base) + ".pdf", bbox_inches="tight")
    plt.close(fig)


def plot_validity_vs_artifact(cohort, outdir):
    if cohort.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 6))
    sizes = np.clip(
        20 + 100 * cohort["repeat_fraction"].fillna(0).to_numpy(),
        20, 120
    )
    ax.scatter(
        cohort["SV_VALIDITY_SCORE"],
        cohort["ARTIFACT_RISK_SCORE"],
        s=sizes,
        alpha=0.7,
    )
    ax.set_xlabel("SV validity score")
    ax.set_ylabel("Artifact risk score")
    ax.set_title("SV validity versus artifact risk")
    ax.grid(alpha=0.2)
    _save(fig, Path(outdir) / "sv_validity_vs_artifact_risk")


def plot_hist(series, xlabel, title, base):
    vals = pd.to_numeric(series, errors="coerce").dropna()
    if vals.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(vals, bins=30)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("SV count")
    ax.set_title(title)
    ax.grid(alpha=0.2)
    _save(fig, base)


def plot_sample_burden(sample_df, outdir):
    burden = (
        sample_df.assign(
            strong=sample_df["evidence_class"].eq("STRONG")
        )
        .groupby("sample")["strong"]
        .sum()
        .sort_values(ascending=True)
    )
    if burden.empty:
        return

    fig, ax = plt.subplots(
        figsize=(9, max(5, len(burden) * 0.28))
    )
    ax.barh(burden.index, burden.values)
    ax.set_xlabel("Strongly supported SV count")
    ax.set_ylabel("Sample")
    ax.set_title("Strong BAM-supported SV burden by sample")
    ax.grid(axis="x", alpha=0.2)
    _save(fig, Path(outdir) / "sample_strong_call_burden")


def plot_heatmap(sample_df, cohort, outdir):
    if sample_df.empty or cohort.empty:
        return

    top = cohort.head(TOP_HEATMAP_SVS)["sv_uid"].tolist()
    g = sample_df[sample_df["sv_uid"].isin(top)].copy()
    if g.empty:
        return

    code = {
        "REFERENCE_OR_NO_SIGNAL": 0,
        "SINGLE_READ": 1,
        "WEAK": 2,
        "MODERATE": 3,
        "STRONG": 4,
    }
    g["evidence_code"] = g["evidence_class"].map(code).fillna(0)

    mat = g.pivot(
        index="sv_uid", columns="sample", values="evidence_code"
    ).fillna(0)
    order = [x for x in top if x in mat.index]
    mat = mat.loc[order]

    fig, ax = plt.subplots(
        figsize=(
            max(12, len(mat.columns) * 0.55),
            max(6, len(mat) * 0.18),
        )
    )
    im = ax.imshow(
        mat.to_numpy(), aspect="auto", interpolation="nearest"
    )
    ax.set_xticks(np.arange(len(mat.columns)))
    ax.set_xticklabels(
        mat.columns, rotation=90, fontsize=7
    )
    ax.set_yticks(np.arange(len(mat.index)))
    labels = [str(x).split("|")[0] for x in mat.index]
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_title(
        "Cohort BAM evidence matrix "
        "(0=reference/no signal, 4=strong)"
    )
    ax.set_xlabel("Sample")
    ax.set_ylabel("SV")
    fig.colorbar(im, ax=ax, label="Evidence code")
    _save(fig, Path(outdir) / "cohort_evidence_heatmap")


def plot_repeat_vs_bp(cohort, outdir):
    vals = cohort[
        ["repeat_fraction", "cohort_bp_mad", "ARTIFACT_RISK_SCORE"]
    ].copy()
    vals = vals.dropna(
        subset=["repeat_fraction", "cohort_bp_mad"]
    )
    if vals.empty:
        return

    fig, ax = plt.subplots(figsize=(8, 6))
    sizes = np.clip(
        20 + vals["ARTIFACT_RISK_SCORE"].to_numpy(),
        20, 120
    )
    ax.scatter(
        vals["repeat_fraction"],
        vals["cohort_bp_mad"],
        s=sizes,
        alpha=0.7,
    )
    ax.set_xlabel("Repeat-overlap fraction")
    ax.set_ylabel("Cohort breakpoint MAD (bp)")
    ax.set_title("Repeat overlap versus breakpoint instability")
    ax.grid(alpha=0.2)
    _save(fig, Path(outdir) / "repeat_fraction_vs_bp_instability")


def plot_per_sv(
    sample_df, cohort, outdir, top_n=PER_SV_PLOTS_TOP_N
):
    pdir = Path(outdir) / "per_sv"
    pdir.mkdir(parents=True, exist_ok=True)

    chosen = cohort.head(top_n)
    for row in chosen.itertuples(index=False):
        g = sample_df[
            sample_df["sv_uid"] == row.sv_uid
        ].sort_values("sample")
        if g.empty:
            continue

        safe = (
            str(row.AnnotSV_ID)
            .replace("/", "_")
            .replace(":", "_")
        )
        x = np.arange(len(g))

        fig, ax = plt.subplots(figsize=(10, 5))
        ax.bar(x, g["read_vaf"].fillna(0).to_numpy())
        ax.set_xticks(x)
        ax.set_xticklabels(
            g["sample"], rotation=90, fontsize=7
        )
        ax.set_ylim(0, 1)
        ax.set_ylabel("Read VAF")
        ax.set_title(f"{row.AnnotSV_ID} cohort read VAF")
        ax.grid(axis="y", alpha=0.2)
        _save(fig, pdir / f"{safe}.cohort_vaf")

        fig, ax = plt.subplots(figsize=(10, 5))
        ax.bar(
            x,
            g["sample_validity_score"].fillna(0).to_numpy()
        )
        ax.set_xticks(x)
        ax.set_xticklabels(
            g["sample"], rotation=90, fontsize=7
        )
        ax.set_ylim(0, 100)
        ax.set_ylabel("Sample validity score")
        ax.set_title(
            f"{row.AnnotSV_ID} sample-level read evidence"
        )
        ax.grid(axis="y", alpha=0.2)
        _save(fig, pdir / f"{safe}.sample_score")



def plot_caller_vs_bam_af(cohort, outdir):
    if cohort.empty:
        return
    vals = cohort[["caller_carrier_af", "bam_strong_carrier_af"]].dropna()
    if vals.empty:
        return
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(
        vals["caller_carrier_af"],
        vals["bam_strong_carrier_af"],
        alpha=0.7,
    )
    ax.plot([0, 1], [0, 1], linestyle="--")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Caller carrier fraction")
    ax.set_ylabel("Strong BAM-supported carrier fraction")
    ax.set_title("Caller versus BAM cohort carrier fraction")
    ax.grid(alpha=0.2)
    _save(fig, Path(outdir) / "caller_af_vs_bam_af")


def plot_top_priority(cohort, outdir, top_n=30):
    if cohort.empty:
        return
    x = cohort.head(top_n).copy()
    if x.empty:
        return
    x = x.sort_values("DISEASE_PRIORITY_SCORE", ascending=True)
    labels = [
        f"{a} | {t} {c}:{s}"
        for a, t, c, s in zip(
            x["AnnotSV_ID"], x["SV_type"],
            x["SV_chrom"], x["SV_start"]
        )
    ]
    fig, ax = plt.subplots(figsize=(10, max(6, len(x) * 0.28)))
    ax.barh(labels, x["DISEASE_PRIORITY_SCORE"])
    ax.set_xlabel("Disease-priority score")
    ax.set_ylabel("SV")
    ax.set_title("Top cohort-prioritized SVs")
    ax.grid(axis="x", alpha=0.2)
    _save(fig, Path(outdir) / "top_disease_priority_svs")


def plot_sv_type_counts(cohort, outdir):
    if cohort.empty:
        return
    counts = cohort["SV_type"].value_counts().sort_values(ascending=True)
    fig, ax = plt.subplots(figsize=(8, max(4, len(counts) * 0.5)))
    ax.barh(counts.index, counts.values)
    ax.set_xlabel("SV count")
    ax.set_ylabel("SV type")
    ax.set_title("SV types evaluated")
    ax.grid(axis="x", alpha=0.2)
    _save(fig, Path(outdir) / "sv_type_counts")


def make_all_plots(
    sample_df, cohort, outdir,
    per_sv_top_n=PER_SV_PLOTS_TOP_N
):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    plot_validity_vs_artifact(cohort, outdir)

    plot_hist(
        cohort["ARTIFACT_RISK_SCORE"],
        "Artifact risk score",
        "Artifact-risk distribution",
        outdir / "artifact_risk_distribution",
    )
    plot_hist(
        cohort["bam_any_signal_af"],
        "Fraction of cohort with any BAM signal",
        "Cohort signal recurrence",
        outdir / "cohort_signal_af_distribution",
    )
    plot_hist(
        cohort["SV_VALIDITY_SCORE"],
        "SV validity score",
        "SV validity-score distribution",
        outdir / "sv_validity_distribution",
    )

    plot_sample_burden(sample_df, outdir)
    plot_heatmap(sample_df, cohort, outdir)
    plot_repeat_vs_bp(cohort, outdir)
    plot_caller_vs_bam_af(cohort, outdir)
    plot_top_priority(cohort, outdir)
    plot_sv_type_counts(cohort, outdir)

    if per_sv_top_n > 0:
        plot_per_sv(
            sample_df, cohort, outdir,
            top_n=per_sv_top_n
        )
