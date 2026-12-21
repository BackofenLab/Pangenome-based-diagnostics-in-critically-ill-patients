                      
"""Draw seven saved HPO–SV summaries on an exact 50.002 × 35 cm canvas."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({'svg.fonttype': 'none', 'font.family': 'DejaVu Sans', 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})
COLORS = ['#33658a', '#f6ae2d', '#2f9c95', '#d76c5e', '#8267a6', '#96a64e']


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--summary-dir', type=Path, default=Path(__file__).resolve().parent / 'summary_figures')
    ap.add_argument('--results', type=Path, default=Path(__file__).resolve().parent / 'SV_HPO_hierarchical_analysis_PRECOMPUTED_HPO_v3p2_1_fix_genome_location')
    ap.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parent / 'summary_figures')
    a = ap.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    read = lambda name: pd.read_csv(a.summary_dir / name, sep='\t')
    patient = read('02_patient_sv_counts.tsv')
    types = read('03_sv_type_counts.tsv')
    region = read('04_genomic_region_counts.tsv')
    priority = read('05_hpo_priority_counts.tsv')
    cluster = read('06_cluster_summary.tsv')
    top = read('07_top_cluster_genes.tsv')
    metrics = pd.read_csv(a.results / '00_run_info/core_run_summary.tsv', sep='\t').set_index('metric')['value']

    fig = plt.figure(figsize=(50.002/2.54, 35/2.54), facecolor='white')
    gs = fig.add_gridspec(3, 3, left=.055, right=.985, bottom=.075, top=.93, wspace=.36, hspace=.42, width_ratios=[1, 1, 1.15], height_ratios=[1, 1, 1])
    def title(ax, letter, text):
        ax.set_title(f'{letter}  {text}', loc='left', fontweight='bold', fontsize=12, pad=9)
    ax = fig.add_subplot(gs[0, 0])
    labels = ['Input carrier\nobservations', 'Retained carrier\nobservations', 'Unique\nSVs', 'SV–gene\nrows', 'Unique\ngenes']
    vals = [int(metrics[k]) for k in ['input_carrier_rows', 'retained_carrier_rows', 'retained_unique_svs', 'final_sv_gene_rows', 'final_unique_genes']]
    bars = ax.bar(range(5), vals, color=COLORS[:5]); ax.bar_label(bars, labels=[f'{v:,}' for v in vals], padding=2, fontsize=8); ax.set_xticks(range(5), labels, fontsize=8); ax.set_ylabel('Count'); ax.set_ylim(0, max(vals)*1.20); title(ax, 'A', 'Analysis overview')
    ax.text(0, -0.26, 'Bars represent different units.', transform=ax.transAxes, fontsize=8, color='#555555')

    ax = fig.add_subplot(gs[0, 1]); ax.bar(patient.label, patient.n, color=[COLORS[(int(c)-1)%6] for c in patient.cluster]); ax.tick_params(axis='x', labelrotation=90, labelsize=8); ax.set_ylabel('Distinct retained SV events'); ax.set_xlabel('Patient'); title(ax, 'B', 'SV events per patient')

    ax = fig.add_subplot(gs[0, 2]); ax.bar(types.SV_type.astype(str), types.events, color=COLORS[0]); ax.tick_params(axis='x', rotation=30, labelsize=8); ax.set_ylabel('Distinct retained SV events'); title(ax, 'C', 'SV types')

    ax = fig.add_subplot(gs[1, 0]); d = region.iloc[::-1]; ax.barh(d.gtf_region_class, d.events, color=COLORS[2]); ax.set_xlabel('Distinct retained SV events'); title(ax, 'D', 'GENCODE region class')

    ax = fig.add_subplot(gs[1, 1]); d = priority.iloc[::-1].copy(); d['priority_label'] = d.priority_label.str.replace('_', ' ', regex=False); ax.barh(d.priority_label, d.patient_gene_pairs, color=COLORS[3]); ax.tick_params(axis='y', labelsize=7.5); ax.set_xlabel('Distinct patient–gene pairs'); title(ax, 'E', 'HPO priority labels')

    ax = fig.add_subplot(gs[1:, 2]); d = top.iloc[::-1]; ax.barh(d.label, d.HIERARCHY_GENE_FOCUS_SCORE_V6P2, color=[COLORS[(int(c)-1)%6] for c in d.hierarchy_group]); ax.tick_params(axis='y', labelsize=9); ax.set_xlabel('Cluster–gene focus score'); title(ax, 'G', 'Top 20 cluster–gene candidates')
    ax.text(0, -0.13, 'Exploratory ranking; no group–gene signals\nwere statistically supported in the saved run.', transform=ax.transAxes, fontsize=8, color='#555555')

    sub = gs[2, :2].subgridspec(1, 3, wspace=.38)
    for i, (column, caption) in enumerate([('patients','Patients with SV data'),('events','Distinct SV events'),('genes','Distinct genes')]):
        ax = fig.add_subplot(sub[0, i]); ax.bar(['C'+str(int(x)) for x in cluster.cluster], cluster[column], color=COLORS); ax.set_title(caption, fontsize=10); ax.set_xlabel('HPO cluster'); ax.set_ylabel('Count')
        if i == 0: ax.text(-.16, 1.18, 'F  SV analysis by phenotype cluster', transform=ax.transAxes, fontsize=12, fontweight='bold', ha='left')
    fig.text(.055, .025, 'Colors indicate HPO cluster. SVs are deduplicated by event key; events and genes may appear in multiple clusters. Patient 17 has no SV genotype data.\nScores and labels are prioritization measures, not evidence of causality.', fontsize=9, color='#444444', va='bottom')
    fig.suptitle('Integrated HPO and structural-variant analysis', x=.055, y=.975, ha='left', fontsize=18, fontweight='bold')
    for ext in ('svg', 'png'):
        fig.savefig(a.output_dir / f'HPO_SV_seven_panel_summary.{ext}', dpi=300, facecolor='white')
    plt.close(fig)
    print(f'Saved exact 50.002 × 35 cm figure to {a.output_dir.resolve()}')

if __name__ == '__main__': main()
