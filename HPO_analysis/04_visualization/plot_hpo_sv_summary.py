                      
"""Summarize a completed precomputed-cluster SV/HPO analysis."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({'svg.fonttype': 'none', 'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
COLORS = ['#33658a', '#f6ae2d', '#2f9c95', '#d76c5e', '#8267a6', '#96a64e']


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results', type=Path, default=Path(r'EXAMPLE_PATH'))
    ap.add_argument('--output', type=Path, default=Path('hpo_sv_summary_figures'))
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    integrated = args.results / '03_integrated'
    groups = args.results / '02_HPO_cluster_SV_gene_analysis'
    columns = ['patient_id', 'sample_base', 'cluster', '_event_key_v4', 'SV_type', 'gtf_region_class', 'Gene_name', 'priority_label', 'final_patient_hpo_score', 'causal_rarity_eligible_v6p2', 'SV_chrom', 'SV_start', 'SV_end']
    data = pd.read_csv(integrated / '40_all_integrated_ranked_candidates.tsv', sep='\t', usecols=columns, low_memory=False, dtype={'patient_id': str, 'SV_chrom': str})
    focus = pd.read_csv(groups / 'HPO_cluster_gene_focus.tsv', sep='\t')
    events = data.drop_duplicates(['patient_id', '_event_key_v4']).copy()
    unique = data.drop_duplicates('_event_key_v4').copy()
    named_genes = data[data.Gene_name.notna() & ~data.Gene_name.astype(str).str.strip().isin(['', '.', 'NA'])]
    pairs = named_genes.drop_duplicates(['patient_id', 'Gene_name']).copy()
    patient_map = data[['patient_id', 'sample_base', 'cluster']].drop_duplicates('patient_id').copy()
    patient_map['patient_num'] = pd.to_numeric(patient_map.patient_id)
    patient_map = patient_map.sort_values('patient_num')
    patient_map['label'] = patient_map.patient_id.map(lambda x: 'P'+str(x))
    def save(name):
        plt.tight_layout()
        for suffix in ('png', 'svg'):
            plt.savefig(args.output / (name + '.' + suffix), dpi=300, bbox_inches='tight')
        plt.close()
    def foot(text):
        plt.gcf().text(.01, .01, text, fontsize=8, color='#555555')

    summary = pd.read_csv(args.results / '00_run_info/core_run_summary.tsv', sep='\t').set_index('metric')['value']
    labels = ['Input carrier\nobservations', 'Retained carrier\nobservations', 'Retained unique\nSVs', 'SV–gene\nrows', 'Unique\ngenes']
    vals = [int(summary[k]) for k in ['input_carrier_rows', 'retained_carrier_rows', 'retained_unique_svs', 'final_sv_gene_rows', 'final_unique_genes']]
    fig, ax = plt.subplots(figsize=(10, 5.3)); bars = ax.bar(labels, vals, color=COLORS[:5]); ax.bar_label(bars, labels=[f'{v:,}' for v in vals], padding=3); ax.set_ylabel('Count'); ax.set_ylim(0, max(vals)*1.17); ax.set_title('Analysis overview: recorded run counts', loc='left', weight='bold'); foot('Bars represent different units; compare counts within their stated unit.'); save('01_analysis_overview')

    counts = patient_map[['patient_id', 'label', 'cluster']].merge(events.groupby('patient_id').size().rename('n'), left_on='patient_id', right_index=True)
    counts.to_csv(args.output/'02_patient_sv_counts.tsv', sep='\t', index=False)
    fig, ax = plt.subplots(figsize=(11, 5.4)); ax.bar(counts.label, counts.n, color=[COLORS[(int(c)-1)%6] for c in counts.cluster]); ax.set_ylabel('Distinct retained SV events per patient'); ax.set_xlabel('Patient'); ax.set_title('Retained SV events by patient', loc='left', weight='bold'); ax.tick_params(axis='x', rotation=90); foot('Each patient–event counted once; colors indicate precomputed HPO cluster.'); save('02_patient_sv_counts')

    kind = unique.SV_type.fillna('Unknown').value_counts(); kind.to_csv(args.output/'03_sv_type_counts.tsv', sep='\t', header=['events'])
    fig, ax = plt.subplots(figsize=(8, 5)); ax.bar(kind.index.astype(str), kind.values, color=COLORS[0]); ax.set_ylabel('Distinct retained SV events'); ax.set_xlabel('Normalized SV type'); ax.set_title('SV event types', loc='left', weight='bold'); ax.tick_params(axis='x', rotation=30); foot('Unique event keys across all retained patient–gene rows.'); save('03_sv_type_distribution')

    region = unique.gtf_region_class.fillna('Unknown').value_counts(); region.to_csv(args.output/'04_genomic_region_counts.tsv', sep='\t', header=['events'])
    fig, ax = plt.subplots(figsize=(9, max(4.5, len(region)*.42+1.5))); region.sort_values().plot.barh(ax=ax, color=COLORS[2]); ax.set_xlabel('Distinct retained SV events'); ax.set_ylabel('GENCODE region class'); ax.set_title('Genomic distribution of retained SVs', loc='left', weight='bold'); foot('One row per event; region class is the event-level GTF annotation.'); save('04_genomic_region_distribution')

    pp = pairs.priority_label.fillna('Unknown').value_counts(); pp.to_csv(args.output/'05_hpo_priority_counts.tsv', sep='\t', header=['patient_gene_pairs'])
    fig, ax = plt.subplots(figsize=(9, 5.8)); pp.sort_values().plot.barh(ax=ax, color=COLORS[3]); ax.set_xlabel('Distinct patient–gene pairs'); ax.set_ylabel('HPO priority label'); ax.set_title('Patient–gene phenotype evidence', loc='left', weight='bold'); foot('Labels are descriptive ranking categories, not probabilities of causality.'); save('05_hpo_priority_distribution')

    cluster = patient_map.groupby('cluster').patient_id.nunique().rename('patients').to_frame(); cluster['events'] = events.groupby('cluster')['_event_key_v4'].nunique(); cluster['genes'] = named_genes.groupby('cluster')['Gene_name'].nunique(); cluster.to_csv(args.output/'06_cluster_summary.tsv', sep='\t')
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.7));
    for ax, col, label in zip(axes, ['patients','events','genes'], ['Patients with SV data','Distinct SV events','Distinct genes']):
        ax.bar(['C'+str(int(x)) for x in cluster.index], cluster[col], color=COLORS); ax.set_title(label); ax.set_xlabel('HPO cluster'); ax.set_ylabel('Count')
    fig.suptitle('SV analysis by precomputed HPO cluster', x=.02, ha='left', weight='bold'); foot('Events and genes can occur in more than one cluster; patient 17 has no SV data.'); save('06_cluster_summary')

    focus = focus[focus.Gene_name.notna() & ~focus.Gene_name.astype(str).str.strip().isin(['', '.', 'NA'])].copy()
    focus['HIERARCHY_GENE_FOCUS_SCORE_V6P2'] = pd.to_numeric(focus['HIERARCHY_GENE_FOCUS_SCORE_V6P2'], errors='coerce')
    top = focus.sort_values('HIERARCHY_GENE_FOCUS_SCORE_V6P2', ascending=False).head(20).copy()
    top['label'] = top.apply(lambda row: f"{row.Gene_name} (C{int(row.hierarchy_group)})", axis=1)
    top.to_csv(args.output/'07_top_cluster_genes.tsv', sep='\t', index=False)
    fig, ax = plt.subplots(figsize=(10, 8)); plot=top.iloc[::-1]; ax.barh(plot.label, plot.HIERARCHY_GENE_FOCUS_SCORE_V6P2, color=[COLORS[(int(c)-1)%6] for c in plot.hierarchy_group]); ax.set_xlabel('Cluster–gene focus score'); ax.set_ylabel('Gene and HPO cluster'); ax.set_title('Top 20 cluster–gene candidates', loc='left', weight='bold'); foot('Highest focus scores across cluster–gene pairs; exploratory prioritization, not evidence of causality.'); save('07_top_cluster_genes')
    print(f'Saved 7 plots (PNG and editable-text SVG) and underlying tables to {args.output.resolve()}')

if __name__ == '__main__':
    main()
