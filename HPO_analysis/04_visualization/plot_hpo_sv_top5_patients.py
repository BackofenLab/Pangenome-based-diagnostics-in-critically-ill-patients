                      
"""Plot the first five distinct genes in each patient's saved SV ranking."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({'svg.fonttype': 'none', 'font.family': 'DejaVu Sans', 'font.size': 13,
                     'axes.spines.top': False, 'axes.spines.right': False})
COLORS = {'exonic': '#d66c5f', 'intronic': '#2f9c95', 'intergenic': '#8267a6', 'other': '#8090a0'}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    base = Path(__file__).resolve().parent
    ap.add_argument('--results', type=Path, default=base/'SV_HPO_hierarchical_analysis_PRECOMPUTED_HPO_v3p2_1_fix_genome_location')
    ap.add_argument('--output-dir', type=Path, default=base/'patient_top5_figures')
    a = ap.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    cols = ['patient_id','sample_base','Gene_name','final_rank_within_patient_v6p2', 'final_patient_hpo_score','priority_label','gtf_row_gene_region','gtf_region_class','SV_type','SV_chrom','SV_start','SV_end','cluster','INTEGRATED_PRIORITY_SCORE_V6P2']
    data = pd.read_csv(a.results/'03_integrated/41_top20_per_patient.tsv', sep='\t', usecols=cols, low_memory=False, dtype={'patient_id':str, 'SV_chrom':str})
    data = data[data.Gene_name.notna() & ~data.Gene_name.astype(str).str.strip().isin(['', '.', 'NA'])].copy()
    data['rank'] = pd.to_numeric(data.final_rank_within_patient_v6p2, errors='coerce')
    data = data.sort_values(['patient_id','rank'], kind='stable').drop_duplicates(['patient_id','Gene_name']).groupby('patient_id',sort=False).head(5)
    data.to_csv(a.output_dir/'patient_top5_gene_data.tsv', sep='\t', index=False)
    for pid, group in data.groupby('patient_id', sort=False):
        group = group.sort_values('rank').copy()
        code = str(group.sample_base.iloc[0]).removeprefix('RWGS-')
        cl = int(group.cluster.iloc[0])
        def category(row):
            value = str(row.gtf_region_class).lower()
            return value if value in COLORS else 'other'
        group['class'] = group.apply(category, axis=1)
        fig = plt.figure(figsize=(50.002/2.54, 35/2.54), facecolor='white')
        grid = fig.add_gridspec(2, 1, left=.08, right=.97, top=.86, bottom=.12, hspace=.48, height_ratios=[1, 1.15])
        ax = fig.add_subplot(grid[0])
        scores = pd.to_numeric(group.final_patient_hpo_score, errors='coerce').fillna(0)
        positions = list(range(len(group)))
        bars = ax.barh(positions, scores, color=[COLORS[x] for x in group['class']], height=.66)
        ax.set_yticks(positions, [f"#{int(r)}  {g}" for r,g in zip(group['rank'], group.Gene_name)], fontsize=16)
        ax.invert_yaxis(); ax.set_xlabel('Patient–gene HPO score', fontsize=15)
        ax.bar_label(bars, fmt='%.1f', padding=5, fontsize=12)
        ax.set_xlim(0, max(1, scores.max()*1.20)); ax.set_title('Top five distinct genes in the saved integrated ranking', loc='left', fontsize=17, weight='bold', pad=12)
        for bar, (_, row) in zip(bars, group.iterrows()):
            label = f"{row.SV_chrom}:{int(row.SV_start):,}-{int(row.SV_end):,} (priority: {str(row.priority_label).replace('_', ' ')})"
            if bar.get_width() > 0:
                text = ax.text(bar.get_x() + bar.get_width()*0.02, bar.get_y() + bar.get_height()/2, label,
                               ha='left', va='center', color='white', fontsize=11, weight='bold')
                fig.canvas.draw()
                renderer = fig.canvas.get_renderer()
                available = bar.get_window_extent(renderer).width * 0.94
                required = text.get_window_extent(renderer).width
                if required > available:
                    text.set_fontsize(max(5, 11 * available / required))
                    fig.canvas.draw()
                    if text.get_window_extent(renderer).width > available:
                        text.set_position((bar.get_width() + scores.max()*0.04, bar.get_y() + bar.get_height()/2))
                        text.set_color('#333333')
            else:
                ax.text(0, bar.get_y() + bar.get_height()/2, label, ha='left', va='center',
                        color='#333333', fontsize=11)
        from matplotlib.patches import Patch
        fig.legend(handles=[Patch(facecolor=c, label=k.capitalize()) for k,c in COLORS.items()], title='Event genomic class', frameon=False, loc='upper right', bbox_to_anchor=(.97,.955), ncol=4, fontsize=11)
        ax.text(0, -.22, 'Ordering is the saved integrated rank; bar length is the HPO score, which is one component of that rank.', transform=ax.transAxes, fontsize=11, color='#444444')
        ax2 = fig.add_subplot(grid[1]); ax2.axis('off'); ax2.set_title('Candidate SV and phenotype evidence', loc='left', fontsize=17, weight='bold', pad=14)
        rows=[]
        for _, row in group.iterrows():
            row_region = str(row.gtf_row_gene_region)
            if row_region in ('.','nan',''): row_region = 'Not assigned'
            rows.append([str(int(row['rank'])), str(row.Gene_name), str(row.SV_type), str(row['class']).capitalize(), row_region.replace(';', ', '), f"{row.SV_chrom}:{int(row.SV_start):,}–{int(row.SV_end):,}", str(row.priority_label).replace('_',' ')])
        table = ax2.table(cellText=rows, colLabels=['Rank','Gene','SV type','Event class','Gene-level class','SV position (hg38)','HPO priority'], loc='upper center', cellLoc='left', colLoc='left', colWidths=[.055,.10,.08,.105,.18,.24,.20], bbox=[0,.17,1,.75])
        table.auto_set_font_size(False); table.set_fontsize(12)
        for (r,c), cell in table.get_celld().items():
            cell.set_edgecolor('#d9d9d9')
            if r==0: cell.set_facecolor('#dce7ed'); cell.set_text_props(weight='bold')
            elif r%2==0: cell.set_facecolor('#f4f6f7')
        fig.suptitle(f'Patient {pid}  |  {code}  |  HPO cluster C{cl}', x=.08, y=.96, ha='left', fontsize=22, weight='bold')
        fig.text(.08,.045,'Ranked candidates are exploratory, not proof of causality. One highest-ranked SV per gene is shown.\nEvent class uses event-level GENCODE annotation; gene-level class uses the row-specific GTF annotation.', fontsize=11, color='#444444')
        for ext in ('svg','png'): fig.savefig(a.output_dir/f'patient_{int(pid):02d}_{code}_top5.{ext}', dpi=220, facecolor='white')
        plt.close(fig)
    print(f'Created {data.patient_id.nunique()} patient figures in {a.output_dir.resolve()}')

if __name__ == '__main__': main()
