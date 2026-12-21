                      
"""Draw patient top-five candidate genes on a fixed 50.002 × 35 cm canvas."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np

plt.rcParams.update({'svg.fonttype':'none', 'font.family':'DejaVu Sans', 'font.size':8})
REGION_COLORS={'exonic':'#d66c5f','intronic':'#218b85','intergenic':'#8267a6','other':'#8090a0'}
CLUSTER_COLORS=['#33658a','#f6ae2d','#2f9c95','#d76c5e','#8267a6','#96a64e']

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent
    ap.add_argument('--input',type=Path,default=root/'patient_top5_figures/patient_top5_gene_data.tsv')
    ap.add_argument('--clusters',type=Path,default=root/'SV_HPO_hierarchical_analysis_PRECOMPUTED_HPO_v3p2_1_fix_genome_location/01_HPO_patient_clustering/patient_clusters.csv')
    ap.add_argument('--output-dir',type=Path,default=root/'patient_top5_figures')
    a=ap.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(a.input,sep='\t',dtype={'patient_id':str, 'SV_chrom':str})
    p=pd.read_csv(a.clusters,dtype={'patient_id':str})[['patient_id','cluster']]
    p['number']=p.patient_id.astype(int); p=p.sort_values(['cluster','number']).reset_index(drop=True)
    p['x']=np.arange(len(p)); lookup=dict(zip(p.patient_id,p.x)); missing=set(p.patient_id)-set(d.patient_id)
    counts=d.groupby('Gene_name').patient_id.nunique().sort_values(ascending=False)
    genes=sorted(counts.index, key=lambda g:(-counts[g],g))
    d['patient_count_top5']=d.Gene_name.map(counts)
    d['event_class']=d.gtf_region_class.fillna('other').astype(str).str.lower().where(lambda x:x.isin(REGION_COLORS),'other')
    d['SV_location']=d.apply(lambda r:f"{r.SV_chrom}:{int(r.SV_start)}-{int(r.SV_end)}",axis=1)
    d.to_csv(a.output_dir/'patient_gene_dotmap_data.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(1,2,figsize=(50.002/2.54,35/2.54),gridspec_kw={'wspace':.32})
    fig.subplots_adjust(left=.075,right=.99,top=.855,bottom=.145)
    cut=(len(genes)+1)//2
    max_score=pd.to_numeric(d.final_patient_hpo_score,errors='coerce').fillna(0).max()
    def size(v): return 24+125*max(float(v),0)/max(max_score,1)
    for ax,subset in zip(axes,[genes[:cut],genes[cut:]]):
        rows={g:i for i,g in enumerate(subset)}; part=d[d.Gene_name.isin(subset)]
        for pid in missing: ax.axvspan(lookup[pid]-.48,lookup[pid]+.48,color='#e7e7e7',zorder=0)
        for cl,g in p.groupby('cluster',sort=True):
            start,end=g.x.min()-.5,g.x.max()+.5
            ax.axvspan(start,end,ymin=1.006,ymax=1.022,color=CLUSTER_COLORS[int(cl)-1],clip_on=False)
            ax.text((start+end)/2,1.027,f'C{int(cl)}',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontweight='bold',fontsize=9)
            if end < len(p)-.5: ax.axvline(end,color='#bbbbbb',linewidth=.6)
        ax.scatter(part.patient_id.map(lookup),part.Gene_name.map(rows),s=[size(v) for v in pd.to_numeric(part.final_patient_hpo_score,errors='coerce').fillna(0)],c=[REGION_COLORS[v] for v in part.event_class],edgecolors='white',linewidths=.35,zorder=3)
        ax.set_xlim(-.6,len(p)-.4);ax.set_ylim(len(subset)-.5,-.5)
        ax.set_xticks(p.x,[f'P{x}' for x in p.patient_id],rotation=90,fontsize=7.5);ax.tick_params(axis='x',length=0,pad=3)
        ax.set_yticks(range(len(subset)),subset,fontsize=8);ax.tick_params(axis='y',length=0,pad=4)
        ax.grid(axis='y',color='#ededed',linewidth=.5);ax.set_axisbelow(True)
        for spine in ax.spines.values():spine.set_visible(False)
    fig.suptitle('Top-five SV-associated genes across patients',x=.075,y=.97,ha='left',fontweight='bold',fontsize=19)
    fig.text(.075,.935,'Patients are grouped by precomputed HPO cluster; genes are ordered by the number of patients with that gene in their top five.',fontsize=10)
    fig.text(.075,.915,'Two panels continue the same gene list. Gray column: patient 17 has no SV genotype data.',fontsize=10,color='#555555')
    region_handles=[Patch(facecolor=color,label=name.capitalize()) for name,color in REGION_COLORS.items()]
    fig.legend(handles=region_handles,title='Event genomic class',loc='lower left',bbox_to_anchor=(.075,.064),ncol=4,frameon=False,fontsize=9,title_fontsize=10)
    vals=[10,30,60]; handles=[Line2D([],[],marker='o',linestyle='',markerfacecolor='#555555',markeredgecolor='white',markersize=np.sqrt(size(x)),label=str(x)) for x in vals]
    fig.legend(handles=handles,title='Patient–gene HPO score',loc='lower left',bbox_to_anchor=(.43,.064),ncol=3,frameon=False,fontsize=9,title_fontsize=10)
    fig.text(.075,.025,'A dot means the gene is among the patient’s top five distinct genes by saved integrated rank; dot size shows HPO score, one component of that rank.\nCoordinates, HPO priority and SV details are in the accompanying table. Rankings are exploratory and do not establish causality.',fontsize=9,color='#444444',va='bottom')
    for ext in ('svg','png'):fig.savefig(a.output_dir/f'patient_gene_top5_dotmap.{ext}',dpi=300,facecolor='white')
    plt.close(fig);print(f'{len(d)} dots, {len(genes)} genes, {len(p)} patients; saved to {a.output_dir.resolve()}')

if __name__=='__main__':main()
