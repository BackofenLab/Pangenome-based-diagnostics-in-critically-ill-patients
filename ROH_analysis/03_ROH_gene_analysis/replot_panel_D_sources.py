#!/usr/bin/env python3
"""Replot Panel D with database sources, from a completed ROH gene analysis.
Place this file next to analyze_roh_genes.py. No permutations are run.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import analyze_roh_genes as m
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


def as_bool(x):
    z=x.astype(str).str.lower().map({'true':True,'false':False,'1':True,'0':False})
    m.check(z.notna().all(), f'Unexpected boolean values: {x.name}')
    return z.astype(bool)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run-dir',type=Path,required=True,help='Existing completed output directory (pilot or full run)')
    p.add_argument('--dpi',type=int,default=None); p.add_argument('--threshold',type=int)
    a=p.parse_args(); root=a.run_dir.resolve(); cfg=m.load_config(root/'run_config.json'); q=cfg['analysis']; t=q['primary_threshold'] if a.threshold is None else a.threshold
    meta=m.tab(root/'06_QC/patient_metadata_qc.tsv',dtype=str).set_index('sample_id'); ids=m.sample_order(meta)
    cc=m.tab(root/'04_reference_comparison/primary_gene_states.tsv.gz'); cc=cc[cc.threshold==t].copy()
    m.check(len(cc)>0 and not cc.duplicated(['sample_id','ensembl_id']).any(),'Missing or duplicate states')
    top=cc[cc.comparison_code.isin(m.POSITIVE_STATES)].groupby('ensembl_id').sample_id.nunique().sort_values(ascending=False).head(q['heatmap_top_genes']).index.tolist()
    plt.rcParams.update({'font.size':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(13,12))
    out=root/'05_figures'; out.mkdir(exist_ok=True)
    stem=out/f'panel_D_threshold_{t}_database_sources'
    if not top:
        ax.text(.5,.5,'No fully contained primary genes',ha='center',va='center',transform=ax.transAxes); ax.set_axis_off()
        m.savefig(fig,stem,a.dpi or q['dpi']); m.write(pd.DataFrame(columns=['ensembl_id',*ids]),stem.with_name(stem.name+'_matrix.tsv')); m.write(pd.DataFrame(columns=['ensembl_id','gene_symbol','membership','sources','plot_label']),stem.with_name(stem.name+'_labels.tsv')); return
    cc=cc[cc.ensembl_id.isin(top)]
    uni=m.tab(root/'00_all_gene_annotations/paired_gene_universe.tsv',dtype=str).set_index('ensembl_id').loc[top]
    ev=m.tab(root/'00_all_gene_annotations/catalogue_phenotype_evidence.tsv.gz',dtype=str)
    m.check(set(ev.source)<=m.SOURCES,'Unexpected catalogue sources')
    source_map=ev.groupby('catalogue_key').source.agg(lambda x:', '.join(sorted(set(x))))
    labels=[]; audit=[]
    for k in top:
        z=uni.loc[k]; sources=source_map.get(k,''); known=z.membership=='catalogue'
        m.check(bool(sources)==known,f'Catalogue source/membership discrepancy: {k}')
        label=(z.gene_symbol or k)+(' ['+sources+']' if known else '')
        labels.append(label); audit.append({'ensembl_id':k,'gene_symbol':z.gene_symbol,'membership':z.membership,'sources':sources,'plot_label':label})
    mat=cc.pivot(index='ensembl_id',columns='sample_id',values='comparison_code').reindex(index=top,columns=ids)
    m.check(not mat.isna().any().any(),'Missing comparison state')
    mat=mat.to_numpy(dtype=int); states=m.STATE_KEYS
    m.draw_state_matrix(ax,mat,labels,ids,meta,'D  Recurrent primary genes (database sources)',font=8)
    fig.subplots_adjust(left=.33,right=.98,top=.95,bottom=.23)
    m.savefig(fig,stem,a.dpi or q['dpi'])
    m.write(pd.DataFrame(audit),out/f'panel_D_threshold_{t}_database_sources_labels.tsv')
    m.write(pd.DataFrame(mat,index=top,columns=ids).rename_axis('ensembl_id').reset_index().replace({i:s for i,s in enumerate(states)}),out/f'panel_D_threshold_{t}_database_sources_matrix.tsv')
    print('Saved:',stem,flush=True)

if __name__=='__main__': main()
