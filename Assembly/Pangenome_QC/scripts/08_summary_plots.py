#!/usr/bin/env python3
"""Generate summary tables and figures from primary graph QC results."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(); p.add_argument('--root',type=Path,required=True); p.add_argument('--completeness',action='store_true'); a=p.parse_args()
r=a.root; o=r/'08_summary'; o.mkdir(exist_ok=True)
plt.rcParams.update({'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'font.size':10})
refs=['CHM13','GRCh38']; colors=['#227b90','#765389']; chrs=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
def save(fig,name):
    fig.tight_layout(); fig.savefig(o/(name+'.svg')); fig.savefig(o/(name+'.png'),dpi=300); plt.close(fig)
stats=pd.concat([pd.read_csv(r/'03_graph_stats'/f'{ref}.tsv',sep='\t',dtype=str).set_index('metric')['value'].rename(ref) for ref in refs],axis=1); stats.to_csv(o/'graph_metrics.tsv',sep='\t')
w=pd.read_csv(r/'04_walk_coverage/walk_coverage_comparison.tsv',sep='\t'); cols=[f'{ref}_represented_bp' for ref in refs]; assert len(w)==44 and w[['sample','haplotype']].drop_duplicates().shape[0]==44
pat=w.groupby('sample')[cols].sum(); pat.to_csv(o/'patient_unioned_walk_span.tsv',sep='\t'); assert len(pat)==22
fig,ax=plt.subplots(figsize=(5,5)); x,y=pat[cols[0]]/1e9,pat[cols[1]]/1e9; lo=min(x.min(),y.min()); hi=max(x.max(),y.max()); ax.plot([lo,hi],[lo,hi],'--',color='0.5'); ax.scatter(x,y,c=colors[0]); ax.set(xlabel='CHM13 represented span (Gb)',ylabel='GRCh38 represented span (Gb)',title='Matched patient source-coordinate unions'); ax.set_aspect('equal'); save(fig,'patient_walk_union')
c=pd.read_csv(r/'05_chromosomes/chromosome_comparison.tsv',sep='\t').set_index('chromosome').loc[chrs]; fig,axes=plt.subplots(3,1,figsize=(11,8),sharex=True)
for ax,metric,title,scale in zip(axes,['graph_ACGT_bp','graph_expansion','compactness'],['Explicit graph sequence (Mb)','ACGT expansion / reference non-N bp','Represented source span / graph ACGT bp'],[1e6,1,1]):
    for ref,col in zip(refs,colors): ax.plot(range(24),c[f'{ref}_{metric}']/scale,marker='o',ms=3,color=col,label=ref)
    ax.set_ylabel(title); ax.grid(axis='y',alpha=.2)
axes[0].legend(frameon=False); axes[-1].set_xticks(range(24),[c[3:] for c in chrs]); save(fig,'chromosome_graph_metrics')
if a.completeness:
    data=pd.concat([pd.read_csv(r/'07_completeness'/f'{ref}.tsv',sep='\t') for ref in refs],ignore_index=True); data.to_csv(o/'chromosome_completeness_all.tsv',sep='\t',index=False)
    assert len(data)==2112 and not data.duplicated(['reference','sample_id','haplotype','chromosome']).any()
    fig,axes=plt.subplots(2,1,figsize=(12,7),sharex=True)
    for ref,ax,col in zip(refs,axes,colors):
        sub=data[data.reference.eq(ref) & data.status.eq('measured')]; vals=[sub.loc[sub.chromosome.eq(c),'completeness_pct'].dropna().to_numpy() for c in chrs]; ax.boxplot(vals,positions=np.arange(24),widths=.65,showfliers=False); ax.set(ylabel='Covered reference (%)',title=ref,ylim=(-2,102)); ax.grid(axis='y',alpha=.2)
    axes[-1].set_xticks(range(24),[c[3:] for c in chrs]); save(fig,'chromosome_completeness')
    g=data[data.status.eq('measured')].groupby(['reference','sample_id','haplotype'])[['covered_bp','denominator_bp']].sum(); g['coverage_pct']=100*g.covered_bp/g.denominator_bp; g.to_csv(o/'haplotype_weighted_reference_coverage.tsv',sep='\t')
