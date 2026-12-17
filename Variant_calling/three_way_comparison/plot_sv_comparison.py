#!/usr/bin/env python3
import os, sys
import pandas as pd
import matplotlib.pyplot as plt

if len(sys.argv)!=2:
    raise SystemExit('usage: plot_sv_comparison.py <analysis_dir>')
D=sys.argv[1]
P=os.path.join(D,'plots'); os.makedirs(P,exist_ok=True)


def save(name):
    plt.tight_layout(); plt.savefig(os.path.join(P,name+'.png'),dpi=300,bbox_inches='tight'); plt.savefig(os.path.join(P,name+'.pdf'),bbox_inches='tight'); plt.close()

m=pd.read_csv(os.path.join(D,'summary.membership.tsv'),sep='\t')
datasets=[c for c in m.columns if c not in ('MEMBERSHIP','COUNT','PCT_OF_UNION')]

# Membership bar
x=m.sort_values('COUNT',ascending=False).head(30)
plt.figure(figsize=(max(8,0.35*len(x)),6)); plt.bar(range(len(x)),x['COUNT']); plt.xticks(range(len(x)),x['MEMBERSHIP'],rotation=90); plt.ylabel('SV clusters'); plt.xlabel('Membership'); plt.title('SV intersection membership'); save('membership_bar')

# Display the 30 largest intersection patterns with binary membership indicators.
x=m.sort_values('COUNT',ascending=False).head(30).reset_index(drop=True)
fig=plt.figure(figsize=(max(9,0.4*len(x)),7))
gs=fig.add_gridspec(2,1,height_ratios=[2.2,1.4],hspace=0.04)
ax1=fig.add_subplot(gs[0]); ax2=fig.add_subplot(gs[1],sharex=ax1)
ax1.bar(range(len(x)),x['COUNT']); ax1.set_ylabel('Intersection size'); ax1.set_title('UpSet plot'); ax1.tick_params(axis='x',labelbottom=False)
for j,row in x.iterrows():
    ys=[]
    for i,d in enumerate(datasets):
        if int(row[d])==1:
            ax2.scatter(j,i,s=35); ys.append(i)
        else:
            ax2.scatter(j,i,s=12,alpha=.25)
    if len(ys)>1: ax2.plot([j,j],[min(ys),max(ys)],linewidth=1)
ax2.set_yticks(range(len(datasets))); ax2.set_yticklabels(datasets); ax2.set_xlabel('Intersection pattern (top 30 by size)');
fig.tight_layout(); fig.savefig(os.path.join(P,'upset.png'),dpi=300,bbox_inches='tight'); fig.savefig(os.path.join(P,'upset.pdf'),bbox_inches='tight'); plt.close(fig)

# Dataset-level shared and unmatched cluster counts.
ds=pd.read_csv(os.path.join(D,'summary.dataset.tsv'),sep='\t')
plt.figure(figsize=(max(7,1.2*len(ds)),5)); idx=range(len(ds)); plt.bar(idx,ds['UNIQUE_EVENTS'],label='Unique'); plt.bar(idx,ds['SHARED_ANY_EVENTS'],bottom=ds['UNIQUE_EVENTS'],label='Shared'); plt.xticks(idx,ds['DATASET'],rotation=30,ha='right'); plt.ylabel('SV clusters'); plt.legend(); plt.title('Unique vs shared SVs'); save('dataset_unique_shared')

# heatmaps
for metric in ('jaccard','dice','intersection'):
    f=os.path.join(D,f'plot.heatmap.{metric}.tsv'); df=pd.read_csv(f,sep='\t',index_col=0)
    plt.figure(figsize=(max(6,.9*len(df)),max(5,.8*len(df))))
    im=plt.imshow(df.values,aspect='auto'); plt.colorbar(im,label=metric.capitalize()); plt.xticks(range(len(df.columns)),df.columns,rotation=45,ha='right'); plt.yticks(range(len(df.index)),df.index)
    for i in range(len(df.index)):
        for j in range(len(df.columns)):
            v=df.iloc[i,j]; label=f'{v:.2f}' if metric!='intersection' else f'{int(v)}'; plt.text(j,i,label,ha='center',va='center',fontsize=8)
    plt.title(f'{metric.capitalize()} matrix'); save('heatmap_'+metric)

# Dimension totals
for field,file,title in [('SVTYPE','summary.svtype.tsv','SV type totals'),('SIZE_BIN','summary.sizebin.tsv','SV size-bin totals'),('CHROM','summary.chromosome.tsv','Chromosome totals')]:
    df=pd.read_csv(os.path.join(D,file),sep='\t'); tot=df.groupby(field,as_index=False)['COUNT'].sum()
    if field=='CHROM':
        def ck(c):
            s=str(c).replace('chr',''); return (int(s) if s.isdigit() else 100, s)
        tot=tot.sort_values(field,key=lambda s:s.map(ck))
    plt.figure(figsize=(max(8,.42*len(tot)),5)); plt.bar(range(len(tot)),tot['COUNT']); plt.xticks(range(len(tot)),tot[field],rotation=90 if len(tot)>10 else 30,ha='right'); plt.ylabel('SV clusters'); plt.title(title); save(field.lower()+'_totals')

# Generate three-set Venn diagrams when matplotlib-venn is available.
if len(datasets)==3:
    try:
        from matplotlib_venn import venn3
        a,b,c=datasets
        def cnt(bits):
            mask=pd.Series(True,index=m.index)
            for d,val in zip((a,b,c),bits): mask &= (m[d].astype(int)==val)
            return int(m.loc[mask,'COUNT'].sum())
        subsets=(cnt((1,0,0)),cnt((0,1,0)),cnt((1,1,0)),cnt((0,0,1)),cnt((1,0,1)),cnt((0,1,1)),cnt((1,1,1)))
        plt.figure(figsize=(7,7)); venn3(subsets=subsets,set_labels=(a,b,c)); plt.title('Three-way SV overlap'); save('venn3')
    except Exception as e:
        open(os.path.join(P,'venn3.NOT_GENERATED.txt'),'w').write('Install matplotlib-venn to generate Venn diagram.\n'+str(e)+'\n')

print('Plots written:',os.path.basename(D))
