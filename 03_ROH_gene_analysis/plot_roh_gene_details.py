#!/usr/bin/env python3
"""Plot existing ROH-gene results. No variant calling or permutations."""
import argparse
from pathlib import Path
import subprocess,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
# Shared analysis definitions and sample ordering.
import analyze_roh_genes as m

REFS=m.REFS; RC=dict(zip(REFS,['#0072B2','#D55E00']))
MEM=['catalogue','non_catalogue','unresolved']; MC=dict(zip(MEM,['#0072B2','#D55E00','#999999']))
MODELS=['length_matched','density_matched']; METRICS=['total_genes','catalogue_genes','non_catalogue_genes','catalogue_fraction']
SOURCE_ORDER=['OMIM','DDG2P','sysndd','ClinGen_curation','ClinGen_VCEP']

def read(p,**kw): return pd.read_csv(p,sep='\t',**kw)
def bools(s):
    z=s.astype(str).str.lower().map({'true':True,'false':False,'1':True,'0':False}); m.check(z.notna().all(),f'Invalid boolean {s.name}'); return z.astype(bool)
def source_combo(value):
    tokens=set(str(value).split('|'))-{''}
    m.check(tokens<=set(SOURCE_ORDER),f'Unexpected database source: {value}')
    return ' + '.join(x for x in SOURCE_ORDER if x in tokens)

def source_counts(h,groups):
    return h.groupby(groups+['source_combination']).gene_key.nunique().rename('unique_genes').reset_index()

def union_counts(ph):
    records=[]
    for k in MEM:
        z=ph[ph.membership==k]
        a=set(z.loc[z.reference=='GRCh38','gene_key']); b=set(z.loc[z.reference=='CHM13','gene_key'])
        scopes={'GRCh38':a,'CHM13':b,'Either reference':a|b,'Shared detections':a&b,'GRCh38 detections only':a-b,'CHM13 detections only':b-a}
        records.extend({'scope':name,'membership':k,'count':len(v)} for name,v in scopes.items())
    out=pd.DataFrame(records).pivot(index='scope',columns='membership',values='count').reindex(columns=MEM,fill_value=0).reset_index().rename_axis(None,axis=1)
    out['total']=out[MEM].sum(axis=1)
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--run-dir',type=Path,required=True); ap.add_argument('--threshold',type=int); ap.add_argument('--dpi',type=int,default=300); ap.add_argument('--skip-heatmap',action='store_true'); a=ap.parse_args()
    root=a.run_dir.resolve(); cfg=m.load_config(root/'run_config.json'); q=cfg['analysis']; t=q['primary_threshold'] if a.threshold is None else a.threshold; dpi=a.dpi
    out=root/'07_detailed_figures'/f'threshold_{t}'; out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    meta=m.tab(root/'06_QC/patient_metadata_qc.tsv',dtype=str).set_index('sample_id'); ids=m.sample_order(meta); y=np.arange(len(ids)); n=len(ids)
    labels=[s.replace('RWGS-','')+' | '+meta.loc[s,'nationality']+(' *' if meta.loc[s,'qc']=='Low' else '') for s in ids]
    def save(fig,name): m.savefig(fig,out/name,dpi); print('Saved',name,flush=True)
    def label(ax):
        ax.set_yticks(y,labels,fontsize=7); ax.set_ylim(n-.5,-.5); ax.grid(axis='x',alpha=.15); ax.set_axisbelow(True)
        for tick,s in zip(ax.get_yticklabels(),ids): tick.set_color(m.GROUP_COLORS[meta.loc[s,'geographic_group']])
    def note(fig,text): fig.text(.01,.01,text,fontsize=8,color='#555555',wrap=True)
    def finish(fig,name,foot=None):
        fig.tight_layout(rect=(0,.045 if foot else 0,1,.96));
        if foot: note(fig,foot)
        save(fig,name)
    def pairlegend(ax): ax.legend(handles=[Patch(facecolor=RC[r],label=r) for r in REFS],frameon=False)
    sm=read(root/'02_patient_statistics/patient_gene_counts.tsv'); z=sm[sm.threshold==t].copy(); m.check(len(z)==n*2 and not z.duplicated(['reference','sample_id']).any(),'Incomplete patient summary')
    # Full segment table is essential to retain ROHs that have zero gene overlaps.
    links=read(root/'01_gene_ROH_overlap/gene_ROH_segment_links.tsv.gz',low_memory=False); links=links[links.threshold==t].copy()
    for c in ('primary_gene','fully_contained_single_roh'): links[c]=bools(links[c])
    links['primary_hit']=links.primary_gene & links.fully_contained_single_roh & (links.evaluable_fraction>=q['minimum_gene_evaluable_fraction'])
    keys=['reference','sample_id','roh_id']; rows=[]
    for r in REFS:
        seg=read(cfg['references'][r]['segments']); seg=seg[seg.threshold_het_per_Mb==t].copy(); seg['reference']=r; seg['chrom']=seg.chrom.map(m.chrom); seg['roh_id']=seg.chrom+':'+seg.start0.astype(str)+'-'+seg.end0.astype(str); rows.append(seg)
    seg=pd.concat(rows,ignore_index=True); m.check(not seg.duplicated(keys).any(),'Duplicate ROH segment identifiers'); m.check(set(map(tuple,links[keys].drop_duplicates().to_numpy()))<=set(map(tuple,seg[keys].to_numpy())),'Saved overlaps do not match source segments')
    burden=seg.copy(); burden['roh_mb']=burden.span_bp/1e6
    for name,g in [('all_overlap',links),('primary_total',links[links.primary_hit])]+[(f'primary_{k}',links[links.primary_hit & (links.membership==k)]) for k in MEM]:
        counts=g.groupby(keys).gene_key.nunique().rename(name); burden=burden.merge(counts,on=keys,how='left'); burden[name]=burden[name].fillna(0).astype(int)
    burden['primary_genes_per_Mb']=burden.primary_total/burden.roh_mb; burden['all_overlap_genes_per_Mb']=burden.all_overlap/burden.roh_mb
    burden=burden.merge(meta.reset_index()[['sample_id','nationality','geographic_group','qc']],on='sample_id',how='left'); m.write(burden,out/'per_ROH_gene_burden.tsv')
    chk=burden.groupby(['reference','sample_id']).primary_total.sum(); expected=z.set_index(['reference','sample_id']).primary_total; m.check(np.array_equal(chk.reindex(expected.index,fill_value=0).to_numpy(),expected.to_numpy()),'Per-segment primary gene totals disagree with original summary')
    counts=burden.groupby(['reference','sample_id']).size().rename('n_roh'); zz=z.merge(counts,on=['reference','sample_id'],how='left'); zz.n_roh=zz.n_roh.fillna(0).astype(int)
    for k in ['primary_total','primary_catalogue','primary_non_catalogue','all_overlap_total']:
        zz[k+'_per_ROH']=zz[k]/zz.n_roh.replace(0,np.nan); zz[k+'_per_Mb']=zz[k]/(zz.roh_span_bp/1e6).replace(0,np.nan)
    m.write(zz,out/'per_patient_gene_burden_normalized.tsv')
    # Source combinations are mutually exclusive. Count gene identities, not source memberships.
    h=links[links.primary_hit & (links.membership=='catalogue')].copy()
    h['source_combination']=h.catalogue_sources.map(source_combo)
    m.check(not (h.source_combination=='').any(),'Catalogue hit has no source')
    m.check(h.groupby('gene_key').source_combination.nunique().le(1).all(),'Conflicting source combinations for one gene ID')
    h=h.drop_duplicates(['reference','sample_id','gene_key'])
    source=source_counts(h, ['reference'])
    union=source_counts(h.assign(reference='Either reference'),['reference'])
    source=pd.concat([source,union],ignore_index=True)
    m.write(source,out/'source_rankings.tsv')
    rank=union.sort_values(['unique_genes','source_combination'],ascending=[False,True]).source_combination.tolist()
    source_patient=source_counts(h,['reference','sample_id'])
    m.write(source_patient,out/'source_combinations_by_patient.tsv')
    # Verify counts against the saved patient-level primary catalogue counts.
    src_check=source_patient.groupby(['reference','sample_id']).unique_genes.sum()
    exp=z.set_index(['reference','sample_id']).primary_catalogue
    m.check(np.array_equal(src_check.reindex(exp.index,fill_value=0).to_numpy(),exp.to_numpy()),'Exclusive source counts disagree with patient summary')
    refs_plot=[*REFS,'Either reference']; colors=[RC[r] for r in REFS]+['#009E73']
    fig,ax=plt.subplots(figsize=(11,max(3.5,len(rank)*.5+1.6))); yy=np.arange(len(rank))
    for j,(r,color) in enumerate(zip(refs_plot,colors)):
        vv=source[source.reference==r].set_index('source_combination').unique_genes.reindex(rank,fill_value=0)
        ax.barh(yy+(j-1)*.23,vv,height=.21,color=color,label=f'{r} (n={int(vv.sum())})')
    ax.set_yticks(yy,rank,fontsize=8); ax.invert_yaxis(); ax.set_xlabel('Distinct catalogue genes'); ax.set_title('Exclusive database combinations across the cohort'); ax.legend(frameon=False)
    if not rank: ax.text(.5,.5,'No primary catalogue genes',transform=ax.transAxes,ha='center')
    finish(fig,'01_top_database_sources','Each gene occurs in exactly one source combination per reference or union. Do not sum reference totals; the union already deduplicates them.')
    fig,axs=plt.subplots(1,2,figsize=(max(12,len(rank)*.8+5),max(5,n*.36)),sharey=True)
    for ax,r in zip(axs,REFS):
        sub=source_patient[source_patient.reference==r]
        mat=sub.pivot(index='sample_id',columns='source_combination',values='unique_genes').reindex(index=ids,columns=rank).fillna(0)
        if rank:
            im=ax.imshow(np.log1p(mat),aspect='auto',cmap='Blues',vmin=0,vmax=max(1,np.log1p(source_patient.unique_genes.max())))
            ax.set_xticks(np.arange(len(rank)),rank,rotation=70,ha='right',fontsize=7)
            for i in range(n):
                for j in range(len(rank)): ax.text(j,i,str(int(mat.iloc[i,j])),ha='center',va='center',fontsize=6,color='white' if np.log1p(mat.iloc[i,j])>.65*im.norm.vmax else '#222222')
        else:
            ax.set_xticks([]); ax.text(.5,.5,'No primary catalogue genes',transform=ax.transAxes,ha='center')
        label(ax); ax.set_title(r)
    finish(fig,'02_database_sources_by_patient','Exclusive source combinations; each primary catalogue gene is counted once per patient and reference. * Low genome eligibility.')
    # Distinct primary IDs across patients and references. Reference-specific detection is
    # not evidence of discordance without opposite-reference evaluability.
    ph=links[links.primary_hit].copy()
    m.check(ph.groupby('gene_key').membership.nunique().le(1).all(),'Conflicting primary membership')
    m.check(ph.gene_key.astype(str).str.fullmatch(r'ENSG[0-9]+').all(),'Primary gene lacks stable Ensembl ID')
    pooled=union_counts(ph)
    m.write(pooled,out/'cohort_unique_primary_gene_counts.tsv')
    m.write(ph[['gene_key','gene_symbol','membership','reference','sample_id']].drop_duplicates(),out/'primary_gene_presence.tsv.gz')
    patient_union=pd.concat([union_counts(ph[ph.sample_id==ss]).assign(sample_id=ss) for ss in ids],ignore_index=True)
    m.write(patient_union,out/'patient_unique_primary_gene_counts.tsv')
    fig,axs=plt.subplots(1,2,figsize=(12,4.7))
    scopes=['GRCh38','CHM13','Either reference']; cats=['GRCh38 detections only','CHM13 detections only','Shared detections'];
    for ax,scopes,title in zip(axs,[scopes,cats],['Distinct primary genes','Reference detection sets']):
        left=np.zeros(len(scopes)); vv=pooled.set_index('scope').reindex(scopes)
        for k in MEM:
            ax.barh(np.arange(len(scopes)),vv[k],left=left,color=MC[k],label=k.replace('_',' ')); left+=vv[k].to_numpy()
        for i,v in enumerate(left): ax.text(v,i,f' {int(v)}',va='center',fontsize=8)
        ax.set_xlim(0,max(1,left.max()*1.18)); ax.set_yticks(np.arange(len(scopes)),scopes); ax.invert_yaxis(); ax.set_xlabel('Distinct stable gene IDs'); ax.set_title(title); ax.legend(frameon=False,fontsize=7)
    finish(fig,'17_cohort_unique_gene_burden','Union counts each gene once across all patients and both references. Shared means detected in both reference datasets, not necessarily in the same patient; detection-only counts do not imply joint evaluability.')
    fig,ax=plt.subplots(figsize=(10,max(6,n*.39))); left=np.zeros(n)
    for k in MEM:
        vals=patient_union[patient_union.scope=='Either reference'].set_index('sample_id').reindex(ids)[k].to_numpy(); ax.barh(y,vals,left=left,color=MC[k],label=k.replace('_',' ')); left+=vals
    label(ax); ax.set_xlabel('Distinct primary genes across either reference'); ax.set_title('Per-patient deduplicated reference union'); ax.legend(frameon=False)
    finish(fig,'18_patient_unique_gene_burden','One count per stable gene ID in each patient, regardless of which reference detects it. Does not require joint evaluability.')
    # Per-patient absolute and normalized burden.
    fig,axs=plt.subplots(1,3,figsize=(16,max(6,n*.39)))
    for ax,k,title in zip(axs,['primary_total','primary_total_per_ROH','primary_total_per_Mb'],['Total primary genes','Mean primary genes per ROH','Primary genes per Mb of ROH']):
        for j,r in enumerate(REFS):
            v=zz[zz.reference==r].set_index('sample_id').reindex(ids); xx=v[k].to_numpy(); yy=y+(j-.5)*.34; ax.barh(yy,np.nan_to_num(xx,nan=0),height=.3,color=RC[r],label=r)
            for i in np.flatnonzero(~np.isfinite(xx)): ax.text(0,yy[i],'NA',fontsize=6,va='center')
        label(ax); ax.set_title(title); ax.set_xlabel('Genes' if k=='primary_total' else ('Genes / ROH' if k.endswith('ROH') else 'Genes / Mb')); ax.legend(frameon=False,fontsize=7)
    finish(fig,'03_patient_gene_burden','Primary = fully contained, evaluable, matched protein-coding genes. No ROH means normalized rates are undefined (NA).')
    # Each dot is a single segment, including zero gene segments.
    fig,axs=plt.subplots(2,2,figsize=(11,8));
    for ax,k,title in zip(axs.ravel(),['all_overlap','primary_total','primary_catalogue','primary_non_catalogue'],['All overlapping gene identifiers','Primary protein-coding genes','Catalogue primary genes','Non-catalogue primary genes']):
        for r in REFS:
            v=burden[burden.reference==r]; ax.scatter(v.roh_mb,v[k],s=17,alpha=.6,color=RC[r],label=r)
        ax.set_xlabel('Individual ROH span (Mb)'); ax.set_ylabel('Gene count'); ax.set_title(title); ax.legend(frameon=False)
    finish(fig,'04_gene_burden_per_individual_ROH','Each point is a segment, not an independent patient. Zero-gene ROHs are included. Association is descriptive, not a causal effect.')
    # Patient-level segment density, keep separate refs; zero-ROH rows blank.
    fig,axs=plt.subplots(1,2,figsize=(12,max(6,n*.38)))
    for ax,r in zip(axs,REFS):
        for i,s in enumerate(ids):
            v=burden[(burden.reference==r)&(burden.sample_id==s)].primary_genes_per_Mb.to_numpy();
            if len(v): ax.scatter(v,np.full(len(v),i),s=13,color=RC[r],alpha=.5); ax.scatter(np.median(v),i,marker='D',s=22,color='#222222')
            else: ax.text(0,i,'No ROH',fontsize=7,va='center')
        label(ax); ax.set_xlabel('Primary genes per Mb in each ROH'); ax.set_title(r)
    finish(fig,'05_ROH_gene_density_by_patient','Dots = individual ROHs; black diamonds = median segment density within patient. Rates differ from pooled patient gene/Mb.')
    # Length classes, paired sample rows, membership non-overlapping.
    length=read(root/'02_patient_statistics/gene_counts_by_ROH_length.tsv'); length=length[length.threshold==t]; fig,axs=plt.subplots(1,3,figsize=(16,max(6,n*.39)))
    for ax,cl in zip(axs,m.CLASSES):
        for j,r in enumerate(REFS):
            sub=length[(length.reference==r)&(length.roh_length_class==cl)].pivot(index='sample_id',columns='membership',values='primary_genes').reindex(index=ids,columns=MEM).fillna(0); left=np.zeros(n)
            for k in MEM:
                ax.barh(y+(j-.5)*.34,sub[k],left=left,height=.31,color=MC[k],hatch='///' if j else '',edgecolor='#ffffff',linewidth=.3); left+=sub[k].to_numpy()
        label(ax); ax.set_title(cl); ax.set_xlabel('Primary gene count')
    axs[-1].legend(handles=[Patch(facecolor=MC[k],label=k.replace('_',' ')) for k in MEM[:2]]+[Patch(facecolor='white',edgecolor='gray',label='GRCh38'),Patch(facecolor='white',edgecolor='gray',hatch='///',label='CHM13')],frameon=False,fontsize=7)
    finish(fig,'06_gene_counts_by_ROH_length','Full gene containment and ≥95% evaluability (or configured cutoff). Categories are based on segment physical span.')
    # All gene biotypes: deduplicate across patients, loci and ROH segments within each reference.
    # A stable key with different biotypes across loci is retained once as ambiguous biotype.
    bio=links[['reference','gene_key','gene_type','membership']].drop_duplicates()
    m.check(bio.groupby(['reference','gene_key']).membership.nunique().le(1).all(),'Conflicting catalogue membership for all-gene key')
    bio=bio.groupby(['reference','gene_key'],as_index=False).agg(gene_type=('gene_type',lambda x: x.iloc[0] if x.nunique(dropna=False)==1 else 'ambiguous biotype'),membership=('membership','first'))
    bc=bio.groupby(['reference','gene_type','membership']).size().rename('unique_genes').reset_index()
    m.write(bc,out/'cohort_unique_genes_by_biotype.tsv')
    m.write(bio,out/'cohort_unique_gene_keys.tsv.gz')
    # Include every biotype; collapse the tail for readability without dropping counts.
    types=bc.groupby('gene_type').unique_genes.sum().nlargest(12).index.tolist()
    bc['display_type']=bc.gene_type.where(bc.gene_type.isin(types),'Other biotypes')
    if (bc.display_type=='Other biotypes').any(): types.append('Other biotypes')
    fig,axs=plt.subplots(1,2,figsize=(12,5))
    for ax,r in zip(axs,REFS):
        v=bc[bc.reference==r].groupby(['display_type','membership']).unique_genes.sum().unstack(fill_value=0).reindex(index=types,columns=MEM,fill_value=0).fillna(0); left=np.zeros(len(v))
        for k in MEM: ax.barh(np.arange(len(v)),v[k],left=left,color=MC[k],label=k.replace('_',' ')); left+=v[k].to_numpy()
        ax.set_yticks(np.arange(len(v)),types,fontsize=8); ax.invert_yaxis(); ax.set_xlabel('Distinct gene keys across patients'); ax.set_title(f'{r} (n={int(left.sum())})'); ax.legend(frameon=False,fontsize=7)
        if not len(v): ax.text(.5,.5,'No overlapping genes',transform=ax.transAxes,ha='center')
    finish(fig,'07_all_gene_biotypes','Any positive gene-body overlap; deduplicated by gene key within each reference. Unidentified loci have reference-local keys; reference totals are not additive.')
    # Threshold sensitivity (descriptive only).
    fig,axs=plt.subplots(1,2,figsize=(12,6));
    for ax,r in zip(axs,REFS):
        for s in ids:
            v=sm[(sm.reference==r)&(sm.sample_id==s)].sort_values('threshold'); ax.plot(v.threshold,v.primary_total,marker='o',ms=2,lw=.8,alpha=.75,color=m.GROUP_COLORS[meta.loc[s,'geographic_group']]);
        ax.set_xticks(sorted(sm.threshold.unique())); ax.set_xlabel('Maximum heterozygous SNVs/Mb'); ax.set_ylabel('Primary gene count'); ax.set_title(r)
    finish(fig,'08_threshold_sensitivity','One line per patient. No permutation inference is implied at untested thresholds.')
    # Detailed per-patient segment counts, with a consistent reference and membership key.
    for r in REFS:
        fig,axs=plt.subplots(int(np.ceil(n/3)),3,figsize=(15,max(3,np.ceil(n/3)*2.6)),squeeze=False)
        for ax,s in zip(axs.ravel(),ids):
            v=burden[(burden.reference==r)&(burden.sample_id==s)].sort_values(['roh_mb','chrom','start0']).reset_index(drop=True); yy=np.arange(len(v)); left=np.zeros(len(v)); ax.set_title(s.replace('RWGS-','')+' | '+meta.loc[s,'nationality']+(' *' if meta.loc[s,'qc']=='Low' else ''),fontsize=8,color=m.GROUP_COLORS[meta.loc[s,'geographic_group']])
            if not len(v): ax.text(.5,.5,'No ROH',ha='center',va='center',transform=ax.transAxes); ax.set_xticks([]); ax.set_yticks([]); continue
            for k in MEM[:2]: ax.barh(yy,v['primary_'+k],left=left,color=MC[k],height=.8); left+=v['primary_'+k].to_numpy()
            # Keep zero-gene segments visible; lengths remain available in the segment TSV.
            ax.scatter(np.zeros((v.primary_total==0).sum()),yy[v.primary_total==0],marker='|',s=18,color='#555555'); ax.set_ylim(len(v)-.5,-.5); ax.set_xlabel('Primary gene count',fontsize=7); ax.set_ylabel('ROH (ordered by size)',fontsize=7)
            if len(v)<=10: ax.set_yticks(yy,[f'{a} {b:.1f} Mb' for a,b in zip(v.chrom,v.roh_mb)],fontsize=6)
            else: ax.set_yticks([])
        for ax in axs.ravel()[n:]: ax.set_axis_off()
        fig.suptitle(r+' | catalogue and non-catalogue genes in each ROH'); fig.legend(handles=[Patch(facecolor=MC[k],label=k.replace('_',' ')) for k in MEM[:2]],loc='upper right',frameon=False,fontsize=8)
        finish(fig,f'15_per_patient_segment_composition_{r}','One bar per ROH, ordered shortest to longest. A tick at zero marks an ROH with no primary genes; see per_ROH_gene_burden.tsv for exact intervals.')
    # Seven-state counts, deduplicated within each patient.
    sc=read(root/'04_reference_comparison/patient_primary_state_counts.tsv'); sc=sc[sc.threshold==t].set_index('sample_id').reindex(ids)
    m.check(sc.n_primary_genes.notna().all(),'Missing seven-state summary')
    fig,axs=plt.subplots(1,2,figsize=(15,max(6,n*.39)))
    for ax,codes,normalize,title in zip(axs,[[3,1,2,4,5],range(7)],[False,True],['Positive gene detections','All comparison states']):
        left=np.zeros(n)
        for i in codes:
            vv=sc[m.STATE_KEYS[i]].to_numpy(); vv=100*vv/sc.n_primary_genes.to_numpy() if normalize else vv
            ax.barh(y,vv,left=left,color=m.STATE_COLORS[i],label=m.STATE_LABELS[i]); left+=vv
        label(ax); ax.set_xlabel('Percentage of paired primary gene universe' if normalize else 'Distinct primary genes detected in ROHs'); ax.set_title(title); ax.legend(frameon=False,fontsize=7)
        if normalize: ax.set_xlim(0,100)
    finish(fig,'19_seven_class_reference_comparison','Positive in one reference with the other unevaluable is not confirmed disagreement. Each gene is counted once per patient.')
    m.write(sc.reset_index(),out/'seven_class_patient_counts.tsv')
    states=read(root/'04_reference_comparison/primary_gene_states.tsv.gz',low_memory=False); states=states[states.threshold==t]
    pos=states[states.comparison_code.isin(m.POSITIVE_STATES)].copy(); m.write(pos,out/'positive_gene_states.tsv.gz')
    state_genes=pos.groupby(['comparison_status','membership']).ensembl_id.nunique().rename('distinct_gene_ids').reset_index()
    m.write(state_genes,out/'cohort_distinct_gene_ids_by_positive_state_NONADDITIVE.tsv')
    st=pos.groupby(['sample_id','comparison_code','membership']).ensembl_id.nunique().rename('n').reset_index()
    fig,axs=plt.subplots(1,2,figsize=(15,max(6,n*.39)))
    for ax,mem in zip(axs,MEM[:2]):
        left=np.zeros(n)
        for i in [3,1,2,4,5]:
            v=st[(st.membership==mem)&(st.comparison_code==i)].set_index('sample_id').n.reindex(ids,fill_value=0).to_numpy(); ax.barh(y,v,left=left,color=m.STATE_COLORS[i],label=m.STATE_LABELS[i]); left+=v
        label(ax); ax.set_xlabel('Distinct primary genes'); ax.set_title(mem.replace('_',' ').capitalize()); ax.legend(frameon=False,fontsize=7)
    finish(fig,'20_seven_class_catalogue_composition','Each patient/gene belongs to one comparison class. Recurrence across patients is not a cohort distinct-gene total.')
    del states,pos
    # Permutation plots use saved nulls and original valid/invalid status, never re-test.
    pdirectory=root/'03_permutation_analysis'; statpath=pdirectory/'patient_enrichment.tsv'
    if not statpath.is_file(): print('No saved permutation statistics: descriptive plots only.',flush=True)
    else:
        stats=read(statpath); stats=stats[stats.threshold==t].copy(); null=read(pdirectory/'patient_null_distributions.tsv.gz'); null=null[null.threshold==t].copy(); null['catalogue_fraction']=null.catalogue_genes/null.total_genes.replace(0,np.nan)
        support=read(root/'06_QC/permutation_support.tsv'); support=support[support.threshold==t]; m.write(support,out/'permutation_support.tsv')
        if len(stats):
            m.check(not stats.duplicated(['sample_id','reference','model','metric']).any(),'Duplicate permutation result keys')
            for model in MODELS:
                fig,axs=plt.subplots(1,4,figsize=(20,max(6,n*.39)))
                for ax,k in zip(axs,METRICS):
                    for j,r in enumerate(REFS):
                        v=stats[(stats.model==model)&(stats.reference==r)&(stats.metric==k)].set_index('sample_id'); scale=100 if k=='catalogue_fraction' else 1
                        for i,s in enumerate(ids):
                            if s not in v.index: continue
                            row=v.loc[s]; yy=i+(j-.5)*.34
                            if row.status!='ok' or not np.isfinite(row.expected) or not np.isfinite(row.observed): ax.text(.01,yy,'NA',transform=ax.get_yaxis_transform(),fontsize=6,color=RC[r],va='center'); continue
                            ax.plot([row.null_q025*scale,row.null_q975*scale],[yy,yy],lw=2,color=RC[r],alpha=.45); ax.scatter(row.expected*scale,yy,marker='|',s=40,color=RC[r]); ax.scatter(row.observed*scale,yy,s=22,color=RC[r],marker='o' if j==0 else 's',edgecolor='black' if row.q_BH<.05 else 'none',linewidth=.8)
                    label(ax); ax.set_title(k.replace('_',' ')); ax.set_xlabel('%' if k=='catalogue_fraction' else 'Gene count')
                pairlegend(axs[-1]); finish(fig,f'09_observed_expected_{model}','Points observed; ticks null means; lines central 95% null ranges (not confidence intervals). Black outline: saved BH q < 0.05; NA: unsupported or undefined.')
                # Separate patient null plots for each reference; only supported tests shown.
                for r in REFS:
                    for k in METRICS:
                        fig,axs=plt.subplots(int(np.ceil(n/4)),4,figsize=(14,max(3,np.ceil(n/4)*2.35)),squeeze=False); sub=stats[(stats.reference==r)&(stats.model==model)&(stats.metric==k)].set_index('sample_id'); nd=null[(null.reference==r)&(null.model==model)]
                        for ax,s in zip(axs.ravel(),ids):
                            ax.set_title(s.replace('RWGS-','')+(' *' if meta.loc[s,'qc']=='Low' else ''),fontsize=8); row=sub.loc[s] if s in sub.index else None; v=nd.loc[nd.sample_id==s,k].dropna(); scale=100 if k=='catalogue_fraction' else 1
                            if row is None or row.status!='ok' or not len(v) or not np.isfinite(row.observed): ax.text(.5,.5,'NA: '+(str(row.status) if row is not None and row.status!='ok' else 'undefined'),ha='center',va='center',transform=ax.transAxes,fontsize=7); ax.set_xticks([]); ax.set_yticks([]); continue
                            ax.hist(v*scale,bins=min(30,max(1,v.nunique())),color='#a5b8c5',edgecolor='white'); ax.axvline(row.expected*scale,color='#444444',ls='--',lw=1); ax.axvline(row.observed*scale,color=RC[r],lw=1.6); ax.set_xlabel('%' if k=='catalogue_fraction' else 'Genes',fontsize=7); ax.text(.98,.95,f'q={row.q_BH:.3g}',ha='right',va='top',transform=ax.transAxes,fontsize=7)
                        for ax in axs.ravel()[n:]: ax.set_axis_off()
                        fig.suptitle(f'{r} | {model} | {k.replace("_"," ")}'); finish(fig,f'10_null_{r}_{model}_{k}','Histogram: saved null layouts; dashed: null mean; colored line: observed. * Low genome eligibility.')
            # Signed FDR heatmap, capped for readability; invalid cells grey.
            fig,axs=plt.subplots(1,2,figsize=(13,max(6,n*.38))); cols=[(r,k) for r in REFS for k in METRICS]
            for ax,model in zip(axs,MODELS):
                sub=stats[stats.model==model].set_index(['sample_id','reference','metric']); arr=np.full((n,len(cols)),np.nan)
                for i,s in enumerate(ids):
                    for j,(r,k) in enumerate(cols):
                        if (s,r,k) not in sub.index: continue
                        v=sub.loc[(s,r,k)];
                        if v.status=='ok' and np.isfinite(v.q_BH): arr[i,j]=np.sign(v.observed-v.expected)*(-np.log10(max(v.q_BH,1e-300)))
                cmap=plt.get_cmap('RdBu_r').copy(); cmap.set_bad('#bdbdbd'); im=ax.imshow(np.ma.masked_invalid(arr),cmap=cmap,vmin=-4,vmax=4,aspect='auto'); label(ax); ax.set_xticks(np.arange(len(cols)),[r+'\n'+k.replace('_',' ') for r,k in cols],rotation=65,ha='right',fontsize=7); ax.set_title(model); fig.colorbar(im,ax=ax,shrink=.6,label='Signed −log10(BH q), capped at 4')
            finish(fig,'11_enrichment_depletion_FDR','Red = enrichment direction, blue = depletion direction, grey = unavailable. q < 0.05 corresponds to |score| > 1.301. Tests are correlated.')
            # Cohort null summaries with explicit numbers of patients included.
            if (pdirectory/'cohort_enrichment.tsv').is_file():
                co=read(pdirectory/'cohort_enrichment.tsv'); co=co[co.threshold==t]; fig,axs=plt.subplots(2,2,figsize=(12,8));
                for ax,k in zip(axs.ravel(),METRICS):
                    v=co[co.metric==k].copy().reset_index(drop=True); scale=100 if k=='catalogue_fraction' else 1; labs=[]
                    for i,row in enumerate(v.itertuples()):
                        labs.append(f'{row.reference} | {row.model.split("_")[0]} | {row.cohort} ({row.n_patients}/{row.n_expected_patients})');
                        if np.isfinite(row.expected) and np.isfinite(row.observed): ax.plot([row.null_q025*scale,row.null_q975*scale],[i,i],color=RC[row.reference],alpha=.4,lw=2); ax.scatter(row.expected*scale,i,marker='|',color=RC[row.reference]); ax.scatter(row.observed*scale,i,color=RC[row.reference],s=22,edgecolor='black' if row.q_BH<.05 else 'none');
                    ax.set_yticks(np.arange(len(v)),labs,fontsize=6); ax.invert_yaxis(); ax.set_title(k.replace('_',' ')); ax.set_xlabel('%' if k=='catalogue_fraction' else 'Patient–gene observations')
                finish(fig,'12_cohort_enrichment','Saved permutation statistic: summed patient–gene events, not distinct cohort genes. Labels include analyzed/expected patients; incomplete cohorts require caution.')
            fig,axs=plt.subplots(1,2,figsize=(12,max(6,n*.38)))
            for ax,model in zip(axs,MODELS):
                for j,r in enumerate(REFS):
                    v=support[(support.model==model)&(support.reference==r)].set_index('sample_id').reindex(ids); ax.barh(y+(j-.5)*.34,v.success_fraction*100,height=.3,color=RC[r],alpha=.8);
                    for i,row in enumerate(v.itertuples()):
                        if row.status!='ok': ax.text(1,i+(j-.5)*.34,str(row.status),fontsize=6,va='center')
                label(ax); ax.axvline(q['minimum_success_fraction']*100,ls='--',color='black',lw=1); ax.set_xlim(0,105); ax.set_xlabel('Completed layout success (%)'); ax.set_title(model); pairlegend(ax)
            finish(fig,'13_permutation_QC','Success fraction alone does not establish a valid null; distinct layout counts and candidate support are also checked in the original pipeline.')
            recpath=pdirectory/'gene_recurrence_statistics.tsv.gz'
            if recpath.is_file():
                rec=read(recpath); rec=rec[(rec.threshold==t)&(rec.observed_patients>0)]; fig,axs=plt.subplots(1,2,figsize=(11,5))
                for ax,r in zip(axs,REFS):
                    v=rec[rec.reference==r];
                    for k in MEM[:2]:
                        h=v[v.membership==k]; ax.scatter(h.expected_patients,h.observed_patients,s=12,alpha=.45,color=MC[k],label=k.replace('_',' '));
                    mx=max(1,v.expected_patients.max() if len(v) else 0,v.observed_patients.max() if len(v) else 0); ax.plot([0,mx],[0,mx],ls='--',color='gray'); ax.set_xlabel('Expected patients'); ax.set_ylabel('Observed patients'); ax.set_title(r); ax.legend(frameon=False)
                    for row in v.sort_values(['q_BH','observed_patients'],ascending=[True,False]).head(5).itertuples(): ax.annotate(row.gene_symbol,(row.expected_patients,row.observed_patients),fontsize=7,xytext=(3,2),textcoords='offset points')
                finish(fig,'14_gene_recurrence','Length-matched model; exploratory recurrence among QC-included patients. Genes with zero observed recurrence are not displayed.')
                m.write(rec.sort_values(['q_BH','observed_patients'],ascending=[True,False]),out/'observed_gene_recurrence.tsv')
            probpath=pdirectory/'patient_gene_inclusion_probabilities.tsv.gz'
            if probpath.is_file():
                prob=read(probpath); prob=prob[(prob.threshold==t)&(prob.observed==1)].copy(); uni=read(root/'00_all_gene_annotations/paired_gene_universe.tsv',usecols=['ensembl_id','gene_symbol','membership']); prob=prob.merge(uni,on='ensembl_id',how='left',validate='many_to_one'); m.write(prob,out/'observed_gene_null_inclusion_probabilities.tsv')
                fig,axs=plt.subplots(1,2,figsize=(12,max(6,n*.38)))
                for ax,r in zip(axs,REFS):
                    for i,s in enumerate(ids):
                        v=prob[(prob.reference==r)&(prob.sample_id==s)]
                        for k in MEM[:2]:
                            h=v[v.membership==k]; ax.scatter(h.null_inclusion_probability*100,np.full(len(h),i)+(-.13 if k=='catalogue' else .13),s=10,alpha=.5,color=MC[k])
                    label(ax); ax.set_xlabel('Null inclusion probability (%)'); ax.set_xlim(-2,102); ax.set_title(r); ax.legend(handles=[Patch(facecolor=MC[k],label=k.replace('_',' ')) for k in MEM[:2]],frameon=False,fontsize=7)
                finish(fig,'16_observed_gene_null_inclusion','Each point is an observed primary gene in a supported patient null model. Missing points may mean no hits or no supported null; zero is an empirical frequency, not proof of impossibility.')
        else: print(f'No permutation results at threshold {t}.',flush=True)
    if not a.skip_heatmap:
        subprocess.run([sys.executable,str(Path(__file__).with_name('replot_panel_D_sources.py')),'--run-dir',str(root),'--threshold',str(t),'--dpi',str(dpi)],check=True)
    print('COMPLETE',out,flush=True)
if __name__=='__main__': main()
