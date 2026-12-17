#!/usr/bin/env python3
"""Compare assembly-derived ROH calls between GRCh38 and T2T-CHM13."""
import argparse
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.collections import PolyCollection

CHROMS = [f'chr{i}' for i in range(1, 23)]
REFS = ['GRCh38', 'CHM13']
LENGTH_COLORS = ['#56B4E9', '#E69F00', '#D55E00']
REF_COLORS = ['#0072B2', '#D55E00']
GROUPS = {'Yemen':'Middle East', 'UAE':'Middle East', 'Syria':'Middle East', 'Saudi Arabia':'Middle East', 'Pakistan':'South Asia', 'India':'South Asia', 'Philippines':'Southeast Asia', 'Egypt':'Northern Africa', 'Sudan':'Northern Africa', 'Cameroon':'Middle Africa'}
GROUP_COLORS = {'Middle East':'#0072B2','South Asia':'#009E73','Southeast Asia':'#CC79A7','Northern Africa':'#E69F00','Middle Africa':'#D55E00','Unknown':'#888888'}
EMPTY = np.empty((0,2), dtype=np.int64)

def chrom(s):
    s = str(s)
    return s if s.startswith('chr') else 'chr'+s

def merge(x):
    x = np.asarray(x, dtype=np.int64).reshape(-1,2)
    if not len(x): return EMPTY.copy()
    x = x[x[:,1]>x[:,0]]
    if not len(x): return EMPTY.copy()
    x = x[np.argsort(x[:,0], kind='stable')]
    ends = np.maximum.accumulate(x[:,1])
    starts = np.r_[0, np.flatnonzero(x[1:,0]>ends[:-1])+1]
    return np.column_stack((x[starts,0], ends[np.r_[starts[1:]-1,len(x)-1]]))

def pairs(a,b):
    """Index pairs for overlaps of sorted intervals; b must be disjoint."""
    if not len(a) or not len(b):
        return np.empty(0,dtype=np.int64),np.empty(0,dtype=np.int64)
    l = np.searchsorted(b[:,1], a[:,0], side='right')
    r = np.searchsorted(b[:,0], a[:,1], side='left')
    n = np.maximum(r-l,0)
    i = np.repeat(np.arange(len(a)),n)
    j = np.repeat(l,n) + np.arange(n.sum()) - np.repeat(np.cumsum(n)-n,n)
    return i,j

def intersect(a,b):
    i,j = pairs(a,b)
    return merge(np.column_stack((np.maximum(a[i,0],b[j,0]),np.minimum(a[i,1],b[j,1]))))

def bp(x): return int((x[:,1]-x[:,0]).sum())

def union(a,b): return merge(np.vstack((a,b)))

def bychr(df, start, end):
    return {c:merge(df.loc[df.chrom==c,[start,end]].to_numpy()) for c in CHROMS}

def bed(path):
    try: d=pd.read_csv(path,sep='\t',header=None,usecols=[0,1,2],names=['chrom','start','end'],comment='#')
    except pd.errors.EmptyDataError: return {c:EMPTY.copy() for c in CHROMS}
    d['chrom']=d.chrom.map(chrom)
    return bychr(d,'start','end')

def unique_mask(starts,ends):
    """Retain bases covered by exactly one chain alignment block."""
    if not len(starts): return EMPTY.copy()
    p = np.r_[starts,ends]; delta=np.r_[np.ones(len(starts),dtype=np.int32),-np.ones(len(ends),dtype=np.int32)]
    order=np.argsort(p); p=p[order]; delta=delta[order]
    idx=np.r_[0,np.flatnonzero(p[1:]!=p[:-1])+1]
    u=p[idx]; count=np.cumsum(np.add.reduceat(delta,idx))
    return merge(np.column_stack((u[:-1][count[:-1]==1],u[1:][count[:-1]==1])))

def parse_chain(path, source):
    """Canonicalize each ungapped block to hg38 coordinates and hs1 mapping.

    Chain target is the input assembly for a liftOver chain. Reverse-strand
    blocks use c_start = offset - h_end; forward c_start = h_start + offset.
    """
    blocks=[]; covered={r:defaultdict(list) for r in REFS}; sizes={r:{} for r in REFS}
    dest=REFS[1-REFS.index(source)]
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        for line in f:
            v=line.split()
            if not v: continue
            if v[0]=='chain':
                _,_,tn,ts,tstrand,t0,t1,qn,qs,qstrand,q0,q1,*_=v
                tn,qn=chrom(tn),chrom(qn); ts,qs=int(ts),int(qs); t,q=int(t0),int(q0)
                if tstrand!='+' or qstrand not in ['+','-']: raise ValueError('Unsupported chain strand')
                for r,c,n in [(source,tn,ts),(dest,qn,qs)]:
                    if c in CHROMS:
                        if c in sizes[r] and sizes[r][c]!=n: raise ValueError('Inconsistent chain chromosome size')
                        sizes[r][c]=n
                continue
            if len(v) not in [1,3]: raise ValueError(f'Invalid chain block: {line}')
            n=int(v[0]); a,b=t,t+n
            u,w=(q,q+n) if qstrand=='+' else (qs-q-n,qs-q)
            if tn in CHROMS: covered[source][tn].append((a,b))
            if qn in CHROMS: covered[dest][qn].append((u,w))
            if tn in CHROMS and qn in CHROMS:
                h,c,hs,he,cs,ce=(tn,qn,a,b,u,w) if source=='GRCh38' else (qn,tn,u,w,a,b)
                sign=1 if qstrand=='+' else -1
                off=cs-hs if sign==1 else cs+he
                blocks.append((h,c,sign,off,hs,he))
            if len(v)==3: t+=n+int(v[1]); q+=n+int(v[2])
    expected={'GRCh38':248956422,'CHM13':248387328}
    for r in REFS:
        if sizes[r].get('chr1')!=expected[r]: raise ValueError(f'{path}: wrong chain orientation/build for {r}: {sizes[r].get("chr1")}')
    masks={r:{} for r in REFS}
    for r in REFS:
        for c in CHROMS:
            a=np.asarray(covered[r][c],dtype=np.int64).reshape(-1,2)
            masks[r][c]=unique_mask(a[:,0],a[:,1])
    blocks.sort()
    return blocks,masks,sizes

def reciprocal(a,b):
    """Intersect forward/reverse blocks only where the affine mapping agrees."""
    from itertools import groupby
    ga=iter(groupby(a,key=lambda x:x[:4])); gb=iter(groupby(b,key=lambda x:x[:4]))
    A=next(ga,None); B=next(gb,None)
    while A is not None and B is not None:
        if A[0]<B[0]: A=next(ga,None)
        elif A[0]>B[0]: B=next(gb,None)
        else:
            x=merge([v[4:] for v in A[1]]); y=merge([v[4:] for v in B[1]])
            for s,e in intersect(x,y): yield (*A[0],int(s),int(e))
            A=next(ga,None); B=next(gb,None)

def map_h_to_c(hs,he,sign,off):
    return (hs+off,he+off) if sign==1 else (off-he,off-hs)

def map_c_to_h(cs,ce,sign,off):
    return (cs-off,ce-off) if sign==1 else (off-ce,off-cs)

def build_map(forward,reverse,out):
    a,ma,sizes=parse_chain(forward,'GRCh38'); b,mb,sizes2=parse_chain(reverse,'CHM13')
    if sizes!=sizes2: raise ValueError('Chain files disagree on chromosome lengths')
    masks={r:{c:intersect(ma[r][c],mb[r][c]) for c in CHROMS} for r in REFS}
    grouped=defaultdict(list)
    for h,c,sg,off,s,e in reciprocal(a,b): grouped[(h,c,sg,off)].append((s,e))
    del a,b,ma,mb
    rows=[]
    for (h,c,sg,off),iv in grouped.items():
        iv=intersect(merge(iv),masks['GRCh38'][h])
        if not len(iv): continue
        cs,ce=map_h_to_c(iv[:,0],iv[:,1],sg,off)
        ci=merge(np.column_stack((cs,ce)))
        ci=intersect(ci,masks['CHM13'][c])
        hs,he=map_c_to_h(ci[:,0],ci[:,1],sg,off)
        for s,e in merge(np.column_stack((hs,he))):
            cs,ce=map_h_to_c(int(s),int(e),sg,off)
            rows.append((h,int(s),int(e),c,cs,ce,sg,off))
    df=pd.DataFrame(rows,columns=['hg_chrom','hg_start','hg_end','hs_chrom','hs_start','hs_end','strand','offset'])
    if df.empty: raise ValueError('No unambiguous reciprocal chain blocks')
    # Confirm that the retained mapping is one-to-one on both assemblies.
    for prefix in ['hg','hs']:
        for c,g in df.groupby(prefix+'_chrom'):
            x=g[[prefix+'_start',prefix+'_end']].to_numpy()
            if bp(x)!=bp(merge(x)): raise ValueError(f'Ambiguous reciprocal mapping: {prefix} {c}')
    df.to_csv(out/'reciprocal_mapping_blocks.tsv.gz',sep='\t',index=False,compression='gzip')
    maps={}
    for c,g in df.groupby('hs_chrom'):
        g=g.sort_values('hs_start'); maps[c]=(g[['hs_start','hs_end']].to_numpy(dtype=np.int64),g.hg_chrom.to_numpy(),g.strand.to_numpy(dtype=np.int64),g.offset.to_numpy(dtype=np.int64))
    return maps,sizes,int((df.hg_end-df.hg_start).sum())

def project_hs(mask,maps):
    result=defaultdict(list)
    for c,(blocks,hchrom,sg,off) in maps.items():
        i,j=pairs(mask[c],blocks)
        if not len(i): continue
        s=np.maximum(mask[c][i,0],blocks[j,0]); e=np.minimum(mask[c][i,1],blocks[j,1])
        hs=np.where(sg[j]==1,s-off[j],off[j]-e); he=np.where(sg[j]==1,e-off[j],off[j]-s)
        hc=hchrom[j]
        for h in np.unique(hc): result[h].append(np.column_stack((hs[hc==h],he[hc==h])))
    return {c:merge(np.vstack(result[c])) if result[c] else EMPTY.copy() for c in CHROMS}

def save(fig,path,dpi):
    for ext in ['png','svg','pdf']:
        fig.savefig(path.with_suffix('.'+ext),dpi=dpi,bbox_inches='tight',facecolor='white')

def load_ref(root,r,sizes):
    d=root/f'ROH_pilot_{r}'
    sm=pd.read_csv(d/'patient_ROH_summary.tsv',sep='\t')
    seg=pd.read_csv(d/'ROH_segments.tsv',sep='\t'); seg['chrom']=seg.chrom.map(chrom)
    params=json.loads((d/'run_parameters.json').read_text())
    if params.get('window')!=100000 or params.get('min_callable')!=0.95: raise ValueError(f'Unexpected analysis parameters: {r}')
    if sm.duplicated(['sample_id','threshold_het_per_Mb']).any(): raise ValueError(f'Duplicate summary rows: {r}')
    if not (sm.autosome_bp==sum(sizes[r].values())).all(): raise ValueError(f'{r}: summary autosomal length does not match chain lengths')
    return d,sm,seg,params

def read_patient(d,s,seg,sizes):
    w=pd.read_csv(d/'windows'/f'{s}.windows.tsv',sep='\t'); w['chrom']=w.chrom.map(chrom)
    w=w[w.chrom.isin(CHROMS)].copy(); w['evaluable']=pd.to_numeric(w.evaluable,errors='raise')
    if not w.evaluable.isin([0,1]).all(): raise ValueError('Invalid evaluable value')
    for c,g in w.groupby('chrom'):
        if g.start0.min()<0 or g.end0.max()>sizes[c]: raise ValueError(f'Window coordinates outside reference: {s} {c}')
    eligible=bychr(w[w.evaluable==1],'start0','end0')
    callable_bed=bed(d/'bed'/f'{s}.callable.bed')
    eligible_callable={c:intersect(eligible[c],callable_bed[c]) for c in CHROMS}
    return eligible,eligible_callable

def sample_key(s):
    # Retain study-ID numeric order; use lexical order for other identifiers.
    m=re.search(r'-F(\d+)-',s)
    return (0,int(m[1]),s) if m else (1,0,s)

def qc_label(p):
    return 'High' if p>=80 else ('Moderate' if p>=70 else 'Low')

def plot_figure(A,B,C,D,labels,meta,summary,concord,tracks,sizes,threshold):
    ids=list(meta.index); n=len(ids); y=np.arange(n)
    for ax in [A,B,C]:
        ax.set_ylim(n-.5,-.5); ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=7); ax.spines[['top','right']].set_visible(False); ax.grid(axis='x',alpha=.18); ax.set_axisbelow(True)
        for t,s in zip(ax.get_yticklabels(),ids): t.set_color(GROUP_COLORS.get(meta.loc[s,'geographic_group'],'#444444'))
    for i,s in enumerate(ids):
        q=summary[(summary.sample_id==s)&(summary.threshold_het_per_Mb==threshold)].set_index('reference')
        x=q.loc[REFS,'FROH_eligible_pct'].to_numpy(); A.plot(x,[i,i],color='#aaaaaa',lw=.8,zorder=1)
        for j,r in enumerate(REFS):
            A.scatter(x[j],i+(j-.5)*.24,s=22,color=REF_COLORS[j],marker=['o','D'][j],zorder=3,edgecolors='none')
            vals=q.loc[r,['span_1to5Mb','span_5to10Mb','span_ge10Mb']].to_numpy(float)/1e6
            left=0
            for v,col in zip(vals,LENGTH_COLORS):
                B.barh(i+(j-.5)*.38,v,height=.32,left=left,color=col,edgecolor='#555555' if j==0 else 'none',linewidth=.25,hatch='///' if j==0 else None); left+=v
        cc=concord[(concord.sample_id==s)&(concord.threshold_het_per_Mb==threshold)].iloc[0]
        if np.isfinite(cc.jaccard): C.scatter(cc.jaccard,i,s=24,color='#447F84',marker='o')
        else: C.text(.025,i,'NA',va='center',fontsize=6,color='#777777')
    A.set_xlabel('ROH / eligible callable bases (%)'); B.set_xlabel('ROH physical span (Mb)'); C.set_xlabel('Jaccard index (shared callable space)'); C.set_xlim(-.02,1.04)
    A.legend(handles=[Line2D([],[],marker=m,ls='',color=c,label=r) for r,c,m in zip(REFS,REF_COLORS,['o','D'])],loc='lower right',fontsize=7,frameon=False)
    B.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(LENGTH_COLORS,['1–<5 Mb','5–<10 Mb','≥10 Mb'])]+[Patch(facecolor='white',edgecolor='#555555',hatch='///',label='GRCh38'),Patch(facecolor='white',edgecolor='#555555',label='CHM13 (solid)')],fontsize=6,frameon=False,loc='lower right')
    D.set_ylim(2*n-.5,-.5); D.spines[['top','right','left']].set_visible(False); D.tick_params(axis='y',length=0); D.set_yticks([2*i+.5 for i in range(n)]); D.set_yticklabels(labels,fontsize=7)
    for t,s in zip(D.get_yticklabels(),ids): t.set_color(GROUP_COLORS.get(meta.loc[s,'geographic_group'],'#444444'))
    # Use chromosome-specific normalized positions on a common axis, not coordinate equivalence.
    widths=np.array([sizes['GRCh38'][c] for c in CHROMS],float)/1e6; starts=np.r_[0,np.cumsum(widths)[:-1]]
    layers=defaultdict(list)
    def rectangles(intervals,offset,scale,row,color):
        if not len(intervals): return
        x=intervals*scale+offset; h=.34
        verts=np.stack([np.column_stack((x[:,0],np.full(len(x),row-h))),np.column_stack((x[:,1],np.full(len(x),row-h))),np.column_stack((x[:,1],np.full(len(x),row+h))),np.column_stack((x[:,0],np.full(len(x),row+h)))],axis=1)
        layers[color].append(verts)
    for i,s in enumerate(ids):
        for j,r in enumerate(REFS):
            elig,seg=tracks[(r,s,threshold)]; row=2*i+j
            for k,c in enumerate(CHROMS):
                scale=widths[k]/sizes[r][c]; off=starts[k]
                rectangles(np.array([[0,sizes[r][c]]]),off,scale,row,'#777777')
                rectangles(elig[c],off,scale,row,'#E7E7E7')
                g=seg[seg.chrom==c]
                for lo,hi,col in zip([1e6,5e6,10e6],[5e6,10e6,np.inf],LENGTH_COLORS):
                    x=g.loc[(g.span_bp>=lo)&(g.span_bp<hi),['start0','end0']].to_numpy(dtype=np.int64)
                    rectangles(x,off,scale,row,col)
    for col in ['#777777','#E7E7E7']+LENGTH_COLORS:
        if layers[col]: D.add_collection(PolyCollection(np.concatenate(layers[col]),facecolors=col,edgecolors='none',rasterized=(col in ['#777777','#E7E7E7'])))
    for x in starts[1:]: D.axvline(x,color='white',lw=.4,zorder=4)
    D.set_xlim(0,widths.sum()); D.set_xticks(starts+widths/2); D.set_xticklabels(range(1,23),fontsize=8); D.set_xlabel('Autosome (chromosome-relative positions; GRCh38 above CHM13 for each patient)')
    D.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(['#E7E7E7','#777777']+LENGTH_COLORS,['Evaluable, no ROH','Non-evaluable window','1–<5 Mb','5–<10 Mb','≥10 Mb'])],loc='upper center',bbox_to_anchor=(.5,1.07),ncol=5,fontsize=7,frameon=False)
    for ax,t in zip([A,B,C,D],['A','B','C','D']): ax.set_title(t,loc='left',fontweight='bold',fontsize=13,pad=10)

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--root',type=Path,required=True); p.add_argument('--forward-chain',type=Path,required=True); p.add_argument('--reverse-chain',type=Path,required=True); p.add_argument('--metadata',type=Path,required=True); p.add_argument('--out',type=Path,required=True); p.add_argument('--threshold',type=int,choices=[0,50,100],default=50); p.add_argument('--expected-samples',type=int,default=22,help='Expected number of unique individuals'); p.add_argument('--dpi',type=int,default=600); p.add_argument('--primary-only-plots',action='store_true',help='Write plots for primary threshold only; retain all threshold statistics'); args=p.parse_args()
    out=args.out; out.mkdir(parents=True,exist_ok=True)
    print('Building reciprocal unique mapping...',flush=True); maps,sizes,map_bp=build_map(args.forward_chain,args.reverse_chain,out)
    print(f'Reciprocal mapped bases: {map_bp:,}',flush=True)
    data={r:load_ref(args.root,r,sizes) for r in REFS}
    ids=sorted(data['GRCh38'][1].sample_id.unique(),key=sample_key)
    if set(ids)!=set(data['CHM13'][1].sample_id): raise ValueError('Patient sets differ')
    if len(ids)!=args.expected_samples: raise ValueError(f'Expected {args.expected_samples} patients, found {len(ids)}')
    for r in REFS:
        sm=data[r][1]
        if set(sm.threshold_het_per_Mb)!={0,50,100} or len(sm)!=3*len(ids): raise ValueError('Incomplete threshold grid')
    meta=pd.read_csv(args.metadata,sep='\t',dtype=str,keep_default_na=False).set_index('sample_id')
    if meta.index.has_duplicates or not set(ids)<=set(meta.index): raise ValueError('Missing or duplicated patient metadata')
    meta=meta.loc[ids].copy()
    if 'genetic_ancestry' not in meta: meta['genetic_ancestry']='NA'
    meta['geographic_group']=meta.nationality.map(GROUPS).fillna('Unknown')
    srows=[]; crows=[]; tracks={}; thresholds=[0,50,100]
    for s in ids:
        print(f'Analyzing {s}',flush=True)
        masks={}; rs={}
        for r in REFS:
            d,sm,seg,_=data[r]; eligible,ec=read_patient(d,s,seg,sizes[r]); masks[r]=ec
            ecbp=sum(bp(x) for x in ec.values())
            for t in thresholds:
                q=sm[(sm.sample_id==s)&(sm.threshold_het_per_Mb==t)].iloc[0].to_dict()
                g=seg[(seg.sample_id==s)&(seg.threshold_het_per_Mb==t)].copy()
                if not g.chrom.isin(CHROMS).all(): raise ValueError('Non-autosomal ROH')
                if not np.all(g.end0-g.start0==g.span_bp): raise ValueError('ROH span mismatch')
                if (g.span_bp<1e6).any(): raise ValueError('ROH below minimum length')
                intervals=bychr(g,'start0','end0'); rc={c:intersect(intervals[c],ec[c]) for c in CHROMS}
                actual=sum(bp(x) for x in rc.values())
                if sum(bp(x) for x in intervals.values())!=int(q['ROH_span_bp']) or len(g)!=int(q['n_ROH']): raise ValueError(f'{s} {r} {t}: ROH summary differs from segment table')
                if ecbp!=int(q['eligible_window_callable_bp']) or actual!=int(q['ROH_callable_bp']): raise ValueError(f'{s} {r} {t}: callable BED and summary disagree: eligible {ecbp} vs {q["eligible_window_callable_bp"]}; ROH {actual} vs {q["ROH_callable_bp"]}. Inspect BED semantics before proceeding.')
                rs[(r,t)]=rc
                q.update(reference=r,FROH_eligible_pct=100*actual/ecbp if ecbp else np.nan,FROH_all_callable_pct=100*q['ROH_callable_fraction_all_callable'],FROH_autosome_span_pct=100*q['ROH_span_fraction_autosome'],eligible_pct=100*ecbp/q['autosome_bp'])
                for L in [1,2,4,5,8,10,16]:
                    z=g[g.span_bp>=L*1e6]; q[f'FROH_ge{L}Mb_eligible_pct']=100*z.callable_bp.sum()/ecbp if ecbp else np.nan; q[f'n_ge{L}Mb']=len(z)
                srows.append(q)
                if t==args.threshold: tracks[(r,s,t)]=(eligible,g)
        projected=project_hs(masks['CHM13'],maps)
        common={c:intersect(masks['GRCh38'][c],projected[c]) for c in CHROMS}; common_bp=sum(bp(x) for x in common.values())
        for t in thresholds:
            hc={c:intersect(rs[('GRCh38',t)][c],common[c]) for c in CHROMS}
            proj=project_hs(rs[('CHM13',t)],maps); cc={c:intersect(proj[c],common[c]) for c in CHROMS}
            h=sum(bp(x) for x in hc.values()); c=sum(bp(x) for x in cc.values()); inter=sum(bp(intersect(hc[k],cc[k])) for k in CHROMS); u=h+c-inter
            crows.append(dict(sample_id=s,threshold_het_per_Mb=t,shared_callable_bp=common_bp,shared_callable_pct_of_reciprocal_map=100*common_bp/map_bp,GRCh38_ROH_bp=h,CHM13_ROH_bp=c,intersection_bp=inter,union_bp=u,jaccard=inter/u if u else np.nan,GRCh38_ROH_overlap_pct=100*inter/h if h else np.nan,CHM13_ROH_overlap_pct=100*inter/c if c else np.nan,GRCh38_shared_FROH_pct=100*h/common_bp if common_bp else np.nan,CHM13_shared_FROH_pct=100*c/common_bp if common_bp else np.nan,status='no_shared_callable' if not common_bp else ('neither_ROH' if not u else ('one_reference_only' if not h or not c else 'both_ROH'))))
    summary=pd.DataFrame(srows); concord=pd.DataFrame(crows)
    qc=summary[summary.threshold_het_per_Mb==args.threshold].pivot(index='sample_id',columns='reference',values='eligible_pct').reindex(ids); meta['qc']=qc.min(axis=1).map(qc_label); meta['eligible_GRCh38_pct']=qc.GRCh38; meta['eligible_CHM13_pct']=qc.CHM13
    summary=summary.merge(meta.reset_index(),on='sample_id',validate='many_to_one'); concord=concord.merge(meta.reset_index(),on='sample_id',validate='many_to_one')
    summary.to_csv(out/'patient_autozygosity.tsv',sep='\t',index=False,na_rep='NA'); concord.to_csv(out/'reference_concordance.tsv',sep='\t',index=False,na_rep='NA'); meta.to_csv(out/'patient_metadata_qc.tsv',sep='\t',na_rep='NA')
    stats=[]
    for name,keep in [('all',ids),('eligible_ge70',meta.index[meta.qc!='Low']),('eligible_ge80',meta.index[meta.qc=='High'])]:
        for (r,t),g in summary[summary.sample_id.isin(keep)].groupby(['reference','threshold_het_per_Mb']):
            for metric in ['eligible_pct','FROH_eligible_pct','FROH_autosome_span_pct','FROH_ge5Mb_eligible_pct','FROH_ge10Mb_eligible_pct','ROH_span_bp','longest_ROH_bp']:
                v=g[metric]; stats.append(dict(cohort=name,reference=r,threshold=t,metric=metric,n=v.count(),mean=v.mean(),median=v.median(),minimum=v.min(),maximum=v.max(),sd=v.std()))
        for t,g in concord[concord.sample_id.isin(keep)].groupby('threshold_het_per_Mb'):
            for metric in ['shared_callable_bp','jaccard','GRCh38_ROH_overlap_pct','CHM13_ROH_overlap_pct']:
                v=g[metric]; stats.append(dict(cohort=name,reference='shared',threshold=t,metric=metric,n=v.count(),mean=v.mean(),median=v.median(),minimum=v.min(),maximum=v.max(),sd=v.std()))
    pd.DataFrame(stats).to_csv(out/'cohort_statistics.tsv',sep='\t',index=False,na_rep='NA')
    labels=[s.replace('RWGS-','')+' | '+meta.loc[s,'nationality']+(' | '+meta.loc[s,'genetic_ancestry'] if meta.loc[s,'genetic_ancestry'] not in ['','NA','Unknown'] else '')+(' *' if meta.loc[s,'qc']=='Low' else '') for s in ids]
    geo_handles=[Patch(facecolor=GROUP_COLORS[g],label=g) for g in GROUP_COLORS if g in set(meta.geographic_group)]
    plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42,'font.size':9})
    for t in ([args.threshold] if args.primary_only_plots else thresholds):
        # Primary chromosome painting uses cached tracks; sensitivity paintings reload windows only.
        if t!=args.threshold:
            for s in ids:
                for r in REFS:
                    d,_,seg,_=data[r]; elig=tracks[(r,s,args.threshold)][0]; tracks[(r,s,t)]=(elig,seg[(seg.sample_id==s)&(seg.threshold_het_per_Mb==t)])
        fig=plt.figure(figsize=(18,15),layout='constrained'); gs=fig.add_gridspec(2,3,height_ratios=[1,1.4]); axes=[fig.add_subplot(gs[0,j]) for j in range(3)]+[fig.add_subplot(gs[1,:])]
        plot_figure(*axes,labels,meta,summary,concord,tracks,sizes,t)
        fig.suptitle(f'Assembly-derived ROHs | maximum {t} heterozygous SNVs/Mb | * <70% eligible in either reference',fontsize=12)
        fig.legend(handles=geo_handles,title='Nationality-based geographic group (label color)',loc='outside lower center',ncol=len(geo_handles),fontsize=8,frameon=False) if tuple(map(int, matplotlib.__version__.split('.')[:2])) >= (3,7) else fig.legend(handles=geo_handles,title='Nationality-based geographic group (label color)',loc='lower center',bbox_to_anchor=(.5,-.025),ncol=len(geo_handles),fontsize=8,frameon=False)
        save(fig,out/f'ROH_four_panels_threshold_{t}',args.dpi); plt.close(fig)
        if t==args.threshold:
            # Render each individual panel at a readable scale using the same plot function.
            for j,letter in enumerate('ABCD'):
                fig=plt.figure(figsize=(15,10) if j==3 else (7,8),layout='constrained'); ax=fig.add_subplot(111)
                dummy=[plt.figure().add_subplot(111) for _ in range(3)]; a=dummy.copy(); a.insert(j,ax)
                plot_figure(*a,labels,meta,summary,concord,tracks,sizes,t)
                fig.legend(handles=geo_handles,title='Nationality-based geographic group (label color)',loc='outside lower center',ncol=3,fontsize=7,frameon=False) if tuple(map(int, matplotlib.__version__.split('.')[:2])) >= (3,7) else fig.legend(handles=geo_handles,title='Nationality-based geographic group (label color)',loc='lower center',bbox_to_anchor=(.5,-.04),ncol=3,fontsize=7,frameon=False)
                save(fig,out/f'panel_{letter}_threshold_{t}',args.dpi); plt.close(fig)
                for x in dummy: plt.close(x.figure)
    (out/'analysis_parameters.json').write_text(json.dumps({'primary_threshold':args.threshold,'expected_samples':args.expected_samples,'thresholds':thresholds,'window_bp':100000,'minimum_callable_fraction':.95,'reciprocal_unique_mapping_bp':map_bp,'qc_minimum_pct_both':70,'qc_high_pct_both':80,'ancestry_note':'Genetic ancestry is used only if provided; geographic grouping is based on reported nationality.'},indent=2)+'\n')
    print(f'Completed: {out}',flush=True)

if __name__=='__main__': main()
