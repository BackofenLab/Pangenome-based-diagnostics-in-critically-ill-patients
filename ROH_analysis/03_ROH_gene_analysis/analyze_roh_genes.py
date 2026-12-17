#!/usr/bin/env python3
"""All-gene ROH inventory and conditional genomic nulls. See README for inference limits."""
import argparse, csv, gzip, hashlib, json, math, re, sys
from pathlib import Path
from collections import defaultdict, Counter
from urllib.parse import unquote
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

REFS=['GRCh38','CHM13']; CHR=['chr'+str(i) for i in range(1,23)]
SOURCES={'sysndd','DDG2P','ClinGen_curation','OMIM','ClinGen_VCEP'}
CLASSES=['1–<5 Mb','5–<10 Mb','≥10 Mb']; MEMBERS=['catalogue','non_catalogue','unresolved']
COLORS=['#0072B2','#D55E00','#999999']; EMPTY=np.empty((0,2),dtype=np.int64)
GROUPS={'UAE':'Middle East','YEMEN':'Middle East','SYRIA':'Middle East','SAUDI ARABIA':'Middle East','PAKISTAN':'South Asia','INDIA':'South Asia','PHILIPPINES':'Southeast Asia','EGYPT':'Northern Africa','SUDAN':'Northern Africa','CAMEROON':'Middle Africa'}
GROUP_ORDER=['Middle East','South Asia','Southeast Asia','Northern Africa','Middle Africa','Unknown']
NAT_ORDER=['UAE','YEMEN','SYRIA','SAUDI ARABIA','PAKISTAN','INDIA','PHILIPPINES','EGYPT','SUDAN','CAMEROON']
GROUP_COLORS=dict(zip(GROUP_ORDER,['#0072B2','#009E73','#CC79A7','#E69F00','#D55E00','#555555']))
csv.field_size_limit(64*1024*1024)

# Seven mutually exclusive reference-comparison states.
STATE_KEYS = ['neither','GRCh38_only','CHM13_only','both',
              'GRCh38_positive_CHM13_unevaluable','CHM13_positive_GRCh38_unevaluable',
              'indeterminate_no_positive']
STATE_LABELS = ['Neither (both evaluable)','GRCh38 only (both evaluable)',
                'CHM13 only (both evaluable)','Both (both evaluable)',
                'GRCh38 ROH / CHM13 not evaluable','CHM13 ROH / GRCh38 not evaluable',
                'Indeterminate (no evaluable positive)']
STATE_COLORS = ['#F1F1F1','#3975A8','#B8662C','#4C987C','#142E61','#8C3A10','#808080']
POSITIVE_STATES = [1,2,3,4,5]

def comparison_codes(g_eval,c_eval,g_contained,c_contained):
    """0..6: containment alone is not a confident hit unless evaluable."""
    ge,ce,gc,cc=np.broadcast_arrays(*[np.asarray(x,dtype=bool) for x in (g_eval,c_eval,g_contained,c_contained)])
    gh=ge&gc; ch=ce&cc
    return np.where(ge&ce,gh.astype(np.int8)+2*ch.astype(np.int8),
                    np.where(gh,4,np.where(ch,5,6))).astype(np.int8)

def source_label(symbol,sources):
    text=', '.join(sorted(set(str(sources).split('|'))-{''}))
    return str(symbol)+(' ['+text+']' if text else '')

def draw_state_matrix(ax,mat,labels,ids,meta,title='D  Recurrent primary genes',font=7):
    from matplotlib.colors import ListedColormap,BoundaryNorm
    ax.imshow(mat,aspect='auto',interpolation='nearest',cmap=ListedColormap(STATE_COLORS),norm=BoundaryNorm(np.arange(-.5,7.5),7))
    ax.set_yticks(np.arange(len(labels)),labels,fontsize=font)
    ax.set_xticks(np.arange(len(ids)),[s.replace('RWGS-','')+(' *' if meta.loc[s,'qc']=='Low' else '') for s in ids],rotation=90,fontsize=font)
    for tick,s in zip(ax.get_xticklabels(),ids): tick.set_color(GROUP_COLORS[meta.loc[s,'geographic_group']])
    ax.set_title(title,loc='left',fontweight='bold')
    ax.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(STATE_COLORS,STATE_LABELS)],bbox_to_anchor=(0,-.17),loc='upper left',ncol=2,fontsize=max(5.5,font-1),frameon=False)

def check(x,msg):
    if not x: raise ValueError(msg)

def open_text(p):
    with open(p,'rb') as f: zipped=f.read(2)==b'\x1f\x8b'
    return gzip.open(p,'rt',encoding='utf-8-sig',newline='') if zipped else open(p,encoding='utf-8-sig',newline='')

def tab(p,**kw): return pd.read_csv(p,sep='\t',keep_default_na=False,**kw)
def write(df,p):
    p.parent.mkdir(parents=True,exist_ok=True); df.to_csv(p,sep='\t',index=False,na_rep='NA')
def chrom(x): return 'chr'+x if x in {str(i) for i in range(1,23)} else x

def stable(x):
    m=re.fullmatch(r'(?:gene:)?(ENSG\d+)(?:\.\d+)?(?:_copy\d+)?',str(x)); return m.group(1) if m else ''

def attrs(s):
    d={}
    for t in s.strip().strip(';').split(';'):
        t=t.strip(); m=re.match(r'^([^\s=]+)\s*=\s*(.*)$',t) or re.match(r'^([^\s=]+)\s+"?(.*?)"?$',t)
        if m: d.setdefault(m[1],unquote(m[2].strip('"')))
    return d

def num(x):
    try: return float(x)
    except (ValueError,TypeError): return np.nan

def merge(a):
    a=np.asarray(a,dtype=np.int64).reshape(-1,2)
    if not len(a): return EMPTY.copy()
    a=a[np.argsort(a[:,0],kind='stable')]; z=[a[0].tolist()]
    for s,e in a[1:]:
        if s<=z[-1][1]: z[-1][1]=max(z[-1][1],e)
        else: z.append([s,e])
    return np.array(z,dtype=np.int64)

def intersect(a,b):
    i=j=0; z=[]
    while i<len(a) and j<len(b):
        s=max(a[i,0],b[j,0]); e=min(a[i,1],b[j,1])
        if s<e: z.append((s,e))
        if a[i,1]<b[j,1]: i+=1
        else: j+=1
    return np.array(z,dtype=np.int64).reshape(-1,2)

def bp(a): return int((a[:,1]-a[:,0]).sum())

def covered(a,s,e):
    """Vectorized coverage in merged disjoint mask, using cumulative integral."""
    s=np.asarray(s,dtype=np.int64); e=np.asarray(e,dtype=np.int64)
    if not len(a): return np.zeros_like(s)
    cum=np.r_[0,np.cumsum(a[:,1]-a[:,0])]
    def F(x):
        i=np.searchsorted(a[:,1],x,side='right'); j=np.minimum(i,len(a)-1)
        return cum[i]+np.where(i<len(a),np.clip(x-a[j,0],0,a[j,1]-a[j,0]),0)
    return F(e)-F(s)

def bychr(df): return {c:merge(df.loc[df.chrom==c,['start0','end0']].to_numpy()) for c in CHR}

def fai(p):
    d={}
    with open_text(p) as f:
        for l in f:
            a=l.rstrip('\n').split('\t'); c=chrom(a[0])
            if c in CHR: check(c not in d,f'Duplicate FAI contig {c}'); d[c]=int(a[1])
    check(set(d)==set(CHR),f'{p}: missing autosomes'); return d

def annotation(p,sizes,ref,out):
    rows=[]; qc=Counter(); seen=set()
    with open_text(p) as f:
        for i,l in enumerate(f,1):
            if l.startswith('##FASTA'): break
            if l.startswith('#') or not l.strip(): continue
            a=l.rstrip('\r\n').split('\t'); check(len(a)==9,f'{p}:{i} invalid annotation fields')
            if a[2] not in ('gene','pseudogene'): continue
            qc['gene_features']+=1; c=chrom(a[0]);
            if c not in CHR: qc['non_autosomal_features']+=1; continue
            s,e=int(a[3])-1,int(a[4]); check(0<=s<e<=sizes[c],f'{p}:{i} invalid autosomal interval')
            at=attrs(a[8]); raw=at.get('gene_id') or at.get('ID',''); sym=at.get('gene_name') or at.get('gene') or at.get('Name',''); ids={stable(at.get(k,'')) for k in ('gene_id','ID','source_gene_id','original_gene_id')}-{''}; sid=next(iter(ids)) if len(ids)==1 else ''
            typ=at.get('gene_type') or at.get('gene_biotype') or at.get('biotype','') or 'unknown'
            key=(c,s,e,a[6],sid or raw or sym or f'line{i}')
            if key in seen: qc['duplicate_loci_collapsed']+=1; continue
            seen.add(key)
            rows.append(dict(reference=ref,chrom=c,start0=s,end0=e,strand=a[6],gene_symbol=sym,gene_id_raw=raw,ensembl_id=sid,gene_type=typ,hgnc_id=at.get('hgnc_id',''),transfer_coverage=num(at.get('coverage')),transfer_identity=num(at.get('sequence_ID')),extra_copy_number=at.get('extra_copy_number',''),copy_num_ID=at.get('copy_num_ID',''),annotation_line=i,annotation_attributes=a[8],id_conflict=len(ids)>1))
    d=pd.DataFrame(rows); check(set(d.chrom)==set(CHR),f'{ref}: missing autosomal annotation'); d['gene_key']=np.where(d.ensembl_id!='',d.ensembl_id,ref+':locus:'+d.annotation_line.astype(str)); d['locus_id']=ref+':'+d.annotation_line.astype(str); d['n_autosomal_loci']=d.groupby('gene_key').gene_key.transform('size'); d['gene_bp']=d.end0-d.start0
    qc.update(autosomal_loci=len(d),distinct_gene_keys=d.gene_key.nunique(),missing_stable_id=int((d.ensembl_id=='').sum()),multiple_locus_records=int((d.n_autosomal_loci>1).sum()))
    write(pd.DataFrame(list(qc.items()),columns=['metric','count']),out/f'{ref}.annotation_qc.tsv'); return d

def catalogue(cfg,genes,out):
    p=cfg['catalogue']; m=tab(p['master'],dtype=str); ev=tab(p['evidence'],dtype=str); au=tab(p['audit'],dtype=str); ca=tab(p['candidates'],dtype=str); hg=tab(p['hgnc'],dtype=str)
    check(not m.catalogue_key.duplicated().any(),'Duplicate master catalogue keys'); check(set(ev.source)<=SOURCES,'Unexpected catalogue source (HGMD must be absent)'); check(set(ev.catalogue_key)<=set(m.catalogue_key),'Orphan evidence keys'); check(set(au.original_gene)==set(ev.original_gene),'Audit/evidence identifier sets differ')
    positive={x for x in m.catalogue_key if stable(x)==x and x}; review=au[~au.mapping_status.str.startswith('paired_') & (au.mapping_status!='GRCh38_only')]; suspect_names=set(review.original_gene)|set(review.resolved_symbol)|{x for s in review.HGNC_alias_candidates for x in s.split('|') if x}; suspect_ids={x for x in review.ensembl_id if x}|{x for x in ca.loc[ca.original_gene.isin(review.original_gene),'ensembl_id'] if x}
    for x in hg.itertuples(index=False):
        if getattr(x,'symbol','') in suspect_names:
            suspect_ids.update(stable(y) for y in getattr(x,'ensembl_gene_id','').split('|') if stable(y))
    mm=m.set_index('catalogue_key');
    for r,d in genes.items():
        known=d.ensembl_id.isin(positive) & ~d.id_conflict
        uncertain=(d.ensembl_id=='')|d.id_conflict|d.ensembl_id.isin(suspect_ids)|d.gene_symbol.isin(suspect_names)
        # A nonmatching stable ID with a catalogue symbol is an unresolved identity, not a negative.
        uncertain |= d.gene_symbol.isin(set(m.gene_symbol)|{x for s in m.original_identifiers for x in s.split('|')})
        # Propagate uncertain identities across loci of a stable gene.
        uncertain |= d.ensembl_id.isin(set(d.loc[uncertain & (d.ensembl_id!=''),'ensembl_id']))
        d['membership']=np.where(known,'catalogue',np.where(uncertain,'unresolved','non_catalogue'))
        for k in ['sources','n_sources','n_phenotype_records','original_identifiers','mapping_status']:
            d['catalogue_'+k]=d.ensembl_id.map(mm[k]).where(known,'').fillna('')
        d['catalogue_key']=np.where(known,d.ensembl_id,'')
    g,c=genes['GRCh38'],genes['CHM13'];
    def unique(d): return d[(d.ensembl_id!='')&(d.n_autosomal_loci==1)&~d.id_conflict].set_index('ensembl_id',drop=False)
    a,b=unique(g),unique(c); ids=a.index.intersection(b.index); a=a.loc[ids]; b=b.loc[ids]; same=(a.chrom==b.chrom)&(a.gene_type==b.gene_type)&(a.membership==b.membership)&(a.membership!='unresolved'); paired=set(ids[same]);
    q=cfg['analysis']; quality=(b.transfer_coverage>=q['minimum_transfer_coverage'])&(b.transfer_identity>=q['minimum_transfer_identity']); primary=set(ids[same & quality & (a.gene_type=='protein_coding')]);
    # Verify paired catalogue loci against current reference annotations.
    for rr,dd in [('GRCh38',a),('CHM13',b)]:
        expected=m[m.mapping_status=='paired_autosomal'].set_index('catalogue_key'); check(set(expected.index)<=set(dd.index),f'{rr}: original paired catalogue missing from current annotation')
        t=dd.loc[expected.index]; check((t.chrom==expected[rr+'_chrom']).all() and (t.start0==expected[rr+'_start0'].astype(int)).all() and (t.end0==expected[rr+'_end0'].astype(int)).all(),f'{rr}: annotation differs from catalogue coordinates')
    for r,d in genes.items():
        d['paired_gene']=d.ensembl_id.isin(paired); d['primary_gene']=d.ensembl_id.isin(primary); write(d,out/f'{r}.all_gene_annotations.tsv.gz');
        bed=d[['chrom','start0','end0','locus_id','gene_symbol','ensembl_id','gene_type','membership']].sort_values(['chrom','start0','end0']); bed.to_csv(out/f'{r}.all_genes.bed',sep='\t',index=False,header=False)
    pp=pd.DataFrame({'ensembl_id':sorted(paired)}); pp['primary_gene']=pp.ensembl_id.isin(primary); pp['gene_symbol']=pp.ensembl_id.map(a.gene_symbol); pp['membership']=pp.ensembl_id.map(a.membership); pp['gene_type']=pp.ensembl_id.map(a.gene_type); pp['catalogue_sources']=pp.ensembl_id.map(a.catalogue_sources); pp['CHM13_transfer_coverage']=pp.ensembl_id.map(b.transfer_coverage); pp['CHM13_transfer_identity']=pp.ensembl_id.map(b.transfer_identity); write(pp,out/'paired_gene_universe.tsv'); write(ev,out/'catalogue_phenotype_evidence.tsv.gz');
    check(len(primary)>0,'No primary genes; inspect annotation transfer attributes'); print('Paired genes:',len(paired),'Primary protein-coding genes:',len(primary),flush=True); return pp

def load_bed(p,sizes):
    rows=defaultdict(list)
    with open_text(p) as f:
        for i,l in enumerate(f,1):
            if not l.strip() or l.startswith('#'): continue
            a=l.split(); c=chrom(a[0]);
            if c not in CHR: continue
            s,e=map(int,a[1:3]); check(0<=s<e<=sizes[c],f'{p}:{i} invalid interval'); rows[c].append((s,e))
    return {c:merge(rows[c]) for c in CHR}

def patient_masks(rc,s,sizes,q):
    w=tab(rc['windows'].format(sample=s)); w['chrom']=w.chrom.map(chrom); w=w[w.chrom.isin(CHR)].copy(); check(w.evaluable.isin([0,1]).all(),'Invalid evaluable value'); check(not w.duplicated(['chrom','start0']).any(),'Duplicate windows'); ca=load_bed(rc['callable_bed'].format(sample=s),sizes)
    for c in CHR:
        z=w[w.chrom==c].sort_values('start0'); ss=z.start0.to_numpy(); ee=z.end0.to_numpy(); check(len(z)>0 and ss[0]==0 and ee[-1]==sizes[c] and np.array_equal(ss[1:],ee[:-1]) and (ee>ss).all(),f'{s} {c}: windows do not tile chromosome'); check((ee-ss<=q['window_bp']).all(),f'{s} {c}: window too long'); cb=covered(ca[c],ss,ee); check(np.array_equal(cb,z.callable_bp.to_numpy()),f'{s} {c}: window callable bases differ from BED')
    eligible=bychr(w[w.evaluable==1]); ec={c:intersect(eligible[c],ca[c]) for c in CHR}; return w,eligible,ca,ec

def gene_callability(d,ca,ec):
    d=d.copy(); d['callable_bp']=0; d['evaluable_callable_bp']=0
    for c,idx in d.groupby('chrom').groups.items():
        s=d.loc[idx,'start0']; e=d.loc[idx,'end0']; d.loc[idx,'callable_bp']=covered(ca[c],s,e); d.loc[idx,'evaluable_callable_bp']=covered(ec[c],s,e)
    d['callable_fraction']=d.callable_bp/d.gene_bp; d['evaluable_fraction']=d.evaluable_callable_bp/d.gene_bp; return d

def length_class(x): return CLASSES[0] if x<5e6 else CLASSES[1] if x<10e6 else CLASSES[2]

def observe(d,seg,ec,q):
    # Per-locus overlaps plus per-ROH links; retain all overlaps, not just full containment.
    parts=[]; links=[]
    for c,z in seg.groupby('chrom'):
        g=d[d.chrom==c]; s=g.start0.to_numpy(); e=g.end0.to_numpy()
        for row in z.itertuples(index=False):
            ii=np.flatnonzero((s<row.end0)&(e>row.start0)); h=g.iloc[ii].copy()
            if h.empty: continue
            h['roh_id']=f'{c}:{row.start0}-{row.end0}'; h['roh_start0']=row.start0; h['roh_end0']=row.end0; h['roh_span_bp']=row.end0-row.start0; h['roh_length_class']=length_class(row.end0-row.start0); h['overlap_bp']=np.minimum(h.end0,row.end0)-np.maximum(h.start0,row.start0); h['overlap_callable_bp']=covered(ec[c],np.maximum(h.start0,row.start0),np.minimum(h.end0,row.end0)); h['fully_contained_single_roh']=h.overlap_bp==h.gene_bp; links.append(h)
    cols=list(d.columns)+['roh_id','roh_start0','roh_end0','roh_span_bp','roh_length_class','overlap_bp','overlap_callable_bp','fully_contained_single_roh']
    link=pd.concat(links,ignore_index=True) if links else pd.DataFrame(columns=cols)
    if len(link):
        ag=link.groupby('locus_id').agg(roh_overlap_bp=('overlap_bp','sum'),roh_overlap_callable_bp=('overlap_callable_bp','sum'),fully_contained=('fully_contained_single_roh','max'),n_overlapping_rohs=('roh_id','nunique')).reset_index(); loc=d.merge(ag,on='locus_id',how='left')
    else:
        loc=d.copy(); loc['roh_overlap_bp']=0; loc['roh_overlap_callable_bp']=0; loc['fully_contained']=False; loc['n_overlapping_rohs']=0
    for k in ['roh_overlap_bp','roh_overlap_callable_bp','n_overlapping_rohs']: loc[k]=loc[k].fillna(0).astype(int)
    loc['fully_contained']=loc.fully_contained.eq(True); loc['roh_overlap_fraction']=loc.roh_overlap_bp/loc.gene_bp; loc['evaluable_gene']=loc.evaluable_fraction>=q['minimum_gene_evaluable_fraction']; loc['primary_hit']=loc.primary_gene & loc.evaluable_gene & loc.fully_contained
    check((loc.roh_overlap_bp<=loc.gene_bp).all(),'Overlapping ROH spans would double-count gene bases'); return loc,link

def bh(p):
    p=np.asarray(p,float); out=np.full(len(p),np.nan); ix=np.flatnonzero(np.isfinite(p)); order=ix[np.argsort(p[ix])]; n=len(order)
    if n: out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

def counts_at(starts,L,g):
    """Count fully-contained unique eligible loci for every candidate start (difference array)."""
    if not len(starts): return np.zeros(0,dtype=np.int32)
    lo=np.searchsorted(starts,g.end0.to_numpy()-L,'left'); hi=np.searchsorted(starts,g.start0.to_numpy(),'right'); valid=lo<hi
    delta=np.zeros(len(starts)+1,dtype=np.int32); np.add.at(delta,lo[valid],1); np.add.at(delta,hi[valid],-1); return np.cumsum(delta[:-1],dtype=np.int32)

def build_candidates(seg,w,eligible,ec,g,q,model):
    result=[]
    for z in seg.sort_values(['span_bp','chrom','start0'],ascending=[False,True,True]).itertuples(index=False):
        c=z.chrom; L=int(z.end0-z.start0); ws=w[(w.chrom==c)&(w.evaluable==1)]; starts=np.sort(ws.start0.to_numpy(dtype=np.int64)); ends=np.sort(ws.end0.to_numpy(dtype=np.int64)); starts=starts[np.isin(starts+L,ends)]; starts=starts[covered(eligible[c],starts,starts+L)==L]
        observed_callable=int(covered(ec[c],z.start0,z.end0)); cand_callable=covered(ec[c],starts,starts+L); starts=starts[np.abs(cand_callable-observed_callable)<=q['callable_fraction_tolerance']*L+1e-8]; gg=g[g.chrom==c]; n=counts_at(starts,L,gg); k=counts_at(starts,L,gg[gg.membership=='catalogue']); obsn=int(((gg.start0>=z.start0)&(gg.end0<=z.end0)).sum())
        if model=='density_matched':
            tolerance=max(q['density_absolute_tolerance_genes'],q['density_relative_tolerance']*obsn); keep=np.abs(n-obsn)<=tolerance; starts,n,k=starts[keep],n[keep],k[keep]
        # Original interval must itself be a valid candidate; otherwise the null is not comparable.
        check(z.start0 in starts,f'Observed ROH {c}:{z.start0}-{z.end0} incompatible with {model} window/null assumptions')
        result.append(dict(chrom=c,L=L,observed_start=int(z.start0),observed_n=obsn,starts=starts,n=n,k=k))
    return result

def simulate(cands,B,rng,q):
    """Length-descending sequential random placement; reject conflicting candidate draws.
    Complete layouts only. Not a uniform sample of all joint configurations.
    """
    if not cands: return np.zeros((B,0),dtype=np.int64),np.zeros((B,2),dtype=np.int32),1.,1
    nseg=len(cands); chosen=np.full((B,nseg),-1,dtype=np.int64); alive=np.ones(B,bool)
    totals=np.zeros((B,2),dtype=np.int32)
    for j,z in enumerate(cands):
        pending=np.flatnonzero(alive); prior=[i for i in range(j) if cands[i]['chrom']==z['chrom']]
        for _ in range(q['max_placement_attempts']):
            if not len(pending): break
            draw=rng.integers(len(z['starts']),size=len(pending)); st=z['starts'][draw]; ok=np.ones(len(pending),bool)
            for i in prior:
                p=chosen[pending,i]; ok &= (st+z['L']<=p)|(p+cands[i]['L']<=st)
            acc=pending[ok]; chosen[acc,j]=st[ok]; totals[acc,0]+=z['n'][draw[ok]]; totals[acc,1]+=z['k'][draw[ok]]; pending=pending[~ok]
        alive[pending]=False
    a=chosen[alive]; t=totals[alive]; canon=a.copy(); groups=defaultdict(list)
    for i,z in enumerate(cands): groups[(z['chrom'],z['L'])].append(i)
    for js in groups.values():
        if len(js)>1: canon[:,js]=np.sort(canon[:,js],axis=1)
    unique=len(np.unique(canon,axis=0)) if len(a) else 0; return a,t,float(alive.mean()),unique

def rng_for(seed,*parts):
    h=hashlib.sha256('|'.join(map(str,parts)).encode()).digest(); return np.random.default_rng(np.random.SeedSequence([seed,int.from_bytes(h[:4],'little'),int.from_bytes(h[4:8],'little')]))

def metrics(t):
    n=t[:,0].astype(float); k=t[:,1].astype(float); return {'total_genes':n,'catalogue_genes':k,'non_catalogue_genes':n-k,'catalogue_fraction':np.divide(k,n,out=np.full_like(k,np.nan),where=n>0)}

def test_metric(obs,v):
    v=np.asarray(v,float); v=v[np.isfinite(v)]; d=dict(observed=obs,n_valid_metric=len(v),expected=np.nan,null_q025=np.nan,null_q975=np.nan,fold_enrichment=np.nan,p_enrichment=np.nan,p_depletion=np.nan,p_two_sided=np.nan)
    if not len(v) or not np.isfinite(obs): return d
    ex=float(v.mean()); up=(1+np.sum(v>=obs-1e-12))/(len(v)+1); down=(1+np.sum(v<=obs+1e-12))/(len(v)+1)
    d.update(expected=ex,null_q025=np.quantile(v,.025),null_q975=np.quantile(v,.975),fold_enrichment=obs/ex if ex>0 else np.nan,p_enrichment=up,p_depletion=down,p_two_sided=min(1.,2*min(up,down))); return d

def recurrence_hits(cands,layouts,g,gids,mat=None):
    # A fully contained gene can occur in at most one disjoint interval per layout.
    counts=np.zeros(len(gids),dtype=np.int64); index={x:i for i,x in enumerate(gids)}
    for j,z in enumerate(cands):
        order=np.argsort(layouts[:,j]); st=layouts[order,j]; gg=g[g.chrom==z['chrom']]; lo=np.searchsorted(st,gg.end0.to_numpy()-z['L'],'left'); hi=np.searchsorted(st,gg.start0.to_numpy(),'right')
        for sid,l,h in zip(gg.ensembl_id,lo,hi):
            if h<=l: continue
            k=index[sid]; counts[k]+=h-l
            if mat is not None: mat[order[l:h],k]+=1
    check((counts<=len(layouts)).all(),'Duplicate gene hits in null layouts'); return counts

def sample_order(meta):
    def key(s):
        n=meta.loc[s,'nationality'].upper(); g=meta.loc[s,'geographic_group']; m=re.search(r'-F(\d+)-',s); return (GROUP_ORDER.index(g),NAT_ORDER.index(n) if n in NAT_ORDER else 99,int(m[1]) if m else 0,s)
    return sorted(meta.index,key=key)

def load_config(p):
    p=Path(p).resolve(); cfg=json.loads(p.read_text()); base=str((p.parent/Path(cfg['base_dir'])).resolve()); cfg['base_dir']=base
    def expand(v):
        if isinstance(v,str): return v.replace('{base}',base)
        if isinstance(v,dict): return {k:expand(x) for k,x in v.items()}
        if isinstance(v,list): return [expand(x) for x in v]
        return v
    return expand(cfg)

def savefig(fig,p,dpi):
    for ext in ('png','svg','pdf'): fig.savefig(p.with_suffix('.'+ext),dpi=dpi,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def plots(out,summary,stats,primary_hits,meta,q):
    t=q['primary_threshold']; z=summary[summary.threshold==t]; ids=sample_order(meta); y=np.arange(len(ids)); labels=[s.replace('RWGS-','')+' | '+meta.loc[s,'nationality']+(' | '+meta.loc[s,'genetic_ancestry'] if meta.loc[s,'genetic_ancestry'] not in ('','NA','Unknown') else '')+(' *' if meta.loc[s,'qc']=='Low' else '') for s in ids]; figdir=out/'05_figures'; figdir.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    def label(ax):
        ax.set_yticks(y,labels,fontsize=7); ax.set_ylim(len(ids)-.5,-.5); ax.grid(axis='x',alpha=.15); ax.set_axisbelow(True)
        for tick,s in zip(ax.get_yticklabels(),ids): tick.set_color(GROUP_COLORS[meta.loc[s,'geographic_group']])
    def A(ax):
        for j,r in enumerate(REFS):
            v=z[z.reference==r].set_index('sample_id').reindex(ids); bottom=np.zeros(len(ids)); yy=y+(-.19 if j==0 else .19)
            for k,col in zip(MEMBERS,COLORS):
                x=v[f'primary_{k}'].to_numpy(); ax.barh(yy,x,left=bottom,height=.32,color=col,hatch='' if j==0 else '///',edgecolor='white',linewidth=.3); bottom+=x
        label(ax); ax.set_xlabel('Fully contained, evaluable paired protein-coding genes'); ax.set_title('A  Gene composition within ROHs',loc='left',fontweight='bold'); ax.legend(handles=[Patch(facecolor=COLORS[0],label='Catalogue'),Patch(facecolor=COLORS[1],label='Non-catalogue'),Patch(facecolor='white',edgecolor='gray',label='GRCh38'),Patch(facecolor='white',edgecolor='gray',hatch='///',label='CHM13')],fontsize=7,frameon=False,loc='lower right')
    def B(ax):
        for r,mark,color in zip(REFS,['o','s'],['#0072B2','#D55E00']):
            v=z[z.reference==r]; ax.scatter(v.roh_span_bp/1e6,v.primary_total,s=23,marker=mark,color=color,label=r,alpha=.8); 
            for x in v.nlargest(3,'primary_total').itertuples(): ax.annotate(x.sample_id.replace('RWGS-',''),(x.roh_span_bp/1e6,x.primary_total),fontsize=6,xytext=(3,3),textcoords='offset points')
        ax.set_xlabel('Total ROH span (Mb)'); ax.set_ylabel('Fully contained, evaluable paired protein-coding genes'); ax.set_title('B  Gene burden versus ROH span',loc='left',fontweight='bold'); ax.legend(frameon=False,fontsize=8)
    def C(ax):
        v=stats[(stats.threshold==t)&(stats.model=='density_matched')&(stats.metric=='catalogue_fraction')] if len(stats) else pd.DataFrame()
        for j,(r,color) in enumerate(zip(REFS,['#0072B2','#D55E00'])):
            h=v[v.reference==r].set_index('sample_id') if len(v) else pd.DataFrame()
            for i,s in enumerate(ids):
                if s not in h.index: continue
                a=h.loc[s]; ex=a.expected; obs=a.observed
                if not np.isfinite(ex) or not np.isfinite(obs): continue
                yy=i+(-.17 if j==0 else .17); ax.plot([a.null_q025*100,a.null_q975*100],[yy,yy],color=color,lw=2,alpha=.45); ax.scatter(obs*100,yy,color=color,s=19,marker='o' if j==0 else 's'); ax.scatter(ex*100,yy,color=color,s=16,marker='|')
        label(ax); ax.set_xlabel('Catalogue fraction (%)'); ax.set_title('C  Observed and density-matched null',loc='left',fontweight='bold'); ax.legend(handles=[plt.Line2D([0],[0],marker='o',color='#0072B2',label='GRCh38',lw=0),plt.Line2D([0],[0],marker='s',color='#D55E00',label='CHM13',lw=0)],frameon=False,fontsize=7); ax.text(.01,-.13,'Points: observed; bars: 95% null range; ticks: null mean',transform=ax.transAxes,fontsize=7)
    def D(ax):
        h=primary_hits[primary_hits.threshold==t]; h=h[h.hit]; top=h.groupby('ensembl_id').sample_id.nunique().sort_values(ascending=False).head(q['heatmap_top_genes']).index.tolist()
        if not top: ax.text(.5,.5,'No fully contained primary genes',ha='center',va='center',transform=ax.transAxes); ax.set_axis_off(); return
        lookup=primary_hits[primary_hits.threshold==t].set_index(['sample_id','reference','ensembl_id']); mat=np.zeros((len(top),len(ids)),int); names=[]
        for i,k in enumerate(top):
            u=lookup.xs(k,level='ensembl_id'); rec=u.iloc[0]; names.append(source_label(rec.gene_symbol or k,rec.catalogue_sources))
            for j,s in enumerate(ids):
                a=u.loc[(s,'GRCh38')]; b=u.loc[(s,'CHM13')]; mat[i,j]=comparison_codes(a.evaluable,b.evaluable,a.hit,b.hit).item()
        draw_state_matrix(ax,mat,names,ids,meta,'D  Recurrent genes (database sources)',font=5.5)
    fig,ax=plt.subplots(2,2,figsize=(17,15),gridspec_kw={'height_ratios':[1,1.3]});
    for f,a in zip((A,B,C,D),ax.ravel()): f(a)
    fig.suptitle(f'ROH gene inventory | {t} heterozygous SNVs/Mb | * <{q["qc_minimum_pct_both"]}% eligible in either reference',fontsize=12); fig.subplots_adjust(wspace=.5,hspace=.45,left=.17,right=.97,bottom=.12); savefig(fig,figdir/f'ROH_gene_four_panels_threshold_{t}',q['dpi'])
    for tag,f in zip('ABCD',(A,B,C,D)):
        fig,ax=plt.subplots(figsize=(11,9 if tag!='D' else 12)); f(ax); fig.subplots_adjust(left=.25,bottom=.22 if tag=='D' else .13); savefig(fig,figdir/f'panel_{tag}_threshold_{t}',q['dpi'])
    # All annotated gene counts (not restricted to protein-coding universe).
    fig,ax=plt.subplots(1,2,figsize=(14,8),sharey=True)
    for a,r in zip(ax,REFS):
        v=z[z.reference==r].set_index('sample_id').reindex(ids); bottom=np.zeros(len(ids))
        for k,col in zip(MEMBERS,COLORS):
            x=v[f'all_overlap_{k}'].to_numpy(); a.barh(y,x,left=bottom,color=col,label=k.replace('_',' ')); bottom+=x
        label(a); a.set_title(r); a.set_xlabel('Distinct gene keys with any ROH overlap')
    ax[1].legend(frameon=False,fontsize=8); fig.subplots_adjust(left=.23,wspace=.3); savefig(fig,figdir/f'all_annotated_genes_threshold_{t}',q['dpi'])

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--config',required=True); p.add_argument('--stage',choices=['all','inventory'],default='all'); p.add_argument('--permutations',type=int,help='Override for pilot runs; use a different output directory'); p.add_argument('--out',type=Path,help='Override config output directory'); a=p.parse_args(); cfg=load_config(a.config); q=cfg['analysis'];
    if a.permutations is not None: q['n_permutations']=a.permutations
    check(q['n_permutations']>0,'Need positive permutation count'); check(q['primary_threshold'] in q['thresholds'],'Primary threshold not included'); check(set(q['permutation_thresholds'])<=set(q['thresholds']),'Permutation threshold not in inventory'); B=q['n_permutations']; out=a.out or Path(cfg['output_dir']); check(not out.exists() or not any(out.iterdir()),f'Output already exists/nonempty: {out}');
    for path in [cfg['patient_metadata'],*cfg['catalogue'].values(),*[v for r in cfg['references'].values() for k,v in r.items() if k not in ('windows','callable_bed')]]: check(Path(path).is_file() and Path(path).stat().st_size>0,f'Missing/empty file: {path}')
    out.mkdir(parents=True,exist_ok=True); dirs={k:out/k for k in ['00_all_gene_annotations','01_gene_ROH_overlap','02_patient_statistics','03_permutation_analysis','04_reference_comparison','05_figures','06_QC']}; [x.mkdir(exist_ok=True) for x in dirs.values()]; cfg['output_dir']=str(out.resolve()); cfg['pipeline_version']='2.0'; cfg['execution_stage']=a.stage; (out/'run_config.json').write_text(json.dumps(cfg,indent=2)+'\n'); (out/'03_permutation_analysis/permutation_parameters.json').write_text(json.dumps({'analysis':q,'model':'length-descending sequential placements; no overlap; original chromosome, exact span and window endpoints; eligible physical windows; matched mean callable fraction; density_matched additionally matches fully-contained eligible paired coding gene count per segment','recombination_matched':False},indent=2)+'\n')
    sizes={r:fai(cfg['references'][r]['fai']) for r in REFS}; genes={r:annotation(cfg['references'][r]['annotation'],sizes[r],r,dirs['00_all_gene_annotations']) for r in REFS}; pair=catalogue(cfg,genes,dirs['00_all_gene_annotations']); gids=pair.loc[pair.primary_gene,'ensembl_id'].tolist(); pp=pair.set_index('ensembl_id'); data={};
    for r in REFS:
        rc=cfg['references'][r]; sm=tab(rc['summary']); seg=tab(rc['segments']); seg['chrom']=seg.chrom.map(chrom); prm=json.loads(Path(rc['parameters']).read_text()); check(prm['window']==q['window_bp'] and prm['min_callable']==q['minimum_window_callable'],f'{r}: parameter disagreement'); check(not sm.duplicated(['sample_id','threshold_het_per_Mb']).any(),f'{r}: duplicate summaries'); check((sm.autosome_bp==sum(sizes[r].values())).all(),f'{r}: autosome lengths disagree'); check(seg.chrom.isin(CHR).all(),f'{r}: non-autosomal ROH'); data[r]=(sm,seg)
    ids=set(data['GRCh38'][0].sample_id); check(ids==set(data['CHM13'][0].sample_id) and len(ids)==q['expected_samples'],'Patient sets/counts differ'); meta=tab(cfg['patient_metadata'],dtype=str).set_index('sample_id'); check(not meta.index.has_duplicates and ids<=set(meta.index),'Metadata missing or duplicated'); meta=meta.loc[sorted(ids)].copy(); meta['geographic_group']=meta.nationality.str.upper().map(GROUPS).fillna('Unknown');
    if 'genetic_ancestry' not in meta: meta['genetic_ancestry']='NA'
    for r in REFS:
        sm=data[r][0]; check(set(q['thresholds'])<=set(sm.threshold_het_per_Mb),f'{r}: missing threshold'); check(len(sm[sm.threshold_het_per_Mb.isin(q['thresholds'])])==len(ids)*len(q['thresholds']),f'{r}: incomplete grid'); meta[r+'_eligible_pct']=sm[sm.threshold_het_per_Mb==q['primary_threshold']].set_index('sample_id').eligible_window_callable_bp/sm[sm.threshold_het_per_Mb==q['primary_threshold']].set_index('sample_id').autosome_bp*100
    mn=meta[[r+'_eligible_pct' for r in REFS]].min(axis=1); meta['qc']=np.where(mn>=q['qc_high_pct_both'],'High',np.where(mn>=q['qc_minimum_pct_both'],'Moderate','Low')); ids=sample_order(meta); meta=meta.loc[ids]; write(meta.reset_index(),dirs['06_QC']/'patient_metadata_qc.tsv'); summary=[]; lengths=[]; biotypes=[]; sources=[]; exclusive_sources=[]; tests=[]; support=[]; primary_hits=[]; compare_records=[]; cohort_tests=[]; recur_tests=[]; evidence_seen=set(); observed_keys={};
    # Stream large output tables instead of storing full patient-by-gene annotations in RAM.
    def append(df,p): df.to_csv(p,mode='a',header=not p.exists(),sep='\t',index=False,na_rep='NA',compression='gzip' if p.suffix=='.gz' else None)
    for r in REFS:
        rc=cfg['references'][r]; sm,seg=data[r]; g=genes[r]; accum=defaultdict(list); recmat={}; recobs={}; recelig={}; recpatients=defaultdict(list)
        for t in q['permutation_thresholds'] if a.stage=='all' and q['run_gene_recurrence'] else []:
            recmat[t]=np.zeros((B,len(gids)),dtype=np.uint8 if len(ids)<256 else np.uint16); recobs[t]=np.zeros(len(gids),int); recelig[t]=np.zeros(len(gids),int)
        for s in ids:
            print(f'{r} {s}',flush=True); w,eligible,ca,ec=patient_masks(rc,s,sizes[r],q); base=gene_callability(g,ca,ec); ecbp=sum(bp(x) for x in ec.values());
            for t in q['thresholds']:
                x=sm[(sm.sample_id==s)&(sm.threshold_het_per_Mb==t)].iloc[0]; sg=seg[(seg.sample_id==s)&(seg.threshold_het_per_Mb==t)].copy(); check((sg.end0-sg.start0==sg.span_bp).all() and (sg.span_bp>=1e6).all(),f'{r} {s} {t}: invalid ROH length'); check(len(sg)==x.n_ROH and sg.span_bp.sum()==x.ROH_span_bp,f'{r} {s} {t}: segment counts disagree'); check(sum(bp(y) for y in bychr(sg).values())==x.ROH_span_bp,f'{r} {s} {t}: ROH spans overlap'); check(ecbp==x.eligible_window_callable_bp,f'{r} {s}: eligible callable bases disagree'); check(sum(bp(intersect(y,ec[c])) for c,y in bychr(sg).items())==x.ROH_callable_bp,f'{r} {s} {t}: ROH callable bases disagree');
                for row in sg.itertuples(index=False): check(int(covered(eligible[row.chrom],row.start0,row.end0))==row.span_bp,f'{r} {s} {t}: observed ROH crosses non-evaluable window')
                loc,link=observe(base,sg,ec,q); hits=loc[loc.roh_overlap_bp>0].copy(); full=hits[hits.fully_contained]; primary=loc[loc.primary_gene & loc.evaluable_gene]; hit=primary[primary.fully_contained]; tags={'sample_id':s,'threshold':t,'nationality':meta.loc[s,'nationality'],'geographic_group':meta.loc[s,'geographic_group'],'qc':meta.loc[s,'qc']};
                for df in (hits,link):
                    for k,v in tags.items(): df[k]=v
                drop=['annotation_attributes']; hits=hits.drop(columns=drop); link=link.drop(columns=drop); append(hits,dirs['01_gene_ROH_overlap']/'all_gene_overlaps.tsv.gz'); append(link,dirs['01_gene_ROH_overlap']/'gene_ROH_segment_links.tsv.gz')
                for mem in MEMBERS: append(hits[hits.membership==mem],dirs['01_gene_ROH_overlap']/f'{mem}_gene_overlaps.tsv.gz')
                evidence_seen.update(hits.loc[hits.membership=='catalogue','catalogue_key']); row=dict(reference=r,**tags,roh_span_bp=int(x.ROH_span_bp),roh_callable_bp=int(x.ROH_callable_bp),eligible_pct=100*ecbp/x.autosome_bp,primary_background=len(primary),primary_background_catalogue=int((primary.membership=='catalogue').sum()),primary_total=len(hit),all_overlap_total=hits.gene_key.nunique(),all_overlap_loci=len(hits),all_fully_contained_total=full.gene_key.nunique());
                for mem in MEMBERS:
                    row['all_overlap_'+mem]=hits[hits.membership==mem].gene_key.nunique(); row['all_fully_contained_'+mem]=full[full.membership==mem].gene_key.nunique(); row['primary_'+mem]=int((hit.membership==mem).sum())
                # stable-key membership should be consistent within a reference; count locus-level for conflicting identities separately in QC.
                check(sum(row['all_overlap_'+m] for m in MEMBERS)==row['all_overlap_total'],f'{r} {s} {t}: one gene key has conflicting membership'); summary.append(row)
                for cls in CLASSES:
                    z=link[(link.roh_length_class==cls)&(link.fully_contained_single_roh==True)]; z=z[z.evaluable_fraction>=q['minimum_gene_evaluable_fraction']];
                    for mem in MEMBERS: lengths.append(dict(reference=r,**tags,roh_length_class=cls,membership=mem,all_distinct_genes=z[z.membership==mem].gene_key.nunique(),primary_genes=z[(z.membership==mem)&z.primary_gene].gene_key.nunique()))
                for (typ,mem),z in hits.groupby(['gene_type','membership']): biotypes.append(dict(reference=r,**tags,gene_type=typ,membership=mem,distinct_genes=z.gene_key.nunique(),loci=len(z)))
                for source in sorted(SOURCES): sources.append(dict(reference=r,**tags,source=source,overlapping_genes=hits.loc[hits.catalogue_sources.str.split('|',regex=False).map(lambda a:source in a).astype(bool),'gene_key'].nunique(),primary_genes=hit.loc[hit.catalogue_sources.str.split('|',regex=False).map(lambda a:source in a).astype(bool),'gene_key'].nunique()))
                # Source combination is exclusive; individual source memberships are not additive.
                for scope,hx in [('any_overlap',hits),('primary',hit)]:
                    hx=hx[hx.membership=='catalogue'].copy()
                    hx['source_combination']=hx.catalogue_sources.map(lambda x:'|'.join(sorted(set(x.split('|'))-{''})))
                    check(hx.groupby('gene_key').source_combination.nunique().le(1).all(),'Conflicting source combination')
                    for combo,xx in hx.groupby('source_combination'):
                        exclusive_sources.append(dict(reference=r,**tags,scope=scope,source_combination=combo,unique_genes=xx.gene_key.nunique()))
                # Paired gene comparison includes non-evaluable observations explicitly (gene-level, not basewise homology).
                h=loc[loc.paired_gene][['ensembl_id','gene_symbol','gene_type','membership','evaluable_gene','fully_contained','roh_overlap_bp','primary_gene']].copy(); h['sample_id']=s; h['reference']=r; h['threshold']=t; compare_records.append(h.drop(columns=['gene_symbol','gene_type','membership','primary_gene']));
                if t==q['primary_threshold']:
                    hh=loc[loc.primary_gene][['ensembl_id','gene_symbol','membership','catalogue_sources','evaluable_gene','primary_hit']].rename(columns={'evaluable_gene':'evaluable','primary_hit':'hit'}); hh['sample_id']=s; hh['reference']=r; hh['threshold']=t; primary_hits.append(hh)
                observed_keys[(r,s,t)]=set(hit.ensembl_id)
                if a.stage!='all' or t not in q['permutation_thresholds']: continue
                obs=np.array([[len(hit),int((hit.membership=='catalogue').sum())]],dtype=np.int32)
                for model in ('length_matched','density_matched'):
                    rng=rng_for(q['seed'],r,s,t,model); candidates=build_candidates(sg,w,eligible,ec,primary,q,model); check(sum(c['observed_n'] for c in candidates)==obs[0,0],f'{r} {s} {t}: observed and null counting rules disagree'); layouts,vals,success,unique=simulate(candidates,B,rng,q); status='no_ROH' if not len(sg) else ('insufficient_placements' if success<q['minimum_success_fraction'] or len(vals)<B*q['minimum_success_fraction'] else ('insufficient_unique_layouts' if unique<q['minimum_unique_null_layouts'] else 'ok'))
                    # No inference on a low-support null; preserve candidate counts and actual nulls for inspection.
                    support.append(dict(reference=r,**tags,model=model,status=status,n_roh=len(sg),n_requested=B,n_completed=len(vals),success_fraction=success,n_unique_layouts=unique,min_candidate_starts=min((len(c['starts']) for c in candidates),default=0),max_candidate_starts=max((len(c['starts']) for c in candidates),default=0)))
                    for j,c in enumerate(candidates): append(pd.DataFrame([dict(reference=r,**tags,model=model,segment_index=j,chrom=c['chrom'],observed_start0=c['observed_start'],length_bp=c['L'],observed_gene_count=c['observed_n'],n_candidate_starts=len(c['starts']))]),dirs['03_permutation_analysis']/'candidate_support.tsv.gz')
                    null=pd.DataFrame(dict(iteration=np.arange(len(vals)),total_genes=vals[:,0],catalogue_genes=vals[:,1],non_catalogue_genes=vals[:,0]-vals[:,1])); null['reference']=r; null['sample_id']=s; null['threshold']=t; null['model']=model; append(null,dirs['03_permutation_analysis']/'patient_null_distributions.tsv.gz')
                    for metric,v in metrics(vals).items():
                        ob=metrics(obs)[metric][0]; res=test_metric(ob,v if status=='ok' else []); tests.append(dict(reference=r,**tags,model=model,status=status,metric=metric,**res))
                    if status in ('ok','no_ROH'):
                        # Retain valid layouts; aggregate using the common minimum number of draws.
                        accum[(t,model)].append((s,obs[0],vals))
                    if model=='length_matched' and t in recmat and status in ('ok','no_ROH'):
                        use_cohort=meta.loc[s,'qc']!='Low' and len(layouts)==B
                        counts=recurrence_hits(candidates,layouts,primary,gids,recmat[t] if use_cohort else None); idx=pd.Index(gids); elig=idx.isin(primary.ensembl_id); ob=idx.isin(hit.ensembl_id);
                        if use_cohort: recobs[t]+=ob; recelig[t]+=elig; recpatients[t].append(s)
                        prob=pd.DataFrame({'ensembl_id':idx[elig],'observed':ob[elig].astype(int),'null_hit_count':counts[elig],'n_permutations':len(layouts),'null_inclusion_probability':counts[elig]/len(layouts),'sample_id':s,'reference':r,'threshold':t,'cohort_included':use_cohort}); append(prob,dirs['03_permutation_analysis']/'patient_gene_inclusion_probabilities.tsv.gz')
        for (t,model),v in accum.items():
            for cohort,keep in [('all',set(ids)),('eligible_ge70',set(meta[meta.qc!='Low'].index)),('eligible_ge80',set(meta[meta.qc=='High'].index))]:
                vv=[x for x in v if x[0] in keep];
                if not vv: continue
                n=min(len(x[2]) for x in vv); obs=np.sum([x[1] for x in vv],axis=0)[None,:]; null=np.sum([x[2][:n] for x in vv],axis=0)
                for metric,y in metrics(null).items(): cohort_tests.append(dict(reference=r,threshold=t,model=model,cohort=cohort,n_patients=len(vv),n_expected_patients=len(keep),included_samples='|'.join(x[0] for x in vv),omitted_samples='|'.join(sorted(keep-{x[0] for x in vv})),metric=metric,**test_metric(metrics(obs)[metric][0],y)))
        for t,mat in recmat.items():
            # Empirical recurrence across independent patient layouts, no assumption of independent genes.
            mask=recelig[t]>0; js=np.flatnonzero(mask); npt=len(recpatients[t]);
            if not npt: continue
            for block in np.array_split(js,max(1,math.ceil(len(js)/512))):
                if not len(block): continue
                a1=mat[:,block]; ob=recobs[t][block]; ex=a1.mean(axis=0); pv=(1+(a1>=ob).sum(axis=0))/(B+1)
                for j,o,e,pv1 in zip(block,ob,ex,pv): recur_tests.append(dict(reference=r,threshold=t,ensembl_id=gids[j],gene_symbol=pp.loc[gids[j],'gene_symbol'],membership=pp.loc[gids[j],'membership'],n_cohort_patients=npt,n_evaluable_patients=recelig[t][j],observed_patients=o,expected_patients=e,p_enrichment=pv1,fold_enrichment=o/e if e else np.nan,included_samples='|'.join(recpatients[t])))
        del recmat
    ss=pd.DataFrame(summary); write(ss,dirs['02_patient_statistics']/'patient_gene_counts.tsv'); write(pd.DataFrame(lengths),dirs['02_patient_statistics']/'gene_counts_by_ROH_length.tsv'); write(pd.DataFrame(biotypes,columns=['reference','sample_id','threshold','nationality','geographic_group','qc','gene_type','membership','distinct_genes','loci']),dirs['02_patient_statistics']/'gene_counts_by_biotype.tsv'); write(pd.DataFrame(sources),dirs['02_patient_statistics']/'gene_counts_by_database_nonexclusive.tsv'); write(pd.DataFrame(exclusive_sources,columns=['reference','sample_id','threshold','nationality','geographic_group','qc','scope','source_combination','unique_genes']),dirs['02_patient_statistics']/'gene_counts_by_source_combination.tsv');
    ev=tab(cfg['catalogue']['evidence'],dtype=str); write(ev[ev.catalogue_key.isin(evidence_seen)],dirs['01_gene_ROH_overlap']/'overlapping_catalogue_phenotype_evidence.tsv.gz')
    # Merge paired gene keys; avoid treating inadequate callability as true absence.
    cc=pd.concat(compare_records,ignore_index=True); keys=['sample_id','threshold','ensembl_id']; left=cc[cc.reference==REFS[0]].drop(columns='reference'); right=cc[cc.reference==REFS[1]].drop(columns='reference'); comp=left.merge(right,on=keys,suffixes=('_GRCh38','_CHM13'),validate='one_to_one'); del cc,compare_records
    comp=comp.merge(pair[['ensembl_id','gene_symbol','gene_type','membership','primary_gene','catalogue_sources']],on='ensembl_id',validate='many_to_one')
    ge=comp.evaluable_gene_GRCh38; ce=comp.evaluable_gene_CHM13; gc=comp.fully_contained_GRCh38; ch=comp.fully_contained_CHM13
    comp['positive_GRCh38']=ge&gc; comp['positive_CHM13']=ce&ch
    comp['comparison_code']=comparison_codes(ge,ce,gc,ch)
    comp['comparison_status']=pd.Categorical.from_codes(comp.comparison_code,STATE_KEYS)
    check((comp.positive_GRCh38==(comp.comparison_code.isin([1,3,4]))).all(),'GRCh38 positive state mismatch')
    check((comp.positive_CHM13==(comp.comparison_code.isin([2,3,5]))).all(),'CHM13 positive state mismatch')
    write(comp[(comp.roh_overlap_bp_GRCh38>0)|(comp.roh_overlap_bp_CHM13>0)],dirs['04_reference_comparison']/'paired_gene_overlap_comparison.tsv.gz')
    write(comp.groupby(['sample_id','threshold','primary_gene','membership','comparison_status'],observed=True).size().rename('n_genes').reset_index(),dirs['04_reference_comparison']/'patient_gene_concordance.tsv')
    # Full primary comparison: includes negatives and missingness even for zero-overlap genes.
    statecols=['sample_id','threshold','ensembl_id','gene_symbol','membership','catalogue_sources','evaluable_gene_GRCh38','evaluable_gene_CHM13','fully_contained_GRCh38','fully_contained_CHM13','positive_GRCh38','positive_CHM13','comparison_code','comparison_status']
    primary_comp=comp.loc[comp.primary_gene,statecols]
    write(primary_comp,dirs['04_reference_comparison']/'primary_gene_states.tsv.gz')
    write(pd.DataFrame({'comparison_code':range(7),'comparison_status':STATE_KEYS,'label':STATE_LABELS,'color':STATE_COLORS}),dirs['04_reference_comparison']/'state_definitions.tsv')
    # Distinct primary IDs per patient/threshold; categories are mutually exclusive within that patient.
    count=primary_comp.groupby(['sample_id','threshold','comparison_status'],observed=True).size().unstack(fill_value=0).reindex(columns=STATE_KEYS,fill_value=0).reset_index()
    count['jointly_evaluable']=count[STATE_KEYS[:4]].sum(axis=1)
    count['positive_either_reference']=count[[STATE_KEYS[i] for i in POSITIVE_STATES]].sum(axis=1)
    count['positive_GRCh38']=count[[STATE_KEYS[i] for i in [1,3,4]]].sum(axis=1)
    count['positive_CHM13']=count[[STATE_KEYS[i] for i in [2,3,5]]].sum(axis=1)
    den=count[STATE_KEYS[1:4]].sum(axis=1)
    count['jointly_evaluable_positive_jaccard']=count['both']/den.replace(0,np.nan)
    count['jointly_evaluable_net_CHM13']=count['CHM13_only']-count['GRCh38_only']
    count['n_primary_genes']=count[STATE_KEYS].sum(axis=1)
    check(count.n_primary_genes.eq(len(gids)).all(),'Primary state totals differ from gene universe')
    for r in REFS:
        v=ss[ss.reference==r].set_index(['sample_id','threshold']).primary_total
        check(count.set_index(['sample_id','threshold'])['positive_'+r].eq(v).all(),f'{r}: state positive count differs from patient burden')
    count=count.merge(meta.reset_index()[['sample_id','nationality','geographic_group','qc']],on='sample_id',validate='many_to_one')
    write(count,dirs['04_reference_comparison']/'patient_primary_state_counts.tsv')
    del primary_comp,comp

    stats=pd.DataFrame(tests); co=pd.DataFrame(cohort_tests); rr=pd.DataFrame(recur_tests)
    for df,fn in [(stats,'patient_enrichment.tsv'),(co,'cohort_enrichment.tsv')]:
        if len(df):
            df['q_BH']=np.nan
            # Distinct prespecified test families: each model/metric, all references, thresholds and tested samples/cohorts.
            for _,idx in df.groupby(['model','metric']).groups.items(): df.loc[idx,'q_BH']=bh(df.loc[idx,'p_two_sided'])
            write(df,dirs['03_permutation_analysis']/fn)
    if len(rr): rr['q_BH']=bh(rr.p_enrichment); write(rr,dirs['03_permutation_analysis']/'gene_recurrence_statistics.tsv.gz')
    if support: write(pd.DataFrame(support),dirs['06_QC']/'permutation_support.tsv')
    plots(out,ss,stats,pd.concat(primary_hits,ignore_index=True),meta,q); print('COMPLETE',out,flush=True)

if __name__=='__main__': main()
