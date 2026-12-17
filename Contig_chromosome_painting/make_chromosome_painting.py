#!/usr/bin/env python3
"""Contig-coloured chromosome painting from existing minimap2 PAFs.
Python >=3.9; requires matplotlib and numpy. All coordinates are 0-based half-open.
"""
from __future__ import annotations
import argparse, csv, gzip, hashlib, re, sys, colorsys, heapq, json, platform
from collections import defaultdict, Counter
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_hex
import numpy as np

CHROMS = [f'chr{i}' for i in range(1,23)] + ['chrX','chrY']
MODES = ['individual','sample','cohort','nationality','region','ancestry','cluster','sex','comparison','chromosome','heatmap']

# Region is a derived geographic grouping, distinct from the supplied ancestry.
REGION_BY_NATIONALITY = {
    'YEMEN': 'Middle East', 'UAE': 'Middle East', 'SYRIA': 'Middle East',
    'SAUDI ARABIA': 'Middle East', 'PAKISTAN': 'South Asia', 'INDIA': 'South Asia',
    'CAMEROON': 'Africa', 'SUDAN': 'Africa', 'EGYPT': 'Africa',
    'PHILIPPINES': 'SE Asia',
}
GROUP_FIELDS = ('nationality', 'region', 'ancestry', 'cluster', 'sex')
META_FIELDS = ('cluster', 'cluster_signature', 'n_hpo_terms', 'age_at_presentation_days',
               'sex', 'clinical_pathology', 'ancestry', 'nationality', 'region')
# Only nationality and region are included in routine sample-level tables.
# Use --export-metadata for a separate, complete metadata file.


plt.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,
                     'font.family':'DejaVu Sans','axes.labelweight':'bold', 'axes.titleweight':'bold'})

def op(path):
    return gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)

def union(intervals):
    out=[]
    for a,b in sorted(intervals):
        if a>=b: continue
        if out and a<=out[-1][1]: out[-1]=(out[-1][0],max(out[-1][1],b))
        else: out.append((a,b))
    return out

def length(intervals): return sum(b-a for a,b in union(intervals))

def safe(s):
    s=str(s)
    t=re.sub(r'[^A-Za-z0-9_.-]+','_',s).strip('._') or 'unknown'
    return t if t==s else t+'_'+hashlib.sha1(s.encode()).hexdigest()[:8]

def sample_key(s):
    return tuple((0,int(x)) if x.isdigit() else (1,x.lower()) for x in re.split(r'(\d+)',s))

def hapnum(h):
    h=re.sub(r'^hap(?:lotype)?[_-]?','',str(h).strip(),flags=re.I)
    if h not in ('1','2'): raise ValueError(f'Unsupported haplotype {h!r}; expected 1 or 2')
    return h

def read_ref(path):
    d={}
    with op(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            x=line.rstrip('\n').split('\t'); d[x[0]]=int(x[1]) if len(x)>1 else None
    # Primary chromosomes use chr1..chrY. ID-only lists are supported, but FAI is preferred.
    if not d: raise ValueError(f'Empty reference list: {path}')
    return d

def read_map(path):
    d={}
    if path:
        with op(path) as f:
            for row in csv.reader(f,delimiter='\t'):
                if not row or row[0].lower()=='contig' or row[0].startswith('#'): continue
                if len(row)<3: raise ValueError('Contig map requires contig, sample, haplotype')
                d[row[0]]=(row[1],hapnum(row[2]))
    return d

def identity(q,m):
    if q in m: return m[q]
    p=re.match(r'^(.+?)_hap([12])\|',q)
    if p: return p.group(1),p.group(2)
    p=re.match(r'^([^#]+)#([12])#',q)
    if p: return p.group(1),p.group(2)
    s=re.search(r'RWGS-[A-Za-z0-9]+-\d+',q)
    h=re.search(r'(?:^|[_|.-])(?:hap(?:lotype)?[_-]?|h)([12])(?:$|[_|.-])',q,re.I)
    if s and h: return s.group(),h.group(1)
    raise ValueError(f'Cannot infer sample/haplotype from {q!r}; provide --contig-map')

def manifest(path):
    pairs=set()
    if path:
        with op(path) as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if not r.get('sample'): continue
                pairs.add((r['sample'].strip(),hapnum(r.get('hap') or r.get('haplotype'))))
    return pairs

def metadata(path):
    d={}
    # Metadata are provided through a separate, optional TSV.
    if path:
        with op(path) as f:
            reader=csv.DictReader(f,delimiter='\t')
            names=reader.fieldnames or []
            idcol='sample' if 'sample' in names else 'rwgs_id' if 'rwgs_id' in names else None
            if idcol is None: raise ValueError('Metadata requires sample or rwgs_id column')
            seen=set()
            for r in reader:
                sample=(r.get(idcol) or '').strip()
                if not sample: continue
                if sample in seen: raise ValueError(f'Duplicate metadata sample: {sample}')
                seen.add(sample)
                entry=d.setdefault(sample,{})
                for field in META_FIELDS:
                    value=(r.get(field) or '').strip()
                    if value: entry[field]=value.upper() if field=='nationality' else value
                if (r.get('nationality') or '').strip() and not (r.get('region') or '').strip():
                    entry['region']=REGION_BY_NATIONALITY.get(entry['nationality'],'Unknown')
    return d

def group_value(meta,s,field):
    return str(meta.get(s,{}).get(field,'Unknown'))

def parse_paf(path, refs, args, cmap):
    # keys: (sample,hap,contig) -> chromosome -> list of (qstart,qend,rstart,rend,strand,mapq)
    hits=defaultdict(lambda: defaultdict(list)); sizes={}; seen=set(); counts=Counter()
    with op(path) as f:
        for lineno,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'): continue
            x=line.rstrip('\n').split('\t'); counts['records']+=1
            if len(x)<12: raise ValueError(f'{path}:{lineno}: malformed PAF')
            q,t=x[0],x[5]; ql,qs,qe,tl,ts,te,matches,alen,mq=map(int,[x[1],x[2],x[3],x[6],x[7],x[8],x[9],x[10],x[11]])
            if (q in refs)==(t in refs): counts['not_reference_or_ambiguous']+=1; continue
            if t in refs: ct,cl,cs,ce,chrom,rl,rs,re_=q,ql,qs,qe,t,tl,ts,te
            else: ct,cl,cs,ce,chrom,rl,rs,re_=t,tl,ts,te,q,ql,qs,qe
            if not (0<=cs<ce<=cl and 0<=rs<re_<=rl): raise ValueError(f'{path}:{lineno}: invalid coordinates')
            if refs[chrom] is not None and refs[chrom]!=rl: raise ValueError(f'{path}:{lineno}: reference length mismatch for {chrom}')
            refs[chrom]=rl
            s,h=identity(ct,cmap); key=(s,h,ct); seen.add((s,h))
            if key in sizes and sizes[key]!=cl: raise ValueError(f'Inconsistent contig length: {ct}')
            sizes[key]=cl
            if mq<args.min_mapq or (mq==255 and not args.allow_unknown_mapq): counts['mapq_filtered']+=1; continue
            if min(ce-cs,re_-rs)<args.min_block_bp: counts['short_block_filtered']+=1; continue
            if 'tp:A:S' in x[12:] and not args.include_secondary: counts['secondary_filtered']+=1; continue
            if args.min_identity and (not alen or matches/alen<args.min_identity): counts['identity_filtered']+=1; continue
            hits[key][chrom].append((cs,ce,rs,re_,x[4],mq)); counts['retained']+=1
    if not counts['records']: print(f'WARNING: empty PAF: {path}',file=sys.stderr)
    if any(v is None for v in refs.values()): raise ValueError('Reference length missing; pass the full .fai instead of ID list')
    if not hits: print(f'WARNING: no qualifying alignments in {path}',file=sys.stderr)
    print(path,dict(counts),flush=True)
    return hits,sizes,seen,counts

def color_map(keys):
    # Stable across both references in this run; colour varies by contig within a sample/hap.
    d={}; groups=defaultdict(list)
    for k in keys: groups[k[:2]].append(k)
    for g,ks in groups.items():
        for i,k in enumerate(sorted(set(ks))):
            hue=(i*0.618033988749895)%1
            sat=[.55,.72,.84][(i//7)%3]; val=[.88,.75,.96][(i//19)%3]
            d[k]=to_hex(colorsys.hsv_to_rgb(hue,sat,val))
    return d

def tsv(path, fields, rows):
    with open(path,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(fields); w.writerows(rows)

def summarize(name,hits,sizes,refs,pairs,colors,meta,args,out):
    # plotdata: (sample,hap,chr) -> list (contig, merged reference intervals, colour)
    data=defaultdict(list); cov=defaultdict(list); cov_all=defaultdict(list); contigrows=[]; blocks=[]
    for key in sorted(hits):
        s,h,c=key; per=hits[key]; clen=sizes[key]
        qcov={chrom:length((v[0],v[1]) for v in vs) for chrom,vs in per.items()}
        best=min(per,key=lambda ch:(-qcov[ch],ch))
        for chrom,vs in sorted(per.items()):
            qi=union((v[0],v[1]) for v in vs); ri=union((v[2],v[3]) for v in vs)
            qb=length(qi); rb=length(ri); bestflag=int(chrom==best)
            chosen=bool(bestflag or args.placement=='all'); plotted=chosen and rb>=args.min_aligned_bp
            scale=qb/clen>=.95 and rb/refs[chrom]>=.90 and qi[0][0]==0 and qi[-1][1]==clen
            contigrows.append((s,h,c,meta.get(s,{}).get('nationality','Unknown'),meta.get(s,{}).get('region','Unknown'),clen,chrom,refs[chrom],qb,rb,qb/clen,rb/refs[chrom],ri[0][0],ri[-1][1],bestflag,int(plotted),colors[key], 'chromosome_scale' if scale else 'partial',len(vs)))
            cov_all[s,h,chrom].extend(ri)
            if chosen: cov[s,h,chrom].extend(ri)
            if plotted: data[s,h,chrom].append((c,ri,colors[key]))
            for qs,qe,rs,re_,strand,mq in vs: blocks.append((s,h,c,chrom,qs,qe,rs,re_,strand,mq,bestflag,int(plotted),colors[key]))
    tsv(out/f'{name}_contig_placements.tsv',['sample','haplotype','contig','nationality','region','contig_len','reference_chr','reference_chr_len','query_aligned_bp','reference_covered_bp','contig_aligned_fraction','reference_covered_fraction','reference_start','reference_end','best_chromosome','plotted','color','classification','alignment_blocks'],contigrows)
    tsv(out/f'{name}_alignment_blocks.tsv',['sample','haplotype','contig','reference_chr','query_start','query_end','reference_start','reference_end','strand','mapq','best_chromosome','plotted','color'],blocks)
    rows=[]; coverage={}
    for s,h in pairs:
        for chrom,rl in refs.items():
            k=(s,h,chrom)
            # Missing input is unknown; valid input with no retained hits is zero.
            present=(s,h) in args.observed[name]
            bp=length(cov[k]) if present else None; allbp=length(cov_all[k]) if present else None
            pb=length(i for _,ints,_ in data[k] for i in ints) if present else None
            coverage[k]=bp/rl if present else np.nan
            rows.append((s,h,chrom,rl,int(present),bp,allbp,pb,bp/rl if present else '',len(data[k]) if present else ''))
    tsv(out/f'{name}_chromosome_coverage.tsv',['sample','haplotype','chromosome','reference_length','observed_in_paf','covered_bp_selected_placement','covered_bp_all_placements','painted_bp','coverage_fraction_selected','n_plotted_contigs'],rows)
    return data,coverage

def lanes(records):
    # Interval-envelope lane packing: nonoverlapping contigs share a lane; overlapping
    # envelopes occupy separate lanes. All blocks of a contig stay on the same lane.
    active=[]; available=[]; n=0; result=[]
    for c,ints,col in sorted(records,key=lambda r:(r[1][0][0],r[1][-1][1],r[0])):
        a,b=ints[0][0],ints[-1][1]
        while active and active[0][0]<=a:
            _,i=heapq.heappop(active); heapq.heappush(available,i)
        if available: i=heapq.heappop(available)
        else: i=n; n+=1
        heapq.heappush(active,(b,i)); result.append((i,c,ints,col))
    return result,max(n,1)

def polygons(ax,rects,colors):
    if rects: ax.add_collection(PolyCollection(rects,facecolors=colors,edgecolors='none',closed=True))

def rect(a,b,y0,y1): return [(a,y0),(b,y0),(b,y1),(a,y1)]

def track(ax,records,rl,y,args):
    ax.hlines(y,0,rl/1e6,color='#c5c9ce',linewidth=.65,zorder=0)
    # missing reference coverage is grey, not a continuous painted envelope
    ax.add_collection(PolyCollection([rect(0,rl/1e6,y-.30,y+.30)],facecolors=['#e7e9ec'],edgecolors='none',zorder=0))
    laid,n=lanes(records); polys=[]; cols=[]
    if args.overlap=='separate':
        laid=[(i,c,ints,col) for i,(c,ints,col) in enumerate(sorted(records,key=lambda r:(r[1][0][0],r[0])))]
        n=max(1,len(laid))
    band=.60/n if args.overlap!='overlay' else .60
    for i,c,ints,col in laid:
        yy=y-.30+(i*band if args.overlap!='overlay' else 0)
        for a,b in ints:
            polys.append(rect(a/1e6,b/1e6,yy,yy+band*.94)); cols.append(col)
        if args.label_min_mb>0 and length(ints)>=args.label_min_mb*1e6:
            a,b=max(ints,key=lambda ab:ab[1]-ab[0]); ax.text((a+b)/2e6,yy+band*.47,c.split('|')[-1],fontsize=4.5,ha='center',va='center',clip_on=True,zorder=4)
    polygons(ax,polys,cols)
    ax.plot(rl/1e6,y,marker='D',ms=2,mfc='white',mec='#555555',mew=.45,zorder=5)

def axis_style(ax,labels,xmax,show_y=True):
    ax.set_xlim(0,xmax); ax.set_ylim(len(labels)-.5,-.5)
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels if show_y else ['']*len(labels),fontsize=7)
    ax.tick_params(axis='both',length=0,labelsize=7); ax.tick_params(axis='x',labelrotation=35)
    ax.set_xlabel('Reference position (Mb)',fontsize=8)
    for side in ('top','right','left'): ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color('#a0a0a0'); ax.set_axisbelow(True); ax.grid(axis='x',color='#eeeeee',lw=.5)

def panel(ax,ref,s,h,refs,data,chroms,xmax,args,show_y=True):
    for y,ch in enumerate(chroms):
        if ch in refs: track(ax,data.get((s,h,ch),[]),refs[ch],y,args)
    axis_style(ax,chroms,xmax,show_y)
    missing='\n(no PAF records)' if (s,h) not in args.observed[ref] else ''
    ax.set_title(f'{s}\nHap{h} · {ref}'+missing,fontsize=9)

def save(fig,base,args):
    base.parent.mkdir(parents=True,exist_ok=True)
    for ext in args.formats:
        fig.savefig(str(base)+'.'+ext,dpi=args.dpi if ext=='png' else None,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def grid_plot(items,base,title,refs,all_data,chroms,args,ncols=None):
    if not items: return
    ncols=min(ncols or args.columns,len(items)); nr=(len(items)+ncols-1)//ncols
    fig,axes=plt.subplots(nr,ncols,figsize=(args.panel_width*ncols,max(3,len(chroms)*.25+1.5)*nr),squeeze=False)
    xmax=max(v for r in refs.values() for c,v in r.items() if c in chroms)/1e6*1.025
    for i,(ref,s,h) in enumerate(items): panel(axes.flat[i],ref,s,h,refs[ref],all_data[ref],chroms,xmax,args,i%ncols==0 or args.label_every_panel)
    for ax in list(axes.flat)[len(items):]: ax.axis('off')
    fig.suptitle(title,fontsize=13,fontweight='bold'); fig.tight_layout(rect=(0,0,1,.97)); save(fig,base,args)

def pages(items,n):
    for i in range(0,len(items),n): yield i//n+1,items[i:i+n]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for ref in ('chm13','grch38'):
        p.add_argument(f'--{ref}-paf',type=Path,required=True)
        p.add_argument(f'--{ref}-ref-ids',f'--{ref}-fai',dest=ref+'_ids',type=Path,required=True,help='FAI recommended; ID-only list supported if all lengths found in PAF')
    p.add_argument('--manifest',type=Path); p.add_argument('--metadata',type=Path,help='Optional sample metadata TSV'); p.add_argument('--contig-map',type=Path)
    p.add_argument('--export-metadata',action='store_true',help='Export full clinical/demographic metadata for selected samples (sensitive; opt-in)')
    for field in GROUP_FIELDS:
        p.add_argument('--'+field, nargs='+', help=f'Filter samples by {field} (quote values containing spaces)')
    p.add_argument('--sort-by',choices=['sample',*GROUP_FIELDS],default='sample',help='Order samples in cohort, chromosome and heatmap plots')
    p.add_argument('--outdir',type=Path,default=Path('chromosome_painting_results'))
    p.add_argument('--modes',nargs='+',choices=MODES+['all'],default=['all'])
    p.add_argument('--samples',nargs='+'); p.add_argument('--haps',nargs='+',choices=['1','2'],default=['1','2']); p.add_argument('--chromosomes',nargs='+')
    p.add_argument('--min-mapq',type=int,default=10); p.add_argument('--allow-unknown-mapq',action='store_true'); p.add_argument('--include-secondary',action='store_true')
    p.add_argument('--min-block-bp',type=int,default=1); p.add_argument('--min-identity',type=float,default=0)
    p.add_argument('--min-aligned-bp',type=int,default=10000,help='Minimum union reference bp per contig/chromosome for painting only')
    p.add_argument('--placement',choices=['best','all'],default='best'); p.add_argument('--overlap',choices=['stack','overlay','separate'],default='stack')
    p.add_argument('--formats',nargs='+',choices=['png','svg','pdf'],default=['png','svg','pdf']); p.add_argument('--dpi',type=int,default=300)
    p.add_argument('--columns',type=int,default=5); p.add_argument('--panels-per-page',type=int,default=10); p.add_argument('--panel-width',type=float,default=3.5)
    p.add_argument('--label-min-mb',type=float,default=0,help='Label contigs at or above this size; zero disables')
    p.add_argument('--label-every-panel',action='store_true')
    args=p.parse_args()
    if min(args.columns,args.panels_per_page,args.dpi)<1 or args.panel_width<=0 or min(args.min_aligned_bp,args.min_block_bp,args.min_mapq,args.label_min_mb)<0 or not 0<=args.min_identity<=1: p.error('Invalid numeric options')
    out=args.outdir; out.mkdir(parents=True,exist_ok=True); tables=out/'tables'; tables.mkdir(exist_ok=True)
    with (tables/'run_parameters.json').open('w') as f:
        json.dump({'arguments':vars(args),'python':platform.python_version(),'numpy':np.__version__,'matplotlib':matplotlib.__version__},f,indent=2,default=str)
    refs={'CHM13':read_ref(args.chm13_ids),'GRCh38':read_ref(args.grch38_ids)}
    maps=read_map(args.contig_map); meta=metadata(args.metadata); pairs=manifest(args.manifest); raw={}; args.observed={}; allkeys=set(); qc=[]
    for ref,path in [('CHM13',args.chm13_paf),('GRCh38',args.grch38_paf)]:
        hits,sizes,seen,counts=parse_paf(path,refs[ref],args,maps); raw[ref]=(hits,sizes); args.observed[ref]=seen; pairs.update(seen); allkeys.update(sizes)
        qc.extend((ref,k,v) for k,v in sorted(counts.items()))
    if not pairs: p.error('No sample/haplotype pairs found')
    def selected_sample(s):
        return (not args.samples or s in args.samples) and all(
            not getattr(args, field) or group_value(meta,s,field).casefold() in {v.casefold() for v in getattr(args,field)}
            for field in GROUP_FIELDS)
    def order_sample(s):
        return (sample_key(group_value(meta,s,args.sort_by)), sample_key(s)) if args.sort_by!='sample' else (sample_key(s),)
    pairs=sorted((x for x in pairs if selected_sample(x[0]) and x[1] in args.haps),key=lambda x:(order_sample(x[0]),x[1]))
    if not pairs: p.error('No selected sample/haplotype pairs')
    samples=sorted({s for s,h in pairs},key=order_sample); pairset=set(pairs)
    missing=sorted(set(samples)-set(meta),key=sample_key)
    if missing: print('WARNING: no metadata for: '+', '.join(missing),file=sys.stderr)
    print(f'Selected {len(samples)} samples, {len(pairs)} haplotypes; {len(meta)} metadata records available',flush=True)
    # Report group counts (selected samples, not haplotypes).
    tsv(tables/'group_counts.tsv',['grouping','group','n_samples','n_haplotypes'],[
        (field, group, sum(group_value(meta,s,field)==group for s in samples),
         sum(group_value(meta,s,field)==group for s,h in pairs))
        for field in GROUP_FIELDS for group in sorted({group_value(meta,s,field) for s in samples},key=sample_key)])
    if args.export_metadata:
        tsv(tables/'sample_metadata_full.tsv',['rwgs_id',*META_FIELDS],[(s,*(meta.get(s,{}).get(f,'') for f in META_FIELDS)) for s in samples])
    chroms=args.chromosomes or [c for c in CHROMS if c in refs['CHM13'] or c in refs['GRCh38']]
    if not chroms or any(c not in refs['CHM13'] or c not in refs['GRCh38'] for c in chroms): p.error('Selected chromosomes must exist in both references')
    colors=color_map(allkeys); data={}; coverage={}
    tsv(tables/'contig_colors.tsv',['sample','haplotype','contig','color'],[(*k,v) for k,v in sorted(colors.items()) if k[:2] in pairset]); tsv(tables/'paf_qc.tsv',['reference','metric','count'],qc)
    tsv(tables/'sample_haplotypes.tsv',['sample','haplotype','nationality','region','observed_CHM13','observed_GRCh38'],[(s,h,meta.get(s,{}).get('nationality','Unknown'),meta.get(s,{}).get('region','Unknown'),int((s,h) in args.observed['CHM13']),int((s,h) in args.observed['GRCh38'])) for s,h in pairs])
    for ref,(hits,sizes) in raw.items():
        selected={k:v for k,v in hits.items() if k[:2] in pairset}; data[ref],coverage[ref]=summarize(ref,selected,sizes,refs[ref],pairs,colors,meta,args,tables)
    tsv(tables/'paired_chromosome_coverage.tsv',['sample','haplotype','chromosome','CHM13_fraction','GRCh38_fraction','CHM13_minus_GRCh38_percentage_points'],[(s,h,c,coverage['CHM13'][s,h,c],coverage['GRCh38'][s,h,c],100*(coverage['CHM13'][s,h,c]-coverage['GRCh38'][s,h,c])) for s,h in pairs for c in chroms])
    modes=MODES if 'all' in args.modes else args.modes
    def grid(items,base,title,ncols=None): grid_plot(items,base,title,refs,data,chroms,args,ncols)
    for mode in modes:
        if mode in GROUP_FIELDS and not any(group_value(meta,s,mode) != 'Unknown' for s in samples):
            print(f'Skipping {mode}: no metadata for selected samples',flush=True)
            continue
        print('Plot mode:',mode,flush=True)
        root=out/mode
        if mode=='individual':
            for r in refs:
                for s,h in pairs: grid([(r,s,h)],root/r/f'{safe(s)}_hap{h}',f'{s} · {r}',1)
        elif mode=='sample':
            for r in refs:
                for s in samples: grid([(r,ss,h) for ss,h in pairs if ss==s],root/r/safe(s),f'{s} · {r}',2)
        elif mode=='comparison':
            for s in samples:
                grid([(r,ss,h) for ss,h in pairs if ss==s for r in refs],root/safe(s),f'{s} · paired reference comparison',2)
        elif mode in ('cohort',*GROUP_FIELDS):
            groups=defaultdict(list)
            for s in samples: groups['cohort' if mode=='cohort' else group_value(meta,s,mode)].append(s)
            for group,ss in sorted(groups.items(),key=lambda item:sample_key(item[0])):
                for r in refs:
                    for h in args.haps:
                        items=[(r,s,h) for s in ss if (s,h) in pairset]
                        for page,chunk in pages(items,args.panels_per_page):
                            grid(chunk,root/r/safe(group)/f'hap{h}_page{page:02}',f'{mode.capitalize()}: {group} · {r} · Hap{h} · page {page}')
        elif mode=='chromosome':
            for c in chroms:
                for page,chunk in pages(pairs,max(1,args.panels_per_page*2)):
                    fig,axs=plt.subplots(1,2,figsize=(11,max(3,len(chunk)*.25+1.6)),squeeze=False)
                    xmax=max(refs[r][c] for r in refs)/1e6*1.025
                    for j,r in enumerate(refs):
                        ax=axs[0,j]; labels=[]
                        for y,(s,h) in enumerate(chunk):
                            track(ax,data[r].get((s,h,c),[]),refs[r][c],y,args)
                            labels.append(f'{s} hap{h}')
                            if (s,h) not in args.observed[r]: ax.text(xmax*.02,y,'no PAF records',fontsize=6,va='center')
                        axis_style(ax,labels,xmax,j==0); ax.set_title(r)
                    fig.suptitle(f'{c} · sample/haplotype comparison'); fig.tight_layout(); save(fig,root/f'{c}_page{page:02}',args)
        elif mode=='heatmap':
            for r in refs:
                mat=np.array([[coverage[r][s,h,c]*100 for c in chroms] for s,h in pairs]); fig,ax=plt.subplots(figsize=(max(5,len(chroms)*.43+2),max(3,len(pairs)*.25+2)))
                cm=plt.get_cmap('viridis').copy(); cm.set_bad('#dedede'); im=ax.imshow(np.ma.masked_invalid(mat),aspect='auto',vmin=0,vmax=100,cmap=cm)
                ax.set_xticks(range(len(chroms))); ax.set_xticklabels(chroms,rotation=45,ha='right',fontsize=8); ax.set_yticks(range(len(pairs))); ax.set_yticklabels([f'{s} hap{h}' for s,h in pairs],fontsize=7)
                fig.colorbar(im,ax=ax,label='Reference covered (%)'); ax.set_title(f'{r} · union coverage ({args.placement} placements)'); fig.tight_layout(); save(fig,root/r,args)
            mat=np.array([[100*(coverage['CHM13'][s,h,c]-coverage['GRCh38'][s,h,c]) for c in chroms] for s,h in pairs]); fig,ax=plt.subplots(figsize=(max(5,len(chroms)*.43+2),max(3,len(pairs)*.25+2)))
            finite=np.abs(mat[np.isfinite(mat)]); vmax=max(1,float(finite.max())) if finite.size else 1
            cm=plt.get_cmap('RdBu_r').copy(); cm.set_bad('#dedede'); im=ax.imshow(np.ma.masked_invalid(mat),aspect='auto',vmin=-vmax,vmax=vmax,cmap=cm)
            ax.set_xticks(range(len(chroms))); ax.set_xticklabels(chroms,rotation=45,ha='right',fontsize=8); ax.set_yticks(range(len(pairs))); ax.set_yticklabels([f'{s} hap{h}' for s,h in pairs],fontsize=7); fig.colorbar(im,ax=ax,label='CHM13 − GRCh38 (percentage points)'); ax.set_title('Paired reference coverage difference'); fig.tight_layout(); save(fig,root/'paired_difference',args)
    print('Results:',out,flush=True)

if __name__=='__main__': main()
