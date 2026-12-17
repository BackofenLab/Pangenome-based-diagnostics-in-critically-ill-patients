#!/usr/bin/env python3
"""Assembly-derived candidate ROH; BED coordinates 0-based half-open."""
import argparse, bisect, csv, gzip, json, os, re, shutil, subprocess, sys
from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean, median, stdev


def tsv(path, fields, rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rows)

def merge(iv):
    out=[]
    for a,b in sorted(iv):
        if a>=b: continue
        if out and a<=out[-1][1]: out[-1]=(out[-1][0],max(out[-1][1],b))
        else: out.append((a,b))
    return out

def subtract(iv,mask):
    out=[]; j=0
    for a,b in iv:
        while j<len(mask) and mask[j][1]<=a: j+=1
        k=j; p=a
        while k<len(mask) and mask[k][0]<b:
            x,y=mask[k];
            if x>p: out.append((p,min(x,b)))
            p=max(p,y)
            if p>=b: break
            k+=1
        if p<b: out.append((p,b))
    return out

def read_bed(path, sizes):
    d=defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(('#','track','browser')): continue
            c,a,b,*_=line.split(); a,b=int(a),int(b)
            if c in sizes:
                if a<0 or b<a or b>sizes[c]: raise ValueError(f'Invalid BED interval {path}: {line}')
                d[c].append((a,b))
    return {c:merge(d[c]) for c in sizes}

def load_vcf(path,sizes):
    """Accept PASS and dipcall unflagged (.) diploid simple ACGT SNPs. Mask other observed records."""
    het=defaultdict(set); bad=defaultdict(list); n_samples=None; filters=Counter()
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#CHROM'):
                n_samples=len(line.rstrip().split('\t'))-9
                if n_samples!=1: raise ValueError(f'Expected 1 diploid sample in {path}, got {n_samples}')
                continue
            if line.startswith('#'): continue
            c,pos,_,ref,alt,_,flt,info,fmt,samp,*_=line.rstrip().split('\t')
            if c not in sizes: continue
            filters[flt]+=1
            p=int(pos)-1; alleles=[ref]+alt.split(','); end=p+len(ref)
            if p<0 or end>sizes[c]: raise ValueError(f'VCF/reference coordinate mismatch: {c}:{pos}')
            if any(x.startswith('<') for x in alleles[1:]):
                m=re.search(r'(?:^|;)END=(\d+)(?:;|$)',info)
                if m: end=min(sizes[c],max(end,int(m.group(1))))
            keys=fmt.split(':'); values=samp.split(':')
            gt=values[keys.index('GT')] if 'GT' in keys and keys.index('GT')<len(values) else '.'
            g=re.split(r'[/|]',gt)
            valid=(len(g)==2 and all(x.isdigit() and int(x)<len(alleles) for x in g))
            simple=all(len(x)==1 and x.upper() in 'ACGT' for x in alleles)
            if flt not in ('PASS', '.') or not valid or not simple:
                bad[c].append((p,end)); continue
            if alleles[int(g[0])].upper()!=alleles[int(g[1])].upper(): het[c].add(p)
    if n_samples!=1: raise ValueError(f'No valid VCF header: {path}')
    print(f"VCF QC {path}: FILTER counts={dict(filters)}; accepted heterozygous SNV sites={sum(map(len,het.values())):,}",flush=True)
    return het,bad

def windows_for(c,L,iv,het,step,min_frac,max_gap):
    starts=[a for a,b in iv]; ends=[b for a,b in iv]
    h=sorted(p for p in het if (i:=bisect.bisect_right(starts,p)-1)>=0 and p<ends[i])
    out=[]
    for a in range(0,L,step):
        b=min(a+step,L); i=bisect.bisect_right(ends,a); p=a; cb=0; gaps=[]; first=None
        while i<len(iv) and starts[i]<b:
            x,y=max(a,starts[i]),min(b,ends[i]);
            if first is None: first=x
            gaps.append(x-p); cb+=y-x; p=y; i+=1
        gaps.append(b-p)
        n=bisect.bisect_left(h,b)-bisect.bisect_left(h,a)
        ok=cb>0 and cb/(b-a)>=min_frac and max(gaps)<=max_gap
        out.append(dict(chrom=c,start0=a,end0=b,span_bp=b-a,callable_bp=cb,callable_fraction=cb/(b-a),het_snvs=n,het_per_Mb=(n*1e6/cb if cb else None),max_uncallable_gap_bp=max(gaps),left_gap_bp=(first-a if first is not None else b-a),right_gap_bp=b-p,evaluable=int(ok)))
    return out

def runs(windows,threshold,min_bp,max_gap):
    out=[]; cur=None; previous=None
    def finish():
        if cur is not None and cur['end0']-cur['start0']>=min_bp:
            d=cur.copy(); d['span_bp']=d['end0']-d['start0']; d['het_per_Mb']=d['het_snvs']*1e6/d['callable_bp']; out.append(d)
    for w in windows:
        ok=w['evaluable'] and w['het_per_Mb'] is not None and w['het_per_Mb']<=threshold
        contiguous=(cur is not None and previous is not None and w['chrom']==cur['chrom'] and w['start0']==cur['end0'] and previous['right_gap_bp']+w['left_gap_bp']<=max_gap)
        if not ok or not contiguous:
            finish(); cur=None
        if ok:
            if cur is None: cur={k:w[k] for k in ('chrom','start0','end0','callable_bp','het_snvs')}
            else:
                cur['end0']=w['end0']; cur['callable_bp']+=w['callable_bp']; cur['het_snvs']+=w['het_snvs']
        previous=w
    finish(); return out

def call_sample(sample,ref,asm,out,dipcall,threads):
    d=out/'dipcall'/sample; d.mkdir(parents=True,exist_ok=True)
    haps=[]
    for i in (1,2):
        choices=[asm/f'{sample}.hap{i}{ext}' for ext in ('.fa','.fa.gz','.fasta','.fasta.gz')]
        found=[x for x in choices if x.is_file()]
        if len(found)!=1: raise FileNotFoundError(f'Expected exactly one FASTA for {sample} hap{i}: {found}; checked {choices}')
        haps.append(found[0].resolve())
    def sig(p):
        s=p.stat(); return [str(p),s.st_size,s.st_mtime_ns]
    config={'reference':sig(ref),'assemblies':[sig(x) for x in haps],'dipcall':str(dipcall)}
    marker=d/'COMPLETED.json'; mf=d/'dipcall.mak'
    if marker.exists():
        if json.loads(marker.read_text())!=config: raise RuntimeError(f'Existing dipcall inputs changed: {d}; use a fresh --out')
        if all((d/f'{sample}{s}').is_file() and (d/f'{sample}{s}').stat().st_size>0 for s in ('.dip.bed','.dip.vcf.gz')): return
        raise RuntimeError(f'Completed marker but missing output: {d}')
    if (d/'inputs.json').exists() and json.loads((d/'inputs.json').read_text())!=config: raise RuntimeError(f'Partial run has different inputs: {d}; use a fresh --out')
    (d/'inputs.json').write_text(json.dumps(config,indent=2))
    with open(mf,'w') as f: subprocess.run([str(dipcall),'-t',str(threads),sample,str(ref),*map(str,haps)],cwd=d,stdout=f,check=True); f.write('\n.DELETE_ON_ERROR:\n')
    with open(d/'make.log','a') as log: subprocess.run(['make','-j2','-f',str(mf),'SHELL=/bin/bash','.SHELLFLAGS=-o pipefail -c'],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
    for suff in ('.dip.bed','.dip.vcf.gz'):
        p=d/f'{sample}{suff}';
        if not p.is_file() or not p.stat().st_size: raise RuntimeError(f'Missing/empty output {p}')
    marker.write_text(json.dumps(config,indent=2))

def plot(out,summ,segments,primary,sizes,dpi):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    d=out/'figures'; d.mkdir(exist_ok=True)
    def save(fig,name):
        fig.tight_layout(); fig.savefig(d/(name+'.png'),dpi=dpi,bbox_inches='tight'); fig.savefig(d/(name+'.svg'),bbox_inches='tight'); plt.close(fig)
    rows=[r for r in summ if r['threshold_het_per_Mb']==primary]; ids=[r['sample_id'] for r in rows]; labels=[x.replace('RWGS-','') for x in ids]
    colors=['#56B4E9','#E69F00','#D55E00']; fig,ax=plt.subplots(figsize=(12,5)); bottom=[0.]*len(rows)
    for col,name,color in zip(('span_1to5Mb','span_5to10Mb','span_ge10Mb'),('1–<5 Mb','5–<10 Mb','≥10 Mb'),colors):
        v=[r[col]/1e6 for r in rows]; ax.bar(labels,v,bottom=bottom,color=color,label=name); bottom=[x+y for x,y in zip(bottom,v)]
    ax.set_ylabel('Candidate ROH span (Mb)'); ax.tick_params(axis='x',rotation=65); ax.legend(frameon=False); ax.set_title(f'Assembly-derived ROH (≤{primary:g} heterozygous SNVs/Mb)'); save(fig,'01_patient_ROH_burden')
    fig,ax=plt.subplots(figsize=(11,4)); ax.bar(labels,[100*r['ROH_callable_fraction'] if r['ROH_callable_fraction'] is not None else float('nan') for r in rows],color='#269C92'); ax.tick_params(axis='x',rotation=65); ax.set_ylabel('Eligible-window callable bases in candidate ROH (%)'); save(fig,'02_callable_ROH_fraction')
    fig,ax=plt.subplots(figsize=(7,4)); th=sorted({r['threshold_het_per_Mb'] for r in summ}); data=[[r['ROH_span_bp']/1e6 for r in summ if r['threshold_het_per_Mb']==t] for t in th]; ax.boxplot(data,labels=[f'{t:g}' for t in th],showmeans=True); ax.set_xlabel('Maximum heterozygous SNVs per callable Mb'); ax.set_ylabel('Candidate ROH span per patient (Mb)'); save(fig,'03_threshold_sensitivity')
    fig,ax=plt.subplots(figsize=(12,8)); offsets={}; cur=0; ticks=[]
    for c,L in sizes.items(): offsets[c]=cur; ticks.append(cur+L/2); cur+=L
    for y,s in enumerate(ids):
        for c,L in sizes.items(): ax.broken_barh([(offsets[c]/1e6,L/1e6)],(y-.32,.64),facecolors='#e7e7e7')
    index={s:i for i,s in enumerate(ids)}
    for r in segments:
        if r['threshold_het_per_Mb']!=primary: continue
        size=r['span_bp']; color=colors[0 if size<5e6 else 1 if size<10e6 else 2]; ax.broken_barh([((offsets[r['chrom']]+r['start0'])/1e6,size/1e6)],(index[r['sample_id']]-.32,.64),facecolors=color)
    for x in offsets.values(): ax.axvline(x/1e6,color='white',linewidth=.6)
    ax.set_xticks([x/1e6 for x in ticks],labels=[c.removeprefix('chr') for c in sizes]); ax.set_yticks(range(len(ids)),labels=labels); ax.invert_yaxis(); ax.set_xlabel('Autosome'); ax.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,('1–<5 Mb','5–<10 Mb','≥10 Mb'))],frameon=False,loc='upper center',bbox_to_anchor=(.5,1.08),ncol=3); save(fig,'04_chromosome_ROH_painting')

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--ref',type=Path,required=True,help='Reference FASTA'); p.add_argument('--assemblies',type=Path,help='Phased assembly directory (required for calling)'); p.add_argument('--cohort',type=Path,required=True,help='Text file with one sample identifier per line'); p.add_argument('--sample',action='append'); p.add_argument('--out',type=Path,required=True); p.add_argument('--dipcall',default='run-dipcall'); p.add_argument('--dipcall-dir',type=Path,help='Existing dipcall root containing sample subdirectories (summary stage only)'); p.add_argument('--threads',type=int,default=24,help='per alignment, make -j2'); p.add_argument('--stage',choices=['all','calls','summary'],default='all'); p.add_argument('--mask',type=Path,help='optional reference-coordinate BED of regions to exclude'); p.add_argument('--window',type=int,default=100000); p.add_argument('--min-callable',type=float,default=.95); p.add_argument('--max-gap',type=int,default=10000); p.add_argument('--min-roh',type=int,default=1000000); p.add_argument('--thresholds',type=float,nargs='+',default=[0,50,100]); p.add_argument('--primary',type=float,default=50); p.add_argument('--no-plots',action='store_true'); p.add_argument('--dpi',type=int,default=600); a=p.parse_args()
    if a.window<=0 or a.min_roh!=1000000 or not 0<a.min_callable<=1 or a.max_gap<0 or a.threads<1 or a.primary not in a.thresholds or any(t<0 for t in a.thresholds): p.error('Invalid thresholds/window; minimum ROH fixed at 1 Mb for size-bin reporting')
    ids=[x.strip() for x in a.cohort.read_text().splitlines() if x.strip() and not x.startswith('#')];
    if len(set(ids))!=len(ids) or not ids or any(s in ('.','..') or not re.fullmatch(r'[A-Za-z0-9_.-]+',s) for s in ids): p.error('Invalid/duplicate cohort IDs')
    if a.sample:
        if set(a.sample)-set(ids): p.error('Requested sample not in cohort')
        ids=[s for s in ids if s in a.sample]
    ref=a.ref.resolve(); out=a.out.resolve(); asm=a.assemblies.resolve() if a.assemblies else None; out.mkdir(parents=True,exist_ok=True)
    if a.stage!='summary' and (asm is None or not asm.is_dir()): p.error('--assemblies must be an existing directory for calling')
    if not ref.is_file(): p.error(f'Reference does not exist: {ref}')
    fai=Path(str(ref)+'.fai')
    if not fai.exists(): subprocess.run(['samtools','faidx',str(ref)],check=True)
    all_sizes={r.split('\t')[0]:int(r.split('\t')[1]) for r in fai.read_text().splitlines()}; sizes={}
    for i in range(1,23):
        options=[c for c in (f'chr{i}',str(i)) if c in all_sizes]
        if len(options)!=1: p.error(f'Expected exactly one reference contig for autosome {i}: {options}')
        sizes[options[0]]=all_sizes[options[0]]
    if a.dipcall_dir is not None and a.stage!='summary': p.error('--dipcall-dir is only supported with --stage summary')
    if a.stage!='summary':
        dipcall=shutil.which(a.dipcall)
        if not dipcall: p.error('run-dipcall not found; supply --dipcall with the executable path')
        for s in ids:
            print('Dipcall',s,flush=True); call_sample(s,ref,asm,out,Path(dipcall).resolve(),a.threads)
    if a.stage=='calls': return
    call_root=a.dipcall_dir.resolve() if a.dipcall_dir else out/'dipcall'
    for s in ids:
        d=call_root/s
        missing=[str(d/f'{s}{suffix}') for suffix in ('.dip.bed','.dip.vcf.gz') if not (d/f'{s}{suffix}').is_file() or (d/f'{s}{suffix}').stat().st_size==0]
        if missing: p.error('Missing or empty dipcall inputs: '+', '.join(missing)+'; supply --dipcall-dir with the parent of the sample directories.')
        for name in ('inputs.json','COMPLETED.json'):
            meta=d/name
            if meta.is_file() and json.loads(meta.read_text())['reference'][0]!=str(ref): p.error(f'Reference mismatch for {s}: {meta}; use the original reference and matching dipcall directory')
    mask=read_bed(a.mask,sizes) if a.mask else {c:[] for c in sizes}; total=sum(sizes.values()); summ=[]; segs=[]; wdir=out/'windows'; wdir.mkdir(exist_ok=True); bdir=out/'bed'; bdir.mkdir(exist_ok=True)
    for s in ids:
        d=call_root/s; bed=d/f'{s}.dip.bed'; vcf=d/f'{s}.dip.vcf.gz'; print('ROH',s,flush=True)
        if (d/'inputs.json').exists() and json.loads((d/'inputs.json').read_text())['reference'][0]!=str(ref): raise RuntimeError(f'Reference mismatch for {s}')
        raw=read_bed(bed,sizes); het,bad=load_vcf(vcf,sizes); callable_iv={c:subtract(raw[c],merge(mask[c]+bad[c])) for c in sizes}; callable_bp=sum(y-x for v in callable_iv.values() for x,y in v)
        if not callable_bp: raise RuntimeError(f'No callable autosomal bases for {s}; check chromosome naming and dipcall output')
        with open(bdir/f'{s}.callable.bed','w') as f:
            for c,iv in callable_iv.items():
                for x,y in iv: f.write(f'{c}\t{x}\t{y}\n')
        wins=[w for c,L in sizes.items() for w in windows_for(c,L,callable_iv[c],het[c],a.window,a.min_callable,a.max_gap)];
        assert sum(w['callable_bp'] for w in wins)==callable_bp
        callable_het=sum(w['het_snvs'] for w in wins); eligible_het=sum(w['het_snvs'] for w in wins if w['evaluable'])
        print(f'ROH QC {s}: callable_bp={callable_bp:,}; heterozygous SNVs in callable regions={callable_het:,}; in eligible windows={eligible_het:,}',flush=True)
        if callable_het==0 or eligible_het==0:
            raise RuntimeError(f'{s}: zero heterozygous SNVs in callable or eligible regions; check VCF filters, genotype representation, and haplotype inputs before interpreting ROH')
        if callable_het*1e6/callable_bp<50:
            print(f'WARNING {s}: unusually low autosomal heterozygosity; verify distinct haplotype inputs and variant calling before interpreting ROH',file=sys.stderr,flush=True)
        tsv(wdir/f'{s}.windows.tsv',list(wins[0]),wins); eval_bp=sum(w['callable_bp'] for w in wins if w['evaluable']); eval_span=sum(w['span_bp'] for w in wins if w['evaluable'])
        for t in sorted(set(a.thresholds)):
            rr=runs(wins,t,a.min_roh,a.max_gap); span=sum(r['span_bp'] for r in rr); rb=sum(r['callable_bp'] for r in rr)
            summ.append(dict(sample_id=s,threshold_het_per_Mb=t,autosome_bp=total,dipcall_callable_bp=sum(y-x for iv in raw.values() for x,y in iv),callable_bp=callable_bp,eligible_window_callable_bp=eval_bp,eligible_window_span_bp=eval_span,n_ROH=len(rr),n_ge5Mb=sum(r['span_bp']>=5e6 for r in rr),n_ge10Mb=sum(r['span_bp']>=10e6 for r in rr),ROH_span_bp=span,ROH_callable_bp=rb,ROH_callable_fraction=(rb/eval_bp if eval_bp else None),ROH_callable_fraction_all_callable=rb/callable_bp,ROH_span_fraction_autosome=span/total,longest_ROH_bp=max((r['span_bp'] for r in rr),default=0),span_1to5Mb=sum(r['span_bp'] for r in rr if r['span_bp']<5e6),span_5to10Mb=sum(r['span_bp'] for r in rr if 5e6<=r['span_bp']<10e6),span_ge10Mb=sum(r['span_bp'] for r in rr if r['span_bp']>=10e6)))
            for r in rr: segs.append(dict(sample_id=s,threshold_het_per_Mb=t,**r))
            with open(bdir/f'{s}.ROH.{t:g}.bed','w') as f:
                for r in rr: f.write(f"{r['chrom']}\t{r['start0']}\t{r['end0']}\t{s}\n")
    tsv(out/'patient_ROH_summary.tsv',list(summ[0]),summ); tsv(out/'ROH_segments.tsv',['sample_id','threshold_het_per_Mb','chrom','start0','end0','callable_bp','het_snvs','span_bp','het_per_Mb'],segs)
    stat=[]
    for t in sorted(set(a.thresholds)):
        for k in ('callable_bp','eligible_window_callable_bp','n_ROH','n_ge5Mb','n_ge10Mb','ROH_span_bp','ROH_callable_bp','ROH_callable_fraction','ROH_callable_fraction_all_callable','ROH_span_fraction_autosome','longest_ROH_bp'):
            x=[r[k] for r in summ if r['threshold_het_per_Mb']==t and r[k] is not None]; stat.append(dict(threshold_het_per_Mb=t,metric=k,n=len(x),mean=mean(x) if x else None,median=median(x) if x else None,minimum=min(x) if x else None,maximum=max(x) if x else None,sd=stdev(x) if len(x)>1 else None))
    tsv(out/'cohort_statistics.tsv',list(stat[0]),stat)
    (out/'run_parameters.json').write_text(json.dumps({**vars(a),'samples':ids},default=str,indent=2));
    if not a.no_plots: plot(out,summ,segs,a.primary,sizes,a.dpi)
    print('Completed',out,flush=True)
if __name__=='__main__': main()
