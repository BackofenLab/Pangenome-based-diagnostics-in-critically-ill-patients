#!/usr/bin/env python3
import argparse, csv, gzip, os, re
from collections import defaultdict, Counter
from bisect import bisect_left, bisect_right

SVTYPES_DEFAULT = {'INS','DEL','DUP','INV'}

def opn(path, mode='rt'):
    return gzip.open(path, mode, encoding='utf-8', errors='replace') if path.endswith('.gz') else open(path, mode, encoding='utf-8', errors='replace')

def parse_info(s):
    d={}
    for x in s.split(';'):
        if not x: continue
        if '=' in x:
            k,v=x.split('=',1); d[k]=v
        else: d[x]=True
    return d

def fnum(v, default=None):
    if v is None or v in ('','.','NA','None'): return default
    try: return float(str(v).split(',')[0])
    except: return default

def fint(v, default=None):
    x=fnum(v,None)
    return default if x is None else int(x)

def load_alias(path):
    alias={}
    if not path: return alias
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'): continue
            p=line.strip().split()
            if len(p)<2: continue
            a,b=p[0],p[1]
            # Harmonize chromosome aliases to chr-prefixed names when available.
            if a.startswith('chr') and not b.startswith('chr'):
                alias[a]=a; alias[b]=a
            elif b.startswith('chr') and not a.startswith('chr'):
                alias[a]=b; alias[b]=b
            else:
                alias[a]=a; alias[b]=a
    return alias

def norm_chrom(c, alias):
    c=c.strip()
    return alias.get(c,c)

def parse_bkps_field(value):
    """Parse WAVE/SWave BKPS strings such as INS_96_chr1_3306_3306.

    Returns a dict with SVTYPE/SVLEN/CHROM/START/END, or None.  Chromosome
    names may themselves contain underscores, so coordinates are taken from
    the last two underscore-delimited fields.
    """
    if value in (None, '', '.', True):
        return None
    # Parse the first valid breakpoint token.
    for token in str(value).split(','):
        token = token.strip()
        if not token:
            continue
        parts = token.split('_')
        if len(parts) < 5:
            continue
        svtype = parts[0].upper()
        if svtype not in {'INS','DEL','DUP','INV'}:
            continue
        try:
            svlen = abs(int(round(float(parts[1]))))
            start = int(float(parts[-2]))
            end = int(float(parts[-1]))
        except Exception:
            continue
        chrom = '_'.join(parts[2:-2])
        return {'SVTYPE':svtype, 'SVLEN':svlen, 'CHROM':chrom,
                'START':start, 'END':end, 'RAW':token}
    return None


def normalize_type(t):
    if t is None or t is True:
        return ''
    x=str(t).strip().upper()
    aliases={
        'INSERTION':'INS','DELETION':'DEL','DUPLICATION':'DUP',
        'TANDEM_DUPLICATION':'DUP','INVERSION':'INV'
    }
    return aliases.get(x,x)

def indexed_value(raw, idx, n_alt):
    """Extract allele-indexed INFO values, including scalar annotations."""
    if raw is None or raw is True:
        return None
    vals=str(raw).split(',')
    if len(vals)==n_alt:
        return vals[idx]
    if len(vals)==1:
        return vals[0]
    if idx < len(vals):
        return vals[idx]
    return None

def infer_type(ref, alt):
    if not alt or alt in ('.','*'):
        return ''
    m=re.fullmatch(r'<([^>]+)>',alt)
    if m:
        return normalize_type(m.group(1))
    dna=set('ACGTNacgtn')
    if any(c not in dna for c in ref) or any(c not in dna for c in alt):
        return ''
    if len(alt)>len(ref): return 'INS'
    if len(ref)>len(alt): return 'DEL'
    return ''

def infer_length(ref, alt, svtype):
    if not alt or alt in ('.','*'):
        return None
    dna=set('ACGTNacgtn')
    if any(c not in dna for c in ref) or any(c not in dna for c in alt):
        return None
    if svtype=='INS': return max(0,len(alt)-len(ref))
    if svtype=='DEL': return max(0,len(ref)-len(alt))
    return abs(len(alt)-len(ref)) or None

def normalize_basic_chrom(c, alias):
    c=str(c).strip()
    if not c: return c
    if c in alias: return alias[c]
    if c=='chrMT': return 'chrM'
    if c=='MT': return 'chrM'
    if c.startswith('chr'): return c
    # Harmonize canonical chromosome names across input formats.
    if c in {str(i) for i in range(1,23)} | {'X','Y','M'}:
        return 'chr'+c
    return c

def vcf_to_events(args):
    """Normalize caller or HPRC WAVE VCFs into one-event-per-allele TSVs.

    mode=standard: SWave/Sniffles, prefers INFO/SVTYPE,SVLEN,END.
    mode=hprc: HPRC WAVE, prefers allele-wise INFO/TYPE and INFO/LEN and
               splits multiallelic rows in memory one ALT allele at a time.
    """
    alias=load_alias(args.alias_map)
    keep_types={normalize_type(x) for x in args.svtypes.split(',')} if args.svtypes else SVTYPES_DEFAULT
    out_fields=[
        'EVENT_KEY','DATASET','REFERENCE','CHROM','START','END','RECORD_INDEX',
        'VCF_ID','ALLELE_INDEX','SVTYPE','SVLEN','QUAL','FILTER','AC','AN','AF','NS',
        'SOURCE_FILE','SOURCE_CHROM','SOURCE_POS','PARSE_SOURCE','BKPS'
    ]
    stats=Counter(); contigs=Counter()
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    with open(args.output,'w',newline='',encoding='utf-8') as out:
        writer=csv.DictWriter(out,delimiter='\t',fieldnames=out_fields,lineterminator='\n')
        writer.writeheader()
        with opn(args.vcf,'rt') as fh:
            record_index=0
            for line in fh:
                if line.startswith('#') or not line.strip(): continue
                record_index+=1; stats['VCF_RECORDS']+=1
                f=line.rstrip('\n\r').split('\t')
                if len(f)<8:
                    stats['SKIP_MALFORMED']+=1; continue
                chrom_raw,pos_raw,vid,ref,alt_raw,qual,flt,infos=f[:8]
                pos=fint(pos_raw)
                if pos is None:
                    stats['SKIP_MALFORMED']+=1; continue
                info=parse_info(infos)
                alts=alt_raw.split(',') if alt_raw else ['.']
                stats['INPUT_ALT_ALLELES']+=len(alts)
                chrom=normalize_basic_chrom(chrom_raw,alias)

                for ai,alt in enumerate(alts):
                    bkps=parse_bkps_field(indexed_value(info.get('BKPS'),ai,len(alts)))
                    parse_source=''
                    if args.mode=='hprc':
                        svtype=normalize_type(indexed_value(info.get('TYPE'),ai,len(alts)))
                        if svtype: parse_source='HPRC_TYPE_LEN'
                        if not svtype:
                            svtype=normalize_type(indexed_value(info.get('SVTYPE'),ai,len(alts)))
                            if svtype: parse_source='INFO'
                        svlen=fint(indexed_value(info.get('LEN'),ai,len(alts)))
                        if svlen is None:
                            svlen=fint(indexed_value(info.get('SVLEN'),ai,len(alts)))
                    else:
                        svtype=normalize_type(indexed_value(info.get('SVTYPE'),ai,len(alts)))
                        if svtype: parse_source='INFO'
                        svlen=fint(indexed_value(info.get('SVLEN'),ai,len(alts)))

                    if not svtype and bkps:
                        svtype=bkps['SVTYPE']; parse_source='BKPS'
                    if not svtype:
                        svtype=infer_type(ref,alt)
                        if svtype: parse_source='ALT'
                    if svtype not in keep_types:
                        stats['SKIP_SVTYPE_'+(svtype or 'UNKNOWN')]+=1; continue

                    if svlen is not None: svlen=abs(svlen)
                    if (svlen is None or svlen==0) and bkps:
                        svlen=bkps['SVLEN']
                    if svlen is None or svlen==0:
                        svlen=infer_length(ref,alt,svtype)

                    explicit_end=fint(indexed_value(info.get('END'),ai,len(alts)))
                    start=pos
                    end=explicit_end
                    if bkps:
                        stats['ALLELES_WITH_BKPS']+=1
                        if end is None: end=bkps['END']
                    if svtype=='INS':
                        if end is None: end=start
                    elif end is None and svlen is not None:
                        end=start+max(1,int(abs(svlen)))-1

                    if start is None or end is None or svlen is None:
                        stats['SKIP_MALFORMED_EVENT']+=1; continue
                    if abs(svlen)<args.min_size:
                        stats['SKIP_SMALL']+=1; continue

                    if args.mode=='hprc':
                        key=f'H{record_index:09d}:A{ai+1}'
                    else:
                        key=f'{args.dataset}:{record_index:09d}:A{ai+1}'
                    nchrom=normalize_basic_chrom(chrom,alias)
                    contigs[nchrom]+=1
                    writer.writerow({
                        'EVENT_KEY':key,'DATASET':args.dataset,'REFERENCE':args.reference,
                        'CHROM':nchrom,'START':start,'END':end,'RECORD_INDEX':record_index,
                        'VCF_ID':vid,'ALLELE_INDEX':ai+1,'SVTYPE':svtype,'SVLEN':int(round(abs(svlen))),
                        'QUAL':qual,'FILTER':flt,
                        'AC':indexed_value(info.get('AC'),ai,len(alts)) or '',
                        'AN':indexed_value(info.get('AN'),ai,len(alts)) or '',
                        'AF':indexed_value(info.get('AF'),ai,len(alts)) or '',
                        'NS':indexed_value(info.get('NS'),ai,len(alts)) or '',
                        'SOURCE_FILE':os.path.basename(args.vcf),'SOURCE_CHROM':chrom_raw,'SOURCE_POS':pos_raw,
                        'PARSE_SOURCE':parse_source or 'UNKNOWN','BKPS':indexed_value(info.get('BKPS'),ai,len(alts)) or ''
                    })
                    stats['EVENTS_WRITTEN']+=1
                    stats['PARSED_FROM_'+(parse_source or 'UNKNOWN')]+=1
    with open(args.output+'.stats.tsv','w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n'); w.writerow(['METRIC','COUNT'])
        for k,v in sorted(stats.items()): w.writerow([k,v])
    with open(args.output+'.contigs.tsv','w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n'); w.writerow(['CHROM','EVENTS'])
        for k,v in sorted(contigs.items()): w.writerow([k,v])
    print(f"{args.dataset}: wrote {stats.get('EVENTS_WRITTEN',0):,} events -> {os.path.basename(args.output)}")
    print(f"  mode={args.mode} HPRC_TYPE_LEN={stats.get('PARSED_FROM_HPRC_TYPE_LEN',0):,} INFO={stats.get('PARSED_FROM_INFO',0):,} BKPS={stats.get('PARSED_FROM_BKPS',0):,} ALT={stats.get('PARSED_FROM_ALT',0):,}")

def events_to_bed(args):
    rows=list(csv.DictReader(open(args.events,encoding='utf-8'),delimiter='\t'))
    with open(args.bed,'w',encoding='utf-8') as bed:
        for r in rows:
            chrom=r['CHROM']; s=int(r['START']); e=int(r['END']); t=r['SVTYPE']; ev=r['EVENT_KEY']
            if s>0: bed.write(f"{chrom}\t{s-1}\t{s}\t{ev}|S\n")
            if t!='INS' and e>0: bed.write(f"{chrom}\t{e-1}\t{e}\t{ev}|E\n")
    print(f"Wrote liftover BED: {os.path.basename(args.bed)}")

def reconstruct_lift(args):
    alias=load_alias(args.alias_map)
    mapped=defaultdict(dict)
    with open(args.mapped_bed,encoding='utf-8') as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'): continue
            p=line.rstrip('\n').split('\t')
            if len(p)<4 or '|' not in p[3]: continue
            ev,which=p[3].rsplit('|',1)
            mapped[ev][which]=(norm_chrom(p[0],alias),int(p[1])+1)
    rows=list(csv.DictReader(open(args.events,encoding='utf-8'),delimiter='\t'))
    fields=list(rows[0].keys())+['LIFT_STATUS','SOURCE_START','SOURCE_END'] if rows else []
    good=[]; bad=[]; reasons=Counter()
    for r in rows:
        ev=r['EVENT_KEY']; t=r['SVTYPE']; m=mapped.get(ev,{})
        rr=dict(r); rr['SOURCE_START']=r['START']; rr['SOURCE_END']=r['END']
        reason=None
        if 'S' not in m: reason='START_UNMAPPED'
        elif t!='INS' and 'E' not in m: reason='END_UNMAPPED'
        elif t!='INS' and m['S'][0]!=m['E'][0]: reason='BREAKPOINTS_DIFFERENT_TARGET_CHROMS'
        if reason:
            rr['LIFT_STATUS']=reason; bad.append(rr); reasons[reason]+=1; continue
        if t=='INS':
            c,p=m['S']; rr['CHROM']=c; rr['START']=p; rr['END']=p
        else:
            c1,p1=m['S']; c2,p2=m['E']; rr['CHROM']=c1; rr['START']=min(p1,p2); rr['END']=max(p1,p2)
        rr['REFERENCE']='CHM13'; rr['LIFT_STATUS']='LIFTED'; good.append(rr)
    for path,data in [(args.output,good),(args.failed,bad)]:
        with open(path,'w',newline='',encoding='utf-8') as fh:
            w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n'); w.writeheader(); w.writerows(data)
    with open(args.stats,'w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n'); w.writerow(['METRIC','COUNT']);
        w.writerow(['INPUT',len(rows)]); w.writerow(['LIFTED',len(good)]); w.writerow(['NON_LIFTABLE',len(bad)])
        for k,v in sorted(reasons.items()): w.writerow([k,v])
    print(f"lifted {len(good):,}/{len(rows):,}; failed {len(bad):,}")

def read_events(path,label=None):
    out=[]
    with open(path,encoding='utf-8') as fh:
        r=csv.DictReader(fh,delimiter='\t')
        for i,row in enumerate(r,1):
            try:
                x={
                    'NODE': f"{label or row.get('DATASET','D')}::{row.get('EVENT_KEY',i)}",
                    'DATASET': label or row.get('DATASET','D'),
                    'SOURCE_EVENT_KEY': row.get('EVENT_KEY',str(i)),
                    'REFERENCE':row.get('REFERENCE',''),
                    'CHROM':row['CHROM'],'START':int(float(row['START'])),'END':int(float(row['END'])),
                    'SVTYPE':row['SVTYPE'].upper(),'SVLEN':abs(float(row['SVLEN'])),
                    'VCF_ID':row.get('VCF_ID',''),'AC':row.get('AC',''),'AF':row.get('AF',''),
                }
            except Exception: continue
            if x['SVLEN']<=0: continue
            out.append(x)
    return out

def size_ratio(a,b): return min(abs(a),abs(b))/max(abs(a),abs(b)) if a and b else 0.0

def recip_overlap(a,b):
    s1,e1=sorted((a['START'],a['END'])); s2,e2=sorted((b['START'],b['END']))
    l1=max(1,e1-s1+1); l2=max(1,e2-s2+1); ov=max(0,min(e1,e2)-max(s1,s2)+1)
    return min(ov/l1,ov/l2) if ov>0 else 0.0

def compare(args):
    specs=[]
    for s in args.set:
        if '=' not in s: raise SystemExit('--set must be LABEL=events.tsv')
        label,path=s.split('=',1); specs.append((label,path))
    datasets=[x[0] for x in specs]
    groups={d:read_events(p,d) for d,p in specs}
    all_events=sum(groups.values(),[])
    def type_match(t1,t2):
        if t1==t2: return True,'EXACT_TYPE',1.0
        if args.allow_dup_ins and {t1,t2}=={'INS','DUP'}: return True,'DUP_INS_EQUIVALENT',0.95
        return False,'TYPE_MISMATCH',0.0
    # Apply type, size, breakpoint and interval-overlap eligibility criteria.
    def metrics(x,y):
        ok,basis,ts=type_match(x['SVTYPE'],y['SVTYPE'])
        if not ok: return None
        sr=size_ratio(x['SVLEN'],y['SVLEN'])
        if sr<args.pctsize: return None
        sd=abs(x['START']-y['START']); ed=abs(x['END']-y['END'])
        insertion_like=(x['SVTYPE']=='INS' or y['SVTYPE']=='INS' or (args.allow_dup_ins and {x['SVTYPE'],y['SVTYPE']}=={'INS','DUP'}))
        ro=recip_overlap(x,y); bp=sd if insertion_like else max(sd,ed)
        if not insertion_like and ro<args.min_ro: return None
        if bp>args.refdist: return None
        bps=max(0.0,1.0-bp/args.refdist) if args.refdist else 1.0
        score=.50*bps+.35*sr+.15*ts
        return {'NODE1':x['NODE'],'NODE2':y['NODE'],'DATASET1':x['DATASET'],'DATASET2':y['DATASET'],
                'BREAKPOINT_DISTANCE_BP':bp,'START_DISTANCE_BP':sd,'END_DISTANCE_BP':ed,'SIZE_RATIO':sr,
                'RECIPROCAL_OVERLAP':ro,'MATCH_BASIS':basis,'MATCH_SCORE':score}
    def index(ev):
        d=defaultdict(list); starts={}
        for x in ev:d[x['CHROM']].append((x['START'],x))
        for c in d:d[c].sort(key=lambda z:z[0]);starts[c]=[z[0] for z in d[c]]
        return d,starts
    def edges_between(left,right):
        ridx,rstarts=index(right); ee=[]
        for x in left:
            if x['CHROM'] not in ridx: continue
            ss=rstarts[x['CHROM']]; lo=bisect_left(ss,x['START']-args.refdist); hi=bisect_right(ss,x['START']+args.refdist)
            for _,y in ridx[x['CHROM']][lo:hi]:
                m=metrics(x,y)
                if m: ee.append(m)
        return ee
    edges=[]
    for i,d1 in enumerate(datasets):
        for d2 in datasets[i+1:]: edges.extend(edges_between(groups[d1],groups[d2]))
    os.makedirs(args.outdir,exist_ok=True)
    ef=['NODE1','NODE2','DATASET1','DATASET2','BREAKPOINT_DISTANCE_BP','START_DISTANCE_BP','END_DISTANCE_BP','SIZE_RATIO','RECIPROCAL_OVERLAP','MATCH_BASIS','MATCH_SCORE']
    def write_edges(path,arr):
        with open(path,'w',newline='',encoding='utf-8') as fh:
            w=csv.DictWriter(fh,delimiter='\t',fieldnames=ef,lineterminator='\n'); w.writeheader()
            for e in arr:
                q=dict(e); q['SIZE_RATIO']=f"{e['SIZE_RATIO']:.6f}";q['RECIPROCAL_OVERLAP']=f"{e['RECIPROCAL_OVERLAP']:.6f}";q['MATCH_SCORE']=f"{e['MATCH_SCORE']:.6f}";w.writerow(q)
    # Rank candidate edges by similarity and deterministic tie-breakers.
    sedges=sorted(edges,key=lambda z:(-z['MATCH_SCORE'],z['BREAKPOINT_DISTANCE_BP'],-z['SIZE_RATIO'],z['NODE1'],z['NODE2']))
    write_edges(os.path.join(args.outdir,'acceptable_pair_edges.tsv'),sedges)
    parent={x['NODE']:x['NODE'] for x in all_events}; mem={x['NODE']:{x['DATASET']} for x in all_events}
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    # Constrain each cluster to at most one event per dataset.
    def union(a,b):
        ra,rb=find(a),find(b)
        if ra==rb or mem[ra]&mem[rb]: return False
        if (len(mem[ra]),ra)<(len(mem[rb]),rb): ra,rb=rb,ra
        parent[rb]=ra;mem[ra]|=mem[rb];del mem[rb];return True
    selected=[]
    for e in sedges:
        if union(e['NODE1'],e['NODE2']): selected.append(e)
    write_edges(os.path.join(args.outdir,'selected_pair_edges.tsv'),selected)
    comps=defaultdict(list)
    for x in all_events: comps[find(x['NODE'])].append(x)
    def sizebin(v):
        v=abs(float(v));
        return '50-99' if v<100 else '100-499' if v<500 else '500-999' if v<1000 else '1k-4.9k' if v<5000 else '5k-9.9k' if v<10000 else '10k-49.9k' if v<50000 else '>=50k'
    def rep(ms):
        return sorted(ms,key=lambda x:(x['CHROM'],x['START'],x['DATASET'],x['NODE']))[0]
    comps_sorted=sorted(comps.values(),key=lambda m:(rep(m)['CHROM'],rep(m)['START']))
    cluster_rows=[];event_rows=[]
    for i,ms in enumerate(comps_sorted,1):
        cid=f'C{i:09d}'; ds={x['DATASET'] for x in ms}; r=rep(ms); by={x['DATASET']:x for x in ms}; cat='+'.join([d for d in datasets if d in ds])
        row={'CLUSTER_ID':cid,'MEMBERSHIP':cat,'N_DATASETS':len(ds),'CHROM':r['CHROM'],'START':r['START'],'END':r['END'],'SVTYPE':r['SVTYPE'],'SVLEN':int(round(r['SVLEN'])),'SIZE_BIN':sizebin(r['SVLEN'])}
        for d in datasets:
            row[d+'_PRESENT']=int(d in ds); row[d+'_EVENT_KEY']=by.get(d,{}).get('SOURCE_EVENT_KEY',''); row[d+'_START']=by.get(d,{}).get('START','')
        cluster_rows.append(row)
        for x in ms:
            event_rows.append({'CLUSTER_ID':cid,'MEMBERSHIP':cat,'DATASET':x['DATASET'],'REFERENCE':x['REFERENCE'],'SOURCE_EVENT_KEY':x['SOURCE_EVENT_KEY'],'CHROM':x['CHROM'],'START':x['START'],'END':x['END'],'SVTYPE':x['SVTYPE'],'SVLEN':int(round(x['SVLEN'])),'VCF_ID':x['VCF_ID'],'AC':x['AC'],'AF':x['AF']})
    cf=['CLUSTER_ID','MEMBERSHIP','N_DATASETS','CHROM','START','END','SVTYPE','SVLEN','SIZE_BIN']+sum(([d+'_PRESENT',d+'_EVENT_KEY',d+'_START'] for d in datasets),[])
    with open(os.path.join(args.outdir,'clusters.tsv'),'w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=cf,lineterminator='\n');w.writeheader();w.writerows(cluster_rows)
    efields=['CLUSTER_ID','MEMBERSHIP','DATASET','REFERENCE','SOURCE_EVENT_KEY','CHROM','START','END','SVTYPE','SVLEN','VCF_ID','AC','AF']
    with open(os.path.join(args.outdir,'events.tsv'),'w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=efields,lineterminator='\n');w.writeheader();w.writerows(event_rows)
    counts=Counter(r['MEMBERSHIP'] for r in cluster_rows); unionn=len(cluster_rows)
    with open(os.path.join(args.outdir,'summary.membership.tsv'),'w',newline='',encoding='utf-8') as fh:
        fields=['MEMBERSHIP','COUNT','PCT_OF_UNION']+datasets
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader()
        for m,c in sorted(counts.items(),key=lambda kv:(-kv[1],kv[0])):
            ds=set(m.split('+')); rr={'MEMBERSHIP':m,'COUNT':c,'PCT_OF_UNION':f'{100*c/unionn if unionn else 0:.6f}'}; rr.update({d:int(d in ds) for d in datasets});w.writerow(rr)
    with open(os.path.join(args.outdir,'summary.dataset.tsv'),'w',newline='',encoding='utf-8') as fh:
        fields=['DATASET','TOTAL_EVENTS','UNIQUE_EVENTS','SHARED_ANY_EVENTS','UNIQUE_PCT','SHARED_ANY_PCT']
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader()
        for d in datasets:
            total=sum(1 for r in cluster_rows if r[d+'_PRESENT']); unique=sum(1 for r in cluster_rows if r[d+'_PRESENT'] and r['N_DATASETS']==1); shared=total-unique
            w.writerow({'DATASET':d,'TOTAL_EVENTS':total,'UNIQUE_EVENTS':unique,'SHARED_ANY_EVENTS':shared,'UNIQUE_PCT':f'{100*unique/total if total else 0:.6f}','SHARED_ANY_PCT':f'{100*shared/total if total else 0:.6f}'})
    pair=[]
    for i,d1 in enumerate(datasets):
        s1=sum(1 for r in cluster_rows if r[d1+'_PRESENT'])
        for d2 in datasets[i+1:]:
            s2=sum(1 for r in cluster_rows if r[d2+'_PRESENT']); inter=sum(1 for r in cluster_rows if r[d1+'_PRESENT'] and r[d2+'_PRESENT']); uni=s1+s2-inter
            pair.append({'DATASET1':d1,'DATASET2':d2,'SET1_TOTAL':s1,'SET2_TOTAL':s2,'INTERSECTION':inter,'UNION':uni,'JACCARD':f'{inter/uni if uni else 0:.8f}','DICE':f'{2*inter/(s1+s2) if s1+s2 else 0:.8f}'})
    with open(os.path.join(args.outdir,'summary.pairwise.tsv'),'w',newline='',encoding='utf-8') as fh:
        fields=['DATASET1','DATASET2','SET1_TOTAL','SET2_TOTAL','INTERSECTION','UNION','JACCARD','DICE']; w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(pair)
    def dim(field,outfile):
        dd=defaultdict(Counter)
        for r in cluster_rows: dd[r[field]][r['MEMBERSHIP']]+=1
        with open(os.path.join(args.outdir,outfile),'w',newline='',encoding='utf-8') as fh:
            w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow([field,'MEMBERSHIP','COUNT','PCT_WITHIN_BIN'])
            for k in sorted(dd):
                den=sum(dd[k].values())
                for m,c in sorted(dd[k].items()): w.writerow([k,m,c,f'{100*c/den if den else 0:.6f}'])
    dim('CHROM','summary.chromosome.tsv');dim('SVTYPE','summary.svtype.tsv');dim('SIZE_BIN','summary.sizebin.tsv')
    # Generate symmetric pairwise concordance matrices.
    for metric in ('JACCARD','DICE','INTERSECTION'):
        mat={d:{e:(1.0 if metric in ('JACCARD','DICE') and d==e else 0) for e in datasets} for d in datasets}
        if metric=='INTERSECTION':
            for d in datasets: mat[d][d]=sum(1 for r in cluster_rows if r[d+'_PRESENT'])
        for r in pair:
            val=float(r[metric]) if metric!='INTERSECTION' else int(r[metric]);mat[r['DATASET1']][r['DATASET2']]=val;mat[r['DATASET2']][r['DATASET1']]=val
        with open(os.path.join(args.outdir,f'plot.heatmap.{metric.lower()}.tsv'),'w',newline='',encoding='utf-8') as fh:
            w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow(['DATASET']+datasets)
            for d in datasets:w.writerow([d]+[mat[d][e] for e in datasets])
    # Encode cluster membership as binary dataset indicators.
    with open(os.path.join(args.outdir,'plot.upset_membership.tsv'),'w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow(datasets+['COUNT','MEMBERSHIP'])
        for m,c in sorted(counts.items(),key=lambda kv:(-kv[1],kv[0])):
            ds=set(m.split('+'));w.writerow([int(d in ds) for d in datasets]+[c,m])
    with open(os.path.join(args.outdir,'SUMMARY.txt'),'w',encoding='utf-8') as fh:
        fh.write('SV comparison\n=============\n'); fh.write('\n'.join(f'{d}: {len(groups[d])}' for d in datasets)); fh.write(f'\nUnion clusters: {unionn}\n')
        for m,c in sorted(counts.items(),key=lambda kv:(-kv[1],kv[0])): fh.write(f'{m}: {c}\n')
    print(f"Comparison {os.path.basename(args.outdir)}: {unionn:,} clusters, {len(edges):,} acceptable edges")

def pairwise_classify(args):
    """Classify cohort and HPRC alleles by greedy one-to-one matching."""
    def load_rows(path):
        rows=[]
        with open(path,encoding='utf-8',newline='') as fh:
            for r in csv.DictReader(fh,delimiter='\t'):
                try:
                    q=dict(r)
                    q['START']=int(float(r['START'])); q['END']=int(float(r['END']))
                    q['SVLEN']=abs(float(r['SVLEN']))
                    rows.append(q)
                except Exception:
                    continue
        return rows
    caller=load_rows(args.caller_events); hprc=load_rows(args.hprc_events)
    os.makedirs(args.outdir,exist_ok=True)
    def type_compat(a,b):
        a=a.upper(); b=b.upper()
        if a==b: return True,'EXACT_TYPE',1.0
        if args.allow_dup_ins and {a,b}=={'INS','DUP'}: return True,'DUP_INS_EQUIVALENT',0.90
        return False,'TYPE_MISMATCH',0.0
    def ro(x,y):
        s1,e1=sorted((x['START'],x['END'])); s2,e2=sorted((y['START'],y['END']))
        l1=max(1,e1-s1+1); l2=max(1,e2-s2+1); ov=max(0,min(e1,e2)-max(s1,s2)+1)
        return min(ov/l1,ov/l2) if ov>0 else 0.0
    hg=defaultdict(list)
    for h in hprc: hg[h['CHROM']].append(h)
    for c in hg: hg[c].sort(key=lambda x:(x['START'],x['END'],x['EVENT_KEY']))
    hstarts={c:[x['START'] for x in rows] for c,rows in hg.items()}
    pairs=[]
    for c in caller:
        chrom=c['CHROM']
        if chrom not in hg: continue
        ss=hstarts[chrom]; lo=bisect_left(ss,c['START']-args.refdist); hi=bisect_right(ss,c['START']+args.refdist)
        for h in hg[chrom][lo:hi]:
            ok,basis,ts=type_compat(c['SVTYPE'],h['SVTYPE'])
            if not ok: continue
            sr=size_ratio(c['SVLEN'],h['SVLEN'])
            if sr<args.pctsize: continue
            sd=abs(c['START']-h['START']); ed=abs(c['END']-h['END'])
            insertion_like=(c['SVTYPE']=='INS' or h['SVTYPE']=='INS' or (args.allow_dup_ins and {c['SVTYPE'],h['SVTYPE']}=={'INS','DUP'}))
            rr=ro(c,h); bp=sd if insertion_like else max(sd,ed)
            if not insertion_like and rr<args.min_ro: continue
            if bp>args.refdist: continue
            bps=max(0.0,1.0-bp/args.refdist) if args.refdist else (1.0 if bp==0 else 0.0)
            score=.50*bps+.35*sr+.15*ts
            pairs.append({'REFERENCE':args.reference,'CALLER':args.caller_name,
                'CALLER_EVENT_KEY':c['EVENT_KEY'],'CALLER_ID':c.get('VCF_ID',''),'CALLER_CHROM':c['CHROM'],'CALLER_START':c['START'],'CALLER_END':c['END'],'CALLER_SVTYPE':c['SVTYPE'],'CALLER_SVLEN':int(round(c['SVLEN'])),'CALLER_AC':c.get('AC',''),'CALLER_AF':c.get('AF',''),
                'HPRC_EVENT_KEY':h['EVENT_KEY'],'HPRC_ID':h.get('VCF_ID',''),'HPRC_ALLELE_INDEX':h.get('ALLELE_INDEX',''),'HPRC_CHROM':h['CHROM'],'HPRC_START':h['START'],'HPRC_END':h['END'],'HPRC_SVTYPE':h['SVTYPE'],'HPRC_SVLEN':int(round(h['SVLEN'])),'HPRC_AC':h.get('AC',''),'HPRC_AF':h.get('AF',''),
                'START_DISTANCE_BP':sd,'END_DISTANCE_BP':ed,'BREAKPOINT_DISTANCE_BP':bp,'SIZE_RATIO':sr,'RECIPROCAL_OVERLAP':rr,'MATCH_BASIS':basis,'MATCH_SCORE':score})
    pairs.sort(key=lambda p:(-p['MATCH_SCORE'],p['BREAKPOINT_DISTANCE_BP'],-p['SIZE_RATIO'],p['CALLER_EVENT_KEY'],p['HPRC_EVENT_KEY']))
    # Select non-redundant caller–HPRC pairs in descending score order.
    used_c=set();used_h=set();selected=[]
    for q in pairs:
        if q['CALLER_EVENT_KEY'] in used_c or q['HPRC_EVENT_KEY'] in used_h: continue
        used_c.add(q['CALLER_EVENT_KEY']);used_h.add(q['HPRC_EVENT_KEY']);selected.append(q)
    fields=['REFERENCE','CALLER','CALLER_EVENT_KEY','CALLER_ID','CALLER_CHROM','CALLER_START','CALLER_END','CALLER_SVTYPE','CALLER_SVLEN','CALLER_AC','CALLER_AF','HPRC_EVENT_KEY','HPRC_ID','HPRC_ALLELE_INDEX','HPRC_CHROM','HPRC_START','HPRC_END','HPRC_SVTYPE','HPRC_SVLEN','HPRC_AC','HPRC_AF','START_DISTANCE_BP','END_DISTANCE_BP','BREAKPOINT_DISTANCE_BP','SIZE_RATIO','RECIPROCAL_OVERLAP','MATCH_BASIS','MATCH_SCORE']
    def write_pairs(path,rows,gz=False):
        opener=(lambda p: gzip.open(p,'wt',encoding='utf-8')) if gz else (lambda p: open(p,'w',encoding='utf-8',newline=''))
        with opener(path) as fh:
            w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader()
            for p in rows:
                q=dict(p);q['SIZE_RATIO']=f"{p['SIZE_RATIO']:.6f}";q['RECIPROCAL_OVERLAP']=f"{p['RECIPROCAL_OVERLAP']:.6f}";q['MATCH_SCORE']=f"{p['MATCH_SCORE']:.6f}";w.writerow(q)
    write_pairs(os.path.join(args.outdir,'overlap.all.tsv.gz'),pairs,True)
    write_pairs(os.path.join(args.outdir,'overlap.one_to_one.tsv'),selected,False)
    matched_c={x['CALLER_EVENT_KEY'] for x in selected};matched_h={x['HPRC_EVENT_KEY'] for x in selected}
    class_fields=['REFERENCE','DATASET','CATEGORY','CHROM','START','END','EVENT_KEY','RECORD_INDEX','VCF_ID','ALLELE_INDEX','SVTYPE','SVLEN','QUAL','FILTER','AC','AN','AF','NS']
    def cr(dataset,matched,r):
        return {'REFERENCE':args.reference,'DATASET':dataset,'CATEGORY':'SHARED' if r['EVENT_KEY'] in matched else 'UNIQUE','CHROM':r['CHROM'],'START':r['START'],'END':r['END'],'EVENT_KEY':r['EVENT_KEY'],'RECORD_INDEX':r.get('RECORD_INDEX',''),'VCF_ID':r.get('VCF_ID',''),'ALLELE_INDEX':r.get('ALLELE_INDEX',''),'SVTYPE':r['SVTYPE'],'SVLEN':int(round(r['SVLEN'])),'QUAL':r.get('QUAL',''),'FILTER':r.get('FILTER',''),'AC':r.get('AC',''),'AN':r.get('AN',''),'AF':r.get('AF',''),'NS':r.get('NS','')}
    cclass=[cr(args.caller_name,matched_c,r) for r in caller]; hclass=[cr('HPRC',matched_h,r) for r in hprc]
    for fn,rows in [('caller.classification.tsv',cclass),('hprc.classification.tsv',hclass)]:
        with open(os.path.join(args.outdir,fn),'w',newline='',encoding='utf-8') as fh:
            w=csv.DictWriter(fh,delimiter='\t',fieldnames=class_fields,lineterminator='\n');w.writeheader();w.writerows(rows)
    nc=len(caller);nh=len(hprc);ns=len(selected);cu=nc-ns;hu=nh-ns;uni=nc+nh-ns
    jac=ns/uni if uni else 0; dice=2*ns/(nc+nh) if nc+nh else 0
    summary={'REFERENCE':args.reference,'CALLER':args.caller_name,'CALLER_ANALYZED_EVENTS':nc,'HPRC_ANALYZED_ALLELES':nh,'SHARED_ONE_TO_ONE':ns,'CALLER_UNIQUE':cu,'HPRC_UNIQUE':hu,'CALLER_SHARED_PCT':100*ns/nc if nc else 0,'HPRC_SHARED_PCT':100*ns/nh if nh else 0,'JACCARD':jac,'DICE':dice,'ALL_ACCEPTABLE_PAIRINGS':len(pairs)}
    with open(os.path.join(args.outdir,'reference.summary.tsv'),'w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=list(summary),lineterminator='\n');w.writeheader();w.writerow({k:(f'{v:.6f}' if isinstance(v,float) else v) for k,v in summary.items()})
    # Summarize classification by SV type, size and chromosome.
    long=[]; svrows=[]; sizerows=[]; chromrows=[]
    def sb(n):
        n=float(n)
        return '50-99' if n<100 else '100-499' if n<500 else '500-999' if n<1000 else '1k-4.9k' if n<5000 else '5k-9.9k' if n<10000 else '10k-49.9k' if n<50000 else '>=50k'
    for dataset,rows in [(args.caller_name,cclass),('HPRC',hclass)]:
        total=len(rows)
        for cat in ('ALL','SHARED','UNIQUE'):
            sub=rows if cat=='ALL' else [r for r in rows if r['CATEGORY']==cat]
            long.append({'REFERENCE':args.reference,'DATASET':dataset,'CATEGORY':cat,'COUNT':len(sub),'PCT_OF_DATASET':f'{100*len(sub)/total if total else 0:.6f}'})
            den=len(sub)
            for typ,n in sorted(Counter(r['SVTYPE'] for r in sub).items()): svrows.append({'REFERENCE':args.reference,'DATASET':dataset,'CATEGORY':cat,'SVTYPE':typ,'COUNT':n,'PCT_WITHIN_CATEGORY':f'{100*n/den if den else 0:.6f}'})
            for b,n in sorted(Counter(sb(r['SVLEN']) for r in sub).items()): sizerows.append({'REFERENCE':args.reference,'DATASET':dataset,'CATEGORY':cat,'SIZE_BIN':b,'COUNT':n,'PCT_WITHIN_CATEGORY':f'{100*n/den if den else 0:.6f}'})
            for ch,n in sorted(Counter(r['CHROM'] for r in sub).items()): chromrows.append({'REFERENCE':args.reference,'DATASET':dataset,'CATEGORY':cat,'CHROM':ch,'COUNT':n,'PCT_WITHIN_CATEGORY':f'{100*n/den if den else 0:.6f}'})
    for fn,fields0,rows in [
        ('summary.categories.long.tsv',['REFERENCE','DATASET','CATEGORY','COUNT','PCT_OF_DATASET'],long),
        ('summary.svtype.tsv',['REFERENCE','DATASET','CATEGORY','SVTYPE','COUNT','PCT_WITHIN_CATEGORY'],svrows),
        ('summary.sizebin.tsv',['REFERENCE','DATASET','CATEGORY','SIZE_BIN','COUNT','PCT_WITHIN_CATEGORY'],sizerows),
        ('summary.chromosome.tsv',['REFERENCE','DATASET','CATEGORY','CHROM','COUNT','PCT_WITHIN_CATEGORY'],chromrows)]:
        with open(os.path.join(args.outdir,fn),'w',newline='',encoding='utf-8') as fh:
            w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields0,lineterminator='\n');w.writeheader();w.writerows(rows)
    print(f"[{args.caller_name} {args.reference}] caller={nc:,} HPRC={nh:,} shared={ns:,} Jaccard={jac:.4f}")

def collapse(args):
    # Represent each multi-dataset cluster once per caller or catalogue group.
    clusters=list(csv.DictReader(open(args.clusters,encoding='utf-8'),delimiter='\t'))
    groups=[]
    for g in args.group:
        name,members=g.split('=',1); groups.append((name,members.split(',')))
    out=[]
    for i,r in enumerate(clusters,1):
        for name,members in groups:
            present=[m for m in members if r.get(m+'_PRESENT','0')=='1']
            if present:
                out.append({'EVENT_KEY':f'{name}:{r["CLUSTER_ID"]}','DATASET':name,'REFERENCE':'CHM13','CHROM':r['CHROM'],'START':r['START'],'END':r['END'],'SVTYPE':r['SVTYPE'],'SVLEN':r['SVLEN'],'VCF_ID':r['CLUSTER_ID'],'AC':'','AF':'','NS':'','FILTER':'','SOURCE_FILE':os.path.basename(args.clusters),'SOURCE_CHROM':r['CHROM'],'SOURCE_POS':r['START']})
    fields=['EVENT_KEY','DATASET','REFERENCE','CHROM','START','END','SVTYPE','SVLEN','VCF_ID','AC','AF','NS','FILTER','SOURCE_FILE','SOURCE_CHROM','SOURCE_POS']
    with open(args.output,'w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(out)
    print(f'Collapsed events written: {len(out):,}')

def main():
    ap=argparse.ArgumentParser(); sub=ap.add_subparsers(dest='cmd',required=True)
    p=sub.add_parser('vcf-to-events');p.add_argument('--vcf',required=True);p.add_argument('--dataset',required=True);p.add_argument('--reference',required=True);p.add_argument('--output',required=True);p.add_argument('--alias-map');p.add_argument('--min-size',type=int,default=50);p.add_argument('--svtypes',default='INS,DEL,DUP,INV');p.add_argument('--mode',choices=['standard','hprc'],default='standard');p.set_defaults(func=vcf_to_events)
    p=sub.add_parser('events-to-bed');p.add_argument('--events',required=True);p.add_argument('--bed',required=True);p.set_defaults(func=events_to_bed)
    p=sub.add_parser('reconstruct-lift');p.add_argument('--events',required=True);p.add_argument('--mapped-bed',required=True);p.add_argument('--output',required=True);p.add_argument('--failed',required=True);p.add_argument('--stats',required=True);p.add_argument('--alias-map');p.set_defaults(func=reconstruct_lift)
    p=sub.add_parser('compare');p.add_argument('--set',action='append',required=True);p.add_argument('--outdir',required=True);p.add_argument('--refdist',type=int,default=500);p.add_argument('--pctsize',type=float,default=.70);p.add_argument('--min-ro',type=float,default=.50);p.add_argument('--allow-dup-ins',type=int,default=1);p.set_defaults(func=compare)
    p=sub.add_parser('pairwise-classify');p.add_argument('--caller-events',required=True);p.add_argument('--hprc-events',required=True);p.add_argument('--caller-name',required=True);p.add_argument('--reference',required=True);p.add_argument('--outdir',required=True);p.add_argument('--refdist',type=int,default=500);p.add_argument('--pctsize',type=float,default=.70);p.add_argument('--min-ro',type=float,default=.50);p.add_argument('--allow-dup-ins',type=int,default=1);p.set_defaults(func=pairwise_classify)
    p=sub.add_parser('collapse');p.add_argument('--clusters',required=True);p.add_argument('--group',action='append',required=True);p.add_argument('--output',required=True);p.set_defaults(func=collapse)
    args=ap.parse_args(); args.func(args)
if __name__=='__main__': main()
