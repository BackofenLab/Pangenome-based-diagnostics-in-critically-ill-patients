#!/usr/bin/env python3
"""Build a provenance-preserving non-HGMD gene/phenotype catalogue and map gene bodies.
Standard library only. Coordinates: BED 0-based half-open; source GTF/GFF 1-based inclusive.
No ROH intersection or clinical classification is performed.
"""
import argparse, csv, gzip, hashlib, json, re, sys
csv.field_size_limit(64 * 1024 * 1024)
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

CANON = ['chr'+str(i) for i in range(1,23)] + ['chrX','chrY','chrM']
AUTO = set(CANON[:22])
ENS = re.compile(r'^(?:gene:)?(ENSG\d+)(?:\.\d+)?(?:_copy\d+)?$')
SOURCES = {'clingen_vcep':'ClinGen_VCEP','clingen_curation':'ClinGen_curation','ddg2p':'DDG2P','omim':'OMIM','sysndd':'sysndd'}

def op(p):
    with open(p,'rb') as f: compressed=f.read(2)==b'\x1f\x8b'
    return gzip.open(p,'rt',encoding='utf-8-sig',newline='') if compressed else open(p,encoding='utf-8-sig',newline='')

def reader(p):
    f=op(p); sample=f.read(65536); f.seek(0)
    delimiter='\t' if '\t' in sample.splitlines()[0] else ','
    return f,csv.DictReader(f,delimiter=delimiter)

def write(p, cols, rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(cols); w.writerows(rows)

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def clean_text(s): return ' '.join((s or '').split())
def normchrom(s):
    if s in [str(i) for i in range(1,23)]+['X','Y']: return 'chr'+s
    if s in ('M','MT','chrMT'): return 'chrM'
    return s

def stable(s):
    m=ENS.fullmatch(s or '')
    return m.group(1) if m else ''

def attrs(s):
    d={}
    for tok in s.strip().strip(';').split(';'):
        tok=tok.strip()
        if not tok: continue
        m=re.match(r'^([^\s=]+)\s*=\s*(.*)$',tok)
        if m: k,v=m.groups(); d.setdefault(k,unquote(v.strip('"'))); continue
        m=re.match(r'^([^\s=]+)\s+"?(.*?)"?$',tok)
        if m: k,v=m.groups(); d.setdefault(k,v.strip('"'))
    return d

def read_fai(p):
    d={}
    with op(p) as f:
        for l in f:
            a=l.rstrip('\n').split('\t'); k=normchrom(a[0]); n=int(a[1]);
            if k in d: raise ValueError(f'Duplicate normalized contig in FAI: {k}')
            d[k]=n
    if not AUTO <= d.keys(): raise ValueError(f'FAI missing autosomes: {AUTO-d.keys()}')
    return d

FIELDS=['chrom','start0','end0','strand','annotation_symbol','gene_id_raw','ensembl_id','gene_type','hgnc_id','annotation_attributes']

def annotation(p, fai, label, out):
    lengths=read_fai(fai); genes=[]; qc=Counter(); bad=[]; seen=set()
    with op(p) as f:
        for lineno,line in enumerate(f,1):
            if line.startswith('##FASTA'): break
            if not line.strip() or line.startswith('#'): continue
            a=line.rstrip('\r\n').split('\t')
            if len(a)!=9:
                raise ValueError(f'{p}:{lineno}: expected 9 annotation fields')
            if a[2] not in ('gene','pseudogene'): continue
            qc['gene_features']+=1
            at=attrs(a[8]); chrom=normchrom(a[0]); start=int(a[3])-1; end=int(a[4]);
            raw=at.get('gene_id') or at.get('ID',''); sym=at.get('gene_name') or at.get('gene') or at.get('Name','');
            # Retain raw identifiers and normalize recognized Ensembl suffixes only.
            ids={stable(at.get(k,'')) for k in ('gene_id','ID','source_gene_id','original_gene_id')}; ids.discard('')
            sid=next(iter(ids)) if len(ids)==1 else ''
            if len(ids)>1: qc['conflicting_stable_ids']+=1
            hgnc=at.get('hgnc_id',''); typ=at.get('gene_type') or at.get('gene_biotype') or at.get('biotype','')
            row=(chrom,start,end,a[6],sym,raw,sid,typ,hgnc,a[8])
            reason=''
            if start<0 or end<=start: reason='invalid_interval'
            elif chrom not in lengths: reason='contig_not_in_fai'
            elif end>lengths[chrom]: reason='end_out_of_bounds'
            if reason:
                qc[reason]+=1; bad.append((lineno,reason,*row)); continue
            if row in seen: qc['duplicate_annotation_rows']+=1; continue
            seen.add(row); genes.append(row)
            qc['valid_gene_features']+=1; qc['canonical_features']+=chrom in CANON; qc['stable_id_features']+=bool(sid); qc['symbol_features']+=bool(sym)
    write(out/f'{label}.annotation_rejected.tsv',['line','reason']+FIELDS,bad)
    write(out/f'{label}.annotation_qc.tsv',['metric','count'],sorted(qc.items()))
    if not genes or not any(g[0] in AUTO for g in genes): raise ValueError(f'{label}: no valid autosomal gene features; verify annotation and FAI')
    if qc['invalid_interval'] or qc['end_out_of_bounds']:
        raise ValueError(f'{label}: invalid/out-of-bounds intervals; see annotation_rejected.tsv')
    # Require all autosomes; audit rejected alternate contigs.
    if AUTO - {g[0] for g in genes}: raise ValueError(f'{label}: missing autosomal gene annotations')
    print(label,dict(qc),flush=True)
    return genes

def indexes(rows):
    bysym=defaultdict(list); byid=defaultdict(list)
    for r in rows:
        if r[4]: bysym[r[4]].append(r)
        if r[6]: byid[r[6]].append(r)
    return bysym,byid

def hgnc_load(p):
    approved=set(); aliases=defaultdict(set)
    if p:
        f,r=reader(p)
        with f:
            if not {'symbol','alias_symbol','prev_symbol'} <= set(r.fieldnames or []): raise ValueError('HGNC file lacks required columns')
            for x in r:
                if x.get('status','Approved')!='Approved': continue
                s=x['symbol'].strip();
                if not s: continue
                approved.add(s)
                for col in ('alias_symbol','prev_symbol'):
                    for v in x[col].split('|'):
                        if v.strip(): aliases[v.strip()].add(s)
    return approved,aliases

def distinct(rows):
    # Dedupe annotation features at the same locus and stable/raw ID, not different loci.
    d={}
    for r in rows: d.setdefault(r[:4]+(r[6] or r[5] or r[4],),r)
    return list(d.values())

def canonical(rows): return distinct([r for r in rows if r[0] in CANON])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('input','grch38','chm13','grch38-fai','chm13-fai','out'): p.add_argument('--'+name,required=True,type=Path)
    p.add_argument('--hgnc',type=Path,help='Optional HGNC complete-set TSV for exact approved/alias resolution')
    a=p.parse_args(); out=a.out
    inputs=[v for k,v in vars(a).items() if isinstance(v,Path) and k!='out']
    unavailable=[str(v) for v in inputs if not v.is_file() or v.stat().st_size==0]
    if unavailable: p.error('Missing or empty input files: '+', '.join(unavailable))
    if out.exists() and any(out.iterdir()): raise SystemExit(f'Output directory is not empty: {out}. Use a new directory.')
    out.mkdir(parents=True,exist_ok=True)
    clean=out/'01_clean'; ann=out/'02_annotation'; audit=out/'03_mapping_audit'; export=out/'04_database'; beds=out/'05_bed'
    for x in (clean,ann,audit,export,beds): x.mkdir()
    f,r=reader(a.input); counts=Counter(); retained=set(); dropped=[]; raw_by_source=defaultdict(set); kept_by_source=defaultdict(set); kept_counts=Counter()
    with f:
        required={'Gene_name','clinical_phenotypes','database_name'}
        if not required<=set(r.fieldnames or []): raise ValueError(f'Expected {required}; found {r.fieldnames}')
        for n,x in enumerate(r,2):
            counts['input_rows']+=1; g=clean_text(x['Gene_name']); ph=clean_text(x['clinical_phenotypes']); db=clean_text(x['database_name']); key=db.casefold(); raw_by_source[db].add(g); counts['source:'+db]+=1
            if key=='hgmd': counts['excluded_HGMD']+=1; continue
            if key not in SOURCES: dropped.append((n,g,ph,db,'unrecognized_source')); continue
            if not g or not ph: dropped.append((n,g,ph,db,'missing_gene_or_phenotype')); continue
            rec=(g,ph,SOURCES[key]);
            if rec in retained: counts['duplicate_cleaned_rows']+=1; continue
            retained.add(rec); kept_counts[rec[2]]+=1; kept_by_source[rec[2]].add(g)
    write(clean/'excluded_other_rows.tsv',['input_row','original_gene','phenotype','source','reason'],dropped)
    write(clean/'non_HGMD_gene_phenotypes.tsv',['original_gene','phenotype_text','source'],sorted(retained))
    names=sorted({x[0] for x in retained}); counts['retained_rows']=len(retained); counts['retained_unique_identifiers']=len(names); counts['excluded_other_rows']=len(dropped)
    write(clean/'source_counts.tsv',['source','input_rows','input_unique_identifiers','retained_rows','retained_unique_identifiers'],[(s,counts['source:'+s],len(raw_by_source[s]),kept_counts[SOURCES.get(s.casefold(),s)],len(kept_by_source[SOURCES.get(s.casefold(),s)])) for s in sorted(raw_by_source)])
    write(clean/'cleanup_summary.tsv',['metric','count'],sorted(counts.items())); print('Cleanup:',dict(counts),flush=True)
    if not names: raise ValueError('No retained gene identifiers')
    if any(x[-1]=='unrecognized_source' for x in dropped): raise ValueError('Unexpected database names: see excluded_other_rows.tsv; review before rerun')
    g=annotation(a.grch38,a.grch38_fai,'GRCh38',ann); c=annotation(a.chm13,a.chm13_fai,'CHM13',ann)
    gs,gi=indexes(g); cs,ci=indexes(c); approved,aliases=hgnc_load(a.hgnc)
    results=[]; candidates=[]; resolutions={}; selected={'GRCh38':{},'CHM13':{}}; pair_keys=set()
    for orig in names:
        # Approved exact symbol wins; otherwise unambiguous aliases only when not conflicting with an exact GRCh38 name.
        opts=aliases.get(orig,set()); sym=orig; method='exact_symbol'; conflict=False
        if orig in approved: method='HGNC_approved_exact'
        elif opts:
            if len(opts)==1:
                target=next(iter(opts))
                if orig in gs and target!=orig: conflict=True; method='alias_conflicts_with_annotation'
                else: sym=target; method='HGNC_unique_alias'
            else: conflict=True; method='HGNC_ambiguous_alias'
        elif stable(orig): method='input_Ensembl_ID'
        elif orig not in gs and orig not in cs: method='unresolved_symbol'
        gr_all=gi.get(stable(orig),[]) if stable(orig) else gs.get(sym,[])
        gr=canonical(gr_all); sid=gr[0][6] if len(gr)==1 else ''
        if len(gr)==1 and sid:
            # Recover all canonical copies of this stable gene, even if symbol differs.
            gr_all=list(gr_all)+list(gi.get(sid,[])); gr=canonical(gr_all)
        if len(gr)!=1: sid=''
        ch_symbol=cs.get(sym,[]); ch_byid=ci.get(sid,[]) if sid else []
        ch=canonical(ch_byid); chsym=canonical(ch_symbol)
        # An alternative symbol-matched locus with a different/unknown ID is flagged; never silently chosen.
        ch_extra=[x for x in chsym if (x[:4]+(x[6] or x[5] or x[4],)) not in {y[:4]+(y[6] or y[5] or y[4],) for y in ch}]
        if conflict: status='identifier_ambiguous'
        elif len(gr)>1: status='GRCh38_multiple_canonical_loci'
        elif not gr: status='GRCh38_noncanonical_only' if gr_all else ('CHM13_symbol_only_review' if chsym else 'unmapped')
        elif not sid: status='GRCh38_missing_stable_id'
        elif len(ch)>1: status='CHM13_multiple_canonical_loci'
        elif ch_extra: status='CHM13_symbol_ID_conflict' if ch else 'CHM13_symbol_only_review'
        elif not ch: status='CHM13_noncanonical_only' if ch_byid else 'GRCh38_only'
        elif gr[0][0]!=ch[0][0]: status='cross_chromosome_review'
        elif not gr[0][6] or not ch[0][6]: status='missing_stable_id_review'
        else: status='paired_autosomal' if gr[0][0] in AUTO else 'paired_non_autosomal'
        resolutions[orig]=(sym,method,sid,status)
        for label,rr in [('GRCh38',gr_all),('CHM13',list(ch_byid)+list(ch_symbol))]:
            for row in distinct(rr): candidates.append((orig,sym,label,status,*row))
        # Native GRCh38 coordinates may remain useful even if CHM13 is missing/ambiguous.
        if not conflict and len(gr)==1 and sid:
            selected['GRCh38'][sid]=gr[0]
        if status in ('paired_autosomal','paired_non_autosomal'):
            selected['CHM13'][sid]=ch[0]; pair_keys.add(sid)
        results.append((orig,sym,method,'|'.join(sorted(opts)),sid,status,len(gr),len(ch),len(chsym),len(distinct(gr_all)),len(distinct(ch_byid))))
    write(audit/'gene_mapping_audit.tsv',['original_gene','resolved_symbol','resolution_method','HGNC_alias_candidates','ensembl_id','mapping_status','GRCh38_canonical_loci','CHM13_stable_ID_canonical_loci','CHM13_symbol_canonical_loci','GRCh38_candidate_features','CHM13_stable_ID_candidate_features'],results)
    write(audit/'all_candidate_coordinates.tsv',['original_gene','resolved_symbol','reference','mapping_status']+FIELDS,candidates)
    write(audit/'mapping_status_counts.tsv',['mapping_status','input_identifier_count'],sorted(Counter(x[5] for x in results).items()))
    write(audit/'requires_review.tsv',['original_gene','resolved_symbol','resolution_method','HGNC_alias_candidates','ensembl_id','mapping_status','GRCh38_canonical_loci','CHM13_stable_ID_canonical_loci','CHM13_symbol_canonical_loci','GRCh38_candidate_features','CHM13_stable_ID_candidate_features'],[x for x in results if not x[5].startswith('paired_')])
    records=[]; gene_info=defaultdict(lambda:{'names':set(),'sources':set(),'phenotypes':set(),'records':0,'status':set()})
    for orig,ph,db in sorted(retained):
        sym,method,sid,status=resolutions[orig]; key=sid if sid and status!='identifier_ambiguous' else 'UNRESOLVED:'+orig
        records.append((key,orig,sym,sid,db,ph,method,status)); q=gene_info[key]; q['names'].add(orig); q['sources'].add(db); q['phenotypes'].add(ph); q['records']+=1; q['status'].add(status)
    write(export/'gene_phenotype_evidence.tsv',['catalogue_key','original_gene','resolved_symbol','ensembl_id','source','phenotype_text','resolution_method','mapping_status'],records)
    cols=['catalogue_key','gene_symbol','original_identifiers','sources','n_sources','n_phenotype_records','n_unique_phenotype_texts','mapping_status']
    cols += [f'{ref}_{f}' for ref in ('GRCh38','CHM13') for f in ('chrom','start0','end0','strand','gene_type','raw_gene_id')]
    master=[]
    for key,q in sorted(gene_info.items()):
        rr=selected['GRCh38'].get(key); cc=selected['CHM13'].get(key); sym=rr[4] if rr else resolutions[sorted(q['names'])[0]][0]
        vals=[key,sym,'|'.join(sorted(q['names'])),'|'.join(sorted(q['sources'])),len(q['sources']),q['records'],len(q['phenotypes']),'|'.join(sorted(q['status']))]
        for row in (rr,cc): vals.extend([row[i] for i in (0,1,2,3,7,5)] if row else ['']*6)
        master.append(vals)
    write(export/'master_disease_gene_coordinates.tsv',cols,master)
    # BED6: symbol|stable ID, score=0, strand. Same paired keys used in both comparative files.
    for label,sel in selected.items():
        write(export/f'{label}.selected_gene_coordinates.tsv',FIELDS,sorted(sel.values(),key=lambda x:(x[0],x[1],x[2],x[6])))
        for mode, keys in [('accepted_autosomes',set(sel)),('paired_autosomes',pair_keys),('canonical_all',set(sel))]:
            rows=[sel[k] for k in keys if k in sel and (mode=='canonical_all' or sel[k][0] in AUTO)]
            rows.sort(key=lambda x:(CANON.index(x[0]),x[1],x[2],x[6]))
            with open(beds/f'{label}.{mode}.bed','w') as f:
                for rr in rows: f.write('\t'.join(map(str,[rr[0],rr[1],rr[2],(rr[4] or rr[6])+'|'+rr[6],0,rr[3]]))+'\n')
    summary={'cleanup':dict(counts),'mapping_status':dict(Counter(x[5] for x in results)),'catalogue_keys':len(gene_info),'selected_GRCh38':len(selected['GRCh38']),'selected_CHM13':len(selected['CHM13']),'paired_autosomal_stable_ids':sum(selected['GRCh38'][k][0] in AUTO for k in pair_keys),'paired_all_stable_ids':len(pair_keys)}
    paths={k:v for k,v in vars(a).items() if isinstance(v,Path) and k!='out'}
    provenance={'inputs':{k:{'filename':v.name,'size_bytes':v.stat().st_size,'sha256':sha(v)} for k,v in paths.items()},'coordinate_system':'0-based half-open','HGMD_excluded':True,'HGNC_alias_resolution':bool(a.hgnc),'CHM13_mapping_policy':'unique canonical stable-ID match on same chromosome; symbol-only and competing loci withheld','annotation_transfer_quality':'not independently assessed by this catalogue builder','summary':summary}
    (out/'run_manifest.json').write_text(json.dumps(provenance,indent=2)+'\n'); print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__': main()