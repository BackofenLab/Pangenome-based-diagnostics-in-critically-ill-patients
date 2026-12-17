#!/usr/bin/env python3
"""Synthetic end-to-end fixture (no patient data)."""
import json,tempfile,subprocess,sys
from pathlib import Path
import pandas as pd
import numpy as np
import analyze_roh_genes as m

def main():
    expected=[[0,2,6],[1,3,4],[6,5,6]]
    for g in range(3):
        for c in range(3):
            assert m.comparison_codes(g!=2,c!=2,g==1,c==1).item()==expected[g][c]
    assert m.comparison_codes(False,False,True,True).item()==6
    assert m.comparison_codes(True,False,True,True).item()==4
    assert m.comparison_codes(False,True,True,True).item()==5
    a=np.array([[0,10],[15,20]]); assert m.covered(a,[0,3,10,12,20],[20,5,15,16,30]).tolist()==[15,2,0,1,0]
    g=pd.DataFrame({'start0':[2,4,8],'end0':[3,7,10]}); st=np.arange(0,11); assert m.counts_at(st,4,g).tolist()==[1,1,1,1,1,0,1,1,1,0,0]
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp); cfg=json.loads(Path(__file__).with_name('config.example.json').read_text()); cfg['base_dir']=tmp; cfg['output_dir']=str(d/'out'); q=cfg['analysis']; q.update(expected_samples=1,n_permutations=200,minimum_unique_null_layouts=2,dpi=60,heatmap_top_genes=10)
        s='SAMPLE_001'; pd.DataFrame([{'sample_id':s,'nationality':'UAE','genetic_ancestry':'NA'}]).to_csv(d/'meta.tsv',sep='\t',index=False); cfg['patient_metadata']=str(d/'meta.tsv')
        cols=['catalogue_key','gene_symbol','original_identifiers','sources','n_sources','n_phenotype_records','mapping_status']; master=dict(catalogue_key='ENSG00000000001',gene_symbol='G1',original_identifiers='G1',sources='OMIM',n_sources=1,n_phenotype_records=1,mapping_status='paired_autosomal');
        for r in m.REFS:
            rdir=d/r; rdir.mkdir(); (rdir/'fai').write_text(''.join(f'{c}\t3000000\t0\t0\t0\n' for c in m.CHR)); lines=[]
            for i,c in enumerate(m.CHR,1):
                for j in range(3):
                    k=(i-1)*3+j+1; st=100000+j*600000; en=st+20000; sid=f'ENSG{k:011d}'; attr=f'gene_id "{sid}.1"; gene_name "G{k}"; gene_type "protein_coding"; coverage "1.0"; sequence_ID "1.0";'; lines.append(f'{c}\tx\tgene\t{st+1}\t{en}\t.\t+\t.\t{attr}\n')
            (rdir/'annot').write_text(''.join(lines)); master.update({r+'_chrom':'chr1',r+'_start0':100000,r+'_end0':120000}); windows=[]
            for c in m.CHR:
                for st in range(0,3000000,100000): windows.append([c,st,st+100000,100000,int(not (c==('chr3' if r=='GRCh38' else 'chr2') and st in (100000,700000)))])
            pd.DataFrame(windows,columns=['chrom','start0','end0','callable_bp','evaluable']).to_csv(rdir/f'{s}.windows.tsv',sep='\t',index=False); (rdir/f'{s}.callable.bed').write_text(''.join(f'{c}\t0\t3000000\n' for c in m.CHR)); segs=[]; sms=[]
            for t in (0,50,100):
                n=3*int(t!=0); length=n*1000000; sms.append([s,t,66000000,65800000,n,length,length]);
                if n:
                    for c in ('chr1','chr2','chr4') if r=='GRCh38' else ('chr1','chr3','chr5'): segs.append([s,t,c,0,1000000,1000000])
            pd.DataFrame(segs,columns=['sample_id','threshold_het_per_Mb','chrom','start0','end0','span_bp']).to_csv(rdir/'seg.tsv',sep='\t',index=False); pd.DataFrame(sms,columns=['sample_id','threshold_het_per_Mb','autosome_bp','eligible_window_callable_bp','n_ROH','ROH_span_bp','ROH_callable_bp']).to_csv(rdir/'sum.tsv',sep='\t',index=False); (rdir/'param.json').write_text(json.dumps({'window':100000,'min_callable':.95})); cfg['references'][r]={k:str(rdir/v) for k,v in {'annotation':'annot','fai':'fai','summary':'sum.tsv','segments':'seg.tsv','parameters':'param.json','windows':'{sample}.windows.tsv','callable_bed':'{sample}.callable.bed'}.items()}
        p={k:str(d/(k+'.tsv')) for k in cfg['catalogue']}; cfg['catalogue']=p; pd.DataFrame([master]).to_csv(p['master'],sep='\t',index=False); pd.DataFrame([{'catalogue_key':master['catalogue_key'],'original_gene':'G1','source':'OMIM','phenotype_text':'test'}]).to_csv(p['evidence'],sep='\t',index=False); pd.DataFrame([{'original_gene':'G1','resolved_symbol':'G1','ensembl_id':master['catalogue_key'],'mapping_status':'paired_autosomal','HGNC_alias_candidates':''}]).to_csv(p['audit'],sep='\t',index=False); pd.DataFrame([{'original_gene':'G1','ensembl_id':master['catalogue_key']}]).to_csv(p['candidates'],sep='\t',index=False); pd.DataFrame([{'symbol':'G1','ensembl_gene_id':master['catalogue_key']}]).to_csv(p['hgnc'],sep='\t',index=False); (d/'config.json').write_text(json.dumps(cfg)); subprocess.run([sys.executable,str(Path(m.__file__)), '--config',str(d/'config.json')],check=True)
        z=pd.read_csv(d/'out/02_patient_statistics/patient_gene_counts.tsv',sep='\t'); assert z.loc[z.threshold==50,'primary_total'].eq(6).all(); assert z.loc[z.threshold==50,'primary_catalogue'].eq(1).all(); assert z.loc[z.threshold==0,'primary_total'].eq(0).all(); assert (d/'out/05_figures/ROH_gene_four_panels_threshold_50.svg').exists(); p1=pd.read_csv(d/'out/03_permutation_analysis/patient_gene_inclusion_probabilities.tsv.gz',sep='\t'); assert p1.null_inclusion_probability.between(0,1).all(); state=pd.read_csv(d/'out/04_reference_comparison/patient_primary_state_counts.tsv',sep='\t'); assert state.loc[state.threshold==50,'both'].eq(2).all(); assert state.loc[state.threshold==0,'positive_either_reference'].eq(0).all(); assert state.n_primary_genes.eq(66).all(); assert state.loc[state.threshold==50,'GRCh38_only'].eq(2).all(); assert state.loc[state.threshold==50,'CHM13_only'].eq(2).all(); assert state.loc[state.threshold==50,'GRCh38_positive_CHM13_unevaluable'].eq(2).all(); assert state.loc[state.threshold==50,'CHM13_positive_GRCh38_unevaluable'].eq(2).all(); assert state.loc[state.threshold==50,'positive_either_reference'].eq(10).all();
        for t in (0,50):
            subprocess.run([sys.executable,str(Path(m.__file__).with_name('plot_roh_gene_details.py')),'--run-dir',str(d/'out'),'--threshold',str(t),'--dpi','40'],check=True)
            assert (d/f'out/07_detailed_figures/threshold_{t}/19_seven_class_reference_comparison.svg').exists()
            assert (d/f'out/05_figures/panel_D_threshold_{t}_database_sources_matrix.tsv').exists()
        print('Synthetic end-to-end V2 test passed')
if __name__=='__main__': main()
