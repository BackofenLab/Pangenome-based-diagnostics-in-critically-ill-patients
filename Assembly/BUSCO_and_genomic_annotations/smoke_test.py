#!/usr/bin/env python3
"""Exercise the Python workflows using entirely synthetic sequences and intervals."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent

def run(script, *args):
    subprocess.run([sys.executable, str(HERE / script), *map(str, args)], check=True)

def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    chroms = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
    gtf = root / 'annotation.gtf'
    attrs = 'gene_id "G1"; gene_type "protein_coding"; transcript_id "T1"; transcript_type "protein_coding";'
    gtf.write_text(''.join(f'chr1\ttest\t{kind}\t{start}\t{end}\t.\t+\t.\t{attrs}\n' for kind, start, end in [('gene',1,100),('transcript',1,100),('exon',1,30),('exon',21,50),('CDS',5,45)]))
    gff = root / 'annotation.gff3'
    gff.write_text('##gff-version 3\nchr1\ttest\tgene\t1\t100\t.\t+\t.\tID=G1;gene_biotype=protein_coding\nchr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=T1;Parent=G1;transcript_biotype=protein_coding\nchr1\ttest\texon\t1\t30\t.\t+\t.\tParent=T1\nchr1\ttest\texon\t21\t50\t.\t+\t.\tParent=T1\nchr1\ttest\tCDS\t5\t45\t.\t+\t0\tParent=T1\n')
    coverage = root / 'coverage'
    for ref, annotation in [('CHM13',gff),('GRCh38',gtf)]:
        prefix = root / ref
        run('annotation_coverage.py','annotation-bed','--annotation',annotation,'--prefix',prefix)
        folder = coverage / 'genes' / ref; folder.mkdir(parents=True)
        output = folder / 'SYNTHETIC_hap1'
        args = []
        for kind,suffix in [('gene','genes'),('exon','exon_union'),('cds','cds_union'),('transcript','transcripts')]:
            lines = Path(f'{prefix}.{suffix}.bed').read_text().splitlines()
            dest = root / f'{ref}.{kind}.tsv'
            records = []
            for line in lines:
                c = line.split('\t'); length = int(c[2])-int(c[1]); covered = min(int(c[2]),80)-int(c[1]); covered=max(0,covered)
                records.append(f'{line}\t1\t{covered}\t{length}\t{covered/length}')
            dest.write_text('\n'.join(records)+'\n'); args.extend([f'--{kind}-coverage',dest])
        run('annotation_coverage.py','summarize-annotation','--graph',ref,'--sample','SYNTHETIC','--hap','1',*args,'--output-prefix',output)
        result=table(Path(f'{output}.per_gene.tsv'))[0]
        assert float(result['gene_body_coverage_fraction'])==.8 and int(result['exon_union_bp'])==50
        assert float(result['cds_coverage_fraction'])==1
        Path(f'{output}.covered.bed').write_text('chr1\t0\t80\n')
        (root/f'{ref}.fai').write_text(''.join(f'{c}\t100\t0\t100\t101\n' for c in chroms))
        (root/f'{ref}.gfa').write_text(''.join(f'W\t{ref}\t0\t{c}\t0\t100\t>s\n' for c in chroms))
        beds=root/'beds'/ref; beds.mkdir(parents=True)
        for name in ['segdups','AllTandemRepeats','satellites_slop5','lowmappabilityall','alldifficultregions','notinalldifficultregions']:
            with gzip.open(beds/f'{ref}_{name}.bed.gz','wt') as f:
                for c in chroms:
                    f.write(f'{c}\t{50 if name=="notinalldifficultregions" else 0}\t{100 if name=="notinalldifficultregions" else 50}\n')
    run('annotation_coverage.py','aggregate','--results',coverage,'--output',root/'aggregate')
    assert len(table(root/'aggregate/sample_haplotype_summary.tsv'))==2
    fasta=root/'synthetic.fa'; fasta.write_text('>ctg1\n'+'A'*100+'\n')
    manifest=root/'manifest.tsv'; manifest.write_text(f'sample\thap\tfasta\nSYNTHETIC\t1\t{fasta}\n')
    w=root/'walk.tsv'; w.write_text('SYNTHETIC\t1\tctg1\t0\t80\nOTHER\t1\tctg1\t0\t100\n')
    run('annotation_coverage.py','retention','--manifest',manifest,'--chm13-w',w,'--grch38-w',w,'--output',root/'retention.tsv')
    assert all(float(r['retained_W_interval_bp_fraction'])==.8 for r in table(root/'retention.tsv'))
    regional=root/'regional'
    run('complex_region_coverage.py','--bed-root',root/'beds','--chm13-fai',root/'CHM13.fai','--grch38-fai',root/'GRCh38.fai','--coverage-root',coverage,'--expected-haplotypes','1','--with-walks','--chm13-gfa',root/'CHM13.gfa','--grch38-gfa',root/'GRCh38.gfa','--outdir',regional)
    rows=table(regional/'08_coverage_per_haplotype_region_coverage.tsv')
    assert len(rows)==2*6*25
    assert all(float(r['percent_covered'])==100 for r in rows if r['chromosome']=='chr1' and r['category']=='all_difficult')
    assert (regional/'01_giab_category_fraction_by_chromosome.svg').exists()
print('Synthetic checks passed.')
