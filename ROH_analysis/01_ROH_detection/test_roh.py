import gzip, tempfile, unittest
from pathlib import Path
from assembly_roh import merge, subtract, windows_for, runs, load_vcf

class TestROH(unittest.TestCase):
    def test_intervals(self):
        self.assertEqual(merge([(1,4),(3,7),(9,12)]),[(1,7),(9,12)])
        self.assertEqual(subtract([(0,20)],[(2,5),(8,12),(18,25)]),[(0,2),(5,8),(12,18)])
    def test_heterozygosity(self):
        w=windows_for('chr1',2200000,[(0,2200000)],{1000,2000,1100000},100000,.95,10000)
        self.assertEqual(sum(r['span_bp'] for r in runs(w,50,1000000,10000)),2200000)
        self.assertEqual(sum(r['span_bp'] for r in runs(w,0,1000000,10000)),2000000)
    def test_no_bridge(self):
        w=windows_for('chr1',2200000,[(0,1094000),(1106000,2200000)],set(),100000,.90,10000)
        r=runs(w,50,1000000,10000)
        self.assertEqual(len(r),2)
        self.assertEqual(sum(x['span_bp'] for x in r),2200000)
        self.assertEqual(sum(x['callable_bp'] for x in r),2188000)
        w=windows_for('chr1',2200000,[(0,1000000),(1200000,2200000)],set(),100000,.95,10000)
        self.assertEqual(len(runs(w,50,1000000,10000)),2)
    def test_vcf(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'a.vcf.gz'
            with gzip.open(p,'wt') as f:
                f.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
                for pos,ref,alt,flt,gt in [(10,'A','C','PASS','0|1'),(20,'A','C,G','PASS','1|2'),(30,'A','C','PASS','1|1'),(40,'A','C','GAP1','.|1'),(50,'ACT','A','PASS','0|1'),(60,'G','T','.','0|1')]:
                    f.write(f'chr1\t{pos}\t.\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t{gt}\n')
            h,b=load_vcf(p,{'chr1':1000})
            self.assertEqual(h['chr1'],{9,19,59}); self.assertEqual(b['chr1'],[(39,40),(49,52)])
if __name__=='__main__': unittest.main()
