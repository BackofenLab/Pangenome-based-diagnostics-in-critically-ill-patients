#!/usr/bin/env python3
"""Synthetic end-to-end test of the PAF processing and plotting workflow."""
import csv
import pathlib
import subprocess
import sys
import tempfile
import unittest
SCRIPT = pathlib.Path(__file__).parent.parent / 'make_chromosome_painting.py'
class WorkflowTest(unittest.TestCase):
    def test_pipeline(self):
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            (root/'ref.fai').write_text('chr1\t100000\nchr2\t50000\n')
            (root/'assemblies.tsv').write_text('sample\thap\tfasta\nSAMPLE01\t1\tunused.fa\nSAMPLE01\t2\tunused.fa\n')
            (root/'metadata.tsv').write_text('sample\tnationality\tancestry\tregion\tcluster\tsex\nSAMPLE01\tCOUNTRY_A\tGROUP_A\tREGION_A\t1\tF\n')
            def row(contig,ql,qs,qe,ts,te,mq=60):
                return '\t'.join(map(str,[f'SAMPLE01_hap1|{contig}',ql,qs,qe,'+','chr1',100000,ts,te,qe-qs,qe-qs,mq,'tp:A:P']))+'\n'
            a = row('c1',40000,0,20000,0,20000)+row('c1',40000,20000,40000,30000,50000)+row('c2',30000,0,30000,10000,40000)+row('filtered',10000,0,10000,80000,90000,0)
            b = row('c1',40000,0,20000,0,20000)+row('c1',40000,20000,40000,30000,50000)
            (root/'a.paf').write_text(a); (root/'b.paf').write_text(b)
            cmd = [sys.executable,str(SCRIPT.resolve()),'--chm13-paf','a.paf','--grch38-paf','b.paf','--chm13-fai','ref.fai','--grch38-fai','ref.fai','--manifest','assemblies.tsv','--metadata','metadata.tsv','--outdir','results','--modes','all','--formats','svg','--columns','2']
            subprocess.run(cmd,cwd=root,check=True)
            results=root/'results'; tables=results/'tables'
            with (tables/'CHM13_chromosome_coverage.tsv').open() as f:
                rows={(r['haplotype'],r['chromosome']):r for r in csv.DictReader(f,delimiter='\t')}
            self.assertEqual(rows['1','chr1']['covered_bp_selected_placement'],'50000')
            self.assertEqual(rows['1','chr2']['covered_bp_selected_placement'],'0')
            self.assertEqual(rows['2','chr1']['observed_in_paf'],'0')
            self.assertEqual(rows['2','chr1']['covered_bp_selected_placement'],'')
            with (tables/'paired_chromosome_coverage.tsv').open() as f:
                r=next(csv.DictReader(f,delimiter='\t'))
                self.assertAlmostEqual(float(r['CHM13_minus_GRCh38_percentage_points']),10)
            for mode in ('individual','sample','cohort','nationality','region','ancestry','cluster','sex','comparison','chromosome','heatmap'):
                self.assertTrue(any((results/mode).rglob('*.svg')),mode)
            with (tables/'CHM13_alignment_blocks.tsv').open() as f:
                self.assertEqual(len(list(csv.DictReader(f,delimiter='\t'))),3)
if __name__ == '__main__':
    unittest.main()
