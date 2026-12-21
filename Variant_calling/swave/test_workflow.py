#!/usr/bin/env python3
"""Synthetic orchestration tests using stand-ins for the external programs."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


WORKFLOW = Path(__file__).with_name("run_swave.py").resolve()


class TestWorkflow(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.env = dict(os.environ, PATH=str(self.bin) + os.pathsep + os.environ.get("PATH", ""))

        def mock(name, code):
            path = self.bin / name
            path.write_text("#!" + sys.executable + "\n" + code)
            path.chmod(0o755)

        mock("minigraph", """
import sys
if '--version' in sys.argv:
    print('mock-minigraph')
elif '--call' in sys.argv:
    print('chr1\t1\t4')
else:
    assert '-cxggs' in sys.argv
    print('S\t1\tACGT')
""")
        mock("gfatools", """
import sys
if '--version' in sys.argv:
    print('mock-gfatools')
else:
    assert sys.argv[1] == 'gfa2fa'
    print('>1\\nACGT')
""")
        mock("bgzip", """
import gzip, sys
if '--version' in sys.argv:
    print('mock-bgzip')
else:
    assert sys.argv[1] == '-c'
    sys.stdout.buffer.write(gzip.compress(open(sys.argv[2], 'rb').read()))
""")
        mock("tabix", """
import pathlib, sys
if '--version' in sys.argv:
    print('mock-tabix')
else:
    assert sys.argv[1:3] == ['-p', 'vcf']
    pathlib.Path(sys.argv[3] + '.tbi').write_text('mock index')
""")

        self.swave = self.root / "Swave.py"
        self.swave.write_text("""
import argparse
from pathlib import Path

p = argparse.ArgumentParser()
sub = p.add_subparsers(dest='command', required=True)
call = sub.add_parser('call')
for name in ('input_path', 'ref_path', 'gfa_source', 'gfa_path', 'output_path'):
    call.add_argument('--' + name, required=True)
convert = sub.add_parser('convert_seq')
for name in ('vcf_path', 'gfa_path', 'ref_path'):
    convert.add_argument('--' + name, required=True)
a = p.parse_args()
if a.command == 'call':
    assert a.gfa_source == 'minigraph'
    assert Path(a.gfa_path + '.gfa2fa.fa').is_file()
    for line in Path(a.input_path).read_text().splitlines():
        sample, h1, h2 = line.split('\\t')
        assert Path(h1).is_absolute() and Path(h2).is_absolute()
        assert Path(h1).is_file() and Path(h2).is_file()
    out = Path(a.output_path)
    for name in ('swave.sample_level.vcf', 'swave.sample_level.split.vcf'):
        (out / name).write_text('##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n')
    (out / 'swave.log').write_text('mock Swave')
else:
    vcf = Path(a.vcf_path)
    vcf.with_name(vcf.stem + '.converted.vcf').write_text(vcf.read_text())
""")
        self.ref = self.root / "ref.fa"
        self.ref.write_text(">chr1\nACGT\n")
        for name in ("sample.hap1.fa", "sample.hap2.fa"):
            (self.root / name).write_text(">contig\nACGT\n")
        self.manifest = self.root / "cohort.tsv"
        self.manifest.write_text("SAMPLE_001\tsample.hap1.fa\tsample.hap2.fa\n")
        self.out = self.root / "results"

    def run_workflow(self, *extra):
        return subprocess.run(
            [sys.executable, str(WORKFLOW), "--swave", str(self.swave),
             "--manifest", str(self.manifest), "--reference", str(self.ref),
             "--out", str(self.out), *extra],
            env=self.env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )

    def test_check_only(self):
        result = self.run_workflow("--check-only", "--convert", "both", "--compress")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertFalse(self.out.exists())

    def test_construct_call_convert(self):
        result = self.run_workflow("--precompute-beds", "--convert", "both", "--compress", "--sha256-inputs")
        self.assertEqual(result.returncode, 0, result.stdout)
        for name in ("pangenome.gfa", "pangenome.gfa.gfa2fa.fa", "ref.fa.bed",
                     "sample.hap1.fa.bed", "sample.hap2.fa.bed", "swave.sample_level.vcf",
                     "swave.sample_level.split.vcf", "swave.sample_level.converted.vcf",
                     "swave.sample_level.split.converted.vcf", "swave.sample_level.split.vcf.gz.tbi"):
            self.assertTrue((self.out / name).is_file(), name)
        meta = json.loads((self.out / "run_manifest.json").read_text())
        self.assertEqual(meta["status"], "completed")
        self.assertEqual(meta["parameters"]["convert"], "both")
        self.assertIn("sha256", meta["reference"])
        self.assertEqual(len(meta["samples"]), 1)
        self.assertTrue(any("-cxggs" in row["argv"] for row in meta["commands"]))
        self.assertTrue(any("--call" in row["argv"] for row in meta["commands"]))

    def test_reuse_graph(self):
        graph = self.root / "existing.gfa"
        graph.write_text("S\t1\tACGT\n")
        result = self.run_workflow("--graph", str(graph))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((self.out / "pangenome.gfa").is_symlink())
        meta = json.loads((self.out / "run_manifest.json").read_text())
        self.assertFalse(any("-cxggs" in row["argv"] for row in meta["commands"]))

    def test_duplicate_sample(self):
        with self.manifest.open("a") as f:
            f.write("SAMPLE_001\tsample.hap1.fa\tsample.hap2.fa\n")
        result = self.run_workflow("--check-only")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertIn("duplicated sample ID", result.stdout)

    def test_missing_assembly(self):
        (self.root / "sample.hap2.fa").unlink()
        result = self.run_workflow("--check-only")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.out.exists())
        self.assertIn("missing or empty", result.stdout)


if __name__ == "__main__":
    unittest.main()
