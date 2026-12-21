import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
MOCK = r'''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
tool = Path(sys.argv[0]).name
args = sys.argv[1:]
with open(os.environ["MOCK_LOG"], "a") as out:
    out.write(json.dumps([tool] + args) + "\n")
if tool == "samtools":
    if args[0] == "--version":
        print("mock samtools")
    elif args[0] == "view":
        print("mock alignment")
    elif args[0] == "collate":
        sys.stdout.write(sys.stdin.read())
    elif args[0] == "fastq":
        sys.stdin.read()
        print("@read\nACGT\n+\nIIII")
    else:
        sys.exit(1)
elif tool == "yak":
    if not args:
        print("mock yak")
    else:
        Path(args[args.index("-o") + 1]).write_text("mock counts\n")
elif tool == "hifiasm":
    if args == ["--version"]:
        print("mock hifiasm")
    else:
        prefix = args[args.index("-o") + 1]
        for hap in (1, 2):
            Path(f"{prefix}.dip.hap{hap}.p_ctg.gfa").write_text(f"S\tctg{hap}\tACGT\n")
'''


class WorkflowTests(unittest.TestCase):
    def test_syntax(self):
        for name in ("run_trio_hifiasm.sh", "run_trio_hifiasm.slurm"):
            subprocess.run(["bash", "-n", str(HERE / name)], check=True)

    def test_missing_arguments(self):
        result = subprocess.run(["bash", str(HERE / "run_trio_hifiasm.sh")], capture_output=True)
        self.assertNotEqual(result.returncode, 0)

    def test_mock_execution(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bindir = root / "bin"
            bindir.mkdir()
            for tool in ("samtools", "yak", "hifiasm"):
                p = bindir / tool
                p.write_text(MOCK)
                p.chmod(0o755)
            for name in ("father.cram", "mother.cram", "ref.fa", "ref.fa.fai"):
                (root / name).write_text("mock input\n")
            with gzip.open(root / "child.fastq.gz", "wt") as out:
                out.write("@child\nACGT\n+\nIIII\n")
            elog = root / "commands.jsonl"
            env = dict(os.environ, PATH=str(bindir) + os.pathsep + os.environ["PATH"], MOCK_LOG=str(elog))
            cmd = ["bash", str(HERE / "run_trio_hifiasm.sh"), "SAMPLE_001",
                   "child.fastq.gz", "father.cram", "mother.cram", "ref.fa", "results", "4"]
            subprocess.run(cmd, cwd=root, env=env, check=True, capture_output=True)
            outdir = root / "results/SAMPLE_001"
            self.assertTrue((outdir / "DONE").is_file())
            commands = [json.loads(line) for line in elog.read_text().splitlines()]
            yak_calls = [c for c in commands if c[:2] == ["yak", "count"]]
            self.assertEqual(len(yak_calls), 2)
            for c in yak_calls:
                self.assertEqual(c[2:5], ["-k31", "-b37", "-t4"])
            hif = next(c for c in commands if c[:2] == ["hifiasm", "--ont"])
            self.assertTrue(hif[hif.index("-1") + 1].endswith(".father.yak"))
            self.assertTrue(hif[hif.index("-2") + 1].endswith(".mother.yak"))
            self.assertEqual(hif[hif.index("-t") + 1], "4")
            for hap in (1, 2):
                self.assertTrue((outdir / f"assembly/SAMPLE_001.asm.dip.hap{hap}.p_ctg.gfa").is_file())
            # Running again should refuse to overwrite existing files.
            second = subprocess.run(cmd, cwd=root, env=env, capture_output=True)
            self.assertNotEqual(second.returncode, 0)
