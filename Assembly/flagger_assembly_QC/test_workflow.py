import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class TestWorkflow(unittest.TestCase):
    def test_shell_syntax(self):
        for name in ("build_trio_flagger_tasks.sh", "run_trio_flagger_array.sbatch",
                     "run_flagger_summary_pipeline.sh"):
            subprocess.run(["bash", "-n", str(HERE / name)], check=True)

    def test_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sample = root / "assemblies" / "SAMPLE_001"
            sample.mkdir(parents=True)
            for hap in (1, 2):
                (sample / f"test.asm.dip.hap{hap}.p_ctg.gfa").write_text("S\tctg\tACGT\n")
            (root / "r.fq").write_text("@r\nACGT\n+\nIIII\n")
            (root / "reads.tsv").write_text("sample_id\tread_paths\nSAMPLE_001\tr.fq\n")
            output = root / "tasks.tsv"
            subprocess.run(["bash", str(HERE / "build_trio_flagger_tasks.sh"),
                            str(root / "assemblies"), str(root / "reads.tsv"), str(output)], check=True)
            rows = read_tsv(output)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["read_paths"], str(root / "r.fq"))
            self.assertEqual(read_tsv(root / "tasks.issues.tsv"), [])

    def test_summary_layouts(self):
        for layout in ("trio", "per-haplotype"):
            with self.subTest(layout=layout), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                results = root / "results"
                for hap, label in ((1, "paternal"), (2, "maternal")):
                    d = results / ("SAMPLE_001" if layout == "trio" else f"SAMPLE_001_hap{hap}")
                    h = d / "hmm_flagger_outputs"
                    h.mkdir(parents=True, exist_ok=True)
                    (h / "prediction_summary_final.tsv").write_text("synthetic\n")
                    suffix = f".{label}" if layout == "trio" else ""
                    whole_suffix = f".hap{hap}" if layout == "trio" else ""
                    (d / f"whole_genome{whole_suffix}.bed").write_text(f"ctg{hap}\t0\t100\n")
                    (h / f"final_flagger_prediction{suffix}.bed").write_text(
                        f"ctg{hap}\t0\t90\tHap\nctg{hap}\t90\t100\tCol\n")
                summary = root / "summary"
                subprocess.run([sys.executable, str(HERE / "summarize_flagger_results.py"),
                                "--root", str(results), "--outdir", str(summary),
                                "--layout", layout, "--strict"], check=True)
                rows = read_tsv(summary / "flagger_assembly_qc_summary.tsv")
                self.assertEqual(len(rows), 2)
                for row in rows:
                    self.assertEqual(float(row["hap_pct"]), 90.0)
                    self.assertEqual(float(row["col_pct"]), 10.0)
                    self.assertEqual(float(row["classified_coverage_pct"]), 100.0)
                self.assertEqual(read_tsv(summary / "flagger_sample_completeness.tsv")[0]["complete_pair"], "YES")

    def test_missing_manifest_rejected(self):
        result = subprocess.run(["bash", str(HERE / "run_trio_flagger_array.sbatch")],
                                capture_output=True)
        self.assertNotEqual(result.returncode, 0)
