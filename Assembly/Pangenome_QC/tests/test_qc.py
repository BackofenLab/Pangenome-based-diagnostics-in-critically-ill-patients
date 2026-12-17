#!/usr/bin/env python3
"""Synthetic checks for graph metrics, cohort matching and coverage definitions."""
import csv
import gzip
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"


def run(*args, env=None, expect=0):
    p = subprocess.run(args, text=True, capture_output=True, env=env)
    if (p.returncode == 0) != (expect == 0):
        raise AssertionError(f"Unexpected exit code: {p.returncode}\n{p.stdout}\n{p.stderr}")


def write_gfa(path, reference, invalid=False):
    chromosomes = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    with gzip.open(path, "wt") as out:
        out.write("H\tVN:Z:1.1\n")
        for i, chrom in enumerate(chromosomes, 1):
            out.write(f"S\t{i}\tACGTNN\nW\t{reference}\t0\t{chrom}\t0\t6\t>{i}\n")
        for sample in range(1, 23):
            for hap in (1, 2):
                out.write(f"W\tRWGS-F{sample}-{sample}\t{hap}\tcontig1\t0\t6\t>1\n")
                out.write(f"W\tRWGS-F{sample}-{sample}\t{hap}\tcontig1\t3\t9\t>2\n")
        if invalid:
            out.write("W\tRWGS-F1-1\t1\tcontig1\t9\t3\t>2\n")


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        chm, gr = d / "CHM13.gfa.gz", d / "GRCh38.gfa.gz"
        write_gfa(chm, "CHM13")
        write_gfa(gr, "GRCh38")
        env = dict(os.environ, CHM13_GFA=str(chm), GRCH38_GFA=str(gr), OUT=str(d / "cohort"))
        run("bash", str(SCRIPTS / "02_cohort_check.sh"), env=env)
        assert len((d / "cohort/CHM13.samples.txt").read_text().splitlines()) == 22
        for label, graph in (("CHM13", chm), ("GRCh38", gr)):
            output = d / f"{label}.tsv"
            run(sys.executable, str(SCRIPTS / "03_graph_stats.py"), "--input", str(graph), "--output", str(output), "--label", label, "--reference-sample", label)
            metrics = {row["metric"]: row["value"] for row in rows(output)}
            assert int(metrics["graph_bp"]) == 144
            assert int(metrics["ACGT_bp"]) == 96
            assert int(metrics["N_bp"]) == 48
            assert int(metrics["walk_span_total_bp"]) == 672
            assert int(metrics["invalid_walk_coordinates"]) == 0
        cmd = [sys.executable, str(SCRIPTS / "04_walk_coverage.py"), "--chm13", str(chm), "--grch38", str(gr), "--outdir", str(d / "walks")]
        run(*cmd)
        comparisons = rows(d / "walks/walk_coverage_comparison.tsv")
        assert len(comparisons) == 44
        assert all(int(r["CHM13_represented_bp"]) == int(r["GRCh38_represented_bp"]) == 9 for r in comparisons)
        assert sum(int(r["represented_bp"]) for r in rows(d / "walks/CHM13.walk_coverage.tsv")) == 396
        write_gfa(chm, "CHM13", invalid=True)
        run(sys.executable, str(SCRIPTS / "03_graph_stats.py"), "--input", str(chm), "--output", str(d / "bad.tsv"), "--reference-sample", "CHM13", expect=1)
        run(*cmd, expect=1)
    spec = importlib.util.spec_from_file_location("coverage", SCRIPTS / "07_chromosome_completeness.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    assert m.merged(m.cigar_aligned_ref("5M3D4=2I2X1N3M", 0, 100)) == [(0, 5), (8, 14), (15, 18)]
    print("PASS: cohort equivalence, graph metrics, walk unions, invalid-coordinate rejection and CIGAR-aware coverage")


if __name__ == "__main__":
    main()
