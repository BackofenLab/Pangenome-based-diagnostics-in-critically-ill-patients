                      
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

VERSION = "3p2.1-PRECOMPUTED-HPO-CLUSTERS-CORE-SCHEMA-BRIDGE"


def resolve(value: str, config_dir: Path, package_dir: Path) -> Path:
    text = os.path.expandvars(os.path.expanduser(str(value)))
    p = Path(text)
    if p.is_absolute() or re.match(r"^[A-Za-z]:[\\/]", text):
        return p
    c = config_dir / p
    if c.exists():
        return c.resolve()
    u = package_dir / "tools" / "SV_HPO_unified_pipeline" / p
    if u.exists():
        return u.resolve()
    return (package_dir / p).resolve()


def run_cmd(cmd):
    print("\n$ " + " ".join(map(str, cmd)))
    subprocess.run(list(map(str, cmd)), check=True)


def main():
    ap = argparse.ArgumentParser(description="SV/HPO pipeline using fixed HPO clustering bundle; no node analysis")
    ap.add_argument("--config", default=str(Path(__file__).with_name("config.precomputed_hpo.json")))
    ap.add_argument("--skip-qc", action="store_true", help="Skip the standalone input audit (core still rechecks GT/HPRC)")
    args = ap.parse_args()

    package = Path(__file__).resolve().parent
    cfg_path = Path(args.config).expanduser().resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    cdir = cfg_path.parent
    paths = cfg["paths"]

    sv = resolve(paths["sv_input_file"], cdir, package)
    metadata = resolve(paths.get("sample_metadata", "data/sample_patient_metadata.tsv"), cdir, package)
    outdir = resolve(paths["output_dir"], cdir, package)
    hpo_results = resolve(paths["hpo_clustering_results_dir"], cdir, package)

    print("=" * 92)
    print(VERSION)
    print("POLICY")
    print("  * HPO patient clusters are imported from the supplied HPO clustering bundle.")
    print("  * Patient grouping is NOT recalculated.")
    print("  * Hierarchical node analysis is removed/disabled.")
    print("  * Convergence/recurrence is evaluated only in the fixed HPO-cluster analysis.")
    print("  * The recalculated BAM-QC columns are read directly from the SV input table.")
    print("=" * 92)
    print(f"SV input       : {sv}")
    print(f"HPO group file : {hpo_results / 'patient_clusters.csv'}")
    print(f"Output         : {outdir}")

    for label, p in [("SV input", sv), ("metadata", metadata), ("HPO clustering results", hpo_results)]:
        if not p.exists():
            raise FileNotFoundError(f"Missing {label}: {p}")

    if not args.skip_qc:
        qc_dir = outdir / "00_run_info" / "SV_input_QC"
        qc = package / "tools" / "sv_input_qc.py"
        cmd = [sys.executable, qc, "--sv", sv, "--metadata", metadata, "--outdir", qc_dir]
        if bool(cfg.get("runtime", {}).get("sv_input_qc_fail_on_error", True)):
            cmd.append("--fail-on-error")
        run_cmd(cmd)

    unified = package / "tools" / "SV_HPO_unified_pipeline" / "run_unified_sv_hpo.py"
    run_cmd([sys.executable, unified, "--config", cfg_path])

    print("\n[OK] Completed. No node-walk outputs were generated.")


if __name__ == "__main__":
    main()
