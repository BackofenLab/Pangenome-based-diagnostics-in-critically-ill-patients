#!/usr/bin/env python3
"""Run graph-based structural variant calling with Minigraph and Swave."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


def required_file(path, label):
    path = Path(path).expanduser().resolve()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"{label} is missing or empty: {path}")
    if any(ch.isspace() for ch in str(path)):
        raise ValueError(f"{label} contains whitespace in its path: {path}")
    return path


def read_assemblies(manifest, reference):
    """Read diploid sample IDs and paths relative to the manifest directory."""
    samples = []
    used_ids = set()
    used_paths = {reference}
    used_basenames = {reference.name}

    for line_no, line in enumerate(manifest.read_text(encoding="utf-8-sig").splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 3:
            raise ValueError(f"Manifest line {line_no}: expected sample ID and two FASTA paths")
        sample, *raw_paths = (field.strip() for field in fields)
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample) or sample in used_ids:
            raise ValueError(f"Manifest line {line_no}: invalid or duplicated sample ID: {sample}")
        if not all(raw_paths):
            raise ValueError(f"Manifest line {line_no}: empty haplotype path")

        paths = []
        for raw in raw_paths:
            path = Path(raw).expanduser()
            if not path.is_absolute():
                path = manifest.parent / path
            path = required_file(path, f"{sample} haplotype")
            if path in used_paths:
                raise ValueError(f"Repeated FASTA input: {path}")
            if path.name in used_basenames:
                raise ValueError(f"Duplicate FASTA basename: {path.name}")
            used_paths.add(path)
            used_basenames.add(path.name)
            paths.append(path)

        used_ids.add(sample)
        samples.append((sample, paths))

    if not samples:
        raise ValueError("No samples in the assembly manifest")
    return samples


def executable(name):
    result = shutil.which(name)
    if not result:
        raise ValueError(f"Missing executable on PATH: {name}")
    return result


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_record(path, checksum=False):
    rec = {
        "path": str(path),
        "size_bytes": Path(path).stat().st_size,
    }
    if checksum:
        rec["sha256"] = sha256(path)
    return rec


def capture(cmd, cwd=None):
    """Capture best-effort version or help output without assuming version flags."""
    try:
        p = subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, check=False)
        return {"returncode": p.returncode, "output": p.stdout.strip()}
    except OSError as exc:
        return {"returncode": None, "output": str(exc)}


def verify_cli(swave, subcommand, flags):
    result = capture([sys.executable, str(swave), subcommand, "-h"], cwd=swave.parent)
    if result["returncode"] != 0:
        raise ValueError(f"Swave {subcommand} help failed:\n{result['output']}")
    absent = [flag for flag in flags if flag not in result["output"]]
    if absent:
        raise ValueError(f"Swave {subcommand} lacks expected options: {', '.join(absent)}")


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--swave", required=True, type=Path, help="Local Swave.py from the upstream repository")
    p.add_argument("--manifest", required=True, type=Path, help="Headerless sample ID, hap1, hap2 TSV")
    p.add_argument("--reference", required=True, type=Path, help="Native reference FASTA")
    p.add_argument("--out", required=True, type=Path, help="New or empty output directory")
    p.add_argument("--graph", type=Path, help="Reuse an existing uncompressed Minigraph GFA")
    p.add_argument("--threads", type=int, default=16, help="Threads for Minigraph construction and BED calling")
    bed = p.add_mutually_exclusive_group()
    bed.add_argument("--precompute-beds", action="store_true", help="Generate reference and haplotype Minigraph call BEDs")
    bed.add_argument("--bed-dir", type=Path, help="Reuse existing FASTA-basename.bed files from this directory")
    p.add_argument("--convert", choices=["none", "multiallelic", "split", "both"], default="none",
                   help="Optional path-to-sequence conversion of selected VCFs")
    p.add_argument("--compress", action="store_true", help="BGZF-compress and tabix-index output VCFs")
    p.add_argument("--sha256-inputs", action="store_true", help="Hash all large input genome files")
    p.add_argument("--check-only", action="store_true", help="Validate inputs and CLI without creating outputs")
    return p


def preflight(args):
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    swave = required_file(args.swave, "Swave entry point")
    ref = required_file(args.reference, "Reference FASTA")
    manifest = required_file(args.manifest, "Assembly manifest")
    out = args.out.expanduser().resolve()
    if any(ch.isspace() for ch in str(out)):
        raise ValueError("Output directory path contains whitespace")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"Output directory is not empty: {out}")
    samples = read_assemblies(manifest, ref)
    fastas = [ref] + [path for _, haps in samples for path in haps]
    graph = required_file(args.graph, "Minigraph GFA") if args.graph else None
    if graph is not None and graph.suffix.lower() != ".gfa":
        raise ValueError("--graph must be an uncompressed .gfa file")
    beds = {}
    if args.bed_dir:
        if graph is None:
            raise ValueError("--bed-dir requires --graph; BEDs must match that exact graph")
        for path in fastas:
            beds[path] = required_file(args.bed_dir / (path.name + ".bed"), "Minigraph call BED")
    tools = {name: executable(name) for name in ("minigraph", "gfatools")}
    if args.compress:
        tools.update({name: executable(name) for name in ("bgzip", "tabix")})
    verify_cli(swave, "call", ["--input_path", "--ref_path", "--gfa_source", "--gfa_path", "--output_path"])
    if args.convert != "none":
        verify_cli(swave, "convert_seq", ["--vcf_path", "--gfa_path", "--ref_path"])
    return swave, ref, manifest, out, samples, fastas, graph, beds, tools


def run_pipeline(args, validated):
    swave, ref, manifest, out, samples, fastas, input_graph, beds, tools = validated
    out.mkdir(parents=True, exist_ok=True)
    graph = out / "pangenome.gfa"
    runtime_manifest = out / "assemblies.tsv"
    log = out / "workflow.log"
    provenance = out / "run_manifest.json"

    commands = []
    meta = {
        "status": "running",
        "python_version": sys.version,
        "swave": {
            "entry_point": file_record(swave, checksum=True),
            "git_commit": capture(["git", "-C", str(swave.parent), "rev-parse", "HEAD"]),
            "git_status": capture(["git", "-C", str(swave.parent), "status", "--porcelain", "--untracked-files=no"]),
        },
        "tools": {name: {"path": path, "version": capture([path, "--version"])}
                  for name, path in tools.items()},
        "source_manifest": file_record(manifest, checksum=True),
        "reference": file_record(ref, args.sha256_inputs),
        "samples": [
            {"sample_id": sample, "haplotypes": [file_record(path, args.sha256_inputs) for path in haps]}
            for sample, haps in samples
        ],
        "prebuilt_graph": file_record(input_graph, args.sha256_inputs) if input_graph else None,
        "prebuilt_beds": [file_record(path, args.sha256_inputs) for path in beds.values()],
        "parameters": {
            "threads": args.threads,
            "gfa_source": "minigraph",
            "precompute_beds": args.precompute_beds,
            "convert": args.convert,
            "compress": args.compress,
        },
        "commands": commands,
    }

    def save():
        provenance.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    def run(cmd, cwd, stdout_path=None):
        cmd = [str(x) for x in cmd]
        commands.append({"argv": cmd, "cwd": str(cwd), "stdout_file": str(stdout_path) if stdout_path else None})
        save()
        print("Running:", " ".join(cmd), flush=True)
        with log.open("a", encoding="utf-8") as log_handle:
            log_handle.write(json.dumps(cmd) + "\n")
            log_handle.flush()
            if stdout_path is None:
                subprocess.run(cmd, cwd=cwd, check=True, stdout=log_handle, stderr=subprocess.STDOUT)
            else:
                with Path(stdout_path).open("wb") as target:
                    subprocess.run(cmd, cwd=cwd, check=True, stdout=target, stderr=log_handle)

    def verify_output(path):
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Expected output is missing or empty: {path}")

    save()
    try:
        runtime_manifest.write_text(
            "".join("\t".join([sample, *map(str, haps)]) + "\n" for sample, haps in samples),
            encoding="utf-8",
        )

        if input_graph:
            graph.symlink_to(input_graph)
        else:
            run([tools["minigraph"], "-t", args.threads, "-cxggs", *fastas], out, graph)
        verify_output(graph)
        graph_fasta = out / (graph.name + ".gfa2fa.fa")
        run([tools["gfatools"], "gfa2fa", graph], out, graph_fasta)
        verify_output(graph_fasta)

        if beds:
            for fasta, bed in beds.items():
                (out / (fasta.name + ".bed")).symlink_to(bed)
        elif args.precompute_beds:
            for fasta in fastas:
                bed = out / (fasta.name + ".bed")
                run([tools["minigraph"], "-t", args.threads, "-xasm", "--call", graph, fasta],
                    out, bed)

        run([sys.executable, swave, "call",
             "--input_path", runtime_manifest,
             "--ref_path", ref,
             "--gfa_source", "minigraph",
             "--gfa_path", graph,
             "--output_path", str(out) + os.sep], swave.parent)

        multi = out / "swave.sample_level.vcf"
        split = out / "swave.sample_level.split.vcf"
        for vcf in (multi, split):
            verify_output(vcf)

        vcfs = [multi, split]
        targets = []
        if args.convert in ("multiallelic", "both"):
            targets.append(multi)
        if args.convert in ("split", "both"):
            targets.append(split)
        for vcf in targets:
            run([sys.executable, swave, "convert_seq", "--vcf_path", vcf,
                 "--gfa_path", graph, "--ref_path", ref], swave.parent)
            converted = vcf.with_name(vcf.stem + ".converted.vcf")
            verify_output(converted)
            vcfs.append(converted)

        if args.compress:
            for vcf in vcfs:
                compressed = vcf.with_suffix(vcf.suffix + ".gz")
                run([tools["bgzip"], "-c", vcf], out, compressed)
                verify_output(compressed)
                run([tools["tabix"], "-p", "vcf", compressed], out)
                verify_output(Path(str(compressed) + ".tbi"))

        meta["outputs"] = [file_record(vcf) for vcf in vcfs]
        meta["status"] = "completed"
        save()
        print(f"Completed: {out}", flush=True)
    except Exception as exc:
        meta["status"] = "failed"
        meta["error"] = str(exc)
        save()
        raise


def main():
    p = parser()
    args = p.parse_args()
    try:
        validated = preflight(args)
    except (ValueError, OSError) as exc:
        p.error(str(exc))
    print(f"Preflight passed: {len(validated[4])} samples, {len(validated[5]) - 1} haplotypes")
    if not args.check_only:
        run_pipeline(args, validated)


if __name__ == "__main__":
    main()
