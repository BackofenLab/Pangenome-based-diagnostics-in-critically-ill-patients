#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

STATES = ("Hap", "Col", "Dup", "Err", "Unk")
ALIASES = {
    "hap": "Hap", "haploid": "Hap",
    "col": "Col", "collapsed": "Col",
    "dup": "Dup", "duplicated": "Dup",
    "err": "Err", "error": "Err",
    "unk": "Unk", "unknown": "Unk",
}


def parse_args():
    p = argparse.ArgumentParser(description="Summarize cohort HMM-Flagger outputs")
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--strict", action="store_true")
    p.add_argument("--layout", choices=("trio", "per-haplotype"), default="trio",
                   help="Combined diploid mapping with split beds, or legacy separate haplotype runs")
    return p.parse_args()


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def parse_id(name):
    m = re.fullmatch(r"(.+)_(hap[12])", name)
    return m.groups() if m else (None, None)


def read_whole_genome(path):
    lengths = {}
    issues = []
    if not path.is_file():
        return lengths, issues
    with path.open() as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip().split("\t")
            if len(f) < 3:
                issues.append(("INVALID_WHOLE_GENOME_RECORD", f"line {n}: <3 columns"))
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                issues.append(("INVALID_WHOLE_GENOME_RECORD", f"line {n}: noninteger coordinates"))
                continue
            if start < 0 or end <= start:
                issues.append(("INVALID_WHOLE_GENOME_RECORD", f"line {n}: {start}-{end}"))
                continue
            lengths[f[0]] = max(lengths.get(f[0], 0), end)
    return lengths, issues


def union_length(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    total = 0
    s, e = intervals[0]
    for ns, ne in intervals[1:]:
        if ns <= e:
            e = max(e, ne)
        else:
            total += e - s
            s, e = ns, ne
    return total + e - s


def read_flagger_bed(path, contig_lengths):
    state_bases = defaultdict(int)
    state_n = defaultdict(int)
    by_contig = defaultdict(list)
    issues = []

    if not path.is_file():
        return state_bases, state_n, 0, 0, 0, 0, issues

    with path.open() as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip().split("\t")
            if len(f) < 4:
                issues.append(("INVALID_FLAGGER_RECORD", f"line {n}: <4 columns"))
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                issues.append(("INVALID_FLAGGER_RECORD", f"line {n}: noninteger coordinates"))
                continue
            if start < 0 or end <= start:
                issues.append(("INVALID_FLAGGER_RECORD", f"line {n}: {start}-{end}"))
                continue
            state = ALIASES.get(f[3].strip().lower())
            if state is None:
                state = "Other"
                issues.append(("UNKNOWN_FLAGGER_STATE", f"line {n}: {f[3]}"))

            contig = f[0]
            if contig_lengths:
                if contig not in contig_lengths:
                    issues.append(("CONTIG_NOT_IN_WHOLE_GENOME", f"line {n}: {contig}"))
                elif end > contig_lengths[contig]:
                    issues.append(("COORDINATE_OUT_OF_BOUNDS", f"line {n}: {contig}:{start}-{end}"))

            state_bases[state] += end - start
            state_n[state] += 1
            by_contig[contig].append((start, end))

    covered = 0
    overlap = 0
    internal_gap = 0
    for records in by_contig.values():
        records.sort()
        covered += union_length(records)
        prev_end = None
        for start, end in records:
            if prev_end is not None:
                if start < prev_end:
                    overlap += min(prev_end, end) - start
                elif start > prev_end:
                    internal_gap += start - prev_end
            prev_end = end if prev_end is None else max(prev_end, end)

    return state_bases, state_n, covered, overlap, internal_gap, len(by_contig), issues


def pct(x, total):
    return 0.0 if total <= 0 else 100.0 * x / total


def qc_flag(row):
    if row["missing_required_files"] != "NONE":
        return "INCOMPLETE"
    if row["validation_issue_count"] > 0 or row["overlap_bases"] > 0:
        return "INVALID_OR_REVIEW"
    if row["classified_coverage_pct_num"] < 99.0:
        return "REVIEW_COVERAGE"
    if row["err_pct_num"] > 1.0 or row["hap_pct_num"] < 85.0 or row["col_pct_num"] > 15.0 or row["dup_pct_num"] > 10.0:
        return "GLOBAL_POOR"
    if row["err_pct_num"] > 0.5 or row["hap_pct_num"] < 90.0 or row["col_pct_num"] > 10.0 or row["dup_pct_num"] > 5.0:
        return "GLOBAL_REVIEW"
    if row["err_pct_num"] <= 0.1 and row["hap_pct_num"] >= 95.0 and row["col_pct_num"] <= 5.0 and row["dup_pct_num"] <= 2.0:
        return "GLOBAL_STRONG"
    return "GLOBAL_ACCEPTABLE"


def main():
    args = parse_args()
    root = args.root.resolve()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    if not root.is_dir():
        raise SystemExit(f"Results directory does not exist: {root}")
    manifest, summary, long_rows, issues_out = [], [], [], []
    sample_haps = defaultdict(set)
    entries = []
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        if args.layout == "trio":
            if not ((d / "assembly").is_dir() or (d / "whole_genome.bed").exists() or (d / "hmm_flagger_outputs").is_dir()):
                continue
            entries.extend((d, d.name, hap) for hap in ("hap1", "hap2"))
        else:
            sample, hap = parse_id(d.name)
            if sample and (d / "hmm_flagger_outputs").is_dir():
                entries.append((d, sample, hap))
    if not entries:
        raise SystemExit("No assembly results found for the specified layout")

    for d, sample_id, hap in entries:
        assembly_id = f"{sample_id}_{hap}"
        if args.layout == "trio":
            suffix = "paternal" if hap == "hap1" else "maternal"
            bed = d / "hmm_flagger_outputs" / f"final_flagger_prediction.{suffix}.bed"
            whole = d / f"whole_genome.{hap}.bed"
            flagstat = d / "mapping" / f"{sample_id}.flagstat.txt"
            log = d / "logs" / f"{sample_id}.trio_flagger.log"
        else:
            bed = d / "hmm_flagger_outputs" / "final_flagger_prediction.bed"
            whole = d / "whole_genome.bed"
            flagstat = d / "mapping" / f"{assembly_id}.flagstat.txt"
            log = d / "logs" / f"{assembly_id}.flagger.log"
        pred_sum = d / "hmm_flagger_outputs" / "prediction_summary_final.tsv"
        cov = d / "coverage_file.cov.gz"
        cov_idx = d / "coverage_file.cov.gz.index"
        json_path = d / "annotations_path.json"
        required = {"final_flagger_prediction.bed": bed, "prediction_summary_final.tsv": pred_sum, "whole_genome.bed": whole}
        missing = [name for name, path in required.items() if not path.is_file() or path.stat().st_size == 0]
        if not missing:
            sample_haps[sample_id].add(hap)
        else:
            sample_haps[sample_id]  # retain incomplete sample

        manifest.append({
            "sample_id": sample_id, "haplotype": hap, "assembly_id": assembly_id,
            "assembly_directory": str(d),
            "flagger_prediction_bed": str(bed) if bed.is_file() else "NA",
            "prediction_summary": str(pred_sum) if pred_sum.is_file() else "NA",
            "whole_genome_bed": str(whole) if whole.is_file() else "NA",
            "coverage_file": str(cov) if cov.is_file() else "NA",
            "coverage_index": str(cov_idx) if cov_idx.is_file() else "NA",
            "annotations_json": str(json_path) if json_path.is_file() else "NA",
            "flagstat_file": str(flagstat) if flagstat.is_file() else "NA",
            "flagger_log": str(log) if log.is_file() else "NA",
            "missing_required_files": ",".join(missing) if missing else "NONE",
        })

        contig_lengths, whole_issues = read_whole_genome(whole)
        state_bases, state_n, covered, overlap, gaps, n_flagger_contigs, bed_issues = read_flagger_bed(bed, contig_lengths)
        assembly_total = sum(contig_lengths.values())
        all_issues = whole_issues + bed_issues
        for typ, detail in all_issues:
            issues_out.append({"sample_id": sample_id, "haplotype": hap, "assembly_id": assembly_id, "issue_type": typ, "details": detail})
        for name in missing:
            issues_out.append({"sample_id": sample_id, "haplotype": hap, "assembly_id": assembly_id, "issue_type": "MISSING_REQUIRED_FILE", "details": name})

        row = {
            "sample_id": sample_id, "haplotype": hap, "assembly_id": assembly_id,
            "assembly_total_bases": assembly_total,
            "whole_genome_contigs": len(contig_lengths),
            "flagger_contigs": n_flagger_contigs,
            "classified_union_bases": covered,
            "classified_coverage_pct_num": pct(covered, assembly_total),
            "unclassified_bases": max(0, assembly_total - covered),
            "overlap_bases": overlap,
            "internal_gap_bases": gaps,
            "validation_issue_count": len(all_issues),
            "missing_required_files": ",".join(missing) if missing else "NONE",
        }

        total_intervals = 0
        for state in STATES:
            key = state.lower()
            bases = int(state_bases.get(state, 0))
            intervals = int(state_n.get(state, 0))
            row[f"{key}_bases"] = bases
            row[f"{key}_pct_num"] = pct(bases, assembly_total)
            row[f"{key}_intervals"] = intervals
            total_intervals += intervals
            long_rows.append({
                "sample_id": sample_id, "haplotype": hap, "assembly_id": assembly_id,
                "state": state, "bases": bases,
                "percentage_of_assembly": f"{pct(bases, assembly_total):.6f}",
                "interval_count": intervals,
            })

        row["other_bases"] = int(state_bases.get("Other", 0))
        row["other_pct_num"] = pct(row["other_bases"], assembly_total)
        row["other_intervals"] = int(state_n.get("Other", 0))
        row["total_intervals"] = total_intervals + row["other_intervals"]
        row["global_qc_flag"] = qc_flag(row)

        for key in ("classified_coverage_pct", "hap_pct", "col_pct", "dup_pct", "err_pct", "unk_pct", "other_pct"):
            row[key] = f"{row[key + '_num']:.6f}"
            del row[key + "_num"]

        summary.append(row)

    completeness = []
    for sample_id in sorted(sample_haps):
        h = sample_haps[sample_id]
        completeness.append({
            "sample_id": sample_id,
            "has_hap1": "YES" if "hap1" in h else "NO",
            "has_hap2": "YES" if "hap2" in h else "NO",
            "haplotype_count": len(h),
            "complete_pair": "YES" if {"hap1", "hap2"}.issubset(h) else "NO",
        })

    manifest_fields = ["sample_id","haplotype","assembly_id","assembly_directory","flagger_prediction_bed","prediction_summary","whole_genome_bed","coverage_file","coverage_index","annotations_json","flagstat_file","flagger_log","missing_required_files"]
    summary_fields = [
        "sample_id","haplotype","assembly_id","assembly_total_bases","whole_genome_contigs","flagger_contigs",
        "classified_union_bases","classified_coverage_pct","unclassified_bases","overlap_bases","internal_gap_bases",
        "hap_bases","hap_pct","hap_intervals","col_bases","col_pct","col_intervals",
        "dup_bases","dup_pct","dup_intervals","err_bases","err_pct","err_intervals",
        "unk_bases","unk_pct","unk_intervals","other_bases","other_pct","other_intervals",
        "total_intervals","validation_issue_count","missing_required_files","global_qc_flag"
    ]
    long_fields = ["sample_id","haplotype","assembly_id","state","bases","percentage_of_assembly","interval_count"]
    issue_fields = ["sample_id","haplotype","assembly_id","issue_type","details"]
    comp_fields = ["sample_id","has_hap1","has_hap2","haplotype_count","complete_pair"]

    write_tsv(outdir / "flagger_file_manifest.tsv", manifest, manifest_fields)
    write_tsv(outdir / "flagger_assembly_qc_summary.tsv", summary, summary_fields)
    write_tsv(outdir / "flagger_state_summary_long.tsv", long_rows, long_fields)
    write_tsv(outdir / "flagger_validation_issues.tsv", issues_out, issue_fields)
    write_tsv(outdir / "flagger_sample_completeness.tsv", completeness, comp_fields)

    readme = f"""HMM-Flagger cohort summary\n===========================\n\nSource: {root}\n\nPrimary file: flagger_assembly_qc_summary.tsv\nOne row per haplotype assembly. Percentages are base-level percentages calculated against whole_genome.bed.\n\nOperational global flags are heuristic QC labels, not clinical standards:\nGLOBAL_STRONG: err<=0.1%, hap>=95%, col<=5%, dup<=2%\nGLOBAL_REVIEW: err>0.5%, hap<90%, col>10%, or dup>5%\nGLOBAL_POOR: err>1%, hap<85%, col>15%, or dup>10%\nREVIEW_COVERAGE: classified coverage <99%\nINVALID_OR_REVIEW: malformed/unknown/out-of-bound records or overlapping intervals\nINCOMPLETE: required file missing\n\nFor novel-sequence candidates, use final_flagger_prediction.bed in assembly coordinates; the global summary is background QC only.\n"""
    (outdir / "README_flagger_summary.txt").write_text(readme)

    print(f"Assemblies found: {len(entries)}")
    print(f"Samples found: {len(sample_haps)}")
    print(f"Issues found: {len(issues_out)}")
    print(outdir / "flagger_assembly_qc_summary.tsv")

    if args.strict and issues_out:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
