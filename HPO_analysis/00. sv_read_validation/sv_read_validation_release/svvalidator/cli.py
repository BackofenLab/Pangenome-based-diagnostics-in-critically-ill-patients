import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import pandas as pd

from . import __version__
from .config import (
    BP_TOLERANCE,
    LENGTH_RELATIVE_TOLERANCE, PER_SV_PLOTS_TOP_N,
    WINDOW,
)
from .io import check_inputs, load_sv_table
from .plots import make_all_plots
from .repeats import RepeatIndex
from .scoring import add_sample_scores, summarize_cohort
from .worker import analyze_sample_task


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Validate SWave/AnnotSV SVs against cohort ONT BAMs "
            "with repeat-aware cohort confidence scoring."
        )
    )
    p.add_argument("--sv-tsv", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--repeats", type=Path, required=True)
    p.add_argument("--bam-root", type=Path, required=True)
    p.add_argument("--output", type=Path, default=Path("sv_read_validation"))
    p.add_argument("--bam-suffix", default=".hg38.aligned.sorted.bam",
                   help="Filename suffix after sample identifier in each sample directory.")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--window", type=int, default=WINDOW)
    p.add_argument("--bp-tolerance", type=int, default=BP_TOLERANCE)
    p.add_argument(
        "--length-relative-tolerance",
        type=float,
        default=LENGTH_RELATIVE_TOLERANCE,
    )
    p.add_argument("--limit", type=int, default=None)
    p.add_argument("--chrom", type=str, default=None)
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--no-read-evidence", action="store_true")
    p.add_argument(
        "--per-sv-plots-top-n",
        type=int,
        default=PER_SV_PLOTS_TOP_N,
    )
    return p.parse_args()


def main():
    args = parse_args()
    print(f"[svvalidator] version {__version__}")

    problems, bams = check_inputs(
        args.sv_tsv,
        args.reference,
        args.repeats,
        args.bam_root,
        args.bam_suffix,
    )

    print(f"[inputs] SV TSV: {args.sv_tsv}")
    print(f"[inputs] FASTA: {args.reference}")
    print(f"[inputs] repeats: {args.repeats}")
    print(f"[inputs] BAM root: {args.bam_root}")
    print(f"[inputs] BAMs discovered: {len(bams)}")

    if problems:
        print("\n[input problems]", file=sys.stderr)
        for item in problems:
            print(f"  - {item}", file=sys.stderr)
        if args.check_only:
            raise SystemExit(1)
        raise SystemExit(
            "Cannot continue until input problems are fixed."
        )

    if args.check_only:
        print("\nAll required inputs and indexes were found.")
        return

    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    (out / "plots").mkdir(exist_ok=True)

    start_time = time.time()

    print("\n[1/7] Loading AnnotSV/SWave table...")
    sv_df, sample_cols = load_sv_table(args.sv_tsv, set(bams))

    if args.chrom:
        chrom = (
            args.chrom
            if args.chrom.startswith("chr")
            else "chr" + args.chrom
        )
        sv_df = sv_df[
            sv_df["SV_chrom"] == chrom
        ].copy()

    if args.limit:
        sv_df = sv_df.head(args.limit).copy()

    if sv_df.empty:
        raise SystemExit("No SVs remain after filtering.")

    samples = sorted(bams)
    print(f"Unique SVs to analyze: {len(sv_df):,}")
    print(f"Samples with BAMs: {len(samples)}")
    print(
        "SV x sample evaluations: "
        f"{len(sv_df) * len(samples):,}"
    )

    print("\n[2/7] Building/loading RepeatMasker index...")
    repeat_index = RepeatIndex.from_tsv(args.repeats)

    repeat_rows = []
    for sv in sv_df.to_dict("records"):
        ann = repeat_index.annotate_sv(
            sv["SV_chrom"],
            sv["SV_start"],
            sv["SV_end"],
            sv["SV_type"],
        )
        repeat_rows.append({
            "sv_uid": sv["sv_uid"],
            **ann,
        })

    repeat_df = pd.DataFrame(repeat_rows)
    repeat_df.to_csv(
        out / "SV_repeat_context.tsv",
        sep="\t",
        index=False,
    )

    print("\n[3/7] Running cohort BAM evidence analysis...")
    sv_records = sv_df.to_dict("records")
    kwargs = {
        "bp_tolerance": args.bp_tolerance,
        "length_relative_tolerance": (
            args.length_relative_tolerance
        ),
        "window": args.window,
    }

    tasks = [
        (
            sample,
            str(bams[sample]),
            sv_records,
            kwargs,
        )
        for sample in samples
    ]

    all_sample_rows = []
    all_read_rows = []

    workers = max(1, min(args.workers, len(tasks)))

    if workers == 1:
        iterator = map(analyze_sample_task, tasks)
        for i, (sample_rows, read_rows) in enumerate(
            iterator, 1
        ):
            all_sample_rows.extend(sample_rows)
            if not args.no_read_evidence:
                all_read_rows.extend(read_rows)
            print(
                f"  completed sample {i}/{len(tasks)}"
            )
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=workers) as pool:
            iterator = pool.imap_unordered(
                analyze_sample_task, tasks
            )
            for i, (sample_rows, read_rows) in enumerate(
                iterator, 1
            ):
                all_sample_rows.extend(sample_rows)
                if not args.no_read_evidence:
                    all_read_rows.extend(read_rows)
                print(
                    f"  completed sample {i}/{len(tasks)}"
                )

    sample_df = pd.DataFrame(all_sample_rows)

    print("\n[4/7] Calculating sample-level evidence scores...")
    sample_df = add_sample_scores(sample_df)

    sample_df.to_csv(
        out / "SV_sample_evidence.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    if not args.no_read_evidence:
        read_df = pd.DataFrame(all_read_rows)
        read_df.to_csv(
            out / "per_read_evidence.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip",
        )

    print(
        "\n[5/7] Calculating cohort confidence "
        "and artifact risk..."
    )
    cohort_df = summarize_cohort(
        sample_df, repeat_df
    )
    cohort_df.to_csv(
        out / "SV_cohort_confidence.tsv",
        sep="\t",
        index=False,
    )

    print(
        "\n[6/7] Appending read confidence "
        "to AnnotSV representative rows..."
    )
    merge_keys = [
        "sv_uid", "AnnotSV_ID", "SV_chrom",
        "SV_start", "SV_end", "SV_type", "SV_length"
    ]
    merged = sv_df.merge(
        cohort_df,
        on=merge_keys,
        how="left",
        suffixes=("", "_evidence"),
    )
    merged.to_csv(
        out / "SV_annotated_with_read_confidence.tsv",
        sep="\t",
        index=False,
    )

    print("\n[7/7] Generating terminal-safe plots...")
    make_all_plots(
        sample_df,
        cohort_df,
        out / "plots",
        per_sv_top_n=args.per_sv_plots_top_n,
    )

    runtime = time.time() - start_time
    summary = {
        "version": __version__,
        "sv_count": int(len(sv_df)),
        "sample_count": int(len(samples)),
        "sv_sample_evaluations": int(
            len(sv_df) * len(samples)
        ),
        "runtime_seconds": runtime,
        "parameters": {
            "window": args.window,
            "bp_tolerance": args.bp_tolerance,
            "length_relative_tolerance": args.length_relative_tolerance,
            "bam_suffix": args.bam_suffix,
            "workers": args.workers,
            "limit": args.limit,
            "chrom": args.chrom,
            "no_read_evidence": args.no_read_evidence,
            "per_sv_plots_top_n": args.per_sv_plots_top_n,
        },
    }

    with open(out / "run_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print("\nDone.")
    print(f"Output: {out}")
    print(f"Runtime: {runtime / 60:.1f} min")

    cols = [
        "AnnotSV_ID",
        "SV_type",
        "SV_chrom",
        "SV_start",
        "SV_length",
        "SV_VALIDITY_SCORE",
        "ARTIFACT_RISK_SCORE",
        "bam_strong_carrier_af",
        "DISEASE_PRIORITY_SCORE",
        "TECHNICAL_CONFIDENCE",
    ]

    print("\nTop 15 by disease-priority score:")
    print(
        cohort_df[cols]
        .head(15)
        .to_string(index=False)
    )
