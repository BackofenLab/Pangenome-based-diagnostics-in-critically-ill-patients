                      
"""Standalone GENCODE GTF validator for AnnotSV full+split TSV files."""
from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd

from _engine.gtf_genomic_validation import annotate_annotsv_with_gtf


def main():
    ap = argparse.ArgumentParser(
        description="Independently validate AnnotSV genomic regions/genes against a GENCODE GTF"
    )
    ap.add_argument("-i", "--input", required=True, help="AnnotSV full+split TSV")
    ap.add_argument("-g", "--gtf", required=True, help="GENCODE GTF or GTF.gz (same genome build)")
    ap.add_argument("-o", "--output-prefix", required=True, help="Output prefix")
    ap.add_argument("--bin-size", type=int, default=100000, help="Interval-index bin size (default 100000)")
    ap.add_argument("--no-cds", action="store_true", help="Skip CDS indexing; exon/gene validation remains enabled")
    args = ap.parse_args()

    inp = Path(args.input)
    gtf = Path(args.gtf)
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    print(f"Reading AnnotSV TSV: {inp}")
    df = pd.read_csv(inp, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    print(f"Rows: {len(df):,}; unique AnnotSV_ID: {df['AnnotSV_ID'].nunique():,}")
    print(f"Loading/indexing GTF: {gtf}")

    annotated, events, summary = annotate_annotsv_with_gtf(
        df,
        gtf_path=gtf,
        event_id_col="AnnotSV_ID",
        bin_size=args.bin_size,
        include_cds=not args.no_cds,
    )

    annotated_path = Path(str(prefix) + ".all_rows.gtf_validated.tsv")
    event_path = Path(str(prefix) + ".events.gtf_validation.tsv")
    summary_path = Path(str(prefix) + ".summary.tsv")
    split_path = Path(str(prefix) + ".split_vs_gtf.tsv")
    disagree_path = Path(str(prefix) + ".split_disagreements.tsv")

    annotated.to_csv(annotated_path, sep="\t", index=False)
    events.to_csv(event_path, sep="\t", index=False)
    summary.to_csv(summary_path, sep="\t", index=False)

    mode = annotated.get("Annotation_mode", pd.Series("full", index=annotated.index)).astype(str).str.lower()
    split = annotated.loc[mode.eq("split")].copy()
    review_cols = [c for c in [
        "AnnotSV_ID", "Annotation_mode", "SV_chrom", "SV_start", "SV_end", "SV_length", "SV_type",
        "Gene_name", "Tx", "Tx_start", "Tx_end", "Exon_count", "Location", "Location2",
        "Intersect_start", "Intersect_end", "gtf_region_class", "gtf_region_detail",
        "gtf_overlaps_gene", "gtf_overlaps_exon", "gtf_overlaps_CDS",
        "gtf_gene_names", "gtf_gene_ids", "gtf_gene_biotypes", "gtf_gene_class_simple",
        "gtf_gene_class_detail", "gtf_protein_coding_genes", "gtf_non_coding_genes",
        "gtf_gene_region_map", "gtf_gene_type_map", "gtf_row_gene_region", "gtf_row_gene_biotype",
        "annotsv_region_from_Location", "gtf_annotsv_gene_agreement", "gtf_annotsv_matched_genes",
        "gtf_annotsv_region_agreement", "gtf_validation_status", "gtf_nearest_gene",
        "gtf_nearest_gene_distance_bp", "gtf_nearest_gene_direction",
    ] if c in split.columns]
    split[review_cols].to_csv(split_path, sep="\t", index=False)

    disagreement = split.loc[
        split.get("gtf_annotsv_gene_agreement", "").eq("MISMATCH") |
        split.get("gtf_annotsv_region_agreement", "").eq("MISMATCH")
    ].copy()
    disagreement[review_cols].to_csv(disagree_path, sep="\t", index=False)

    print("\nEvent-level GTF region counts:")
    print(events["gtf_region_class"].value_counts(dropna=False).to_string())
    print("\nEvent-level simple gene-class counts:")
    print(events["gtf_gene_class_simple"].value_counts(dropna=False).to_string())
    if len(split):
        print("\nSplit-row AnnotSV vs GTF region agreement:")
        print(split["gtf_annotsv_region_agreement"].value_counts(dropna=False).to_string())
        print("\nSplit-row AnnotSV vs GTF gene agreement:")
        print(split["gtf_annotsv_gene_agreement"].value_counts(dropna=False).to_string())
    print("\nWrote:")
    for p in [annotated_path, event_path, summary_path, split_path, disagree_path]:
        print(f"  {p}")


if __name__ == "__main__":
    main()
