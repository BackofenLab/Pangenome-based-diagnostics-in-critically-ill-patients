                      
"""Split-aware AnnotSV helpers retained for SV-HPO v6p2.

The read-validation TSV is event-level/full-only.  The AnnotSV annotation master
may contain one ``full`` row plus many ``split`` gene/transcript rows per event.
This module keeps those layers separate:

* confirmation TSV -> event/read-confidence truth
* full+split AnnotSV -> annotation truth
* HPO analysis -> split rows when available, otherwise full-row fallback

Split rows are NEVER treated as independent SV events.
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable, Mapping, Optional, Sequence, Tuple
import numpy as np
import pandas as pd

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def clean(x, default=""):
    if x is None:
        return default
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def _norm_mode(x):
    s = clean(x, "full").lower()
    if s not in {"full", "split"}:
        return s or "full"
    return s


def _canon_text_num(x):
    """Canonical string form for coordinate/length audit comparisons."""
    if pd.isna(x):
        return "."
    try:
        f = float(x)
        if np.isfinite(f) and f.is_integer():
            return str(int(f))
    except Exception:
        pass
    return clean(x, ".")


def build_full_split_catalog(
    annotation_path: Path | str,
    confirmation_path: Path | str,
    event_id_col: str = "AnnotSV_ID",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Return all AnnotSV full+split rows enriched with event-level confirmation.

    Overlapping biological annotation columns are retained from the annotation
    master.  Confirmation-only columns (read confidence, technical metrics,
    ``sv_uid``, etc.) are added by event ID.  Coordinate/type agreement is
    explicitly audited.
    """
    ann = pd.read_csv(annotation_path, sep="\t", low_memory=False)
    conf = pd.read_csv(confirmation_path, sep="\t", low_memory=False)

    if event_id_col not in ann.columns:
        raise KeyError(f"Full+split annotation file lacks {event_id_col!r}")
    if event_id_col not in conf.columns:
        raise KeyError(f"Confirmation file lacks {event_id_col!r}")

    ann[event_id_col] = ann[event_id_col].astype(str)
    conf[event_id_col] = conf[event_id_col].astype(str)

    if conf[event_id_col].duplicated().any():
        dup = conf.loc[conf[event_id_col].duplicated(), event_id_col].head(20).tolist()
        raise ValueError(
            "Confirmation TSV must be one event row per AnnotSV_ID before the "
            f"full+split merge. Duplicate IDs include: {dup}"
        )

    if "Annotation_mode" not in ann.columns:
        ann["Annotation_mode"] = "full"
    ann["Annotation_mode"] = ann["Annotation_mode"].map(_norm_mode)

                                             
    comp = (
        ann.groupby(event_id_col)["Annotation_mode"]
        .agg(
            annotation_rows="size",
            full_rows=lambda s: int((s == "full").sum()),
            split_rows=lambda s: int((s == "split").sum()),
        )
        .reset_index()
    )
    comp["has_full_annotation"] = comp["full_rows"].gt(0)
    comp["has_split_annotation"] = comp["split_rows"].gt(0)

                                                                        
    audit_cols = [
        c for c in ["SV_chrom", "SV_start", "SV_end", "SV_length", "SV_type"]
        if c in conf.columns
    ]
    audit = conf[[event_id_col] + audit_cols].copy()
    audit = audit.rename(columns={c: f"confirmation__{c}" for c in audit_cols})

    ann = ann.merge(audit, on=event_id_col, how="left", validate="many_to_one")

                                                                            
                                                                             
                                                                           
                                                  
    comparison_series = {}
    for c in audit_cols:
        ac = c
        cc = f"confirmation__{c}"
        if ac in ann.columns:
            flag = f"annotation_confirmation_{c}_match"
            comparison_series[flag] = ann[ac].map(_canon_text_num).eq(
                ann[cc].map(_canon_text_num)
            )

    if comparison_series:
        comparison_df = pd.DataFrame(comparison_series, index=ann.index)
        comparison_df["annotation_confirmation_event_fields_match"] = comparison_df.all(axis=1)
        ann = pd.concat([ann, comparison_df], axis=1).copy()
    else:
        ann = pd.concat([
            ann,
            pd.DataFrame({"annotation_confirmation_event_fields_match": True}, index=ann.index),
        ], axis=1).copy()

                                                                          
                                             
    confirmation_only = [c for c in conf.columns if c not in ann.columns and c != event_id_col]
    if confirmation_only:
        ann = ann.merge(
            conf[[event_id_col] + confirmation_only],
            on=event_id_col,
            how="left",
            validate="many_to_one",
        )

    ann = ann.merge(comp, on=event_id_col, how="left", validate="many_to_one")

    confirmation_match_mask = (
        ann["annotation_confirmation_event_fields_match"]
        .eq(True)
        .fillna(False)
        .astype(bool)
    )
    audit_summary = pd.DataFrame([
        {"metric": "annotation_rows_total", "value": len(ann)},
        {"metric": "annotation_events_total", "value": ann[event_id_col].nunique()},
        {"metric": "annotation_full_rows", "value": int(ann["Annotation_mode"].eq("full").sum())},
        {"metric": "annotation_split_rows", "value": int(ann["Annotation_mode"].eq("split").sum())},
        {"metric": "events_with_full", "value": int(comp["has_full_annotation"].sum())},
        {"metric": "events_with_split", "value": int(comp["has_split_annotation"].sum())},
        {"metric": "events_split_without_full", "value": int((comp["has_split_annotation"] & ~comp["has_full_annotation"]).sum())},
        {"metric": "annotation_rows_with_confirmation_match", "value": int(confirmation_match_mask.sum())},
        {"metric": "annotation_rows_with_confirmation_mismatch", "value": int((~confirmation_match_mask).sum())},
        {"metric": "annotation_events_missing_in_confirmation", "value": int(ann.loc[ann.get("sv_uid", pd.Series(index=ann.index, dtype=object)).isna(), event_id_col].nunique()) if "sv_uid" in ann.columns else int((~ann[event_id_col].isin(conf[event_id_col])).sum())},
    ])

    return ann, audit_summary


def select_gene_analysis_annotations(
    catalog: pd.DataFrame,
    event_id_col: str = "AnnotSV_ID",
    prefer_split_when_available: bool = True,
) -> pd.DataFrame:
    """Select rows used for gene/HPO analysis without losing the full catalog.

    Default behavior:
      * events with split rows -> use split rows only for gene/transcript analysis
      * events without split rows -> use full row(s) as a fallback
    """
    x = catalog.copy()
    if "Annotation_mode" not in x.columns:
        x["Annotation_mode"] = "full"
    x["Annotation_mode"] = x["Annotation_mode"].map(_norm_mode)

    has_split = x.groupby(event_id_col)["Annotation_mode"].transform(lambda s: (s == "split").any())
    x["event_has_split_annotation"] = has_split

    if prefer_split_when_available:
        keep = (has_split & x["Annotation_mode"].eq("split")) | (~has_split & x["Annotation_mode"].eq("full"))
        x = x[keep].copy()
        x["annotation_selection_for_hpo"] = np.where(
            x["Annotation_mode"].eq("split"),
            "SPLIT_PREFERRED",
            "FULL_FALLBACK_NO_SPLIT",
        )
    else:
        x["annotation_selection_for_hpo"] = "ALL_ANNOTATIONS"

    return x


REGION_SEVERITY = {
    "exonic": 6,
    "coding": 6,
    "transcript_boundary": 5,
    "mixed_spanning": 4,
    "intronic": 3,
    "utr": 3,
    "upstream_downstream": 2,
    "intergenic": 1,
    "other": 0,
}


def collapse_transcripts_to_gene_level(
    transcript_rows: pd.DataFrame,
    group_cols: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    """Collapse transcript/split rows to one patient×event×gene row.

    A representative row is selected by region severity, frameshift status,
    CDS overlap and transcript overlap.  All transcript/location detail is also
    aggregated into explicit ``*_all`` columns for later locus review.
    """
    if transcript_rows is None or transcript_rows.empty:
        return transcript_rows.copy()

    x = transcript_rows.copy()
    if group_cols is None:
        group_cols = [c for c in ["patient_id", "sample_id", "_event_key_v4", "Gene_name"] if c in x.columns]
    group_cols = list(group_cols)
    if not group_cols:
        raise ValueError("Could not determine transcript-collapse grouping columns")

    region = x.get("region_class", pd.Series("other", index=x.index)).astype(str).str.lower()
    x["_annotation_region_severity"] = region.map(REGION_SEVERITY).fillna(0).astype(int)
    x["_annotation_frameshift_score"] = x.get("Frameshift", pd.Series("", index=x.index)).astype(str).str.lower().isin({"yes", "true", "1", "frameshift"}).astype(int)
    cds_source = x["Overlapped_CDS_length"] if "Overlapped_CDS_length" in x.columns else pd.Series(0, index=x.index)
    tx_source = x["Overlapped_tx_length"] if "Overlapped_tx_length" in x.columns else pd.Series(0, index=x.index)
    x["_annotation_cds_overlap"] = pd.to_numeric(cds_source, errors="coerce").fillna(0)
    x["_annotation_tx_overlap"] = pd.to_numeric(tx_source, errors="coerce").fillna(0)

    sort_cols = group_cols + [
        "_annotation_region_severity",
        "_annotation_frameshift_score",
        "_annotation_cds_overlap",
        "_annotation_tx_overlap",
    ]
    asc = [True] * len(group_cols) + [False, False, False, False]
    ordered = x.sort_values(sort_cols, ascending=asc, kind="stable")
    representative = ordered.drop_duplicates(group_cols, keep="first").copy()

    def uniq_join(s, limit=100):
        vals = []
        seen = set()
        for v in s:
            z = clean(v, "")
            if not z or z in seen:
                continue
            seen.add(z); vals.append(z)
            if len(vals) >= limit:
                break
        return ";".join(vals) if vals else "."

    agg_spec = {}
    for c, outc in [
        ("Annotation_mode", "annotation_modes_all"),
        ("Tx", "Tx_all"),
        ("Tx_version", "Tx_version_all"),
        ("Location", "Location_all"),
        ("Location2", "Location2_all"),
        ("Nearest_SS_type", "Nearest_SS_type_all"),
    ]:
        if c in x.columns:
            agg_spec[outc] = (c, uniq_join)

    if "Tx" in x.columns:
        agg_spec["transcript_annotation_rows_n"] = ("Tx", "size")
    else:
        agg_spec["transcript_annotation_rows_n"] = (group_cols[0], "size")

    if "Intersect_start" in x.columns:
        x["_Intersect_start_num"] = pd.to_numeric(x["Intersect_start"], errors="coerce")
        agg_spec["Intersect_start_min"] = ("_Intersect_start_num", "min")
    if "Intersect_end" in x.columns:
        x["_Intersect_end_num"] = pd.to_numeric(x["Intersect_end"], errors="coerce")
        agg_spec["Intersect_end_max"] = ("_Intersect_end_num", "max")
    if "Overlapped_CDS_length" in x.columns:
        agg_spec["Overlapped_CDS_length_max"] = ("_annotation_cds_overlap", "max")
    if "Overlapped_tx_length" in x.columns:
        agg_spec["Overlapped_tx_length_max"] = ("_annotation_tx_overlap", "max")
    if "Frameshift" in x.columns:
        agg_spec["any_frameshift"] = ("_annotation_frameshift_score", "max")

    aggregate = x.groupby(group_cols, dropna=False).agg(**agg_spec).reset_index()
    representative = representative.merge(aggregate, on=group_cols, how="left", validate="one_to_one")
    representative["annotation_level_for_ranking"] = "GENE_COLLAPSED_FROM_TRANSCRIPTS"

    return representative.drop(
        columns=[
            "_annotation_region_severity", "_annotation_frameshift_score",
            "_annotation_cds_overlap", "_annotation_tx_overlap",
            "_Intersect_start_num", "_Intersect_end_num",
        ],
        errors="ignore",
    )
