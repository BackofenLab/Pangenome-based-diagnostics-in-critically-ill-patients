                      
"""Independent GTF-based genomic-position validation for the unified SV-HPO pipeline.

The module deliberately does NOT replace AnnotSV annotations.  It adds an
independent GRCh38/GENCODE check based on genomic interval overlap and reports
agreement/disagreement with AnnotSV Location/Location2/Gene_name fields.

Coordinate convention
---------------------
GENCODE GTF coordinates are 1-based inclusive. AnnotSV SV_start/SV_end are
also treated as 1-based inclusive here. Insertions represented by start=end are
validated as a one-base breakpoint locus.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
import gzip
import math
import re

import numpy as np
import pandas as pd

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}


def _clean(x, default="") -> str:
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    s = str(x).strip()
    return default if s.lower() in MISSING else s


def _norm_chrom(x) -> str:
    s = _clean(x, "")
    if s.lower().startswith("chr"):
        s = s[3:]
    return s.upper() if s.upper() in {"X", "Y", "M", "MT"} else s


def _as_int(x) -> Optional[int]:
    try:
        v = int(float(str(x)))
        return v
    except Exception:
        return None


def _parse_gtf_attributes(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for raw in str(text).strip().strip(";").split(";"):
        raw = raw.strip()
        if not raw:
            continue
        if " " in raw:
            key, value = raw.split(None, 1)
            out[key] = value.strip().strip('"')
        elif "=" in raw:
            key, value = raw.split("=", 1)
            out[key.strip()] = value.strip().strip('"')
    return out


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def _uniq_join(values: Iterable[str], sep=";", limit=500) -> str:
    seen = set()
    out = []
    for v in values:
        z = _clean(v, "")
        if not z or z in seen:
            continue
        seen.add(z)
        out.append(z)
        if len(out) >= limit:
            break
    return sep.join(out) if out else "."


def _interval_union_overlap_length(intervals: Iterable[Tuple[int, int]], qstart: int, qend: int) -> int:
    clipped = []
    for s, e in intervals:
        s2, e2 = max(qstart, int(s)), min(qend, int(e))
        if s2 <= e2:
            clipped.append((s2, e2))
    if not clipped:
        return 0
    clipped.sort()
    total = 0
    cs, ce = clipped[0]
    for s, e in clipped[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s, e
    total += ce - cs + 1
    return int(total)


def _simple_gene_class(gene_types: Sequence[str]) -> str:
    types = {_clean(x, "") for x in gene_types if _clean(x, "")}
    if not types:
        return "intergenic"
    has_pc = "protein_coding" in types
    has_non = any(t != "protein_coding" for t in types)
    if has_pc and has_non:
        return "mixed_protein_coding_and_non_coding"
    if has_pc:
        return "protein_coding"
    return "non_coding"


def _gene_type_detail_class(gene_types: Sequence[str]) -> str:
    types = {_clean(x, "") for x in gene_types if _clean(x, "")}
    if not types:
        return "intergenic"
    cats = set()
    for t in types:
        tl = t.lower()
        if t == "protein_coding":
            cats.add("protein_coding")
        elif "pseudogene" in tl:
            cats.add("pseudogene")
        elif tl in {"lncrna", "lincrna", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript"}:
            cats.add("lncRNA/noncoding_transcript")
        elif tl in {"mirna", "snorna", "snrna", "rrna", "trna", "scrna", "misc_rna", "ribozyme", "scaRNA".lower()}:
            cats.add("small/noncoding_RNA")
        else:
            cats.add("other_non_coding")
    return ";".join(sorted(cats))


@dataclass(frozen=True)
class Feature:
    start: int
    end: int
    gene_id: str
    gene_name: str
    gene_type: str
    strand: str


class GTFIntervalIndex:
    """Lightweight binned interval index using only Python standard library.

    It stores gene, exon, and optionally CDS features in configurable genomic
    bins. This avoids adding pybedtools/pyranges as a pipeline dependency.
    """

    def __init__(self, bin_size: int = 100_000, include_cds: bool = True):
        self.bin_size = max(1_000, int(bin_size))
        self.include_cds = bool(include_cds)
        self.bins: Dict[str, Dict[str, Dict[int, List[Feature]]]] = {
            "gene": defaultdict(lambda: defaultdict(list)),
            "exon": defaultdict(lambda: defaultdict(list)),
            "CDS": defaultdict(lambda: defaultdict(list)),
        }
        self.genes_by_start: Dict[str, List[Feature]] = defaultdict(list)
        self.genes_by_end: Dict[str, List[Feature]] = defaultdict(list)
        self._gene_start_values: Dict[str, List[int]] = {}
        self._gene_end_values: Dict[str, List[int]] = {}
        self.feature_counts = {"gene": 0, "exon": 0, "CDS": 0}
        self.gtf_metadata_lines: List[str] = []

    def _add_feature(self, kind: str, chrom: str, feat: Feature) -> None:
        b0 = (feat.start - 1) // self.bin_size
        b1 = (feat.end - 1) // self.bin_size
        for b in range(b0, b1 + 1):
            self.bins[kind][chrom][b].append(feat)
        self.feature_counts[kind] += 1
        if kind == "gene":
            self.genes_by_start[chrom].append(feat)
            self.genes_by_end[chrom].append(feat)

    @classmethod
    def from_gtf(cls, path: Path | str, bin_size: int = 100_000, include_cds: bool = True):
        path = Path(path)
        idx = cls(bin_size=bin_size, include_cds=include_cds)
        wanted = {"gene", "exon"}
        if include_cds:
            wanted.add("CDS")

        with _open_text(path) as fh:
            for line in fh:
                if not line:
                    continue
                if line.startswith("#"):
                    if len(idx.gtf_metadata_lines) < 20:
                        idx.gtf_metadata_lines.append(line.rstrip("\n"))
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom, _source, kind, start, end, _score, strand, _frame, attrs = parts[:9]
                if kind not in wanted:
                    continue
                s = _as_int(start); e = _as_int(end)
                if s is None or e is None:
                    continue
                if e < s:
                    s, e = e, s
                ad = _parse_gtf_attributes(attrs)
                gid = _clean(ad.get("gene_id", ""), ".")
                gname = _clean(ad.get("gene_name", ""), gid)
                gtype = _clean(ad.get("gene_type", ad.get("gene_biotype", "")), "unknown")
                feat = Feature(s, e, gid, gname, gtype, strand)
                idx._add_feature(kind, _norm_chrom(chrom), feat)

        for chrom in list(idx.genes_by_start):
            idx.genes_by_start[chrom].sort(key=lambda f: (f.start, f.end, f.gene_name))
            idx.genes_by_end[chrom].sort(key=lambda f: (f.end, f.start, f.gene_name))
            idx._gene_start_values[chrom] = [f.start for f in idx.genes_by_start[chrom]]
            idx._gene_end_values[chrom] = [f.end for f in idx.genes_by_end[chrom]]
        return idx

    def query(self, kind: str, chrom: str, start: int, end: int) -> List[Feature]:
        chrom = _norm_chrom(chrom)
        if end < start:
            start, end = end, start
        b0 = (start - 1) // self.bin_size
        b1 = (end - 1) // self.bin_size
        found = set()
        chrom_bins = self.bins.get(kind, {}).get(chrom, {})
        for b in range(b0, b1 + 1):
            for feat in chrom_bins.get(b, []):
                if feat.start <= end and feat.end >= start:
                    found.add(feat)
        return sorted(found, key=lambda f: (f.start, f.end, f.gene_name, f.gene_id))

    def nearest_genes(self, chrom: str, start: int, end: int) -> Tuple[str, Optional[int], str]:
        chrom = _norm_chrom(chrom)
        overlaps = self.query("gene", chrom, start, end)
        if overlaps:
            return _uniq_join(f.gene_name for f in overlaps), 0, "overlap"
        if chrom not in self.genes_by_start:
            return ".", None, "none"

        candidates: List[Tuple[int, str, Feature]] = []
        ends = self._gene_end_values[chrom]
        i = bisect_left(ends, start) - 1
        if i >= 0:
            f = self.genes_by_end[chrom][i]
            d = max(0, start - f.end - 1)
            candidates.append((d, "upstream", f))

        starts = self._gene_start_values[chrom]
        j = bisect_right(starts, end)
        if j < len(starts):
            f = self.genes_by_start[chrom][j]
            d = max(0, f.start - end - 1)
            candidates.append((d, "downstream", f))

        if not candidates:
            return ".", None, "none"
        best_d = min(x[0] for x in candidates)
        best = [x for x in candidates if x[0] == best_d]
        return (
            _uniq_join(x[2].gene_name for x in best),
            int(best_d),
            _uniq_join(x[1] for x in best),
        )


def _features_by_gene(features: Sequence[Feature]) -> Dict[str, List[Feature]]:
    out: Dict[str, List[Feature]] = defaultdict(list)
    for f in features:
        out[f.gene_name.upper()].append(f)
    return out


def _event_annotation(idx: GTFIntervalIndex, chrom: str, start: int, end: int) -> Dict[str, object]:
    genes = idx.query("gene", chrom, start, end)
    exons = idx.query("exon", chrom, start, end)
    cds = idx.query("CDS", chrom, start, end) if idx.include_cds else []

    span = max(1, end - start + 1)
    gene_bp = _interval_union_overlap_length(((f.start, f.end) for f in genes), start, end)
    exon_bp = _interval_union_overlap_length(((f.start, f.end) for f in exons), start, end)
    cds_bp = _interval_union_overlap_length(((f.start, f.end) for f in cds), start, end)

    has_exonic = exon_bp > 0
    has_intronic = gene_bp > exon_bp
    has_intergenic = gene_bp < span

    if has_exonic:
        primary = "exonic"
    elif gene_bp > 0:
        primary = "intronic"
    else:
        primary = "intergenic"

    parts = []
    if has_exonic:
        parts.append("exonic_CDS" if cds_bp > 0 else "exonic_nonCDS")
    if has_intronic:
        parts.append("intronic")
    if has_intergenic:
        parts.append("intergenic")
    detail = "+".join(parts) if parts else primary

    gene_types = sorted({f.gene_type for f in genes})
    pc_genes = sorted({f.gene_name for f in genes if f.gene_type == "protein_coding"})
    nc_genes = sorted({f.gene_name for f in genes if f.gene_type != "protein_coding"})

    exon_by_gene = _features_by_gene(exons)
    cds_by_gene = _features_by_gene(cds)
    gene_regions = []
    gene_type_map = []
    for f in sorted({(x.gene_name, x.gene_type) for x in genes}):
        gname, gtype = f
        gu = gname.upper()
        if gu in exon_by_gene:
            reg = "exonic_CDS" if gu in cds_by_gene else "exonic_nonCDS"
        else:
            reg = "intronic"
        gene_regions.append(f"{gname}={reg}")
        gene_type_map.append(f"{gname}={gtype}")

    nearest_name, nearest_dist, nearest_direction = idx.nearest_genes(chrom, start, end)

    return {
        "gtf_region_class": primary,
        "gtf_region_detail": detail,
        "gtf_overlaps_gene": bool(gene_bp > 0),
        "gtf_overlaps_exon": bool(exon_bp > 0),
        "gtf_overlaps_CDS": bool(cds_bp > 0),
        "gtf_has_intronic_segment": bool(has_intronic),
        "gtf_has_intergenic_segment": bool(has_intergenic),
        "gtf_event_span_bp": int(span),
        "gtf_gene_overlap_bp": int(gene_bp),
        "gtf_exon_overlap_bp": int(exon_bp),
        "gtf_CDS_overlap_bp": int(cds_bp),
        "gtf_gene_names": _uniq_join(sorted({f.gene_name for f in genes})),
        "gtf_gene_ids": _uniq_join(sorted({f.gene_id for f in genes})),
        "gtf_gene_biotypes": _uniq_join(gene_types),
        "gtf_gene_class_simple": _simple_gene_class(gene_types),
        "gtf_gene_class_detail": _gene_type_detail_class(gene_types),
        "gtf_protein_coding_genes": _uniq_join(pc_genes),
        "gtf_non_coding_genes": _uniq_join(nc_genes),
        "gtf_exonic_gene_names": _uniq_join(sorted({f.gene_name for f in exons})),
        "gtf_CDS_gene_names": _uniq_join(sorted({f.gene_name for f in cds})),
        "gtf_gene_region_map": _uniq_join(gene_regions),
        "gtf_gene_type_map": _uniq_join(gene_type_map),
        "gtf_nearest_gene": nearest_name,
        "gtf_nearest_gene_distance_bp": nearest_dist if nearest_dist is not None else np.nan,
        "gtf_nearest_gene_direction": nearest_direction,
    }


def _parse_map(text: str) -> Dict[str, str]:
    out = {}
    s = _clean(text, "")
    if not s:
        return out
    for part in s.split(";"):
        if "=" not in part:
            continue
        k, v = part.split("=", 1)
        out[k.strip().upper()] = v.strip()
    return out


def _annotsv_genes(text: str) -> List[str]:
    s = _clean(text, "")
    if not s:
        return []
    out = []
    seen = set()
    for g in re.split(r"[,|;]+", s):
        z = g.strip()
        if not z or z == ".":
            continue
        u = z.upper()
        if u not in seen:
            out.append(z)
            seen.add(u)
    return out


def _annotsv_region(location, location2) -> str:
                                                                          
                                                                        
                                                                              
                                                                              
                      
    low = _clean(location, '').lower()
    has_exon = bool(re.search(r"\bexon\d*\b", low))
    has_intron = bool(re.search(r"\bintron\d*\b", low))
    has_tx = "txstart" in low or "txend" in low
    n = sum([has_exon, has_intron, has_tx])
    if has_exon and has_intron:
        return "mixed_exonic_intronic"
    if n > 1:
        return "mixed"
    if has_exon:
        return "exonic"
    if has_intron:
        return "intronic"
    if has_tx:
        return "transcript_boundary"
    if "intergenic" in low:
        return "intergenic"
    return "not_informative"


def _primary_from_gene_region(region: str) -> str:
    r = _clean(region, "").lower()
    if r.startswith("exonic"):
        return "exonic"
    if r.startswith("intronic"):
        return "intronic"
    if r.startswith("intergenic"):
        return "intergenic"
    return "not_informative"


def _row_validation(row: pd.Series) -> pd.Series:
    a_genes = _annotsv_genes(row.get("Gene_name", ""))
    gtf_genes = {x.upper() for x in _annotsv_genes(row.get("gtf_gene_names", ""))}
    region_map = _parse_map(row.get("gtf_gene_region_map", ""))
    type_map = _parse_map(row.get("gtf_gene_type_map", ""))

    matched_genes = [g for g in a_genes if g.upper() in gtf_genes]
    gene_agreement = "NOT_COMPARABLE" if not a_genes else ("MATCH" if matched_genes else "MISMATCH")

    a_region = _annotsv_region(row.get("Location", ""), row.get("Location2", ""))
    row_gtf_regions = [region_map[g.upper()] for g in a_genes if g.upper() in region_map]
    row_gtf_primary = sorted({_primary_from_gene_region(r) for r in row_gtf_regions if _primary_from_gene_region(r) != "not_informative"})

    if len(row_gtf_primary) == 1:
        gtf_compare_region = row_gtf_primary[0]
    elif len(row_gtf_primary) > 1:
        gtf_compare_region = "mixed_exonic_intronic" if set(row_gtf_primary) == {"exonic", "intronic"} else "mixed"
    else:
        gtf_compare_region = _clean(row.get("gtf_region_class", ""), "not_informative")

    if a_region == "not_informative" or gtf_compare_region == "not_informative":
        region_agreement = "NOT_COMPARABLE"
    elif a_region == gtf_compare_region:
        region_agreement = "MATCH"
    elif a_region.startswith("mixed") and gtf_compare_region in {"exonic", "intronic"}:
        detail = _clean(row.get("gtf_region_detail", "")).lower()
        region_agreement = "MATCH" if ("exonic" in detail and "intronic" in detail) else "MISMATCH"
    else:
        region_agreement = "MISMATCH"

    if gene_agreement == "MATCH" and region_agreement == "MATCH":
        status = "CONFIRMED_GENE_AND_REGION"
    elif gene_agreement == "MATCH" and region_agreement == "MISMATCH":
        status = "GENE_CONFIRMED_REGION_DISAGREEMENT"
    elif gene_agreement == "MISMATCH" and region_agreement == "MATCH":
        status = "REGION_CONFIRMED_GENE_DISAGREEMENT"
    elif gene_agreement == "MISMATCH" and region_agreement == "MISMATCH":
        status = "GENE_AND_REGION_DISAGREEMENT"
    else:
        status = "PARTIALLY_NOT_COMPARABLE"

    matched_types = [type_map[g.upper()] for g in a_genes if g.upper() in type_map]
    return pd.Series({
        "annotsv_region_from_Location": a_region,
        "gtf_row_gene_region": _uniq_join(row_gtf_regions),
        "gtf_row_gene_biotype": _uniq_join(matched_types),
        "gtf_annotsv_gene_agreement": gene_agreement,
        "gtf_annotsv_matched_genes": _uniq_join(matched_genes),
        "gtf_annotsv_region_agreement": region_agreement,
        "gtf_validation_status": status,
    })


def annotate_annotsv_with_gtf(
    df: pd.DataFrame,
    gtf_path: Path | str,
    event_id_col: str = "AnnotSV_ID",
    bin_size: int = 100_000,
    include_cds: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Annotate full+split AnnotSV rows with an independent GTF validation layer.

    Returns
    -------
    annotated_rows
        Same number/order of rows as input, with GTF columns added.
    event_table
        One row per AnnotSV_ID with independent genomic classifications.
    summary
        Compact QC metrics. Event-level counts are based on unique SV events and
        therefore are not inflated by split transcript rows.
    """
    gtf_path = Path(gtf_path)
    if not gtf_path.exists():
        raise FileNotFoundError(f"GENCODE GTF not found: {gtf_path}")
    for c in [event_id_col, "SV_chrom", "SV_start", "SV_end"]:
        if c not in df.columns:
            raise KeyError(f"GTF validation requires column {c!r}")

    index = GTFIntervalIndex.from_gtf(gtf_path, bin_size=bin_size, include_cds=include_cds)

                                                                             
    event_cols = [event_id_col, "SV_chrom", "SV_start", "SV_end"]
    if "SV_type" in df.columns:
        event_cols.append("SV_type")
    if "SV_length" in df.columns:
        event_cols.append("SV_length")
    events = df[event_cols].drop_duplicates(event_id_col, keep="first").copy()

    records = []
    invalid_coordinates = 0
    for r in events.itertuples(index=False):
        d = r._asdict()
        chrom = _norm_chrom(d.get("SV_chrom"))
        start = _as_int(d.get("SV_start")); end = _as_int(d.get("SV_end"))
        rec = {event_id_col: d[event_id_col]}
        if start is None or end is None or start < 1 or end < 1 or not chrom:
            invalid_coordinates += 1
            rec.update({
                "gtf_region_class": "invalid_coordinate",
                "gtf_region_detail": "invalid_coordinate",
                "gtf_overlaps_gene": False,
                "gtf_overlaps_exon": False,
                "gtf_overlaps_CDS": False,
                "gtf_has_intronic_segment": False,
                "gtf_has_intergenic_segment": False,
                "gtf_event_span_bp": np.nan,
                "gtf_gene_overlap_bp": np.nan,
                "gtf_exon_overlap_bp": np.nan,
                "gtf_CDS_overlap_bp": np.nan,
                "gtf_gene_names": ".",
                "gtf_gene_ids": ".",
                "gtf_gene_biotypes": ".",
                "gtf_gene_class_simple": "invalid_coordinate",
                "gtf_gene_class_detail": "invalid_coordinate",
                "gtf_protein_coding_genes": ".",
                "gtf_non_coding_genes": ".",
                "gtf_exonic_gene_names": ".",
                "gtf_CDS_gene_names": ".",
                "gtf_gene_region_map": ".",
                "gtf_gene_type_map": ".",
                "gtf_nearest_gene": ".",
                "gtf_nearest_gene_distance_bp": np.nan,
                "gtf_nearest_gene_direction": "none",
            })
        else:
            if end < start:
                start, end = end, start
            rec.update(_event_annotation(index, chrom, start, end))
        records.append(rec)

    event_table = pd.DataFrame(records)
    out = df.merge(event_table, on=event_id_col, how="left", validate="many_to_one", sort=False)
    row_validation = out.apply(_row_validation, axis=1)
    for c in row_validation.columns:
        out[c] = row_validation[c].values

                                                                           
                                        
    mode = out.get("Annotation_mode", pd.Series("full", index=out.index)).astype(str).str.lower()
    split = out.loc[mode.eq("split")].copy()
    summary_rows = [
        {"metric": "gtf_path", "value": str(gtf_path)},
        {"metric": "gtf_bin_size", "value": int(bin_size)},
        {"metric": "gtf_gene_features_loaded", "value": int(index.feature_counts["gene"])},
        {"metric": "gtf_exon_features_loaded", "value": int(index.feature_counts["exon"])},
        {"metric": "gtf_CDS_features_loaded", "value": int(index.feature_counts["CDS"])},
        {"metric": "unique_SV_events_validated", "value": int(len(event_table))},
        {"metric": "invalid_coordinate_events", "value": int(invalid_coordinates)},
    ]
    for value, n in event_table["gtf_region_class"].value_counts(dropna=False).items():
        summary_rows.append({"metric": f"event_region__{value}", "value": int(n)})
    for value, n in event_table["gtf_gene_class_simple"].value_counts(dropna=False).items():
        summary_rows.append({"metric": f"event_gene_class__{value}", "value": int(n)})
    for value, n in split.get("gtf_annotsv_gene_agreement", pd.Series(dtype=str)).value_counts(dropna=False).items():
        summary_rows.append({"metric": f"split_gene_agreement__{value}", "value": int(n)})
    for value, n in split.get("gtf_annotsv_region_agreement", pd.Series(dtype=str)).value_counts(dropna=False).items():
        summary_rows.append({"metric": f"split_region_agreement__{value}", "value": int(n)})
    for value, n in split.get("gtf_validation_status", pd.Series(dtype=str)).value_counts(dropna=False).items():
        summary_rows.append({"metric": f"split_validation_status__{value}", "value": int(n)})

    return out, event_table, pd.DataFrame(summary_rows)
