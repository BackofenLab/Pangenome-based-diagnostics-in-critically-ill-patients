export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

set -euo pipefail

########################################
# CONFIG
########################################

WINDOW_BP="${WINDOW_BP:-131072}"


case "$WINDOW_BP" in
  16384|131072|524288|1048576) ;;
  *)
    echo "ERROR: WINDOW_BP=$WINDOW_BP is not supported. Use one of: 16384, 131072, 524288, 1048576" >&2
    exit 1
    ;;
esac

BASE_DIR="${BASE_DIR:-$(pwd)}"

# Produced by extract_unique_sv_variants_and_carriers.py
VARIANTS_CSV="${VARIANTS_CSV:-$BASE_DIR/sniffles_hg38_vcf.csv}"
CARRIERS_CSV="${CARRIERS_CSV:-$BASE_DIR/sniffles_hg38_vcf.carriers.csv}"


# Optional selection table. If neither SELECTION_CSV nor GENE_LIST is supplied,
# all variants in VARIANTS_CSV are submitted to AlphaGenome.
#
# Supported selection formats:
#
# 1) AnnotSV-style TSV/CSV (preferred for the current workflow)
#      ID, SV_chrom, SV_start, SV_end, SV_type, Samples_ID, ...
#
#    Matching is primarily by AnnotSV's original VCF ID -> the grouped
#    variant table's original_variant_ids. This is important because AnnotSV's
#    REF/ALT columns still contain Swave graph alleles, whereas VARIANTS_CSV
#    contains the explicit translated hg38 alleles used by AlphaGenome.
#
# 2) Explicit translated-allele table
#      chrom, pos, ref, alt
#
# 3) ID-based tables
#      variant_id and/or candidate_id
#
# The selection chooses the SV itself. Once selected, all known carrier samples
# from CARRIERS_CSV are retained so their ontology terms can be requested
# together in one shared AlphaGenome call.
# Optional. Leave unset/empty for gene-proximity-only selection.
SELECTION_CSV="${SELECTION_CSV:-}"


# Optional gene-proximity selection. When GENE_LIST is non-empty, SVs within
# GENE_DISTANCE_BP of any requested gene are selected. If SELECTION_CSV is also
# supplied, BOTH criteria must be satisfied (intersection / logical AND).
# With only one selection source supplied, that source is used by itself.
# With neither source supplied, all variants are selected.
# Gene coordinates are read from GTF.
#
# GENE_LIST format: one gene symbol or gene ID per line; blank lines and lines
# beginning with '#' are ignored. Both gene_name and gene_id from the GTF are
# accepted, and version suffixes such as ENSG... .12 are ignored for matching.
GENE_LIST="${GENE_LIST:-}"
GTF="${GTF:-$BASE_DIR/hg38.ncbiRefSeq.gtf}"
GENE_DISTANCE_BP="${GENE_DISTANCE_BP:-500}"


if ! [[ "$GENE_DISTANCE_BP" =~ ^[0-9]+$ ]]; then
  echo "ERROR: GENE_DISTANCE_BP must be a non-negative integer, got: $GENE_DISTANCE_BP" >&2
  exit 1
fi

if [[ -n "$GENE_LIST" ]]; then
  [[ -s "$GENE_LIST" ]] || {
    echo "ERROR: GENE_LIST was supplied but is missing/empty: $GENE_LIST" >&2
    exit 1
  }
  [[ -n "$GTF" && -s "$GTF" ]] || {
    echo "ERROR: GENE_LIST requires a matching hg38 GTF via GTF=/path/to/annotation.gtf[.gz]" >&2
    exit 1
  }

  if (( GENE_DISTANCE_BP > WINDOW_BP / 2 )); then
    echo "WARNING: GENE_DISTANCE_BP=$GENE_DISTANCE_BP exceeds half of WINDOW_BP=$WINDOW_BP." >&2
    echo "         Some selected genes may lie outside the AlphaGenome prediction window; consider a larger WINDOW_BP." >&2
  fi
fi


SAMPLE_TISSUE_CSV="${SAMPLE_TISSUE_CSV:-$BASE_DIR/sample_to_alphagenome_tissues.csv}"
ALPHAGENOME_REFERENCE_FASTA="${ALPHAGENOME_REFERENCE_FASTA:-$BASE_DIR/hg38.fa}"
API_KEY_ENV_NAME="${API_KEY_ENV_NAME:-ALPHAGENOME_API_KEY}"
REQUESTED_OUTPUTS="${REQUESTED_OUTPUTS:-ATAC,RNA_SEQ,CAGE,DNASE,CHIP_HISTONE,CHIP_TF,SPLICE_SITES,SPLICE_SITE_USAGE,SPLICE_JUNCTIONS,CONTACT_MAPS,PROCAP}"
OUT_DIR="${OUT_DIR:-$BASE_DIR/phase4_alphagenome_hg38}"
REUSE_EXISTING_PICKLES="${REUSE_EXISTING_PICKLES:-1}"

case "$REUSE_EXISTING_PICKLES" in
  0|1) ;;
  *)
    echo "ERROR: REUSE_EXISTING_PICKLES must be 0 or 1." >&2
    exit 1
    ;;
esac

# Make lightweight per-sample symlinks to each shared variant pickle. This keeps
# the existing raw_variant_outputs/<sample>/... directory organization available
# to downstream plotting code without duplicating the pickle bytes.
CREATE_SAMPLE_SYMLINKS="${CREATE_SAMPLE_SYMLINKS:-1}"

case "$CREATE_SAMPLE_SYMLINKS" in
  0|1) ;;
  *)
    echo "ERROR: CREATE_SAMPLE_SYMLINKS must be 0 or 1." >&2
    exit 1
    ;;
esac

MANIFEST_DIR="$OUT_DIR/manifests"
RESULTS_DIR="$OUT_DIR/results"
CACHE_DIR="$OUT_DIR/variant_output_cache"
RAW_OUTPUT_DIR="$OUT_DIR/raw_variant_outputs"
LOG_DIR="$OUT_DIR/logs"

mkdir -p "$MANIFEST_DIR" "$RESULTS_DIR" "$CACHE_DIR" "$RAW_OUTPUT_DIR" "$LOG_DIR"

# Prevent concurrent writers to the same run directory.
if command -v flock >/dev/null 2>&1; then
  exec 9>"$OUT_DIR/.alphagenome_grouped.lock"
  if ! flock -n 9; then
    echo "ERROR: another grouped AlphaGenome job is already using OUT_DIR=$OUT_DIR" >&2
    exit 1
  fi
else
  echo "WARNING: flock is unavailable; concurrent jobs are not protected." >&2
fi

########################################
# CHECKS
########################################

[[ -s "$VARIANTS_CSV" ]] || {
  echo "ERROR: missing variant table: $VARIANTS_CSV" >&2
  exit 1
}
[[ -s "$CARRIERS_CSV" ]] || {
  echo "ERROR: missing carrier table: $CARRIERS_CSV" >&2
  exit 1
}
if [[ -n "$SELECTION_CSV" ]]; then
  [[ -s "$SELECTION_CSV" ]] || {
    echo "ERROR: SELECTION_CSV was supplied but is missing/empty: $SELECTION_CSV" >&2
    exit 1
  }
fi

[[ -s "$SAMPLE_TISSUE_CSV" ]] || {
  echo "ERROR: missing sample tissue table: $SAMPLE_TISSUE_CSV" >&2
  exit 1
}
[[ -s "$ALPHAGENOME_REFERENCE_FASTA" ]] || {
  echo "ERROR: missing hg38 FASTA: $ALPHAGENOME_REFERENCE_FASTA" >&2
  exit 1
}

command -v python3 >/dev/null 2>&1 || {
  echo "ERROR: python3 not found" >&2
  exit 1
}
command -v samtools >/dev/null 2>&1 || {
  echo "ERROR: samtools not found" >&2
  exit 1
}

[[ -s "${ALPHAGENOME_REFERENCE_FASTA}.fai" ]] || \
  samtools faidx "$ALPHAGENOME_REFERENCE_FASTA"

if [[ -z "${!API_KEY_ENV_NAME:-}" ]]; then
  if [[ "$REUSE_EXISTING_PICKLES" == "1" ]]; then
    echo "WARNING: ${API_KEY_ENV_NAME} is not set. Reusable predictions can still be loaded, but any missing/stale prediction will fail." >&2
  else
    echo "ERROR: ${API_KEY_ENV_NAME} is not set" >&2
    exit 1
  fi
fi

########################################
# STEP 1 — BUILD GROUPED MANIFESTS
########################################

echo "=== STEP 1: Group carriers and ontology terms by unique SV ==="

VARIANT_MANIFEST="$MANIFEST_DIR/alphagenome_variant_manifest.tsv"
SAMPLE_MANIFEST="$MANIFEST_DIR/alphagenome_sequence_manifest.tsv"
SAMPLE_ONTOLOGY_TSV="$MANIFEST_DIR/variant_sample_ontology.tsv"
SKIPPED_TSV="$MANIFEST_DIR/alphagenome_skipped.tsv"
SELECTION_REPORT_TSV="$MANIFEST_DIR/selection_match_report.tsv"
GENE_PROXIMITY_REPORT_TSV="$MANIFEST_DIR/gene_proximity_matches.tsv"

python3 - \
  "$VARIANTS_CSV" \
  "$CARRIERS_CSV" \
  "$SELECTION_CSV" \
  "$GENE_LIST" \
  "$GTF" \
  "$GENE_DISTANCE_BP" \
  "$SAMPLE_TISSUE_CSV" \
  "$ALPHAGENOME_REFERENCE_FASTA" \
  "$WINDOW_BP" \
  "$VARIANT_MANIFEST" \
  "$SAMPLE_MANIFEST" \
  "$SAMPLE_ONTOLOGY_TSV" \
  "$SKIPPED_TSV" \
  "$SELECTION_REPORT_TSV" \
  "$GENE_PROXIMITY_REPORT_TSV" << 'PY_BUILD_MANIFEST'
import csv
import gzip
import json
import os
import re
import subprocess
import sys
from collections import defaultdict

(
    variants_csv,
    carriers_csv,
    selection_csv,
    gene_list_path,
    gtf_path,
    gene_distance_bp_text,
    tissue_tsv,
    ref_fasta,
    window_bp_text,
    variant_manifest,
    sample_manifest,
    sample_ontology_tsv,
    skipped_tsv,
    selection_report_tsv,
    gene_proximity_report_tsv,
) = sys.argv[1:16]

window_bp = int(window_bp_text)
gene_distance_bp = int(gene_distance_bp_text)
VALID_BASES = set("ACGTN")

# Some structural-variant REF/ALT alleles are much larger than Python's
# default CSV field limit (131072 bytes).
max_int = sys.maxsize
while True:
    try:
        csv.field_size_limit(max_int)
        break
    except OverflowError:
        max_int //= 10


def clean_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value or "unknown"


def split_terms(value):
    if value is None:
        return []

    raw = str(value).strip()
    if not raw or raw in {".", "NA", "None"}:
        return []

    parsed = None
    if raw.startswith("[") and raw.endswith("]"):
        try:
            parsed = json.loads(raw)
        except Exception:
            try:
                import ast
                parsed = ast.literal_eval(raw)
            except Exception:
                parsed = None

    if isinstance(parsed, (list, tuple, set)):
        candidates = list(parsed)
    elif isinstance(parsed, str):
        candidates = re.split(r"[;,|]+", parsed)
    else:
        candidates = re.split(r"[;,|]+", raw.strip().strip("[](){}"))

    out = []
    seen = set()
    for candidate in candidates:
        term = str(candidate).strip().strip("[](){}").strip("\"'").strip()
        if not term or term in {".", "NA", "None"}:
            continue
        if ":" not in term:
            raise ValueError(f"malformed_ontology_term:{term!r}")
        ontology_type, ontology_id = term.split(":", 1)
        ontology_type = ontology_type.strip().strip("\"'[](){}")
        ontology_id = ontology_id.strip().strip("\"'[](){}")
        term = f"{ontology_type}:{ontology_id}"
        if not ontology_type or not ontology_id:
            raise ValueError(f"malformed_ontology_term:{term!r}")
        if term not in seen:
            seen.add(term)
            out.append(term)
    return out


def uniq(values):
    return sorted({
        str(x).strip()
        for x in values
        if str(x).strip() not in {"", ".", "NA"}
    })



def normalize_pos(value):
    raw = str(value or "").strip()
    if not raw:
        return ""
    try:
        return str(int(float(raw)))
    except ValueError:
        return raw


def normalize_svtype(value):
    return str(value or "").strip().upper()


def allele_key(chrom, pos, ref, alt):
    return (
        str(chrom or "").strip(),
        normalize_pos(pos),
        str(ref or "").strip().upper(),
        str(alt or "").strip().upper(),
    )


def annotsv_coord_key(chrom, start, end, svtype):
    return (
        str(chrom or "").strip(),
        normalize_pos(start),
        normalize_pos(end),
        normalize_svtype(svtype),
    )


def detect_delimiter(path):
    with open(path, newline="") as handle:
        sample = handle.read(65536)

    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        return dialect.delimiter
    except csv.Error:
        return "\t" if "\t" in sample else ","


def split_multi_value(value):
    return {
        part.strip()
        for part in re.split(r"[;,|]+", str(value or ""))
        if part.strip() and part.strip() not in {".", "NA"}
    }


def empty_selection():
    """Return an empty selection object for gene-proximity-only runs."""
    return {
        "format": "none",
        "delimiter": "",
        "rows": 0,
        "original_vcf_ids": {},
        "explicit_alleles": {},
        "generic_ids": set(),
        "annotsv_coords": {},
    }


def load_selection(path):
    """
    Load selected SVs from either an AnnotSV table or an explicit allele table.

    Match preference:
      1. AnnotSV original VCF ID (column ID)
      2. explicit translated chrom+pos+ref+alt
      3. variant_id/candidate_id
      4. AnnotSV SV_chrom+SV_start+SV_end+SV_type fallback

    AnnotSV REF/ALT are deliberately NOT used for matching because they may
    still be Swave graph-path alleles rather than the translated hg38 sequences
    used by AlphaGenome.

    An empty path means that no pre-selection table is being used.
    """
    path = str(path or "").strip()
    if not path:
        return empty_selection()

    delimiter = detect_delimiter(path)

    original_vcf_ids = {}
    explicit_alleles = {}
    generic_ids = set()
    annotsv_coords = {}

    n_rows = 0
    format_name = "unknown"

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = set(reader.fieldnames or [])

        is_annotsv = {
            "SV_chrom", "SV_start", "SV_end", "SV_type"
        }.issubset(fields)

        has_explicit_allele = {
            "chrom", "pos", "ref", "alt"
        }.issubset(fields)

        if is_annotsv:
            format_name = "AnnotSV"
        elif has_explicit_allele:
            format_name = "explicit_allele"
        elif {"variant_id", "candidate_id"} & fields:
            format_name = "id_only"

        if (
            not is_annotsv
            and not has_explicit_allele
            and not ({"variant_id", "candidate_id"} & fields)
        ):
            raise SystemExit(
                "Selection table is not recognized. Expected AnnotSV columns "
                "(ID, SV_chrom, SV_start, SV_end, SV_type), explicit translated "
                "columns (chrom,pos,ref,alt), or variant_id/candidate_id."
            )

        for row_number, row in enumerate(reader, start=2):
            n_rows += 1

            raw_vcf_id = str(row.get("ID", "") or "").strip()
            if raw_vcf_id and raw_vcf_id not in {".", "NA"}:
                rec = original_vcf_ids.setdefault(
                    raw_vcf_id,
                    {
                        "selection_rows": [],
                        "selection_samples": set(),
                        "annotsv_ids": set(),
                        "sv_uids": set(),
                        "matched_variant_ids": set(),
                    },
                )
                rec["selection_rows"].append(row_number)
                rec["selection_samples"].update(
                    split_multi_value(
                        row.get(
                            "Samples_ID",
                            row.get("sample", row.get("sample_id", "")),
                        )
                    )
                )
                rec["annotsv_ids"].update(
                    split_multi_value(row.get("AnnotSV_ID", ""))
                )
                rec["sv_uids"].update(
                    split_multi_value(row.get("sv_uid", ""))
                )

            for column in ("variant_id", "candidate_id"):
                generic_ids.update(split_multi_value(row.get(column, "")))

            if has_explicit_allele:
                key = allele_key(
                    row.get("chrom"),
                    row.get("pos"),
                    row.get("ref"),
                    row.get("alt"),
                )
                if all(key):
                    rec = explicit_alleles.setdefault(
                        key,
                        {
                            "selection_rows": [],
                            "selection_samples": set(),
                            "matched_variant_ids": set(),
                        },
                    )
                    rec["selection_rows"].append(row_number)
                    rec["selection_samples"].update(
                        split_multi_value(
                            row.get("sample", row.get("sample_id", ""))
                        )
                    )

            if is_annotsv:
                key = annotsv_coord_key(
                    row.get("SV_chrom"),
                    row.get("SV_start"),
                    row.get("SV_end"),
                    row.get("SV_type"),
                )
                if all(key):
                    rec = annotsv_coords.setdefault(
                        key,
                        {
                            "selection_rows": [],
                            "selection_ids": set(),
                            "selection_samples": set(),
                            "matched_variant_ids": set(),
                        },
                    )
                    rec["selection_rows"].append(row_number)
                    rec["selection_ids"].update(
                        split_multi_value(row.get("ID", ""))
                    )
                    rec["selection_samples"].update(
                        split_multi_value(row.get("Samples_ID", ""))
                    )

    if (
        not original_vcf_ids
        and not explicit_alleles
        and not generic_ids
        and not annotsv_coords
    ):
        raise SystemExit(
            f"Selection table contains no usable SV identifiers: {path}"
        )

    return {
        "format": format_name,
        "delimiter": delimiter,
        "rows": n_rows,
        "original_vcf_ids": original_vcf_ids,
        "explicit_alleles": explicit_alleles,
        "generic_ids": generic_ids,
        "annotsv_coords": annotsv_coords,
    }


def row_original_ids(row):
    values = set()
    for column in (
        "original_variant_ids",
        "original_variant_id",
        "variant_id",
        "candidate_id",
    ):
        values.update(split_multi_value(row.get(column, "")))
    return values


def derive_variant_end1(row):
    try:
        pos = int(normalize_pos(row.get("pos")))
        ref = str(row.get("ref", "") or "")
        if pos > 0 and ref:
            return str(pos + len(ref) - 1)
    except Exception:
        pass
    return ""


def selection_match_for_variant(row, selection):
    """
    Return (matched, method, selection_key).

    AnnotSV ID -> original_variant_ids is preferred because it remains stable
    across Swave graph-path -> explicit hg38 allele translation.
    """
    original_ids = row_original_ids(row)

    for original_id in original_ids:
        if original_id in selection["original_vcf_ids"]:
            return True, "annotsv_original_vcf_id", original_id

    key = allele_key(
        row.get("chrom"),
        row.get("pos"),
        row.get("ref"),
        row.get("alt"),
    )
    if key in selection["explicit_alleles"]:
        return True, "chrom_pos_ref_alt", key

    generic_matches = original_ids & selection["generic_ids"]
    if generic_matches:
        return True, "generic_id", tuple(sorted(generic_matches))

    coord_key = annotsv_coord_key(
        row.get("chrom"),
        row.get("pos"),
        derive_variant_end1(row),
        row.get("variant_type"),
    )
    if coord_key in selection["annotsv_coords"]:
        return True, "annotsv_coordinate_fallback", coord_key

    return False, "", None


def write_selection_report(path, selection, generic_id_matches):
    fields = [
        "selection_format",
        "match_key_type",
        "selection_key",
        "selection_rows",
        "selection_samples",
        "status",
        "matched_variant_ids",
    ]

    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()

        for original_id, rec in sorted(selection["original_vcf_ids"].items()):
            matched = sorted(rec["matched_variant_ids"])
            writer.writerow({
                "selection_format": selection["format"],
                "match_key_type": "AnnotSV_ID_column_VCF_ID",
                "selection_key": original_id,
                "selection_rows": ";".join(
                    str(x) for x in rec["selection_rows"]
                ),
                "selection_samples": ";".join(
                    sorted(rec["selection_samples"])
                ),
                "status": "MATCHED" if matched else "UNMATCHED",
                "matched_variant_ids": ";".join(matched),
            })

        for key, rec in sorted(selection["explicit_alleles"].items()):
            matched = sorted(rec["matched_variant_ids"])
            chrom, pos, ref, alt = key
            writer.writerow({
                "selection_format": selection["format"],
                "match_key_type": "chrom_pos_ref_alt",
                "selection_key": (
                    f"{chrom}:{pos}:REFLEN={len(ref)}:ALTLEN={len(alt)}"
                ),
                "selection_rows": ";".join(
                    str(x) for x in rec["selection_rows"]
                ),
                "selection_samples": ";".join(
                    sorted(rec["selection_samples"])
                ),
                "status": "MATCHED" if matched else "UNMATCHED",
                "matched_variant_ids": ";".join(matched),
            })

        for key, rec in sorted(selection["annotsv_coords"].items()):
            matched = sorted(rec["matched_variant_ids"])
            chrom, start, end, svtype = key
            writer.writerow({
                "selection_format": selection["format"],
                "match_key_type": "AnnotSV_coordinate_fallback",
                "selection_key": f"{chrom}:{start}-{end}:{svtype}",
                "selection_rows": ";".join(
                    str(x) for x in rec["selection_rows"]
                ),
                "selection_samples": ";".join(
                    sorted(rec["selection_samples"])
                ),
                "status": "MATCHED" if matched else "UNMATCHED",
                "matched_variant_ids": ";".join(matched),
            })

        for generic_id, matched_variant_ids in sorted(
            generic_id_matches.items()
        ):
            writer.writerow({
                "selection_format": selection["format"],
                "match_key_type": "generic_id",
                "selection_key": generic_id,
                "selection_rows": "",
                "selection_samples": "",
                "status": "MATCHED",
                "matched_variant_ids": ";".join(
                    sorted(matched_variant_ids)
                ),
            })




_REFSEQ_CHROMOSOME_ALIASES = {
    **{f"NC_{60_924 + n:06d}": str(n) for n in range(1, 23)},
    "NC_060947": "X",
    **{f"NC_{n:06d}": str(n) for n in range(1, 23)},
    "NC_000023": "X",
    "NC_000024": "Y",
    "NC_012920": "MT",
}


def canonical_chromosome(value):
    chrom = str(value or "").strip().strip('"')
    if not chrom:
        return ""
    accession = chrom.split(".", 1)[0].upper()
    if accession in _REFSEQ_CHROMOSOME_ALIASES:
        return _REFSEQ_CHROMOSOME_ALIASES[accession]
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    upper = chrom.upper()
    return "MT" if upper in {"M", "MT", "MITO", "MITOCHONDRION"} else upper


def normalize_gene_identifier(value):
    return str(value or "").strip().strip('"').split(".", 1)[0].casefold()


def parse_gtf_attributes(raw):
    attrs = {}
    for item in str(raw).strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item and " " not in item.split("=", 1)[0]:
            key, value = item.split("=", 1)
        else:
            parts = item.split(None, 1)
            if len(parts) != 2:
                continue
            key, value = parts
        attrs[key.strip()] = value.strip().strip('"')
    return attrs


def open_maybe_gzip(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def load_gene_queries(path):
    if not path:
        return []
    queries = []
    seen = set()
    with open(path) as handle:
        for line in handle:
            value = line.strip()
            if not value or value.startswith("#"):
                continue
            # One identifier per line is the canonical format. Tolerate a
            # simple one-column CSV/TSV by taking the first cell.
            value = re.split(r"[\t,]", value, maxsplit=1)[0].strip()
            if value.casefold() in {"gene", "gene_name", "gene_id", "symbol"}:
                continue
            norm = normalize_gene_identifier(value)
            if norm and norm not in seen:
                seen.add(norm)
                queries.append(value)
    return queries


def load_target_gene_intervals(gtf, queries):
    """Return requested GTF gene loci indexed by canonical chromosome."""
    if not queries:
        return {}, [], []

    normalized_to_queries = defaultdict(set)
    for query in queries:
        normalized_to_queries[normalize_gene_identifier(query)].add(query)
        normalized_to_queries[str(query).casefold()].add(query)

    loci = {}
    with open_maybe_gzip(gtf) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _, feature, start_text, end_text, _, strand, _, raw_attrs = fields
            if feature.casefold() not in {"gene", "transcript", "mrna", "exon"}:
                continue
            attrs = parse_gtf_attributes(raw_attrs)
            gene_id = attrs.get("gene_id") or attrs.get("gene") or ""
            if feature.casefold() == "gene" and not gene_id:
                gene_id = attrs.get("ID") or ""
            gene_name = (
                attrs.get("gene_name")
                or attrs.get("gene")
                or attrs.get("Name")
                or gene_id
            )

            matched_queries = set()
            for identifier in {
                normalize_gene_identifier(gene_id),
                normalize_gene_identifier(gene_name),
                str(gene_id).casefold(),
                str(gene_name).casefold(),
            }:
                if identifier:
                    matched_queries.update(normalized_to_queries.get(identifier, ()))
            if not matched_queries:
                continue

            try:
                start0 = int(start_text) - 1
                end0 = int(end_text)
            except ValueError:
                continue
            if end0 <= start0:
                continue

            canonical_chrom = canonical_chromosome(chrom)
            locus_id = gene_id or gene_name or f"{canonical_chrom}:{start0}-{end0}"
            key = (canonical_chrom, locus_id)
            rec = loci.get(key)
            if rec is None:
                rec = {
                    "chrom": canonical_chrom,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "start0": start0,
                    "end0": end0,
                    "strand": strand if strand in {"+", "-"} else ".",
                    "queries": set(matched_queries),
                }
                loci[key] = rec
            else:
                rec["start0"] = min(rec["start0"], start0)
                rec["end0"] = max(rec["end0"], end0)
                rec["queries"].update(matched_queries)
                if not rec["gene_name"] and gene_name:
                    rec["gene_name"] = gene_name
                if not rec["gene_id"] and gene_id:
                    rec["gene_id"] = gene_id

    by_chrom = defaultdict(list)
    found_queries = set()
    for rec in loci.values():
        rec["queries"] = tuple(sorted(rec["queries"]))
        found_queries.update(rec["queries"])
        by_chrom[rec["chrom"]].append(rec)
    for records in by_chrom.values():
        records.sort(key=lambda x: (x["start0"], x["end0"], x["gene_name"], x["gene_id"]))

    missing = [query for query in queries if query not in found_queries]
    return dict(by_chrom), sorted(loci.values(), key=lambda x: (x["chrom"], x["start0"], x["end0"])), missing


def variant_affected_interval(pos1, ref, alt):
    """Return minimal changed REF interval as (start0, end0, is_breakpoint)."""
    anchor0 = int(pos1) - 1
    ref = str(ref).upper()
    alt = str(alt).upper()

    prefix = 0
    max_prefix = min(len(ref), len(alt))
    while prefix < max_prefix and ref[prefix] == alt[prefix]:
        prefix += 1

    suffix = 0
    max_suffix = min(len(ref) - prefix, len(alt) - prefix)
    while suffix < max_suffix and ref[len(ref) - 1 - suffix] == alt[len(alt) - 1 - suffix]:
        suffix += 1

    start0 = anchor0 + prefix
    end0 = anchor0 + len(ref) - suffix
    if end0 < start0:
        end0 = start0
    return start0, end0, end0 == start0


def distance_variant_to_gene(sv_start0, sv_end0, is_breakpoint, gene_start0, gene_end0):
    if is_breakpoint:
        point = sv_start0
        if point < gene_start0:
            return gene_start0 - point
        if point > gene_end0:
            return point - gene_end0
        return 0

    if sv_end0 < gene_start0:
        return gene_start0 - sv_end0
    if sv_start0 > gene_end0:
        return sv_start0 - gene_end0
    return 0


def gene_proximity_matches_for_variant(row, genes_by_chrom, max_distance_bp):
    if not genes_by_chrom:
        return [], None

    chrom = canonical_chromosome(row.get("chrom"))
    pos1 = int(row.get("pos"))
    ref = str(row.get("ref", "") or "").upper()
    alt = str(row.get("alt", "") or "").upper()
    sv_start0, sv_end0, is_breakpoint = variant_affected_interval(pos1, ref, alt)

    matches = []
    for gene in genes_by_chrom.get(chrom, ()):
        # Cheap bounding rejection before exact distance calculation.
        if gene["start0"] > sv_end0 + max_distance_bp:
            break
        if gene["end0"] < sv_start0 - max_distance_bp:
            continue
        distance = distance_variant_to_gene(
            sv_start0,
            sv_end0,
            is_breakpoint,
            gene["start0"],
            gene["end0"],
        )
        if distance <= max_distance_bp:
            matches.append({
                **gene,
                "distance_bp": distance,
                "sv_start0": sv_start0,
                "sv_end0": sv_end0,
                "sv_is_breakpoint": is_breakpoint,
            })

    min_distance = min((x["distance_bp"] for x in matches), default=None)
    return matches, min_distance


def gene_match_names(matches):
    values = set()
    for match in matches:
        if match.get("gene_name"):
            values.add(match["gene_name"])
        elif match.get("gene_id"):
            values.add(match["gene_id"])
        else:
            values.update(match.get("queries", ()))
    return sorted(values)


def load_sample_tissues(path):
    mapping = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample_id", "ontology_terms"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                f"Sample tissue table missing columns: {sorted(missing)}"
            )

        for row in reader:
            sample_id = row["sample_id"].strip()
            terms = sorted(set(split_terms(row["ontology_terms"])))
            if sample_id and terms:
                mapping[sample_id] = terms

    if not mapping:
        raise SystemExit("No sample -> ontology mappings were loaded.")

    return mapping


class FastaAccessor:
    def __init__(self, fasta_path):
        self.fasta_path = fasta_path
        self.pysam_fasta = None
        try:
            import pysam
            self.pysam_fasta = pysam.FastaFile(fasta_path)
        except Exception:
            self.pysam_fasta = None

    def close(self):
        if self.pysam_fasta is not None:
            self.pysam_fasta.close()

    def fetch(self, chrom, start0, end0):
        if self.pysam_fasta is not None:
            return self.pysam_fasta.fetch(chrom, start0, end0).upper()

        # Fallback is slower but only used when pysam is unavailable.
        region = f"{chrom}:{start0 + 1}-{end0}"
        result = subprocess.run(
            ["samtools", "faidx", self.fasta_path, region],
            capture_output=True,
            text=True,
            check=True,
        )
        return "".join(
            line.strip()
            for line in result.stdout.splitlines()
            if line and not line.startswith(">")
        ).upper()


def load_chrom_sizes(fai_path):
    sizes = {}
    with open(fai_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                sizes[fields[0]] = int(fields[1])
    return sizes


def bounded_window(chrom, pos1, ref, width, chrom_sizes):
    if chrom not in chrom_sizes:
        raise ValueError(f"chromosome_not_in_reference:{chrom}")

    chrom_len = chrom_sizes[chrom]
    ref_start0 = pos1 - 1
    ref_end0 = ref_start0 + len(ref)

    if ref_start0 < 0 or ref_end0 > chrom_len:
        raise ValueError(
            f"variant_out_of_bounds:{chrom}:{pos1}:"
            f"ref_len={len(ref)}:chrom_len={chrom_len}"
        )

    if chrom_len < width:
        raise ValueError(
            f"chromosome_shorter_than_window:{chrom_len}<{width}"
        )

    center0 = (ref_start0 + ref_end0) // 2
    start0 = center0 - width // 2
    start0 = max(0, min(start0, chrom_len - width))
    end0 = start0 + width

    if not (start0 <= ref_start0 and ref_end0 <= end0):
        raise ValueError(
            f"variant_does_not_fit_window:{chrom}:{ref_start0}-{ref_end0}:"
            f"window={start0}-{end0}"
        )

    return ref_start0, ref_end0, start0, end0


selection = load_selection(selection_csv)
gene_queries = load_gene_queries(gene_list_path)
genes_by_chrom, gene_loci, missing_gene_queries = load_target_gene_intervals(
    gtf_path,
    gene_queries,
) if gene_queries else ({}, [], [])

sample_to_terms = load_sample_tissues(tissue_tsv)
chrom_sizes = load_chrom_sizes(ref_fasta + ".fai")
fasta = FastaAccessor(ref_fasta)

if selection["format"] == "none":
    print("Selection table: disabled")
else:
    print(
        "Selection table: "
        f"{selection_csv} | format={selection['format']} | "
        f"rows={selection['rows']} | "
        f"AnnotSV original VCF IDs={len(selection['original_vcf_ids'])} | "
        f"explicit alleles={len(selection['explicit_alleles'])} | "
        f"generic IDs={len(selection['generic_ids'])}"
    )
if gene_queries:
    print(
        "Gene-proximity selection: "
        f"genes_requested={len(gene_queries)} | loci_loaded={len(gene_loci)} | "
        f"missing_genes={len(missing_gene_queries)} | distance_bp={gene_distance_bp} | "
        f"gtf={gtf_path}"
    )
    if missing_gene_queries:
        preview = ", ".join(missing_gene_queries[:20])
        suffix = " ..." if len(missing_gene_queries) > 20 else ""
        print(f"WARNING: genes not found in GTF ({len(missing_gene_queries)}): {preview}{suffix}", file=sys.stderr)
else:
    print("Gene-proximity selection: disabled")

carriers = defaultdict(list)
with open(carriers_csv, newline="") as handle:
    reader = csv.DictReader(handle)
    required = {"variant_id", "sample"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(
            f"Carrier CSV missing columns: {sorted(missing)}"
        )

    for row in reader:
        carriers[row["variant_id"]].append(row)

variant_fields = [
    "variant_id",
    "carrier_count",
    "mapped_carrier_count",
    "carrier_samples",
    "unmapped_carrier_samples",
    "ontology_term_count",
    "ontology_terms",
    "sample_ontology_json",
    "carrier_metadata_json",
    "chrom",
    "pos",
    "variant_start_0based",
    "variant_end_0based",
    "ref",
    "alt",
    "variant_type",
    "selection_source",
    "matched_target_genes",
    "nearest_target_gene_distance_bp",
    "source",
    "gene",
    "reason",
    "window_start_0based",
    "window_end_0based",
]

# Compatibility manifest for the existing pickle-driven plotter. It contains one
# metadata row per carrier, but this does NOT imply one AlphaGenome API call per
# carrier; all carrier rows point to the same shared variant prediction.
sample_fields = [
    "candidate_id", "sample_id", "sample_dir", "ontology_terms",
    "haplotype", "chrom", "pos", "input_position_base",
    "position_resolution", "variant_start_0based",
    "variant_position_1based", "ref", "alt", "variant_type",
    "selection_source", "matched_target_genes",
    "nearest_target_gene_distance_bp",
    "source", "gene", "reason", "window_start_0based",
    "window_end_0based", "variant_index_0based", "length_delta",
    "left_padding_bp", "right_padding_bp", "ref_n_fraction",
    "alt_n_fraction", "ref_fasta", "alt_fasta",
]

sample_ontology_fields = [
    "variant_id",
    "sample_id",
    "sample_dir",
    "ontology_terms",
    "haplotypes",
    "genotypes",
]

skipped_fields = [
    "variant_id",
    "sample_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "skip_reason",
]

gene_report_fields = [
    "variant_id",
    "chrom",
    "variant_type",
    "affected_start_0based",
    "affected_end_0based",
    "is_insertion_breakpoint",
    "gene_query",
    "gene_symbol",
    "gene_id",
    "gene_start_0based",
    "gene_end_0based",
    "distance_bp",
    "also_selected_by_table",
]

n_variants = 0
n_manifest = 0
n_skipped_variants = 0
n_unmapped_carriers = 0
n_not_selected = 0
n_selected_by_annotsv_id = 0
n_selected_by_allele = 0
n_selected_by_generic_id = 0
n_selected_by_coord_fallback = 0
n_gene_proximity_matches = 0
n_selected_by_both = 0
n_table_only_rejected = 0
n_gene_only_rejected = 0
n_final_selected_before_validation = 0
n_gene_match_pairs = 0
id_fallback_matches = defaultdict(set)

try:
    with (
        open(variant_manifest, "w", newline="") as vmout,
        open(sample_manifest, "w", newline="") as smout,
        open(sample_ontology_tsv, "w", newline="") as soout,
        open(skipped_tsv, "w", newline="") as skout,
        open(gene_proximity_report_tsv, "w", newline="") as gout,
        open(variants_csv, newline="") as vin,
    ):
        vwriter = csv.DictWriter(vmout, fieldnames=variant_fields, delimiter="\t")
        swriter = csv.DictWriter(smout, fieldnames=sample_fields, delimiter="\t")
        sowriter = csv.DictWriter(
            soout,
            fieldnames=sample_ontology_fields,
            delimiter="\t",
        )
        kwriter = csv.DictWriter(skout, fieldnames=skipped_fields, delimiter="\t")
        gwriter = csv.DictWriter(gout, fieldnames=gene_report_fields, delimiter="\t")

        vwriter.writeheader()
        swriter.writeheader()
        sowriter.writeheader()
        kwriter.writeheader()
        gwriter.writeheader()

        reader = csv.DictReader(vin)
        required = {"variant_id", "chrom", "pos", "ref", "alt"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                f"Variant CSV missing columns: {sorted(missing)}"
            )

        for row in reader:
            variant_id = row["variant_id"].strip()
            chrom = row["chrom"].strip()
            pos = int(row["pos"])
            ref = row["ref"].upper().strip()
            alt = row["alt"].upper().strip()

            selected_by_table, selection_method, selection_key = (
                selection_match_for_variant(row, selection)
            )
            gene_matches, nearest_gene_distance = gene_proximity_matches_for_variant(
                row,
                genes_by_chrom,
                gene_distance_bp,
            )
            selected_by_gene = bool(gene_matches)

            # Record matches to each input filter independently. This keeps the
            # selection-match QC meaningful even when the final selection is an
            # intersection and a table-matched SV is rejected for being too far
            # from every requested gene.
            if selected_by_table:
                if selection_method == "annotsv_original_vcf_id":
                    n_selected_by_annotsv_id += 1
                    selection["original_vcf_ids"][selection_key][
                        "matched_variant_ids"
                    ].add(variant_id)

                elif selection_method == "chrom_pos_ref_alt":
                    n_selected_by_allele += 1
                    selection["explicit_alleles"][selection_key][
                        "matched_variant_ids"
                    ].add(variant_id)

                elif selection_method == "annotsv_coordinate_fallback":
                    n_selected_by_coord_fallback += 1
                    selection["annotsv_coords"][selection_key][
                        "matched_variant_ids"
                    ].add(variant_id)

                elif selection_method == "generic_id":
                    n_selected_by_generic_id += 1
                    for selected_id in selection_key:
                        id_fallback_matches[selected_id].add(variant_id)

            if selected_by_gene:
                n_gene_proximity_matches += 1

            has_table_filter = selection["format"] != "none"
            has_gene_filter = bool(genes_by_chrom)

            if has_table_filter and has_gene_filter:
                # IMPORTANT: when both filters are supplied, this is an AND.
                # Only SVs that pass the pre-selection table AND are close to a
                # requested gene are submitted to AlphaGenome.
                final_selected = selected_by_table and selected_by_gene
                if final_selected:
                    selection_source = "selection_table;gene_proximity"
                    n_selected_by_both += 1
                elif selected_by_table:
                    n_table_only_rejected += 1
                    selection_source = ""
                elif selected_by_gene:
                    n_gene_only_rejected += 1
                    selection_source = ""
                else:
                    selection_source = ""
            elif has_table_filter:
                final_selected = selected_by_table
                selection_source = "selection_table" if final_selected else ""
            elif has_gene_filter:
                final_selected = selected_by_gene
                selection_source = "gene_proximity" if final_selected else ""
            else:
                # No selection filters were supplied: run every variant in
                # VARIANTS_CSV that passes the downstream allele/reference,
                # window, carrier, and ontology validation.
                final_selected = True
                selection_source = "all_variants"

            if not final_selected:
                n_not_selected += 1
                continue

            n_final_selected_before_validation += 1

            matched_target_genes = gene_match_names(gene_matches)
            if gene_matches:
                for match in gene_matches:
                    for gene_query in match.get("queries", ()) or (match.get("gene_name") or match.get("gene_id") or "",):
                        if not gene_query:
                            continue
                        gwriter.writerow({
                            "variant_id": variant_id,
                            "chrom": chrom,
                            "variant_type": row.get("variant_type", "NA"),
                            "affected_start_0based": match["sv_start0"],
                            "affected_end_0based": match["sv_end0"],
                            "is_insertion_breakpoint": int(bool(match["sv_is_breakpoint"])),
                            "gene_query": gene_query,
                            "gene_symbol": match.get("gene_name", ""),
                            "gene_id": match.get("gene_id", ""),
                            "gene_start_0based": match["start0"],
                            "gene_end_0based": match["end0"],
                            "distance_bp": match["distance_bp"],
                            "also_selected_by_table": int(bool(selected_by_table)),
                        })
                        n_gene_match_pairs += 1

            try:
                if not variant_id:
                    raise ValueError("missing_variant_id")
                if not ref or not set(ref).issubset(VALID_BASES):
                    raise ValueError("invalid_REF")
                if not alt or not set(alt).issubset(VALID_BASES):
                    raise ValueError("invalid_ALT")

                (
                    variant_start0,
                    variant_end0,
                    window_start0,
                    window_end0,
                ) = bounded_window(
                    chrom,
                    pos,
                    ref,
                    window_bp,
                    chrom_sizes,
                )

                observed_ref = fasta.fetch(
                    chrom,
                    variant_start0,
                    variant_end0,
                )
                if observed_ref != ref:
                    raise ValueError(
                        "REF_does_not_match_hg38:"
                        f"expected={ref[:50]}:"
                        f"observed={observed_ref[:50]}:"
                        f"ref_len={len(ref)}"
                    )

                carrier_rows = carriers.get(variant_id, [])
                sample_rows = defaultdict(list)
                for carrier in carrier_rows:
                    sample = carrier.get("sample", "").strip()
                    if sample and sample not in {"NA", "."}:
                        sample_rows[sample].append(carrier)

                all_samples = sorted(sample_rows)
                mapped_samples = []
                unmapped_samples = []
                sample_ontology = {}

                for sample in all_samples:
                    terms = sample_to_terms.get(sample)
                    if terms:
                        mapped_samples.append(sample)
                        sample_ontology[sample] = terms
                    else:
                        unmapped_samples.append(sample)
                        n_unmapped_carriers += 1
                        kwriter.writerow({
                            "variant_id": variant_id,
                            "sample_id": sample,
                            "chrom": chrom,
                            "pos": pos,
                            "ref": ref,
                            "alt": alt,
                            "skip_reason": "sample_id_not_in_sample_tissue_table",
                        })

                ontology_terms = sorted({
                    term
                    for sample in mapped_samples
                    for term in sample_ontology[sample]
                })

                if not ontology_terms:
                    n_skipped_variants += 1
                    kwriter.writerow({
                        "variant_id": variant_id,
                        "sample_id": "",
                        "chrom": chrom,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "skip_reason": "no_mapped_ontology_terms_for_any_carrier",
                    })
                    continue

                # Keep all carrier observations for auditability.
                carrier_metadata = {}
                for sample in all_samples:
                    obs = sample_rows[sample]
                    carrier_metadata[sample] = {
                        "genotypes": uniq(x.get("genotype", "") for x in obs),
                        "haplotypes": uniq(x.get("haplotype", "") for x in obs),
                        "source_files": uniq(x.get("source_file", "") for x in obs),
                        "original_variant_ids": uniq(
                            x.get("original_variant_id", "") for x in obs
                        ),
                    }

                source = row.get("sources", row.get("source", "NA"))
                gene = row.get("genes", row.get("gene", "NA"))
                reason = row.get("reasons", row.get("reason", "NA"))
                vartype = row.get("variant_type", "NA")

                vwriter.writerow({
                    "variant_id": variant_id,
                    "carrier_count": len(all_samples),
                    "mapped_carrier_count": len(mapped_samples),
                    "carrier_samples": ";".join(all_samples) if all_samples else "NA",
                    "unmapped_carrier_samples": (
                        ";".join(unmapped_samples) if unmapped_samples else ""
                    ),
                    "ontology_term_count": len(ontology_terms),
                    "ontology_terms": ";".join(ontology_terms),
                    "sample_ontology_json": json.dumps(
                        sample_ontology,
                        sort_keys=True,
                        separators=(",", ":"),
                    ),
                    "carrier_metadata_json": json.dumps(
                        carrier_metadata,
                        sort_keys=True,
                        separators=(",", ":"),
                    ),
                    "chrom": chrom,
                    "pos": pos,
                    "variant_start_0based": variant_start0,
                    "variant_end_0based": variant_end0,
                    "ref": ref,
                    "alt": alt,
                    "variant_type": vartype,
                    "selection_source": selection_source,
                    "matched_target_genes": ";".join(matched_target_genes),
                    "nearest_target_gene_distance_bp": (
                        nearest_gene_distance if nearest_gene_distance is not None else ""
                    ),
                    "source": source,
                    "gene": gene,
                    "reason": reason,
                    "window_start_0based": window_start0,
                    "window_end_0based": window_end0,
                })
                n_variants += 1

                for sample in mapped_samples:
                    obs = sample_rows[sample]
                    haplotypes = uniq(x.get("haplotype", "") for x in obs)
                    genotypes = uniq(x.get("genotype", "") for x in obs)
                    sample_terms = sample_ontology[sample]

                    swriter.writerow({
                        "candidate_id": variant_id,
                        "sample_id": sample,
                        "sample_dir": clean_name(sample),
                        "ontology_terms": ";".join(sample_terms),
                        "haplotype": ";".join(haplotypes) if haplotypes else "NA",
                        "chrom": chrom,
                        "pos": pos,
                        "input_position_base": 1,
                        "position_resolution": "grouped_hg38_variant",
                        "variant_start_0based": variant_start0,
                        "variant_position_1based": pos,
                        "ref": ref,
                        "alt": alt,
                        "variant_type": vartype,
                        "selection_source": selection_source,
                        "matched_target_genes": ";".join(matched_target_genes),
                        "nearest_target_gene_distance_bp": (
                            nearest_gene_distance if nearest_gene_distance is not None else ""
                        ),
                        "source": source,
                        "gene": gene,
                        "reason": reason,
                        "window_start_0based": window_start0,
                        "window_end_0based": window_end0,
                        "variant_index_0based": variant_start0 - window_start0,
                        "length_delta": len(alt) - len(ref),
                        "left_padding_bp": 0,
                        "right_padding_bp": 0,
                        "ref_n_fraction": "",
                        "alt_n_fraction": "",
                        "ref_fasta": "",
                        "alt_fasta": "",
                    })

                    sowriter.writerow({
                        "variant_id": variant_id,
                        "sample_id": sample,
                        "sample_dir": clean_name(sample),
                        "ontology_terms": ";".join(sample_terms),
                        "haplotypes": ";".join(haplotypes) if haplotypes else "NA",
                        "genotypes": ";".join(genotypes) if genotypes else "NA",
                    })
                    n_manifest += 1

            except Exception as exc:
                n_skipped_variants += 1
                kwriter.writerow({
                    "variant_id": variant_id or row.get("variant_id", "NA"),
                    "sample_id": "",
                    "chrom": chrom or row.get("chrom", "NA"),
                    "pos": row.get("pos", "NA"),
                    "ref": row.get("ref", "NA"),
                    "alt": row.get("alt", "NA"),
                    "skip_reason": f"exception:{exc}",
                })

finally:
    fasta.close()

write_selection_report(
    selection_report_tsv,
    selection,
    id_fallback_matches,
)

unmatched_annotsv_ids = sum(
    1
    for record in selection["original_vcf_ids"].values()
    if not record["matched_variant_ids"]
)
unmatched_explicit_alleles = sum(
    1
    for record in selection["explicit_alleles"].values()
    if not record["matched_variant_ids"]
)

has_table_filter = selection["format"] != "none"
has_gene_filter = bool(genes_by_chrom)

if has_table_filter and has_gene_filter:
    selection_mode = "selection_table AND gene_proximity"
elif has_table_filter:
    selection_mode = "selection_table only"
elif has_gene_filter:
    selection_mode = "gene_proximity only"
else:
    selection_mode = "all variants (no pre-selection)"

print(f"Selection mode:               {selection_mode}")
print(f"Selection rows read:          {selection['rows']}")
print(f"Selection format:             {selection['format']}")
print(f"Table matches by AnnotSV ID: {n_selected_by_annotsv_id}")
print(f"Table matches exact allele:  {n_selected_by_allele}")
print(f"Table matches generic ID:    {n_selected_by_generic_id}")
print(f"Table matches coord fallback:{n_selected_by_coord_fallback}")
print(f"Gene-proximity matches:      {n_gene_proximity_matches}")
if selection["format"] != "none" and genes_by_chrom:
    print(f"Selected by BOTH criteria:   {n_selected_by_both}")
    print(f"Table-only rejected by gene: {n_table_only_rejected}")
    print(f"Gene-only rejected by table: {n_gene_only_rejected}")
print(f"Final selected before QC:    {n_final_selected_before_validation}")
print(f"SV-gene proximity pairs:     {n_gene_match_pairs}")
print(f"Variants filtered out:       {n_not_selected}")
print(f"Unmatched AnnotSV VCF IDs:   {unmatched_annotsv_ids}")
print(f"Unmatched explicit alleles:  {unmatched_explicit_alleles}")
print(f"Grouped variants in manifest: {n_variants}")
print(f"Carrier/sample manifest rows: {n_manifest}")
print(f"Skipped variants:             {n_skipped_variants}")
print(f"Unmapped carrier samples:     {n_unmapped_carriers}")
print(f"Variant manifest:             {variant_manifest}")
print(f"Compatibility sample manifest:{sample_manifest}")
print(f"Sample/ontology map:          {sample_ontology_tsv}")
print(f"Skipped table:                {skipped_tsv}")
print(f"Selection match report:       {selection_report_tsv}")
print(f"Gene proximity report:        {gene_proximity_report_tsv}")
PY_BUILD_MANIFEST

########################################
# STEP 2 — ONE ALPHAGENOME CALL PER SV
########################################

echo "=== STEP 2: AlphaGenome variant prediction once per unique SV ==="

python3 - \
  "$VARIANT_MANIFEST" \
  "$SAMPLE_ONTOLOGY_TSV" \
  "$RESULTS_DIR" \
  "$CACHE_DIR" \
  "$RAW_OUTPUT_DIR" \
  "$API_KEY_ENV_NAME" \
  "$REQUESTED_OUTPUTS" \
  "$WINDOW_BP" \
  "${ALPHAGENOME_REFERENCE_FASTA}.fai" \
  "$REUSE_EXISTING_PICKLES" \
  "$CREATE_SAMPLE_SYMLINKS" << 'PY_SCORE'
import csv
import gzip
import hashlib
import json
import os
import pickle
import re
import sys

import numpy as np

(
    variant_manifest,
    sample_ontology_tsv,
    results_root,
    cache_root,
    raw_links_root,
    api_env,
    requested_outputs_csv,
    window_bp_text,
    alphagenome_fai,
    reuse_text,
    symlink_text,
) = sys.argv[1:12]

window_bp = int(window_bp_text)
reuse_existing = reuse_text == "1"
create_sample_symlinks = symlink_text == "1"

os.makedirs(results_root, exist_ok=True)
os.makedirs(cache_root, exist_ok=True)
os.makedirs(raw_links_root, exist_ok=True)

max_int = sys.maxsize
while True:
    try:
        csv.field_size_limit(max_int)
        break
    except OverflowError:
        max_int //= 10

api_key = os.environ.get(api_env)

try:
    from alphagenome.data import genome
    from alphagenome.models import dna_client
except ImportError as exc:
    raise SystemExit(
        "Could not import AlphaGenome SDK. Try: pip install -U alphagenome"
    ) from exc

VALID_BASES = set("ACGTN")
model = None


def get_model():
    global model
    if model is None:
        if not api_key:
            raise RuntimeError(
                f"Missing API key in environment variable {api_env}; "
                "a non-reusable prediction was encountered."
            )
        model = dna_client.create(api_key)
    return model


def clean_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value or "unknown"


def split_terms(value):
    if value is None:
        return []

    raw = str(value).strip()
    if not raw or raw in {".", "NA", "None"}:
        return []

    parsed = None
    if raw.startswith("[") and raw.endswith("]"):
        try:
            parsed = json.loads(raw)
        except Exception:
            try:
                import ast
                parsed = ast.literal_eval(raw)
            except Exception:
                parsed = None

    if isinstance(parsed, (list, tuple, set)):
        candidates = list(parsed)
    elif isinstance(parsed, str):
        candidates = re.split(r"[;,|]+", parsed)
    else:
        candidates = re.split(r"[;,|]+", raw.strip().strip("[](){}"))

    out = []
    seen = set()
    for candidate in candidates:
        term = str(candidate).strip().strip("[](){}").strip("\"'").strip()
        if not term or term in {".", "NA", "None"}:
            continue
        if ":" not in term:
            raise ValueError(f"malformed_ontology_term:{term!r}")
        ontology_type, ontology_id = term.split(":", 1)
        ontology_type = ontology_type.strip().strip("\"'[](){}")
        ontology_id = ontology_id.strip().strip("\"'[](){}")
        term = f"{ontology_type}:{ontology_id}"
        if not ontology_type or not ontology_id:
            raise ValueError(f"malformed_ontology_term:{term!r}")
        if term not in seen:
            seen.add(term)
            out.append(term)
    return out


def load_chrom_sizes(fai_path):
    sizes = {}
    with open(fai_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                sizes[fields[0]] = int(fields[1])
    return sizes


chrom_sizes = load_chrom_sizes(alphagenome_fai)


def make_bounded_interval(chrom, pos, ref):
    if chrom not in chrom_sizes:
        raise ValueError(f"chromosome_not_in_AlphaGenome_reference:{chrom}")

    chrom_len = chrom_sizes[chrom]
    variant_start0 = pos - 1
    variant_end0 = variant_start0 + len(ref)

    if variant_start0 < 0 or variant_end0 > chrom_len:
        raise ValueError(
            f"variant_outside_AlphaGenome_reference:{chrom}:{pos}:"
            f"ref_len={len(ref)}:chrom_len={chrom_len}"
        )

    center0 = (variant_start0 + variant_end0) // 2
    start0 = center0 - window_bp // 2
    start0 = max(0, min(start0, chrom_len - window_bp))
    end0 = start0 + window_bp

    if not (start0 <= variant_start0 and variant_end0 <= end0):
        raise ValueError(
            f"variant_does_not_fit_window:{chrom}:"
            f"{variant_start0}-{variant_end0}:window={start0}-{end0}"
        )

    return genome.Interval(
        chromosome=chrom,
        start=start0,
        end=end0,
    )


def parse_output_types(csv_text):
    names = [x.strip() for x in csv_text.split(",") if x.strip()]
    resolved = []
    missing = []

    for name in names:
        if hasattr(dna_client.OutputType, name):
            resolved.append(getattr(dna_client.OutputType, name))
        else:
            missing.append(name)

    if missing:
        valid = [x for x in dir(dna_client.OutputType) if x.isupper()]
        raise SystemExit(
            f"Unknown AlphaGenome OutputType(s): {', '.join(missing)}. "
            f"Available names include: {', '.join(valid[:50])}"
        )

    return names, resolved


requested_output_names, requested_outputs = parse_output_types(
    requested_outputs_csv
)


def request_fingerprint(row, ontology_terms):
    payload = {
        "schema": "grouped_variant_v1",
        "chrom": row["chrom"],
        "pos": int(row["pos"]),
        "ref": row["ref"].upper().strip(),
        "alt": row["alt"].upper().strip(),
        "window_bp": window_bp,
        "ontology_terms": sorted(set(ontology_terms)),
        "requested_outputs": sorted(requested_output_names),
    }
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest(), payload


def atomic_json_dump(data, path):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w") as handle:
        json.dump(data, handle, sort_keys=True, indent=2)
        handle.write("\n")
    os.replace(tmp, path)


def atomic_pickle_dump(obj, path):
    tmp = f"{path}.tmp.{os.getpid()}"
    try:
        with gzip.open(tmp, "wb") as handle:
            pickle.dump(obj, handle, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def load_pickle(path):
    with gzip.open(path, "rb") as handle:
        return pickle.load(handle)


def reusable_prediction(pickle_path, request_path, fingerprint):
    if not reuse_existing:
        return None
    if not (os.path.isfile(pickle_path) and os.path.getsize(pickle_path) > 0):
        return None
    if not (os.path.isfile(request_path) and os.path.getsize(request_path) > 0):
        return None

    try:
        with open(request_path) as handle:
            metadata = json.load(handle)
        if metadata.get("fingerprint") != fingerprint:
            return None
        return load_pickle(pickle_path)
    except Exception as exc:
        print(
            f"WARNING: cached prediction could not be reused: "
            f"{pickle_path}: {exc}",
            file=sys.stderr,
        )
        return None


def safe_array(track):
    if track is None:
        return None
    values = getattr(track, "values", None)
    if values is None:
        return None
    arr = np.asarray(values)
    if arr.size == 0:
        return None
    return arr


# Junction-pair variants from build_tandem_dup_variant_for_alphagenome.py are
# window-length substitutions whose ALT is the patient sequence around a novel
# junction at the window centre. Only one half has REF and ALT from the same
# locus, so only that half is scored.
COMPARABLE_HALF_BY_VARIANT_TYPE = {
    "DUP_JUNCTION_LEFT": "left",
    "DUP_JUNCTION_RIGHT": "right",
}


def comparable_half(arr, half):
    """Keep the comparable half of a positional array (both axes for 2D maps)."""
    if half is None:
        return arr
    n_axes = 2 if arr.ndim == 3 else 1
    for axis in range(n_axes):
        mid = arr.shape[axis] // 2
        index = [slice(None)] * arr.ndim
        index[axis] = slice(0, mid) if half == "left" else slice(mid, None)
        arr = arr[tuple(index)]
    return arr


def relative_channelwise_delta(
    ref_track,
    alt_track,
    eps=1e-8,
    reducer="max",
    half=None,
):
    ref = safe_array(ref_track)
    alt = safe_array(alt_track)

    if ref is None or alt is None or ref.shape != alt.shape:
        return None

    ref = comparable_half(ref, half)
    alt = comparable_half(alt, half)

    if ref.ndim == 1:
        ref = ref[:, None]
        alt = alt[:, None]

    vals = []
    for channel in range(ref.shape[1]):
        num = float(np.mean(np.abs(alt[:, channel] - ref[:, channel])))
        den = float(np.mean(np.abs(ref[:, channel]))) + eps
        vals.append(num / den)

    if not vals:
        return None
    if reducer == "max":
        return float(np.max(vals))
    if reducer == "median":
        return float(np.median(vals))
    return float(np.mean(vals))


def junction_relative_mean_abs_delta(
    ref_track,
    alt_track,
    eps=1e-8,
):
    ref_values = getattr(ref_track, "values", None)
    alt_values = getattr(alt_track, "values", None)

    if ref_values is None or alt_values is None:
        return None

    ref = np.asarray(ref_values)
    alt = np.asarray(alt_values)

    if ref.size == 0 or alt.size == 0:
        return None

    n = min(len(ref), len(alt))
    if n == 0:
        return None

    ref = ref[:n]
    alt = alt[:n]
    num = float(np.mean(np.abs(alt - ref)))
    den = float(np.mean(np.abs(ref))) + eps
    return num / den


def summarize_variant_output(outputs, half=None):
    """
    Summary across ALL tracks returned for the requested union of ontology terms.

    This is useful for ranking variants, but it is intentionally not labelled as
    a sample-specific score.
    """
    ref = outputs.reference
    alt = outputs.alternate

    delta_expression = relative_channelwise_delta(
        ref.rna_seq, alt.rna_seq, reducer="max", half=half
    )

    splice_candidates = [
        relative_channelwise_delta(
            ref.splice_sites,
            alt.splice_sites,
            reducer="max",
            half=half,
        ),
        relative_channelwise_delta(
            ref.splice_site_usage,
            alt.splice_site_usage,
            reducer="max",
            half=half,
        ),
        None if half is not None else junction_relative_mean_abs_delta(
            ref.splice_junctions,
            alt.splice_junctions,
        ),
    ]
    splice_candidates = [x for x in splice_candidates if x is not None]
    delta_splicing = max(splice_candidates) if splice_candidates else None

    accessibility_candidates = [
        relative_channelwise_delta(ref.atac, alt.atac, reducer="max", half=half),
        relative_channelwise_delta(ref.dnase, alt.dnase, reducer="max", half=half),
    ]
    accessibility_candidates = [
        x for x in accessibility_candidates if x is not None
    ]
    delta_accessibility = (
        max(accessibility_candidates)
        if accessibility_candidates
        else None
    )

    delta_tf_binding = relative_channelwise_delta(
        ref.chip_tf,
        alt.chip_tf,
        reducer="max",
        half=half,
    )
    delta_histone = relative_channelwise_delta(
        ref.chip_histone,
        alt.chip_histone,
        reducer="max",
        half=half,
    )
    delta_contact_map = relative_channelwise_delta(
        ref.contact_maps,
        alt.contact_maps,
        reducer="max",
        half=half,
    )

    candidates = {
        "expression": delta_expression,
        "splicing": delta_splicing,
        "accessibility": delta_accessibility,
        "tf_binding": delta_tf_binding,
        "histone": delta_histone,
        "contact_map": delta_contact_map,
    }

    numeric = {key: value for key, value in candidates.items() if value is not None}

    if numeric:
        top_effect_label = max(
            numeric,
            key=lambda key: abs(numeric[key]),
        )
        max_abs_effect = max(abs(value) for value in numeric.values())
    else:
        top_effect_label = "NA"
        max_abs_effect = None

    if max_abs_effect is None:
        priority_tier = "LOW"
    elif max_abs_effect >= 0.9:
        priority_tier = "TIER1"
    elif max_abs_effect >= 0.5:
        priority_tier = "TIER2"
    elif max_abs_effect >= 0.2:
        priority_tier = "TIER3"
    else:
        priority_tier = "LOW"

    return {
        "delta_expression": delta_expression,
        "delta_splicing": delta_splicing,
        "delta_accessibility": delta_accessibility,
        "delta_tf_binding": delta_tf_binding,
        "delta_histone": delta_histone,
        "delta_contact_map": delta_contact_map,
        "top_effect_label": top_effect_label,
        "max_abs_effect": max_abs_effect,
        "priority_tier": priority_tier,
    }


# Variant -> carrier/sample metadata, used to make lightweight sample symlinks.
samples_by_variant = {}
with open(sample_ontology_tsv, newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    for row in reader:
        samples_by_variant.setdefault(row["variant_id"], []).append(row)


summary_path = os.path.join(
    results_root,
    "alphagenome_scores.by_variant.tsv",
)
summary_tmp = f"{summary_path}.tmp.{os.getpid()}"

summary_fields = [
    "variant_id",
    "carrier_count",
    "mapped_carrier_count",
    "carrier_samples",
    "ontology_term_count",
    "ontology_terms",
    "sample_ontology_json",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "source",
    "gene",
    "reason",
    "window_start_0based",
    "window_end_0based",
    "status",
    "summary_scope",
    "delta_expression",
    "delta_splicing",
    "delta_accessibility",
    "delta_tf_binding",
    "delta_histone",
    "delta_contact_map",
    "top_effect_label",
    "max_abs_effect",
    "priority_tier",
    "request_fingerprint",
    "variant_output_pickle",
]

reused = 0
generated = 0
errors = 0

with (
    open(variant_manifest, newline="") as vin,
    open(summary_tmp, "w", newline="") as sout,
):
    reader = csv.DictReader(vin, delimiter="\t")
    writer = csv.DictWriter(
        sout,
        fieldnames=summary_fields,
        delimiter="\t",
    )
    writer.writeheader()

    for row in reader:
        variant_id = row["variant_id"]
        safe_variant_id = clean_name(variant_id)
        chrom = row["chrom"]
        pos = int(row["pos"])
        ref = row["ref"].upper().strip()
        alt = row["alt"].upper().strip()
        ontology_terms = sorted(set(split_terms(row["ontology_terms"])))

        pickle_path = os.path.join(
            cache_root,
            f"{safe_variant_id}.variant_output.pkl.gz",
        )
        request_path = os.path.join(
            cache_root,
            f"{safe_variant_id}.request.json",
        )

        fingerprint, request_payload = request_fingerprint(
            row,
            ontology_terms,
        )

        status = ""
        score_half = None
        summary = {
            "delta_expression": "",
            "delta_splicing": "",
            "delta_accessibility": "",
            "delta_tf_binding": "",
            "delta_histone": "",
            "delta_contact_map": "",
            "top_effect_label": "NA",
            "max_abs_effect": "",
            "priority_tier": "LOW",
        }

        try:
            if not ontology_terms:
                raise ValueError("no_ontology_terms")
            if not set(ref).issubset(VALID_BASES):
                raise ValueError("invalid_REF")
            if not set(alt).issubset(VALID_BASES):
                raise ValueError("invalid_ALT")

            outputs = reusable_prediction(
                pickle_path,
                request_path,
                fingerprint,
            )

            if outputs is not None:
                status = "OK_REUSED_VARIANT"
                reused += 1
                print(
                    f"Reusing {variant_id}: "
                    f"{len(ontology_terms)} ontology term(s)"
                )
            else:
                variant = genome.Variant(
                    chromosome=chrom,
                    position=pos,
                    reference_bases=ref,
                    alternate_bases=alt,
                )
                interval = make_bounded_interval(
                    chrom,
                    pos,
                    ref,
                )

                print(
                    f"Predicting {variant_id}: "
                    f"{len(samples_by_variant.get(variant_id, []))} carrier(s), "
                    f"{len(ontology_terms)} unique ontology term(s)"
                )

                outputs = get_model().predict_variant(
                    interval=interval,
                    variant=variant,
                    ontology_terms=ontology_terms,
                    requested_outputs=requested_outputs,
                )

                # Pickle first; request metadata only becomes valid after the
                # pickle has been atomically finalized.
                atomic_pickle_dump(outputs, pickle_path)
                atomic_json_dump(
                    {
                        "fingerprint": fingerprint,
                        "request": request_payload,
                        "variant_id": variant_id,
                    },
                    request_path,
                )

                status = "OK_VARIANT"
                generated += 1

            score_half = COMPARABLE_HALF_BY_VARIANT_TYPE.get(
                str(row.get("variant_type", "")).strip().upper()
            )
            summary = summarize_variant_output(outputs, half=score_half)

            # Create per-sample *symlinks*, not pickle copies. Existing plotters
            # that discover raw_variant_outputs/<sample>/... can therefore find
            # the same shared prediction without multiplying disk usage.
            if create_sample_symlinks:
                for sample_row in samples_by_variant.get(variant_id, []):
                    sample_dir = os.path.join(
                        raw_links_root,
                        sample_row["sample_dir"],
                    )
                    os.makedirs(sample_dir, exist_ok=True)

                    link_path = os.path.join(
                        sample_dir,
                        f"{safe_variant_id}.variant_output.pkl.gz",
                    )
                    target = os.path.relpath(
                        pickle_path,
                        start=sample_dir,
                    )

                    if os.path.lexists(link_path):
                        if (
                            os.path.islink(link_path)
                            and os.readlink(link_path) == target
                        ):
                            pass
                        else:
                            os.unlink(link_path)

                    if not os.path.lexists(link_path):
                        os.symlink(target, link_path)

        except Exception as exc:
            errors += 1
            status = f"ERROR: {exc}"
            print(
                f"ERROR {variant_id}: {exc}",
                file=sys.stderr,
            )

        writer.writerow({
            "variant_id": variant_id,
            "carrier_count": row["carrier_count"],
            "mapped_carrier_count": row["mapped_carrier_count"],
            "carrier_samples": row["carrier_samples"],
            "ontology_term_count": row["ontology_term_count"],
            "ontology_terms": row["ontology_terms"],
            "sample_ontology_json": row["sample_ontology_json"],
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "variant_type": row.get("variant_type", "NA"),
            "source": row.get("source", "NA"),
            "gene": row.get("gene", "NA"),
            "reason": row.get("reason", "NA"),
            "window_start_0based": row["window_start_0based"],
            "window_end_0based": row["window_end_0based"],
            "status": status,
            "summary_scope": (
                "max_across_all_requested_ontology_tracks"
                + (f"_{score_half}_half_only" if score_half else "")
            ),
            "delta_expression": summary["delta_expression"],
            "delta_splicing": summary["delta_splicing"],
            "delta_accessibility": summary["delta_accessibility"],
            "delta_tf_binding": summary["delta_tf_binding"],
            "delta_histone": summary["delta_histone"],
            "delta_contact_map": summary["delta_contact_map"],
            "top_effect_label": summary["top_effect_label"],
            "max_abs_effect": summary["max_abs_effect"],
            "priority_tier": summary["priority_tier"],
            "request_fingerprint": fingerprint,
            "variant_output_pickle": (
                pickle_path if os.path.isfile(pickle_path) else ""
            ),
        })

os.replace(summary_tmp, summary_path)

print(f"Wrote variant summary: {summary_path}")
print(
    "Prediction accounting: "
    f"{reused} reused, {generated} generated, {errors} errors"
)
print(f"Shared prediction cache: {cache_root}")
if create_sample_symlinks:
    print(f"Per-sample pickle symlinks: {raw_links_root}")
PY_SCORE

########################################
# STEP 3 — FINALIZE CONVENIENCE TABLES
########################################

echo "=== STEP 3: Finalizing grouped output tables ==="

cp \
  "$RESULTS_DIR/alphagenome_scores.by_variant.tsv" \
  "$RESULTS_DIR/alphagenome_prioritized.by_variant.tsv"

cp \
  "$SAMPLE_ONTOLOGY_TSV" \
  "$RESULTS_DIR/variant_sample_ontology.tsv"

echo "Grouped AlphaGenome run complete."
echo "Outputs:"
if [[ -n "$SELECTION_CSV" ]]; then
  echo "  Selection CSV:             $SELECTION_CSV"
else
  echo "  Selection CSV:             disabled"
fi
if [[ -n "$GENE_LIST" ]]; then
  echo "  Gene list:                 $GENE_LIST"
  echo "  GTF:                       $GTF"
  echo "  Gene distance (bp):        $GENE_DISTANCE_BP"
fi
echo "  Selection match report:    $SELECTION_REPORT_TSV"
echo "  Gene proximity report:     $GENE_PROXIMITY_REPORT_TSV"
echo "  Variant manifest:          $VARIANT_MANIFEST"
echo "  Sample compatibility map: $SAMPLE_MANIFEST"
echo "  Variant/sample ontologies: $SAMPLE_ONTOLOGY_TSV"
echo "  Variant score table:       $RESULTS_DIR/alphagenome_scores.by_variant.tsv"
echo "  Shared pickle cache:       $CACHE_DIR/"
echo "  Sample pickle symlinks:    $RAW_OUTPUT_DIR/<sample_id>/"
echo
echo "Each unique SV is submitted to AlphaGenome once with the union of ontology"
echo "terms belonging to all mapped carrier samples."

echo
echo "Selection semantics:"
echo "  If neither GENE_LIST nor SELECTION_CSV is supplied, ALL variants are run."
echo "  If GENE_LIST and SELECTION_CSV are both supplied, an SV must pass BOTH filters."
echo "  If only one is supplied, that selection source is used by itself."
echo "  The table selects SVs, not individual carriers."
echo "  AnnotSV input is matched primarily by ID -> original_variant_ids."
echo "  Each selected SV is still predicted once using the union of ontology terms"
echo "  from all known carrier samples in CARRIERS_CSV."


