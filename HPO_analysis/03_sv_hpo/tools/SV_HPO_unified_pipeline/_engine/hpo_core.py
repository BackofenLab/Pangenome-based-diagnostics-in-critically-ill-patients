                      
"""Ontology-based patient–gene ranking engine."""

import argparse
import json
import math
import os
import re
from collections import defaultdict, deque
from difflib import SequenceMatcher
from functools import lru_cache
from pathlib import Path

import pandas as pd


SCRIPT_VERSION = "2026-08-15-sv-hpo-standalone-v5-core"
RANKING_MODEL_VERSION = "v5_hpo_core_ic_specificity_redundancy_pruned"

RECURRENCE_CLASSES = [
    "sample_specific",
    "present_in_at_least_2",
    "high_sample_frequency",
]

SOURCE_WEIGHTS = {
    "OMIM": 1.00,
    "ORPHANET": 1.00,
    "DECIPHER": 1.00,
    "GENEREVIEWS": 1.00,
    "HGMD": 1.00,
    "CLINVAR": 0.75,
    "CLINGEN": 0.85,
    "CLINGEN_CURATION": 0.85,
    "SYSNDD": 0.85,
    "GWAS": 0.40,
    "GWAS_CATALOG": 0.40,
    "UNKNOWN": 0.50,
}

HPO_SYSTEM_ROOTS = {
    "cardiac": ["HP:0001626"],
    "renal_urinary": ["HP:0000119", "HP:0010935", "HP:0010936"],
    "nervous_system": ["HP:0000707"],
    "neurodevelopmental": ["HP:0012759"],
    "eye": ["HP:0000478"],
    "blood_hematologic": ["HP:0001871"],
    "respiratory": ["HP:0002086"],
    "endocrine_metabolic": ["HP:0000818", "HP:0001939"],
    "growth_prenatal_neonatal": ["HP:0001197", "HP:0001507"],
    "muscle": ["HP:0003011"],
    "connective_tissue": ["HP:0003549"],
    "skeletal": ["HP:0000924"],
    "craniofacial": ["HP:0000152"],
    "abdominal_wall": ["HP:0004298"],
    "immune": ["HP:0002715"],
    "integument": ["HP:0001574"],
    "neoplasm": ["HP:0002664"],
}

MIN_DIRECT_MATCH_TERM_DEPTH = 4
MAX_SHARED_ANCESTOR_TOTAL_DISTANCE = 6
MAX_SCORED_PATIENT_TERMS_PER_GENE_HPO_ID = 2
BROAD_SPAN_EVENT_PENALTY = 0.25
MAX_INDEPENDENT_EVENT_BONUS = 12.0
MIN_HPO_INFORMATION_CONTENT_WEIGHT = 0.25

BROAD_HPO_TERMS_FOR_SCORING = {
    "HP:0000001",
    "HP:0000118",
    "HP:0000152",
    "HP:0000478",
    "HP:0000707",
    "HP:0000818",
    "HP:0000924",
    "HP:0001197",
    "HP:0001507",
    "HP:0001510",
    "HP:0001574",
    "HP:0001626",
    "HP:0001871",
    "HP:0001939",
    "HP:0002086",
    "HP:0002664",
    "HP:0002715",
    "HP:0003011",
    "HP:0003549",
    "HP:0000119",
    "HP:0010935",
    "HP:0010936",
}

TOO_BROAD_HPO_ANCESTORS = set(BROAD_HPO_TERMS_FOR_SCORING)

ORGAN_SYSTEM_KEYWORDS = {
    "cardiac": [
        "heart", "cardiac", "cardio", "cardiovascular", "ventricular", "ventricle",
        "atrial", "atrium", "pulmonary artery", "ductus arteriosus", "aorta",
        "aortic", "valve", "cardiomyopathy", "rhabdomyoma", "pericardial",
        "septal defect", "congenital heart", "heart morphology", "heart defect",
    ],
    "renal_urinary": [
        "kidney", "renal", "urinary", "ureter", "ureteral", "bladder",
        "urogenital", "nephron", "nephro", "cystic kidney", "cakut",
        "renal tract", "urinary tract",
    ],
    "neurodevelopmental": [
        "autism", "developmental", "neurodevelopmental", "intellectual", "speech",
        "language", "social", "behavior", "behaviour", "cognitive",
        "developmental delay",
    ],
    "growth_prenatal_neonatal": [
        "growth", "intrauterine", "premature", "birth", "prenatal", "fetal",
        "foetal", "neonatal", "newborn",
    ],
    "hematologic_metabolic": [
        "thrombocytopenia", "leukopenia", "anemia", "anaemia", "blood", "platelet",
        "hemolytic", "haemolytic", "bilirubin", "hyperbilirubinemia",
        "glucose-6-phosphate", "g6pd", "electrolyte", "hypokalemia",
        "hyponatremia", "sodium", "potassium",
    ],
    "eye": [
        "eye", "ocular", "glaucoma", "retina", "retinal", "cornea", "corneal",
        "discharge", "epiphora", "purulent eye",
    ],
    "respiratory": [
        "respiratory", "lung", "pulmonary", "breathing", "respiration", "distress",
        "airway", "intubation",
    ],
    "broad_malformation": [
        "congenital", "malformation", "anomaly", "anomalies", "cleft",
        "omphalocele", "agenesis", "dysplasia", "defect",
    ],
}


                                                                        
                      
                                                                        
def win_long_path(path):
    """
    Convert a path to a Windows long-path-safe string.

    On Windows, normal paths may fail near 260 characters with FileNotFoundError,
    even when the parent directory exists.

    C:\\some\\very\\long\\path -> \\\\?\\C:\\some\\very\\long\\path
    """
    path = os.fspath(path)

    if os.name != "nt":
        return path

    path = os.path.abspath(path)

    if path.startswith("\\\\?\\"):
        return path

    if path.startswith("\\\\"):
        return "\\\\?\\UNC\\" + path.lstrip("\\")

    return "\\\\?\\" + path


def ensure_file_parent(path):
    path = Path(path)
    parent = path.parent

    if str(parent) not in ["", "."]:
        os.makedirs(win_long_path(parent), exist_ok=True)

    return path


def ensure_dir(path):
    path = Path(path)
    os.makedirs(win_long_path(path), exist_ok=True)
    return path


def write_text(path, text=""):
    path = ensure_file_parent(path)
    with open(win_long_path(path), "w", encoding="utf-8", newline="") as out:
        out.write(text)


def write_empty_text(path):
    write_text(path, "")


def write_tsv(df, path):
    path = ensure_file_parent(path)
    df.to_csv(win_long_path(path), sep="\t", index=False)


def clean_cli_path(path):
    """Return a lightly sanitized command-line path string.

    PowerShell/Windows runs often pass deeply nested relative paths containing
    ``..``.  Python's plain ``Path.exists()`` can fail before the path is
    normalized/long-path-prefixed, so readers below normalize first and then use
    ``win_long_path`` for the existence check and open/read call.
    """
    s = os.fspath(path).strip()

                                                                 
    if len(s) >= 2 and s[0] == s[-1] and s[0] in {"'", '"'}:
        s = s[1:-1].strip()

    s = os.path.expanduser(os.path.expandvars(s))
    return s


def normalize_cli_path(path):
    """Normalize a CLI path without requiring the target to exist."""
    s = clean_cli_path(path)

    if os.name == "nt":
                                                                             
                                                                                  
        return Path(os.path.abspath(s))

    return Path(s)


def path_exists_for_io(path):
    return os.path.exists(win_long_path(path))


def missing_path_error(label, original_path, resolved_path):
    return FileNotFoundError(
        f"{label} not found after Windows-safe path normalization.\n"
        f"  Provided path: {original_path}\n"
        f"  Resolved path: {resolved_path}\n"
        f"  Current working directory: {Path.cwd()}"
    )


def read_tsv(path, label="TSV file"):
    original_path = path
    path = normalize_cli_path(path)
    if not path_exists_for_io(path):
        raise missing_path_error(label, original_path, path)
    return pd.read_csv(win_long_path(path), sep="\t", dtype=str, low_memory=False)


def read_json(path, label="JSON file"):
    original_path = path
    path = normalize_cli_path(path)
    if not path_exists_for_io(path):
        raise missing_path_error(label, original_path, path)
    with open(win_long_path(path), "r", encoding="utf-8") as f:
        return json.load(f)


                                                                        
                 
                                                                        
def safe_num(series):
    return pd.to_numeric(series, errors="coerce")


def clean_str(x, default=""):
    if x is None:
        return default
    s = str(x).strip()
    if s.lower() in {"", ".", "nan", "none", "<na>", "na", "null"}:
        return default
    return s


def normalize_id(x):
    return clean_str(x)


def normalize_hpo_id(x):
    x = clean_str(x).upper()
    m = re.search(r"HP:\d{7}", x)
    return m.group(0) if m else ""


def clean_gene(x):
    return clean_str(x).upper()


def sanitize_name(x):
    if pd.isna(x):
        return "NA"
    x = str(x)
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    x = x.strip("_")
    return x if x else "NA"


GENE_ALIGNED_ANNOTATION_COLUMNS = [
                                                                               
              
                                                          
                                                      
                              
                                                                   
    "functional_tier",
    "Location",
    "Location2",
    "Frameshift",
    "Overlapped_CDS_length",
    "Overlapped_CDS_percent",
    "Dist_nearest_SS",
    "ACMG_class",
    "AnnotSV_ranking_score",
]

MISSING_FIELD_TOKENS = {"", ".", "NA", "N/A", "nan", "NaN", "None", "<NA>", "null", "NULL"}


def is_missing_field_value(x):
    if pd.isna(x):
        return True
    return str(x).strip() in MISSING_FIELD_TOKENS


def split_comma_slots(x):
    """Split an AnnotSV comma-aligned field while preserving '.' placeholders."""
    if pd.isna(x):
        return []

    s = str(x).strip()
    if s in MISSING_FIELD_TOKENS:
        return []

    slots = []
    for part in s.split(","):
        p = str(part).strip()
        slots.append(p if p else ".")
    return slots


def split_gene_slot_members(x):
    """Split genes inside one comma slot. Pipes are intra-slot, not comma-slot separators."""
    if pd.isna(x):
        return []

    s = str(x).strip()
    if s in MISSING_FIELD_TOKENS:
        return []

    genes = []
    seen = set()

                                                                             
                                                                             
    for g in re.split(r"[|;]+", s):
        g_clean = clean_gene(g)
        if not g_clean or g_clean in MISSING_FIELD_TOKENS:
            continue
        if g_clean not in seen:
            genes.append(g_clean)
            seen.add(g_clean)

    return genes


def split_gene_field(x):
    """
    Return a flat nonredundant gene list from a Gene_name cell.

    This helper is only for counting/list outputs. Gene-specific annotation
    mapping must use iter_gene_aligned_annotation_records(), because comma
    positions in AnnotSV fields are concordant across Gene_name, Location,
    Location2, Frameshift, CDS overlap, splice distance, ACMG_class, etc.
    """
    genes = []
    seen = set()

    for slot in split_comma_slots(x):
        for g in split_gene_slot_members(slot):
            if g not in seen:
                genes.append(g)
                seen.add(g)

    return genes


def get_slot_value(slots, slot_index, default="."):
    if slot_index is None or slot_index < 0 or slot_index >= len(slots):
        return default
    value = str(slots[slot_index]).strip()
    return value if value else default


def choose_annotation_slot_for_single_gene(annotation_slots_by_col):
    """
    Infer the annotation slot for a collapsed single-gene Gene_name field.

    Some AnnotSV rows have Gene_name='ASMTL' but annotation columns like
    Location='.,intron1-intron1' and Location2='.,CDS'. In that case the
    first comma slot is a placeholder/whole-event slot and the real gene
    annotation starts at slot 2, so return index 1.
    """
    max_slots = max([len(v) for v in annotation_slots_by_col.values()] + [0])
    if max_slots <= 1:
        return 0, "single_gene_single_annotation_slot"

                                                                          
                                                                          
                       
                              
                           
                                                                           
    gene_local_columns = [
        "Location", "Location2", "Frameshift", "Overlapped_CDS_length",
        "Overlapped_CDS_percent", "Dist_nearest_SS",
    ]
    shifted_votes = []
    for col in gene_local_columns:
        slots = annotation_slots_by_col.get(col, [])
        if len(slots) <= 1 or not is_missing_field_value(slots[0]):
            continue
        informative_after_placeholder = [
            i for i, value in enumerate(slots[1:], start=1)
            if not is_missing_field_value(value)
        ]
        if informative_after_placeholder:
            shifted_votes.append(informative_after_placeholder[0])

    if shifted_votes:
        vote_counts = pd.Series(shifted_votes).value_counts()
        best_count = int(vote_counts.max())
        best_indices = sorted(int(i) for i, count in vote_counts.items() if int(count) == best_count)
        return best_indices[0], "single_gene_shifted_by_gene_local_annotation_vote"

    informative = []
    for i in range(max_slots):
        any_value = False
        for slots in annotation_slots_by_col.values():
            if i < len(slots) and not is_missing_field_value(slots[i]):
                any_value = True
                break
        if any_value:
            informative.append(i)

    if len(informative) == 1:
        idx = informative[0]
        if idx == 0:
            return 0, "single_gene_informative_annotation_slot_1"
        return idx, "single_gene_shifted_to_only_informative_annotation_slot"

    if informative and informative[0] > 0:
        return informative[0], "single_gene_shifted_to_first_informative_annotation_slot"

    return 0, "single_gene_ambiguous_used_slot_1"


def iter_gene_aligned_annotation_records(row, gene_col="Gene_name", aligned_cols=None):
    """
    Yield one dict per analysis gene while preserving AnnotSV comma alignment.

    The comma is the primary alignment separator. A pipe inside one comma slot
    is treated as multiple genes belonging to the same annotation slot. If an
    aggregate pipe slot is followed by individual comma slots for the same
    genes, the aggregate slot is skipped so HPO scoring sees the gene-specific
    slots instead of duplicate placeholder rows.
    """
    if aligned_cols is None:
        aligned_cols = GENE_ALIGNED_ANNOTATION_COLUMNS

    original_gene_field = clean_str(row.get(gene_col, "."), ".")
    gene_slots = split_comma_slots(original_gene_field)

    present_aligned_cols = [c for c in aligned_cols if c in row.index and c != gene_col]
    annotation_slots_by_col = {c: split_comma_slots(row.get(c, ".")) for c in present_aligned_cols}
    max_annotation_slots = max([len(v) for v in annotation_slots_by_col.values()] + [0])

    if not gene_slots:
        yield {
            "gene": ".",
            "gene_slot_index0": None,
            "gene_slot_raw": ".",
            "gene_slot_member_count": 0,
            "annotation_slot_index0": None,
            "annotation_slot_count": max_annotation_slots,
            "alignment_status": "no_gene_name",
            "annotations": {c: "." for c in present_aligned_cols},
        }
        return

    slot_members = [split_gene_slot_members(slot) for slot in gene_slots]
    singleton_genes_elsewhere = set()
    for members in slot_members:
        if len(members) == 1:
            singleton_genes_elsewhere.add(members[0])

                                                                                
                                                                             
    if len(gene_slots) == 1 and len(slot_members[0]) == 1:
        annotation_idx, status = choose_annotation_slot_for_single_gene(annotation_slots_by_col)
        gene = slot_members[0][0]
        yield {
            "gene": gene,
            "gene_slot_index0": 0,
            "gene_slot_raw": gene_slots[0],
            "gene_slot_member_count": 1,
            "annotation_slot_index0": annotation_idx,
            "annotation_slot_count": max_annotation_slots,
            "alignment_status": status,
            "annotations": {c: get_slot_value(slots, annotation_idx) for c, slots in annotation_slots_by_col.items()},
        }
        return

                                                                         
                                                                               
    if len(gene_slots) == 1 and len(slot_members[0]) > 1:
        members = slot_members[0]
        if max_annotation_slots == len(members) + 1:
            slot0_is_empty = all(
                (len(slots) == 0 or is_missing_field_value(slots[0]))
                for slots in annotation_slots_by_col.values()
            )
            if slot0_is_empty:
                for offset, gene in enumerate(members, start=1):
                    yield {
                        "gene": gene,
                        "gene_slot_index0": 0,
                        "gene_slot_raw": gene_slots[0],
                        "gene_slot_member_count": len(members),
                        "annotation_slot_index0": offset,
                        "annotation_slot_count": max_annotation_slots,
                        "alignment_status": "pipe_genes_mapped_by_order_after_leading_placeholder",
                        "annotations": {c: get_slot_value(slots, offset) for c, slots in annotation_slots_by_col.items()},
                    }
                return

    emitted = False
    for slot_index, members in enumerate(slot_members):
        if not members:
            continue

        genes_to_emit = list(members)
        status = "comma_slot_aligned"

        if len(members) > 1 and singleton_genes_elsewhere:
                                                                              
                                                                           
            genes_to_emit = [g for g in members if g not in singleton_genes_elsewhere]
            if not genes_to_emit:
                continue
            status = "aggregate_pipe_slot_partially_used_missing_singletons_only"

        for gene in genes_to_emit:
            emitted = True
            yield {
                "gene": gene,
                "gene_slot_index0": slot_index,
                "gene_slot_raw": gene_slots[slot_index],
                "gene_slot_member_count": len(members),
                "annotation_slot_index0": slot_index,
                "annotation_slot_count": max_annotation_slots,
                "alignment_status": status,
                "annotations": {c: get_slot_value(slots, slot_index) for c, slots in annotation_slots_by_col.items()},
            }

    if not emitted:
        yield {
            "gene": ".",
            "gene_slot_index0": None,
            "gene_slot_raw": original_gene_field,
            "gene_slot_member_count": 0,
            "annotation_slot_index0": None,
            "annotation_slot_count": max_annotation_slots,
            "alignment_status": "no_emittable_gene_after_alignment",
            "annotations": {c: "." for c in present_aligned_cols},
        }


def count_unique_genes(df, gene_col):
    if df.empty:
        return 0
    genes = set()
    for x in df[gene_col].dropna().tolist():
        for g in split_gene_field(x):
            genes.add(g)
    return len(genes)


def list_unique_limited(values, limit=60):
    clean = []
    for v in values:
        if pd.isna(v):
            continue
        v = str(v).strip()
        if not v or v in [".", "nan", "None", "NA"]:
            continue
        parts = [p for p in v.split(";") if p and p != "."]
        if len(parts) > 1:
            clean.extend(parts)
        else:
            clean.append(v)
    uniq = sorted(set(clean))
    if len(uniq) <= limit:
        return ";".join(uniq) if uniq else "."
    return ";".join(uniq[:limit]) + f";...(+{len(uniq) - limit} more)"


def require_columns(df, cols, file_label):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(
            f"{file_label} is missing required columns: {missing}\n"
            f"Available columns: {', '.join(map(str, df.columns.tolist()))}"
        )


def find_first_existing_column(df, candidates):
    exact = {str(c): c for c in df.columns}
    lower = {str(c).lower(): c for c in df.columns}
    for cand in candidates:
        cand = str(cand)
        if cand in exact:
            return exact[cand]
        if cand.lower() in lower:
            return lower[cand.lower()]
    return None


def truthy_flag(x):
    s = clean_str(x).lower()
    return s in {"1", "true", "t", "yes", "y", "broad", "broad_span", "warning"}


def make_sv_key(df):
    if df.empty:
        return pd.Series(dtype="object", index=df.index)

    if "_sv_key" in df.columns:
        return df["_sv_key"].astype(str)

    if "AnnotSV_ID" in df.columns:
        return df["AnnotSV_ID"].astype(str)

    required = ["chrom", "pos", "end", "raw_svtype"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Cannot create SV key. Missing columns: {missing}. "
            "Need _sv_key, AnnotSV_ID, or chrom/pos/end/raw_svtype."
        )

    return (
        df["chrom"].astype(str)
        + ":"
        + df["pos"].astype(str)
        + "-"
        + df["end"].astype(str)
        + ":"
        + df["raw_svtype"].astype(str)
    )


                                                                        
                            
                                                                        
def write_gene_list(genes, path):
    if not genes:
        write_empty_text(path)
        return
    text = "".join(f"{g}\n" for g in genes)
    write_text(path, text)


def write_nonredundant_gene_outputs(df, out_prefix, gene_col):
    out_prefix = Path(out_prefix)
    gene_list_file = Path(str(out_prefix) + ".nonredundant_genes.txt")
    gene_map_file = Path(str(out_prefix) + ".gene_to_sv_mapping.tsv")

    ensure_file_parent(gene_list_file)
    ensure_file_parent(gene_map_file)

    gene_map_columns = [
        "Gene_name", "Gene_name_original_field", "gene_split_index",
        "gene_annotation_slot_index", "gene_annotation_alignment_status",
        "Gene_name_annotation_slot_raw", "sv_key", "sample_base", "Nationality", "Ancestry", "Gender",
        "chrom", "pos", "end", "sv_id", "AnnotSV_ID", "raw_svtype",
        "collapsed_svclass", "svlen_abs", "GT", "FILTER", "AF", "AC", "AN",
        "candidate_tier", "functional_tier", "Location", "Location2", "BAM_QC",
        "BAM_SVQ", "BAM_SUP", "BAM_DP", "repeat_or_segdup_flag",
        "external_common_flag", "high_confidence_DEL_INS_event", "ACMG_class",
        "AnnotSV_ranking_score", "global_carrier_n", "global_carrier_freq",
        "global_recurrence_class", "nationality_carrier_n",
        "nationality_total_samples", "nationality_carrier_freq",
        "nationality_recurrence_class",
    ]

    rows = []
    if not df.empty:
        for _, r in df.iterrows():
            for rec in iter_gene_aligned_annotation_records(r, gene_col=gene_col):
                gene = rec["gene"]
                annotations = rec.get("annotations", {})
                rows.append({
                    "Gene_name": gene,
                    "Gene_name_original_field": clean_str(r.get(gene_col, "."), "."),
                    "gene_split_index": (rec["gene_slot_index0"] + 1) if rec.get("gene_slot_index0") is not None else ".",
                    "gene_annotation_slot_index": (rec["annotation_slot_index0"] + 1) if rec.get("annotation_slot_index0") is not None else ".",
                    "gene_annotation_alignment_status": rec.get("alignment_status", "."),
                    "Gene_name_annotation_slot_raw": rec.get("gene_slot_raw", "."),
                    "sv_key": r.get("_sv_key", "."),
                    "sample_base": r.get("sample_base", "."),
                    "Nationality": r.get("Nationality", "."),
                    "Ancestry": r.get("Ancestry", "."),
                    "Gender": r.get("Gender", "."),
                    "chrom": r.get("chrom", "."),
                    "pos": r.get("pos", "."),
                    "end": r.get("end", "."),
                    "sv_id": r.get("sv_id", "."),
                    "AnnotSV_ID": r.get("AnnotSV_ID", "."),
                    "raw_svtype": r.get("raw_svtype", "."),
                    "collapsed_svclass": r.get("collapsed_svclass", "."),
                    "svlen_abs": r.get("svlen_abs", "."),
                    "GT": r.get("GT", r.get("GTcarrier_hap", ".")),
                    "FILTER": r.get("FILTER", "."),
                    "AF": r.get("AF", "."),
                    "AC": r.get("AC", "."),
                    "AN": r.get("AN", "."),
                    "candidate_tier": r.get("candidate_tier", "."),
                    "functional_tier": annotations.get("functional_tier", r.get("functional_tier", ".")),
                    "Location": annotations.get("Location", r.get("Location", ".")),
                    "Location2": annotations.get("Location2", r.get("Location2", ".")),
                    "BAM_QC": r.get("BAM_QC", "."),
                    "BAM_SVQ": r.get("BAM_SVQ", r.get("BAM_SVQ_num", ".")),
                    "BAM_SUP": r.get("BAM_SUP", r.get("BAM_SUP_num", ".")),
                    "BAM_DP": r.get("BAM_DP", r.get("BAM_DP_num", ".")),
                    "repeat_or_segdup_flag": r.get("repeat_or_segdup_flag", "."),
                    "external_common_flag": r.get("external_common_flag", "."),
                    "high_confidence_DEL_INS_event": r.get("high_confidence_DEL_INS_event", "."),
                    "ACMG_class": annotations.get("ACMG_class", r.get("ACMG_class", ".")),
                    "AnnotSV_ranking_score": annotations.get("AnnotSV_ranking_score", r.get("AnnotSV_ranking_score", ".")),
                    "global_carrier_n": r.get("global_carrier_n", "."),
                    "global_carrier_freq": r.get("global_carrier_freq", "."),
                    "global_recurrence_class": r.get("global_recurrence_class", "."),
                    "nationality_carrier_n": r.get("nationality_carrier_n", "."),
                    "nationality_total_samples": r.get("nationality_total_samples", "."),
                    "nationality_carrier_freq": r.get("nationality_carrier_freq", "."),
                    "nationality_recurrence_class": r.get("nationality_recurrence_class", "."),
                })

    if not rows:
        write_empty_text(gene_list_file)
        write_tsv(pd.DataFrame(columns=gene_map_columns), gene_map_file)
        return

    gene_map = pd.DataFrame(rows).drop_duplicates()
    for col in gene_map_columns:
        if col not in gene_map.columns:
            gene_map[col] = "."
    gene_map = gene_map[gene_map_columns]
    genes = sorted(gene_map["Gene_name"].dropna().astype(str).unique())
    write_gene_list(genes, gene_list_file)
    write_tsv(gene_map, gene_map_file)


def add_global_recurrence(filtered, total_samples, high_sample_frequency):
    if not filtered.empty:
        global_counts = (
            filtered.groupby("_sv_key")["sample_base"]
            .nunique()
            .rename("global_carrier_n")
            .reset_index()
        )
        filtered = filtered.merge(global_counts, on="_sv_key", how="left")
        filtered["global_carrier_freq"] = filtered["global_carrier_n"] / float(total_samples)
    else:
        filtered["global_carrier_n"] = pd.Series(dtype="float")
        filtered["global_carrier_freq"] = pd.Series(dtype="float")

    filtered["global_recurrence_class"] = "sample_specific"
    filtered.loc[filtered["global_carrier_n"] >= 2, "global_recurrence_class"] = "present_in_at_least_2"
    filtered.loc[filtered["global_carrier_freq"] >= high_sample_frequency, "global_recurrence_class"] = "high_sample_frequency"
    return filtered


def add_nationality_recurrence(filtered, df, high_sample_frequency):
    if not filtered.empty:
        nat_counts = (
            filtered.groupby(["Nationality", "_sv_key"], dropna=False)["sample_base"]
            .nunique()
            .rename("nationality_carrier_n")
            .reset_index()
        )
        nat_denoms = (
            df.groupby("Nationality", dropna=False)["sample_base"]
            .nunique()
            .rename("nationality_total_samples")
            .reset_index()
        )
        filtered = filtered.merge(nat_counts, on=["Nationality", "_sv_key"], how="left")
        filtered = filtered.merge(nat_denoms, on="Nationality", how="left")
        filtered["nationality_carrier_freq"] = (
            filtered["nationality_carrier_n"] / filtered["nationality_total_samples"]
        )
    else:
        filtered["nationality_carrier_n"] = pd.Series(dtype="float")
        filtered["nationality_total_samples"] = pd.Series(dtype="float")
        filtered["nationality_carrier_freq"] = pd.Series(dtype="float")

    filtered["nationality_recurrence_class"] = "sample_specific"
    filtered.loc[filtered["nationality_carrier_n"] >= 2, "nationality_recurrence_class"] = "present_in_at_least_2"
    filtered.loc[filtered["nationality_carrier_freq"] >= high_sample_frequency, "nationality_recurrence_class"] = "high_sample_frequency"
    return filtered


def add_ancestry_recurrence(filtered, df, high_sample_frequency):
    """
    Adds ancestry-specific recurrence columns.

    Suggestion:
      Use this as group-level context. It should not by itself make a variant causal.
      In small ancestry groups, high frequency can be unstable.
    """
    if "Ancestry" not in filtered.columns or "Ancestry" not in df.columns:
        filtered["ancestry_carrier_n"] = pd.Series(dtype="float")
        filtered["ancestry_total_samples"] = pd.Series(dtype="float")
        filtered["ancestry_carrier_freq"] = pd.Series(dtype="float")
        filtered["ancestry_recurrence_class"] = "not_available"
        return filtered

    if not filtered.empty:
        anc_counts = (
            filtered.groupby(["Ancestry", "_sv_key"], dropna=False)["sample_base"]
            .nunique()
            .rename("ancestry_carrier_n")
            .reset_index()
        )
        anc_denoms = (
            df.groupby("Ancestry", dropna=False)["sample_base"]
            .nunique()
            .rename("ancestry_total_samples")
            .reset_index()
        )
        filtered = filtered.merge(anc_counts, on=["Ancestry", "_sv_key"], how="left")
        filtered = filtered.merge(anc_denoms, on="Ancestry", how="left")
        filtered["ancestry_carrier_freq"] = filtered["ancestry_carrier_n"] / filtered["ancestry_total_samples"]
    else:
        filtered["ancestry_carrier_n"] = pd.Series(dtype="float")
        filtered["ancestry_total_samples"] = pd.Series(dtype="float")
        filtered["ancestry_carrier_freq"] = pd.Series(dtype="float")

    filtered["ancestry_recurrence_class"] = "sample_specific"
    filtered.loc[filtered["ancestry_carrier_n"] >= 2, "ancestry_recurrence_class"] = "present_in_at_least_2"
    filtered.loc[filtered["ancestry_carrier_freq"] >= high_sample_frequency, "ancestry_recurrence_class"] = "high_sample_frequency"
    return filtered


def parse_gt_alt_and_called_alleles(gt):
    """
    Parse a genotype string and return:
      (alternate_allele_count, called_allele_count, parse_status)

    Examples:
      0|1 -> AC contribution 1, called alleles 2
      1|1 -> AC contribution 2, called alleles 2
      .|1 -> AC contribution 1, called alleles 1
      1/. -> AC contribution 1, called alleles 1

    Any non-zero allele is counted as an ALT allele. This is appropriate for
    the collapsed SV table where each row represents a carrier of the event.
    """
    gt = clean_str(gt)

    if not gt:
        return 0, 0, "missing_gt"

                                                                          
    gt_only = gt.split(":", 1)[0]
    alleles = re.split(r"[\/|]", gt_only)

    alt_count = 0
    called_count = 0
    saw_unparsed = False

    for allele in alleles:
        allele = clean_str(allele)

        if not allele or allele == ".":
            continue

        called_count += 1

        try:
            if int(allele) > 0:
                alt_count += 1
        except Exception:
                                                                                     
            saw_unparsed = True
            if allele not in {"0", "."}:
                alt_count += 1

    if called_count == 0:
        return 0, 0, "no_called_alleles"

    if saw_unparsed:
        return alt_count, called_count, "parsed_with_noninteger_allele"

    return alt_count, called_count, "parsed"


def _join_unique_nonempty(values):
    clean = []
    for value in values:
        value = clean_str(value)
        if value:
            clean.append(value)
    return ";".join(sorted(set(clean))) if clean else "."


def _format_number_for_note(value):
    try:
        if pd.isna(value):
            return "."
        value = float(value)
        if value.is_integer():
            return str(int(value))
        return f"{value:.6g}"
    except Exception:
        return clean_str(value, ".")


def add_recalculated_cohort_ac_af(filtered, total_samples):
    """
    Add post-filter/cohort allele-count columns calculated directly from GT.

    Why this exists:
      The input AC/AF/AN columns are upstream callset-level annotations. After
      filtering, collapsing, and splitting to HPO/gene analyses, they may not
      equal the recalculated carrier/event counts in the final table.

    This function DOES NOT overwrite AF/AC/AN. It preserves those as upstream
    fields and adds explicit recalculated columns:
      - cohort_AC_recalc_from_GT
      - cohort_AN_diploid_estimate
      - cohort_AF_recalc_from_GT
      - carrier_called_alleles_recalc_from_GT
      - AC_recalculation_note

    Note:
      cohort_AN_diploid_estimate uses 2 * total_samples. If your cohort contains
      haploid/sex-chromosome calls or missing non-carrier genotypes, the exact VCF
      AN cannot be reconstructed from a carrier-only TSV. The recalculated AC is
      still useful because it is based on observed carrier GTs in this filtered table.
    """
    filtered = filtered.copy()

    new_cols = [
        "cohort_AC_recalc_from_GT",
        "cohort_AN_diploid_estimate",
        "cohort_AF_recalc_from_GT",
        "carrier_called_alleles_recalc_from_GT",
        "cohort_GT_carrier_n_recalc",
        "cohort_GT_het_sample_n",
        "cohort_GT_hom_alt_sample_n",
        "cohort_GT_missing_or_uncalled_sample_n",
        "input_AC_values_for_sv",
        "input_AF_values_for_sv",
        "input_AN_values_for_sv",
        "GT_parse_status_for_sv",
        "AC_recalculation_note",
    ]

    if filtered.empty:
        for col in new_cols:
            filtered[col] = pd.Series(dtype="object")
        return filtered

    if "_sv_key" not in filtered.columns:
        filtered["_sv_key"] = make_sv_key(filtered)

    if "sample_base" not in filtered.columns or "GT" not in filtered.columns:
        for col in new_cols:
            filtered[col] = "."
        filtered["AC_recalculation_note"] = "not_calculated_missing_sample_base_or_GT"
        return filtered

                                                                          
    for col in ["AF", "AC", "AN"]:
        if col in filtered.columns and f"input_{col}" not in filtered.columns:
            filtered[f"input_{col}"] = filtered[col]

    tmp = filtered[["_sv_key", "sample_base", "GT"]].copy()

    parsed = tmp["GT"].apply(parse_gt_alt_and_called_alleles)
    tmp["__alt_alleles"] = parsed.apply(lambda x: x[0])
    tmp["__called_alleles"] = parsed.apply(lambda x: x[1])
    tmp["__gt_parse_status"] = parsed.apply(lambda x: x[2])

                                                                                  
                                                                                 
    per_sample = (
        tmp.groupby(["_sv_key", "sample_base"], dropna=False)
        .agg(
            sample_alt_allele_count=("__alt_alleles", "max"),
            sample_called_allele_count=("__called_alleles", "max"),
            sample_gt_parse_status=("__gt_parse_status", _join_unique_nonempty),
        )
        .reset_index()
    )

    counts = (
        per_sample.groupby("_sv_key", dropna=False)
        .agg(
            cohort_AC_recalc_from_GT=("sample_alt_allele_count", "sum"),
            carrier_called_alleles_recalc_from_GT=("sample_called_allele_count", "sum"),
            cohort_GT_carrier_n_recalc=("sample_alt_allele_count", lambda x: int((x > 0).sum())),
            cohort_GT_het_sample_n=("sample_alt_allele_count", lambda x: int((x == 1).sum())),
            cohort_GT_hom_alt_sample_n=("sample_alt_allele_count", lambda x: int((x >= 2).sum())),
            cohort_GT_missing_or_uncalled_sample_n=("sample_called_allele_count", lambda x: int((x <= 0).sum())),
            GT_parse_status_for_sv=("sample_gt_parse_status", _join_unique_nonempty),
        )
        .reset_index()
    )

    total_samples = int(total_samples) if total_samples is not None else 0
    estimated_an = total_samples * 2 if total_samples > 0 else pd.NA
    counts["cohort_AN_diploid_estimate"] = estimated_an

    if total_samples > 0:
        counts["cohort_AF_recalc_from_GT"] = counts["cohort_AC_recalc_from_GT"] / float(estimated_an)
    else:
        counts["cohort_AF_recalc_from_GT"] = pd.NA

    original_cols = [c for c in ["AC", "AF", "AN"] if c in filtered.columns]
    if original_cols:
        original = (
            filtered[["_sv_key"] + original_cols]
            .drop_duplicates()
            .groupby("_sv_key", dropna=False)
            .agg({c: _join_unique_nonempty for c in original_cols})
            .reset_index()
        )
    else:
        original = pd.DataFrame({"_sv_key": filtered["_sv_key"].drop_duplicates()})

    for c in ["AC", "AF", "AN"]:
        if c not in original.columns:
            original[c] = "."

    original = original.rename(
        columns={
            "AC": "input_AC_values_for_sv",
            "AF": "input_AF_values_for_sv",
            "AN": "input_AN_values_for_sv",
        }
    )

    counts = counts.merge(original, on="_sv_key", how="left")

    def note_for_row(row):
        input_ac_values = clean_str(row.get("input_AC_values_for_sv"), ".")
        recalc_ac = row.get("cohort_AC_recalc_from_GT")

        if input_ac_values in {"", "."}:
            return "no_upstream_AC_available; cohort_AC_recalc_from_GT_added"

        input_acs = []
        for item in str(input_ac_values).split(";"):
            item = clean_str(item)
            if not item:
                continue
            try:
                input_acs.append(float(item))
            except Exception:
                pass

        if len(input_acs) == 1 and float(input_acs[0]) == float(recalc_ac):
            return "upstream_AC_matches_recalculated_GT_AC"

        return (
            "upstream_AC_differs_from_recalculated_GT_AC; "
            f"upstream_AC_values={input_ac_values}; "
            f"recalculated_GT_AC={_format_number_for_note(recalc_ac)}; "
            "use recalculated cohort columns for post-filter recurrence"
        )

    counts["AC_recalculation_note"] = counts.apply(note_for_row, axis=1)

    filtered = filtered.merge(counts, on="_sv_key", how="left")

    return filtered


def filter_sv_table(args):
    print(f"Running filter mode version: {SCRIPT_VERSION}")

    input_path = Path(args.input)
    outdir = ensure_dir(Path(args.outdir).resolve())

    df = read_tsv(input_path, "input SV file")

    required_cols = ["sample_base", "Nationality", "candidate_tier"]
    require_columns(df, required_cols, "input SV file")

    if args.gene_col not in df.columns:
        raise ValueError(
            f"Gene column '{args.gene_col}' not found. "
            f"Available columns include: {', '.join(df.columns[:40])} ..."
        )

    for col in args.location_cols:
        if col not in df.columns:
            raise ValueError(f"Requested location column not found: {col}")

    if "BAM_SVQ_num" in df.columns:
        bam_svq_col = "BAM_SVQ_num"
    elif "BAM_SVQ" in df.columns:
        bam_svq_col = "BAM_SVQ"
    else:
        raise ValueError("Need BAM_SVQ_num or BAM_SVQ column.")

    df["_BAM_SVQ_NUM"] = safe_num(df[bam_svq_col])
    location_text = df[args.location_cols].fillna("").astype(str).agg("|".join, axis=1)
    location_mask = location_text.str.contains(args.location_pattern, case=False, regex=True, na=False)
    tier_mask = df["candidate_tier"].fillna("").astype(str).str.contains(args.tier_regex, regex=True, na=False)
    svq_mask = df["_BAM_SVQ_NUM"] >= args.min_bam_svq

    filtered = df[svq_mask & location_mask & tier_mask].copy()

    if filtered.empty:
        print("WARNING: No rows passed the filters.")
        print(f"Input rows: {len(df)}")
        print(f"BAM_SVQ threshold: {args.min_bam_svq}")
        print(f"Location columns: {args.location_cols}")
        print(f"Location pattern: {args.location_pattern}")
        print(f"Tier regex: {args.tier_regex}")
        print("\nObserved candidate_tier values:")
        print(df["candidate_tier"].fillna(".").value_counts().head(30).to_string())

    filtered["_sv_key"] = make_sv_key(filtered)

    total_samples = args.total_samples if args.total_samples is not None else df["sample_base"].nunique()
    if total_samples == 0:
        raise ValueError("Total sample count is zero. Check sample_base column.")

    filtered = add_global_recurrence(filtered, total_samples, args.high_sample_frequency)
    filtered = add_nationality_recurrence(filtered, df, args.high_sample_frequency)
    filtered = add_ancestry_recurrence(filtered, df, args.high_sample_frequency)

                                                                              
                                                                      
    filtered = add_recalculated_cohort_ac_af(filtered, total_samples)

    main_out = outdir / "SVs.filtered_BAMSVQ_exonic_tier1_3.tsv"
    write_tsv(filtered.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), main_out)

    for cls in RECURRENCE_CLASSES:
        sub = filtered[filtered["global_recurrence_class"] == cls].copy()
        write_tsv(sub.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), outdir / f"SVs.global_{cls}.tsv")

    by_nat_dir = ensure_dir(outdir / "by_nationality")
    for nat, nat_df in filtered.groupby("Nationality", dropna=False):
        nat_name = sanitize_name(nat)
        write_tsv(nat_df.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), by_nat_dir / f"{nat_name}.all_filtered.tsv")
        for cls in RECURRENCE_CLASSES:
            sub = nat_df[nat_df["nationality_recurrence_class"] == cls].copy()
            write_tsv(sub.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), by_nat_dir / f"{nat_name}.{cls}.tsv")

    if "Ancestry" in filtered.columns:
        by_anc_dir = ensure_dir(outdir / "by_ancestry")
        for anc, anc_df in filtered.groupby("Ancestry", dropna=False):
            anc_name = sanitize_name(anc)
            write_tsv(anc_df.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), by_anc_dir / f"{anc_name}.all_filtered.tsv")
            for cls in RECURRENCE_CLASSES:
                sub = anc_df[anc_df["ancestry_recurrence_class"] == cls].copy()
                write_tsv(sub.drop(columns=["_BAM_SVQ_NUM"], errors="ignore"), by_anc_dir / f"{anc_name}.{cls}.tsv")

    genes_dir = ensure_dir(outdir / "nonredundant_gene_lists")
    write_nonredundant_gene_outputs(filtered, genes_dir / "all_filtered", args.gene_col)

    global_gene_dir = ensure_dir(genes_dir / "global")
    for cls in RECURRENCE_CLASSES:
        sub = filtered[filtered["global_recurrence_class"] == cls].copy()
        write_nonredundant_gene_outputs(sub, global_gene_dir / cls, args.gene_col)

    nationality_gene_dir = ensure_dir(genes_dir / "by_nationality")
    for nat, nat_df in filtered.groupby("Nationality", dropna=False):
        nat_name = sanitize_name(nat)
        nat_dir = ensure_dir(nationality_gene_dir / nat_name)
        write_nonredundant_gene_outputs(nat_df, nat_dir / "all_filtered", args.gene_col)
        for cls in RECURRENCE_CLASSES:
            sub = nat_df[nat_df["nationality_recurrence_class"] == cls].copy()
            write_nonredundant_gene_outputs(sub, nat_dir / cls, args.gene_col)

    if "Ancestry" in filtered.columns:
        ancestry_gene_dir = ensure_dir(genes_dir / "by_ancestry")
        for anc, anc_df in filtered.groupby("Ancestry", dropna=False):
            anc_name = sanitize_name(anc)
            anc_dir = ensure_dir(ancestry_gene_dir / anc_name)
            write_nonredundant_gene_outputs(anc_df, anc_dir / "all_filtered", args.gene_col)
            for cls in RECURRENCE_CLASSES:
                sub = anc_df[anc_df["ancestry_recurrence_class"] == cls].copy()
                write_nonredundant_gene_outputs(sub, anc_dir / cls, args.gene_col)

    summary_rows = [{
        "level": "all",
        "group": "all",
        "total_rows": len(filtered),
        "unique_svs": filtered["_sv_key"].nunique() if not filtered.empty else 0,
        "unique_samples": filtered["sample_base"].nunique() if not filtered.empty else 0,
        "unique_genes": count_unique_genes(filtered, args.gene_col),
    }]

    for cls in RECURRENCE_CLASSES:
        sub = filtered[filtered["global_recurrence_class"] == cls]
        summary_rows.append({
            "level": "global_recurrence_class",
            "group": cls,
            "total_rows": len(sub),
            "unique_svs": sub["_sv_key"].nunique() if not sub.empty else 0,
            "unique_samples": sub["sample_base"].nunique() if not sub.empty else 0,
            "unique_genes": count_unique_genes(sub, args.gene_col),
        })

    for nat, nat_df in filtered.groupby("Nationality", dropna=False):
        summary_rows.append({
            "level": "nationality",
            "group": nat,
            "total_rows": len(nat_df),
            "unique_svs": nat_df["_sv_key"].nunique() if not nat_df.empty else 0,
            "unique_samples": nat_df["sample_base"].nunique() if not nat_df.empty else 0,
            "unique_genes": count_unique_genes(nat_df, args.gene_col),
        })
        for cls in RECURRENCE_CLASSES:
            sub = nat_df[nat_df["nationality_recurrence_class"] == cls]
            summary_rows.append({
                "level": "nationality_recurrence_class",
                "group": f"{nat}::{cls}",
                "total_rows": len(sub),
                "unique_svs": sub["_sv_key"].nunique() if not sub.empty else 0,
                "unique_samples": sub["sample_base"].nunique() if not sub.empty else 0,
                "unique_genes": count_unique_genes(sub, args.gene_col),
            })

    if "Ancestry" in filtered.columns:
        for anc, anc_df in filtered.groupby("Ancestry", dropna=False):
            summary_rows.append({
                "level": "ancestry",
                "group": anc,
                "total_rows": len(anc_df),
                "unique_svs": anc_df["_sv_key"].nunique() if not anc_df.empty else 0,
                "unique_samples": anc_df["sample_base"].nunique() if not anc_df.empty else 0,
                "unique_genes": count_unique_genes(anc_df, args.gene_col),
            })
            for cls in RECURRENCE_CLASSES:
                sub = anc_df[anc_df["ancestry_recurrence_class"] == cls]
                summary_rows.append({
                    "level": "ancestry_recurrence_class",
                    "group": f"{anc}::{cls}",
                    "total_rows": len(sub),
                    "unique_svs": sub["_sv_key"].nunique() if not sub.empty else 0,
                    "unique_samples": sub["sample_base"].nunique() if not sub.empty else 0,
                    "unique_genes": count_unique_genes(sub, args.gene_col),
                })

    summary = pd.DataFrame(summary_rows)
    summary_out = outdir / "summary.tsv"
    write_tsv(summary, summary_out)

    print(f"Input rows: {len(df)}")
    print(f"Filtered rows: {len(filtered)}")
    print(f"Filtered unique SVs: {filtered['_sv_key'].nunique() if not filtered.empty else 0}")
    print(f"Filtered unique samples: {filtered['sample_base'].nunique() if not filtered.empty else 0}")
    print(f"Filtered unique genes: {count_unique_genes(filtered, args.gene_col)}")
    print(f"Total samples used for global frequency denominator: {total_samples}")
    print(f"Output directory: {outdir}")
    print(f"Main output: {main_out}")
    print(f"Summary: {summary_out}")
    print(f"Gene lists: {genes_dir}")
    return main_out


                                                                        
                       
                                                                        
def load_hpo_obo_graph(hpo_obo_path):
    original_path = hpo_obo_path
    hpo_obo_path = normalize_cli_path(hpo_obo_path)
    if not path_exists_for_io(hpo_obo_path):
        raise missing_path_error("HPO OBO file", original_path, hpo_obo_path)

    parents = {}
    names = {}
    current_id = None
    current_name = ""
    current_parents = set()
    current_obsolete = False
    in_term = False

    def commit():
        if current_id and not current_obsolete:
            parents[current_id] = set(current_parents)
            names[current_id] = current_name

    with open(win_long_path(hpo_obo_path), "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()

            if line == "[Term]":
                commit()
                current_id = None
                current_name = ""
                current_parents = set()
                current_obsolete = False
                in_term = True
                continue

            if line.startswith("[") and line != "[Term]":
                commit()
                current_id = None
                current_name = ""
                current_parents = set()
                current_obsolete = False
                in_term = False
                continue

            if not in_term:
                continue

            if line.startswith("id: HP:"):
                current_id = line.replace("id:", "").strip()
            elif line.startswith("name:"):
                current_name = line.replace("name:", "").strip()
            elif line.startswith("is_obsolete: true"):
                current_obsolete = True
            elif line.startswith("is_a: HP:"):
                parent_id = line.split("!")[0].replace("is_a:", "").strip()
                if parent_id:
                    current_parents.add(parent_id)

        commit()

    return parents, names


def make_ancestor_distance_lookup(parents):
    @lru_cache(maxsize=None)
    def ancestor_distances(term_id):
        term_id = clean_str(term_id)
        out = {}
        queue = deque()

        for parent in parents.get(term_id, set()):
            queue.append((parent, 1))

        while queue:
            node, dist = queue.popleft()
            if node in out and out[node] <= dist:
                continue
            out[node] = dist
            for parent in parents.get(node, set()):
                queue.append((parent, dist + 1))

        return out

    return ancestor_distances


def make_term_depth_lookup(ancestor_distances):
    @lru_cache(maxsize=None)
    def term_depth(term_id):
        term_id = clean_str(term_id)
        if not term_id:
            return 0
        if term_id == "HP:0000001":
            return 0
        anc = ancestor_distances(term_id)
        if "HP:0000001" in anc:
            return anc["HP:0000001"]
        if anc:
            return max(anc.values())
        return 0

    return term_depth


def assign_hpo_systems(hpo_id, ancestor_distances):
    hpo_id = clean_str(hpo_id)
    if not hpo_id or ancestor_distances is None:
        return []
    ancestors = ancestor_distances(hpo_id)
    related = set(ancestors.keys()) | {hpo_id}
    systems = []
    for system_label, root_ids in HPO_SYSTEM_ROOTS.items():
        for root_id in root_ids:
            if root_id in related:
                systems.append(system_label)
                break
    return sorted(set(systems))


def build_hpo_information_content(gene_hpo, ancestor_distances):
    """
    Estimate ontology-aware HPO information content from the gene-HPO corpus.

    Each gene contributes once to an annotated term and all of its ancestors.
    Terms attached to nearly every gene receive little weight; terms attached
    to few genes receive high weight. Values are normalized to 0..1.
    """
    if gene_hpo is None or gene_hpo.empty or ancestor_distances is None:
        return {}

    genes_by_term = defaultdict(set)
    all_genes = set()
    for _, row in gene_hpo[["Gene_name", "gene_hpo_id"]].drop_duplicates().iterrows():
        gene = clean_gene(row.get("Gene_name", ""))
        hpo_id = normalize_hpo_id(row.get("gene_hpo_id", ""))
        if not gene or not hpo_id:
            continue
        all_genes.add(gene)
        genes_by_term[hpo_id].add(gene)
        for ancestor in ancestor_distances(hpo_id):
            genes_by_term[ancestor].add(gene)

    n_genes = len(all_genes)
    if n_genes <= 1:
        return {term: 1.0 for term in genes_by_term}

    max_ic = math.log(float(n_genes))
    return {
        term: max(0.0, min(1.0, -math.log(len(genes) / float(n_genes)) / max_ic))
        for term, genes in genes_by_term.items()
        if genes
    }


def prune_redundant_patient_hpo_terms(patient_terms, ancestor_distances):
    """
    Remove a patient HPO term when a more specific recorded descendant exists.

    This prevents one phenotype entered at several ontology levels from being
    counted repeatedly. Terms without usable ontology relationships are kept.
    """
    if patient_terms is None or patient_terms.empty or ancestor_distances is None:
        return patient_terms.copy(), 0

    terms = patient_terms.copy()
    ids = set(terms["patient_hpo_id"].dropna().astype(str))
    redundant = set()
    for descendant in ids:
        redundant.update(ids.intersection(ancestor_distances(descendant).keys()))
    redundant.discard("")

    pruned = terms[~terms["patient_hpo_id"].astype(str).isin(redundant)].copy()
    if pruned.empty:
        return terms.copy(), 0
    return pruned, int(len(terms) - len(pruned))


def hpo_information_content_weight(rel, patient_hpo_id, gene_hpo_id, information_content):
    """Return the specificity of the HPO concept that actually supports a match."""
    if not information_content:
        return 1.0, ""

    evidence_id = clean_str(rel.get("shared_ancestor_id", ""))
    if not evidence_id:
        if rel.get("match_type") == "exact_hpo_id":
            evidence_id = clean_str(patient_hpo_id)
        elif rel.get("match_type") in {"exact_term_text", "similar_hpo_term"}:
            values = [
                information_content.get(clean_str(patient_hpo_id)),
                information_content.get(clean_str(gene_hpo_id)),
            ]
            values = [v for v in values if v is not None]
            if values:
                return max(MIN_HPO_INFORMATION_CONTENT_WEIGHT, min(values)), ""
            return 0.5, ""
        else:
            return 0.35, ""

    ic = information_content.get(evidence_id)
    if ic is None:
        return 0.5, evidence_id
    return max(MIN_HPO_INFORMATION_CONTENT_WEIGHT, float(ic)), evidence_id


def choose_best_shared_ancestor(patient_anc, gene_anc, names):
    shared = set(patient_anc) & set(gene_anc)
    shared = shared - TOO_BROAD_HPO_ANCESTORS
    if not shared:
        return "", "", None, None, None

    candidates = []
    for anc in shared:
        pdist = patient_anc[anc]
        gdist = gene_anc[anc]
        total = pdist + gdist
        candidates.append((total, max(pdist, gdist), anc, names.get(anc, ""), pdist, gdist))

    candidates.sort(key=lambda x: (x[0], x[1], x[2]))
    total, _, anc, name, pdist, gdist = candidates[0]
    return anc, name, pdist, gdist, total


def hpo_hierarchy_relationship(patient_hpo_id, gene_hpo_id, ancestor_distances, term_depth, names):
    patient_hpo_id = clean_str(patient_hpo_id)
    gene_hpo_id = clean_str(gene_hpo_id)

    if not patient_hpo_id or not gene_hpo_id:
        return "no_hpo_hierarchy_match", 0.0, "", "", "", None, None, None

    patient_depth = term_depth(patient_hpo_id)
    gene_depth = term_depth(gene_hpo_id)

    if patient_hpo_id == gene_hpo_id:
        if patient_hpo_id in BROAD_HPO_TERMS_FOR_SCORING or patient_depth < MIN_DIRECT_MATCH_TERM_DEPTH:
            return (
                "broad_exact_hpo_suppressed",
                0.0,
                f"exact HPO ID is too broad for scoring; depth={patient_depth}",
                patient_hpo_id,
                names.get(patient_hpo_id, ""),
                0,
                0,
                0,
            )
        return (
            "exact_hpo_id",
            1.00,
            "same HPO ID",
            patient_hpo_id,
            names.get(patient_hpo_id, ""),
            0,
            0,
            0,
        )

    patient_anc = ancestor_distances(patient_hpo_id)
    gene_anc = ancestor_distances(gene_hpo_id)

    if gene_hpo_id in patient_anc:
        dist = patient_anc[gene_hpo_id]
        if gene_hpo_id in BROAD_HPO_TERMS_FOR_SCORING or gene_depth < MIN_DIRECT_MATCH_TERM_DEPTH:
            return (
                "broad_patient_descendant_of_gene_suppressed",
                0.0,
                f"gene HPO term is too broad for direct descendant scoring; gene_depth={gene_depth}; distance={dist}",
                gene_hpo_id,
                names.get(gene_hpo_id, ""),
                dist,
                0,
                dist,
            )
        weight = 0.78 if dist <= 2 else 0.60 if dist <= 4 else 0.40
        return (
            "patient_descendant_of_gene",
            weight,
            f"patient HPO term is descendant of gene HPO term; distance={dist}; gene_depth={gene_depth}",
            gene_hpo_id,
            names.get(gene_hpo_id, ""),
            dist,
            0,
            dist,
        )

    if patient_hpo_id in gene_anc:
        dist = gene_anc[patient_hpo_id]
        if patient_hpo_id in BROAD_HPO_TERMS_FOR_SCORING or patient_depth < MIN_DIRECT_MATCH_TERM_DEPTH:
            return (
                "broad_gene_descendant_of_patient_suppressed",
                0.0,
                f"patient HPO term is too broad for direct descendant scoring; patient_depth={patient_depth}; distance={dist}",
                patient_hpo_id,
                names.get(patient_hpo_id, ""),
                0,
                dist,
                dist,
            )
        weight = 0.68 if dist <= 2 else 0.50 if dist <= 4 else 0.32
        return (
            "gene_descendant_of_patient",
            weight,
            f"gene HPO term is descendant of patient HPO term; distance={dist}; patient_depth={patient_depth}",
            patient_hpo_id,
            names.get(patient_hpo_id, ""),
            0,
            dist,
            dist,
        )

    anc, anc_name, pdist, gdist, total = choose_best_shared_ancestor(patient_anc, gene_anc, names)

    if anc:
        if total > MAX_SHARED_ANCESTOR_TOTAL_DISTANCE:
            return (
                "distant_shared_hpo_ancestor_suppressed",
                0.0,
                f"shared ancestor too distant for scoring: {anc} ({anc_name}); total_distance={total}",
                anc,
                anc_name,
                pdist,
                gdist,
                total,
            )

        weight = 0.45 if total <= 4 else 0.25
        return (
            "shared_hpo_ancestor",
            weight,
            f"shared non-broad HPO ancestor {anc} ({anc_name}); patient_distance={pdist}; gene_distance={gdist}; total_distance={total}",
            anc,
            anc_name,
            pdist,
            gdist,
            total,
        )

    return "no_hpo_hierarchy_match", 0.0, "", "", "", None, None, None


                                                                        
                        
                                                                        
def normalize_term_for_matching(x):
    s = clean_str(x).lower()
    s = re.sub(r"[^a-z0-9\s]", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def token_jaccard(a, b):
    a_tokens = set(normalize_term_for_matching(a).split())
    b_tokens = set(normalize_term_for_matching(b).split())
    if not a_tokens or not b_tokens:
        return 0.0
    return len(a_tokens & b_tokens) / len(a_tokens | b_tokens)


def sequence_similarity(a, b):
    a = normalize_term_for_matching(a)
    b = normalize_term_for_matching(b)
    if not a or not b:
        return 0.0
    return SequenceMatcher(None, a, b).ratio()


def detect_organ_systems(*terms):
    joined = " ".join([normalize_term_for_matching(t) for t in terms if t])
    systems = set()
    for system, keywords in ORGAN_SYSTEM_KEYWORDS.items():
        for kw in keywords:
            kw_norm = normalize_term_for_matching(kw)
            if kw_norm and kw_norm in joined:
                systems.add(system)
                break
    return systems


def classify_relaxed_match(
    patient_term,
    gene_term,
    patient_hpo_id,
    gene_hpo_id,
    ancestor_distances=None,
    term_depth=None,
    hpo_names=None,
):
    patient_hpo_id = clean_str(patient_hpo_id)
    gene_hpo_id = clean_str(gene_hpo_id)

    if ancestor_distances is not None and term_depth is not None and hpo_names is not None:
        (
            hpo_match_type,
            hpo_weight,
            hpo_explanation,
            shared_ancestor_id,
            shared_ancestor_name,
            pdist,
            gdist,
            total_dist,
        ) = hpo_hierarchy_relationship(
            patient_hpo_id=patient_hpo_id,
            gene_hpo_id=gene_hpo_id,
            ancestor_distances=ancestor_distances,
            term_depth=term_depth,
            names=hpo_names,
        )

        if hpo_match_type != "no_hpo_hierarchy_match":
            return {
                "match_type": hpo_match_type,
                "relationship_weight": hpo_weight,
                "match_explanation": hpo_explanation,
                "shared_ancestor_id": shared_ancestor_id,
                "shared_ancestor_name": shared_ancestor_name,
                "hpo_patient_to_ancestor_distance": pdist,
                "hpo_gene_to_ancestor_distance": gdist,
                "hpo_total_distance": total_dist,
            }

    if patient_hpo_id and gene_hpo_id and patient_hpo_id == gene_hpo_id:
        return {
            "match_type": "exact_hpo_id",
            "relationship_weight": 1.00,
            "match_explanation": "same HPO ID",
            "shared_ancestor_id": patient_hpo_id,
            "shared_ancestor_name": "",
            "hpo_patient_to_ancestor_distance": 0,
            "hpo_gene_to_ancestor_distance": 0,
            "hpo_total_distance": 0,
        }

    p_norm = normalize_term_for_matching(patient_term)
    g_norm = normalize_term_for_matching(gene_term)

    if p_norm and g_norm and p_norm == g_norm:
        return {
            "match_type": "exact_term_text",
            "relationship_weight": 0.80,
            "match_explanation": "same HPO term text",
            "shared_ancestor_id": "",
            "shared_ancestor_name": "",
            "hpo_patient_to_ancestor_distance": None,
            "hpo_gene_to_ancestor_distance": None,
            "hpo_total_distance": None,
        }

    jac = token_jaccard(patient_term, gene_term)
    seq = sequence_similarity(patient_term, gene_term)

    if jac >= 0.60 or seq >= 0.82:
        return {
            "match_type": "similar_hpo_term",
            "relationship_weight": 0.55,
            "match_explanation": f"similar HPO term; token_jaccard={jac:.2f}; sequence_similarity={seq:.2f}",
            "shared_ancestor_id": "",
            "shared_ancestor_name": "",
            "hpo_patient_to_ancestor_distance": None,
            "hpo_gene_to_ancestor_distance": None,
            "hpo_total_distance": None,
        }

    patient_systems = detect_organ_systems(patient_term)
    gene_systems = detect_organ_systems(gene_term)
    shared_systems = sorted(patient_systems & gene_systems)

    if not shared_systems:
        return {
            "match_type": "no_match",
            "relationship_weight": 0.0,
            "match_explanation": "",
            "shared_ancestor_id": "",
            "shared_ancestor_name": "",
            "hpo_patient_to_ancestor_distance": None,
            "hpo_gene_to_ancestor_distance": None,
            "hpo_total_distance": None,
        }

    if "cardiac" in shared_systems:
        match_type, weight, explanation = "same_system_cardiac", 0.18, "same cardiac system keyword fallback"
    elif "renal_urinary" in shared_systems:
        match_type, weight, explanation = "same_system_renal_urinary", 0.18, "same renal/urinary system keyword fallback"
    elif "neurodevelopmental" in shared_systems:
        match_type, weight, explanation = "same_system_neurodevelopmental", 0.16, "same neurodevelopmental system keyword fallback"
    elif "respiratory" in shared_systems:
        match_type, weight, explanation = "same_system_respiratory", 0.15, "same respiratory system keyword fallback"
    elif "hematologic_metabolic" in shared_systems:
        match_type, weight, explanation = "same_system_hematologic_metabolic", 0.15, "same hematologic/metabolic system keyword fallback"
    elif "eye" in shared_systems:
        match_type, weight, explanation = "same_system_eye", 0.14, "same eye/ocular system keyword fallback"
    elif "growth_prenatal_neonatal" in shared_systems:
        match_type, weight, explanation = "same_system_growth_prenatal_neonatal", 0.12, "same growth/prenatal/neonatal system keyword fallback"
    elif "broad_malformation" in shared_systems:
        match_type, weight, explanation = "same_system_broad_malformation", 0.08, "broad congenital malformation keyword fallback"
    else:
        match_type, weight, explanation = "same_organ_system", 0.10, "same broad organ system keyword fallback"

    return {
        "match_type": match_type,
        "relationship_weight": weight,
        "match_explanation": explanation,
        "shared_ancestor_id": "",
        "shared_ancestor_name": "",
        "hpo_patient_to_ancestor_distance": None,
        "hpo_gene_to_ancestor_distance": None,
        "hpo_total_distance": None,
    }


def get_source_weight(databases):
    if not databases:
        return SOURCE_WEIGHTS["UNKNOWN"]
    weights = []
    for db in databases:
        db_clean = clean_str(db, "UNKNOWN").upper()
        weights.append(SOURCE_WEIGHTS.get(db_clean, SOURCE_WEIGHTS["UNKNOWN"]))
    return max(weights) if weights else SOURCE_WEIGHTS["UNKNOWN"]


                                                                        
                                                                           
                                                                        
def normalize_patient_hpo_from_json(obj, min_similarity=0.0):
    rows = []
    for patient_id, record in obj.items():
        phenos = record.get("phenotypes", []) if isinstance(record, dict) else []
        for pheno in phenos:
            hpo_id = normalize_hpo_id(pheno.get("best_hpo_id", pheno.get("hpo_id", "")))
            if not hpo_id:
                continue
            try:
                sim = float(pheno.get("best_similarity", pheno.get("similarity", 0)))
            except Exception:
                sim = 0.0
            if sim < min_similarity:
                continue
            rows.append({
                "patient_id": clean_str(patient_id),
                "patient_hpo_id": hpo_id,
                "patient_hpo_term": clean_str(pheno.get("best_hpo_term", pheno.get("term", "")), "."),
                "patient_clinical_phenotype": clean_str(pheno.get("clinical_phenotype", ""), "."),
                "patient_phrase": clean_str(pheno.get("phrase", ""), "."),
                "patient_similarity": sim,
                "patient_hpo_source": "json",
            })
    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=[
            "patient_id", "patient_hpo_id", "patient_hpo_term",
            "patient_clinical_phenotype", "patient_phrase",
            "patient_similarity", "patient_hpo_source"
        ])
    out = out.sort_values("patient_similarity", ascending=False).drop_duplicates(
        subset=["patient_id", "patient_hpo_id"]
    )
    return out


def normalize_gene_hpo_from_json(obj, min_similarity=0.0):
    rows = []
    for gene, record in obj.items():
        gene_name = clean_gene(gene)
        if not gene_name or not isinstance(record, dict):
            continue
        sources = record.get("sources", [])
        for item in record.get("unique_hpo_terms", []):
            hpo_id = normalize_hpo_id(item.get("hpo_id", ""))
            if not hpo_id:
                continue
            try:
                sim = float(item.get("best_similarity", item.get("similarity", 0)))
            except Exception:
                sim = 0.0
            if sim < min_similarity:
                continue
            dbs = item.get("databases", sources)
            if isinstance(dbs, str):
                dbs = [dbs]
            supporting = item.get("supporting_phenotypes", [])
            if isinstance(supporting, str):
                supporting = [supporting]
            rows.append({
                "Gene_name": gene_name,
                "gene_hpo_id": hpo_id,
                "gene_hpo_term": clean_str(item.get("term", ""), "."),
                "gene_similarity": sim,
                "gene_databases": ";".join([clean_str(x) for x in dbs if clean_str(x)]),
                "source_weight": get_source_weight(dbs),
                "supporting_gene_phenotypes": "; ".join([clean_str(x) for x in supporting if clean_str(x)]),
                "gene_hpo_source": "json",
            })
    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=[
            "Gene_name", "gene_hpo_id", "gene_hpo_term", "gene_similarity",
            "gene_databases", "source_weight", "supporting_gene_phenotypes", "gene_hpo_source"
        ])
    out = out.sort_values("gene_similarity", ascending=False).drop_duplicates(
        subset=["Gene_name", "gene_hpo_id", "gene_hpo_term"]
    )
    return out


def normalize_patient_hpo_from_tsv(
    path, patient_id_col, hpo_id_col, hpo_term_col, similarity_col,
    min_similarity=0.0, best_for_phrase_only=True,
):
    df = read_tsv(path, "patient HPO TSV")

                                                         
                                                                           
    patient_id_col = find_first_existing_column(df, [patient_id_col, "patient_id", "sample_id", "Patient_ID", "patient"])
    hpo_id_col = find_first_existing_column(df, [hpo_id_col, "hpo_id", "best_hpo_id", "best_candidate_hpo_id", "HPO_ID"])
    hpo_term_col = find_first_existing_column(df, [hpo_term_col, "hpo_term", "best_hpo_term", "best_candidate_term", "term"])
    similarity_col = find_first_existing_column(df, [similarity_col, "similarity", "best_similarity", "best_candidate_similarity", "mapping_similarity"])
    best_for_phrase_col = find_first_existing_column(df, ["best_for_phrase", "is_best_for_phrase"])

    require_columns(df, [patient_id_col, hpo_id_col], "patient HPO TSV")

    rows = []
    for _, r in df.iterrows():
        if best_for_phrase_only and best_for_phrase_col and not truthy_flag(r.get(best_for_phrase_col)):
            continue
        pid = normalize_id(r.get(patient_id_col, ""))
        hpo_id = normalize_hpo_id(r.get(hpo_id_col, ""))
        if not pid or not hpo_id:
            continue
        sim = 1.0
        if similarity_col and similarity_col in df.columns:
            try:
                sim = float(r.get(similarity_col, 0))
            except Exception:
                sim = 0.0
        if sim < min_similarity:
            continue
        rows.append({
            "patient_id": pid,
            "patient_hpo_id": hpo_id,
            "patient_hpo_term": clean_str(r.get(hpo_term_col, "."), ".") if hpo_term_col in df.columns else ".",
            "patient_clinical_phenotype": clean_str(r.get("clinical_phenotype", "."), "."),
            "patient_phrase": clean_str(r.get("phrase", "."), "."),
            "patient_similarity": sim,
            "patient_hpo_source": "tsv",
            "patient_hpo_category": clean_str(r.get("category", "."), "."),
            "patient_hpo_reason": clean_str(r.get("reason", "."), "."),
            "patient_hpo_best_for_phrase": clean_str(r.get(best_for_phrase_col, "."), ".") if best_for_phrase_col else ".",
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=[
            "patient_id", "patient_hpo_id", "patient_hpo_term",
            "patient_clinical_phenotype", "patient_phrase", "patient_similarity",
            "patient_hpo_source", "patient_hpo_category", "patient_hpo_reason"
        ])
    out = out.sort_values("patient_similarity", ascending=False).drop_duplicates(
        subset=["patient_id", "patient_hpo_id"]
    )
    return out


def normalize_gene_hpo_from_tsv(
    path, gene_col, hpo_id_col, hpo_term_col, similarity_col,
    min_similarity=0.0, best_for_phrase_only=True,
):
    df = read_tsv(path, "gene HPO TSV")

                                                         
                                                                          
    gene_col = find_first_existing_column(df, [gene_col, "Gene_name", "gene", "gene_name", "symbol", "GeneSymbol"])
    hpo_id_col = find_first_existing_column(df, [hpo_id_col, "hpo_id", "best_hpo_id", "best_candidate_hpo_id", "HPO_ID"])
    hpo_term_col = find_first_existing_column(df, [hpo_term_col, "hpo_term", "best_hpo_term", "best_candidate_term", "term"])
    similarity_col = find_first_existing_column(df, [similarity_col, "similarity", "best_similarity", "best_candidate_similarity", "mapping_similarity"])
    database_col = find_first_existing_column(df, ["database_name", "database", "source_database", "source", "db", "data_source"])
    source_weight_col = find_first_existing_column(df, ["source_weight", "database_weight", "db_weight", "source_score"])
    mapping_confidence_col = find_first_existing_column(df, ["mapping_confidence", "confidence", "hpo_mapping_confidence"])
    best_for_phrase_col = find_first_existing_column(df, ["best_for_phrase", "is_best_for_phrase"])

    require_columns(df, [gene_col, hpo_id_col], "gene HPO TSV")

    rows = []
    for _, r in df.iterrows():
        if best_for_phrase_only and best_for_phrase_col and not truthy_flag(r.get(best_for_phrase_col)):
            continue
        gene = clean_gene(r.get(gene_col, ""))
        hpo_id = normalize_hpo_id(r.get(hpo_id_col, ""))
        if not gene or not hpo_id:
            continue
        sim = 1.0
        if similarity_col and similarity_col in df.columns:
            try:
                sim = float(r.get(similarity_col, 0))
            except Exception:
                sim = 0.0
        if sim < min_similarity:
            continue
        db = clean_str(r.get(database_col, "UNKNOWN"), "UNKNOWN") if database_col in df.columns else "UNKNOWN"
        if source_weight_col and source_weight_col in df.columns:
            try:
                source_weight = float(r.get(source_weight_col, get_source_weight([db])))
            except Exception:
                source_weight = get_source_weight([db])
        else:
            source_weight = get_source_weight([db])
        rows.append({
            "Gene_name": gene,
            "gene_hpo_id": hpo_id,
            "gene_hpo_term": clean_str(r.get(hpo_term_col, "."), ".") if hpo_term_col in df.columns else ".",
            "gene_similarity": sim,
            "gene_databases": db,
            "source_weight": source_weight,
            "supporting_gene_phenotypes": clean_str(r.get("clinical_phenotype", r.get("phrase", ".")), "."),
            "gene_hpo_source": "tsv",
            "gene_hpo_category": clean_str(r.get("category", "."), "."),
            "gene_hpo_reason": clean_str(r.get("reason", "."), "."),
            "gene_hpo_mapping_confidence": clean_str(r.get(mapping_confidence_col, "."), ".") if mapping_confidence_col in df.columns else ".",
            "gene_hpo_best_for_phrase": clean_str(r.get(best_for_phrase_col, "."), ".") if best_for_phrase_col in df.columns else ".",
            "gene_hpo_source_row": clean_str(r.get("source_row", "."), "."),
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=[
            "Gene_name", "gene_hpo_id", "gene_hpo_term", "gene_similarity",
            "gene_databases", "source_weight", "supporting_gene_phenotypes",
            "gene_hpo_source", "gene_hpo_category", "gene_hpo_reason",
            "gene_hpo_mapping_confidence", "gene_hpo_best_for_phrase", "gene_hpo_source_row"
        ])
    out = out.sort_values("gene_similarity", ascending=False).drop_duplicates(
        subset=["Gene_name", "gene_hpo_id", "gene_hpo_term"]
    )
    return out


def load_patient_hpo_any(args):
    if args.patient_hpo_json:
        return normalize_patient_hpo_from_json(
            read_json(args.patient_hpo_json, "patient HPO JSON"),
            min_similarity=args.min_patient_similarity,
            best_for_phrase_only=not args.include_nonbest_hpo_candidates,
        )
    if args.patient_hpo_tsv:
        return normalize_patient_hpo_from_tsv(
            path=args.patient_hpo_tsv,
            patient_id_col=args.patient_id_col,
            hpo_id_col=args.patient_hpo_id_col,
            hpo_term_col=args.patient_hpo_term_col,
            similarity_col=args.patient_similarity_col,
            min_similarity=args.min_patient_similarity,
        )
    raise ValueError("Provide --patient-hpo-json or --patient-hpo-tsv")


def load_gene_hpo_any(args):
    if args.gene_hpo_json:
        return normalize_gene_hpo_from_json(
            read_json(args.gene_hpo_json, "gene HPO JSON"),
            min_similarity=args.min_gene_similarity,
            best_for_phrase_only=not args.include_nonbest_hpo_candidates,
        )
    if args.gene_hpo_tsv:
        return normalize_gene_hpo_from_tsv(
            path=args.gene_hpo_tsv,
            gene_col=args.gene_hpo_gene_col,
            hpo_id_col=args.gene_hpo_id_col,
            hpo_term_col=args.gene_hpo_term_col,
            similarity_col=args.gene_similarity_col,
            min_similarity=args.min_gene_similarity,
        )
    raise ValueError("Provide --gene-hpo-json or --gene-hpo-tsv")


                                                                        
                 
                                                                        
def expand_sv_genes(sv_df, gene_col, sample_col):
    require_columns(sv_df, [sample_col, gene_col], "SV file")
    sv_df = sv_df.copy()
    sv_df["_sv_key"] = make_sv_key(sv_df)

    rows = []
    for idx, r in sv_df.iterrows():
        original_gene_field = clean_str(r.get(gene_col, "."), ".")
        records = list(iter_gene_aligned_annotation_records(r, gene_col=gene_col))
        split_total = len([rec for rec in records if rec.get("gene", ".") != "."])

        for split_index, rec in enumerate(records, start=1):
            gene = rec.get("gene", ".")
            annotations = rec.get("annotations", {})
            item = r.to_dict()

                                                                                 
                                                                
            item["Gene_name_original_field"] = original_gene_field
            for col in GENE_ALIGNED_ANNOTATION_COLUMNS:
                if col in r.index:
                    item[f"{col}_original_field"] = clean_str(r.get(col, "."), ".")
                    if col in annotations:
                        item[col] = annotations[col]

                                                                             
                                                                     
            item[gene_col] = clean_gene(gene) if gene != "." else "."
            item["sv_original_row"] = idx + 1
            item["Gene_name_expanded"] = clean_gene(gene) if gene != "." else "."
            item["gene_split_index"] = split_index
            item["gene_split_total"] = split_total
            item["gene_was_split_from_multigene_field"] = split_total > 1
            item["Gene_name_annotation_slot_raw"] = rec.get("gene_slot_raw", ".")
            item["gene_name_comma_slot_index"] = (rec["gene_slot_index0"] + 1) if rec.get("gene_slot_index0") is not None else "."
            item["gene_annotation_slot_index"] = (rec["annotation_slot_index0"] + 1) if rec.get("annotation_slot_index0") is not None else "."
            item["gene_annotation_slot_count"] = rec.get("annotation_slot_count", 0)
            item["gene_annotation_alignment_status"] = rec.get("alignment_status", ".")
            item["sample_id"] = normalize_id(r.get(sample_col, ""))
            rows.append(item)

    out = pd.DataFrame(rows)
    if out.empty:
        out = pd.DataFrame(columns=[
            "sv_gene_row_id", "sample_id", "patient_id", "Gene_name_expanded",
            "Gene_name_original_field", "Gene_name_annotation_slot_raw",
            "gene_split_index", "gene_split_total", "gene_was_split_from_multigene_field",
            "gene_name_comma_slot_index", "gene_annotation_slot_index",
            "gene_annotation_slot_count", "gene_annotation_alignment_status",
        ])
    else:
        out.insert(0, "sv_gene_row_id", range(1, len(out) + 1))
    return out


def apply_sample_map(sv_gene, sample_map_path, map_sample_col, map_patient_col):
    sv_gene = sv_gene.copy()
    if sample_map_path is None:
        sv_gene["patient_id"] = sv_gene["sample_id"]
        sv_gene["patient_mapping_status"] = "no_sample_map_used_sample_base_as_patient_id"
        return sv_gene

    sample_map = read_tsv(sample_map_path, "sample map TSV")
    require_columns(sample_map, [map_sample_col, map_patient_col], "sample map TSV")
    sample_map = sample_map[[map_sample_col, map_patient_col]].copy()
    sample_map["sample_id"] = sample_map[map_sample_col].map(normalize_id)
    sample_map["patient_id"] = sample_map[map_patient_col].map(normalize_id)
    sample_map = sample_map[(sample_map["sample_id"] != "") & (sample_map["patient_id"] != "")]
    sample_map = sample_map.drop_duplicates(subset=["sample_id"])

    sv_gene = sv_gene.merge(sample_map[["sample_id", "patient_id"]], on="sample_id", how="left")
    sv_gene["patient_id"] = sv_gene["patient_id"].fillna("")
    sv_gene["patient_mapping_status"] = sv_gene["patient_id"].apply(
        lambda x: "mapped" if x else "missing_in_sample_map"
    )
    return sv_gene


def build_group_event_stats(sv_gene):
    """
    Independent event stats from the filtered SV table itself.

    Sample-specific event stats:
      patient_id + gene + _sv_key

    Nationality event stats:
      nationality + gene + _sv_key

    Ancestry event stats:
      ancestry + gene + _sv_key

    Suggestion:
      Do not allow recurrence to dominate HPO signal. The final score only gives
      recurrence a symptom-gated bonus.
    """
    df = sv_gene.copy()
    if df.empty:
        return {}, {}, {}

    if "_sv_key" not in df.columns:
        df["_sv_key"] = make_sv_key(df)

    broad_columns = [
        "broad_span_warning", "broad_reference_span_warning", "is_broad_span",
        "broad_span", "broad_span_flag", "broad_reference_span",
    ]
    broad_col = find_first_existing_column(df, broad_columns)
    if broad_col:
        df["__is_broad_span"] = df[broad_col].map(truthy_flag)
    else:
        df["__is_broad_span"] = False

                                                                      
    event_rows = (
        df.groupby(["patient_id", "Gene_name_expanded", "_sv_key"], dropna=False)
        .agg(
            __is_broad_span=("__is_broad_span", "max"),
            sample_id=("sample_id", "first"),
            Nationality=("Nationality", "first") if "Nationality" in df.columns else ("sample_id", "first"),
            Ancestry=("Ancestry", "first") if "Ancestry" in df.columns else ("sample_id", "first"),
        )
        .reset_index()
    )
    event_rows["__event_weight"] = event_rows["__is_broad_span"].map(
        lambda flagged: BROAD_SPAN_EVENT_PENALTY if flagged else 1.0
    )

    sample_stats = {}
    nat_stats = {}
    anc_stats = {}

    for (pid, gene), sub in event_rows.groupby(["patient_id", "Gene_name_expanded"], dropna=False):
        sample_stats[(str(pid), str(gene))] = {
            "raw_independent_event_count": int(sub["_sv_key"].nunique()),
            "broad_span_adjusted_independent_event_count": float(sub["__event_weight"].sum()),
            "broad_span_event_count": int(sub["__is_broad_span"].sum()),
            "event_id_source": f"_sv_key;broad_span_flag={broad_col or 'not_available'}",
        }

    if "Nationality" in df.columns:
        for (nat, gene), sub in df.groupby(["Nationality", "Gene_name_expanded"], dropna=False):
            nat_stats[(str(nat), str(gene))] = {
                "nationality_gene_event_count": int(sub["_sv_key"].nunique()),
                "nationality_gene_sample_count": int(sub["sample_id"].nunique()),
            }

    if "Ancestry" in df.columns:
        for (anc, gene), sub in df.groupby(["Ancestry", "Gene_name_expanded"], dropna=False):
            anc_stats[(str(anc), str(gene))] = {
                "ancestry_gene_event_count": int(sub["_sv_key"].nunique()),
                "ancestry_gene_sample_count": int(sub["sample_id"].nunique()),
            }

    return sample_stats, nat_stats, anc_stats


def default_event_stats():
    return {
        "raw_independent_event_count": 0,
        "broad_span_adjusted_independent_event_count": 0.0,
        "broad_span_event_count": 0,
        "event_id_source": "none",
    }


def symptom_gate_from_match_counts(n_exact, n_hierarchy_direct, n_hierarchy_shared, n_similar, n_system):
    if n_exact >= 1:
        return 1.00
    if n_hierarchy_direct >= 2:
        return 0.85
    if n_hierarchy_shared >= 2:
        return 0.50
    if n_similar >= 1:
        return 0.35
    if n_system >= 2:
        return 0.15
    return 0.00


def independent_event_bonus_from_stats(event_stats, symptom_gate):
    weighted = float(event_stats.get("broad_span_adjusted_independent_event_count", 0.0))
    if weighted <= 0 or symptom_gate <= 0:
        return 0.0
    return min(MAX_INDEPENDENT_EVENT_BONUS, math.log2(1.0 + weighted) * 4.0 * symptom_gate)


def apply_gene_hpo_cap(provisional_matches):
    used = []
    suppressed = []
    grouped = defaultdict(list)
    exact_rows = []

    for row in provisional_matches:
        if row["match_type"] == "exact_hpo_id":
            exact_rows.append(row)
        else:
            grouped[row["gene_hpo_id"]].append(row)

    for row in exact_rows:
        row["score_used"] = True
        row["score_suppression_reason"] = ""
        used.append(row)

    for gene_hpo_id, rows in grouped.items():
        rows = sorted(rows, key=lambda r: (r["match_score_raw"], r["relationship_weight"]), reverse=True)
        for i, row in enumerate(rows):
            if i < MAX_SCORED_PATIENT_TERMS_PER_GENE_HPO_ID:
                row["score_used"] = True
                row["score_suppression_reason"] = ""
                used.append(row)
            else:
                row["score_used"] = False
                row["score_suppression_reason"] = f"cap_per_gene_hpo_id>{MAX_SCORED_PATIENT_TERMS_PER_GENE_HPO_ID}"
                suppressed.append(row)

    return used, suppressed



def summarize_gene_hpo_metadata(gterms):
    """
    Summarize the gene-HPO database/source evidence for one gene.

    These columns are added to 05_patient_gene_hpo_ranked.tsv and therefore
    also appear in 06_sv_gene_patient_hpo_ranked_merged.tsv.

    Suggestions:
      - `gene_hpo_database_sources` tells you which databases support the gene.
      - `gene_hpo_best_similarity` / mean / min / max summarize the HPO mapping quality
        for that gene after the selected --min-gene-similarity filter.
      - `gene_hpo_similarity_by_hpo_id` is compact but useful for manual review.
    """
    empty = {
        "gene_hpo_database_sources": ".",
        "gene_hpo_database_count": 0,
        "gene_hpo_source_weights": ".",
        "gene_hpo_best_similarity": 0.0,
        "gene_hpo_mean_similarity": 0.0,
        "gene_hpo_min_similarity": 0.0,
        "gene_hpo_max_similarity": 0.0,
        "gene_hpo_similarity_by_hpo_id": ".",
        "gene_hpo_similarity_by_database": ".",
        "gene_hpo_terms_with_similarity_and_source": ".",
        "gene_hpo_mapping_confidences": ".",
        "gene_hpo_best_for_phrase_values": ".",
    }

    if gterms is None or gterms.empty:
        return empty

    g = gterms.copy()
    if "gene_similarity" not in g.columns:
        g["gene_similarity"] = 0.0
    g["gene_similarity_num"] = safe_num(g["gene_similarity"]).fillna(0.0)

    if "gene_databases" not in g.columns:
        g["gene_databases"] = "UNKNOWN"
    if "source_weight" not in g.columns:
        g["source_weight"] = SOURCE_WEIGHTS["UNKNOWN"]
    if "gene_hpo_mapping_confidence" not in g.columns:
        g["gene_hpo_mapping_confidence"] = "."
    if "gene_hpo_best_for_phrase" not in g.columns:
        g["gene_hpo_best_for_phrase"] = "."

    sims = g["gene_similarity_num"]
    db_sources = list_unique_limited(g["gene_databases"])
    db_count = 0 if db_sources == "." else len([x for x in db_sources.split(";") if x and x != "."])

                                                               
    per_hpo_items = []
    per_term_items = []
    for _, row in g.sort_values("gene_similarity_num", ascending=False).iterrows():
        hpo_id = clean_str(row.get("gene_hpo_id", "."), ".")
        hpo_term = clean_str(row.get("gene_hpo_term", "."), ".")
        db = clean_str(row.get("gene_databases", "."), ".")
        sim = float(row.get("gene_similarity_num", 0.0) or 0.0)
        per_hpo_items.append(f"{hpo_id}:sim={sim:.4g}:db={db}")
        per_term_items.append(f"{hpo_id}|{hpo_term}|sim={sim:.4g}|db={db}")

                                          
    db_items = []
    for db, sub in g.groupby("gene_databases", dropna=False):
        db_clean = clean_str(db, "UNKNOWN")
        vals = safe_num(sub["gene_similarity_num"]).dropna()
        if vals.empty:
            db_items.append(f"{db_clean}:n={len(sub)}")
        else:
            db_items.append(
                f"{db_clean}:n={len(sub)}:max={float(vals.max()):.4g}:mean={float(vals.mean()):.4g}"
            )

    weights = []
    if "source_weight" in g.columns:
        for val in safe_num(g["source_weight"]).dropna().tolist():
            weights.append(f"{float(val):.4g}")

    return {
        "gene_hpo_database_sources": db_sources,
        "gene_hpo_database_count": db_count,
        "gene_hpo_source_weights": ";".join(sorted(set(weights))) if weights else ".",
        "gene_hpo_best_similarity": float(sims.max()) if not sims.empty else 0.0,
        "gene_hpo_mean_similarity": float(sims.mean()) if not sims.empty else 0.0,
        "gene_hpo_min_similarity": float(sims.min()) if not sims.empty else 0.0,
        "gene_hpo_max_similarity": float(sims.max()) if not sims.empty else 0.0,
        "gene_hpo_similarity_by_hpo_id": list_unique_limited(per_hpo_items, limit=80),
        "gene_hpo_similarity_by_database": list_unique_limited(db_items, limit=40),
        "gene_hpo_terms_with_similarity_and_source": list_unique_limited(per_term_items, limit=80),
        "gene_hpo_mapping_confidences": list_unique_limited(g["gene_hpo_mapping_confidence"]),
        "gene_hpo_best_for_phrase_values": list_unique_limited(g["gene_hpo_best_for_phrase"]),
    }


def summarize_matched_gene_source_metadata(scoring_rows):
    """Summarize only the scored/matched gene-HPO terms for a patient-gene pair."""
    if not scoring_rows:
        return {
            "matched_gene_hpo_database_sources": ".",
            "matched_gene_hpo_best_similarity": 0.0,
            "matched_gene_hpo_mean_similarity": 0.0,
            "matched_gene_hpo_similarity_by_hpo_id": ".",
        }

    dbs = []
    sims = []
    per_hpo = []
    for r in scoring_rows:
        db = clean_str(r.get("gene_databases", "."), ".")
        hpo_id = clean_str(r.get("gene_hpo_id", "."), ".")
        try:
            sim = float(r.get("gene_similarity", 0.0) or 0.0)
        except Exception:
            sim = 0.0
        dbs.append(db)
        sims.append(sim)
        per_hpo.append(f"{hpo_id}:sim={sim:.4g}:db={db}")

    return {
        "matched_gene_hpo_database_sources": list_unique_limited(dbs),
        "matched_gene_hpo_best_similarity": max(sims) if sims else 0.0,
        "matched_gene_hpo_mean_similarity": sum(sims) / len(sims) if sims else 0.0,
        "matched_gene_hpo_similarity_by_hpo_id": list_unique_limited(per_hpo, limit=80),
    }

def score_gene_for_patient_long(
    patient_id,
    gene_name,
    patient_terms,
    gene_terms,
    ancestor_distances=None,
    term_depth=None,
    hpo_names=None,
    event_stats=None,
    information_content=None,
):
    original_patient_hpo_term_count = int(patient_terms["patient_hpo_id"].nunique()) if not patient_terms.empty else 0
    patient_terms, n_redundant_patient_hpo_terms_pruned = prune_redundant_patient_hpo_terms(
        patient_terms, ancestor_distances
    )
    provisional_matches = []
    diagnostic_suppressed_matches = []

    for _, p in patient_terms.iterrows():
        best_match = None
        best_score = 0.0
        patient_hpo_systems = assign_hpo_systems(p["patient_hpo_id"], ancestor_distances)

        for _, g in gene_terms.iterrows():
            gene_hpo_systems = assign_hpo_systems(g["gene_hpo_id"], ancestor_distances)
            shared_hpo_systems = sorted(set(patient_hpo_systems) & set(gene_hpo_systems))

            rel = classify_relaxed_match(
                patient_term=p["patient_hpo_term"],
                gene_term=g["gene_hpo_term"],
                patient_hpo_id=p["patient_hpo_id"],
                gene_hpo_id=g["gene_hpo_id"],
                ancestor_distances=ancestor_distances,
                term_depth=term_depth,
                hpo_names=hpo_names,
            )

            relationship_weight = rel["relationship_weight"]
            patient_similarity = float(p.get("patient_similarity", 0.0) or 0.0)
            gene_similarity = float(g.get("gene_similarity", 0.0) or 0.0)
            source_weight = float(g.get("source_weight", SOURCE_WEIGHTS["UNKNOWN"]) or SOURCE_WEIGHTS["UNKNOWN"])
            specificity_weight, specificity_hpo_id = hpo_information_content_weight(
                rel, p["patient_hpo_id"], g["gene_hpo_id"], information_content
            )

            match_score_raw = (
                patient_similarity
                * gene_similarity
                * source_weight
                * max(relationship_weight, 0.0)
                * specificity_weight
            )

            base_row = {
                "patient_id": patient_id,
                "Gene_name": gene_name,
                "patient_hpo_id": p["patient_hpo_id"],
                "gene_hpo_id": g["gene_hpo_id"],
                "patient_hpo_term": p["patient_hpo_term"],
                "gene_hpo_term": g["gene_hpo_term"],
                "patient_clinical_phenotype": p.get("patient_clinical_phenotype", "."),
                "patient_phrase": p.get("patient_phrase", "."),
                "supporting_gene_phenotypes": g.get("supporting_gene_phenotypes", "."),
                "gene_databases": g.get("gene_databases", "."),
                "patient_similarity": patient_similarity,
                "gene_similarity": gene_similarity,
                "source_weight": source_weight,
                "relationship_weight": relationship_weight,
                "hpo_information_content_weight": specificity_weight,
                "hpo_specificity_evidence_id": specificity_hpo_id,
                "match_score_raw": match_score_raw,
                "match_type": rel["match_type"],
                "match_explanation": rel["match_explanation"],
                "shared_ancestor_id": rel["shared_ancestor_id"],
                "shared_ancestor_name": rel["shared_ancestor_name"],
                "hpo_patient_to_ancestor_distance": rel["hpo_patient_to_ancestor_distance"],
                "hpo_gene_to_ancestor_distance": rel["hpo_gene_to_ancestor_distance"],
                "hpo_total_distance": rel["hpo_total_distance"],
                "patient_hpo_systems": ";".join(patient_hpo_systems),
                "gene_hpo_systems": ";".join(gene_hpo_systems),
                "shared_hpo_systems": ";".join(shared_hpo_systems),
                "score_used": False,
                "score_suppression_reason": "",
            }

            if relationship_weight > 0 and match_score_raw > best_score:
                best_score = match_score_raw
                best_match = base_row

            if relationship_weight == 0 and rel["match_type"].endswith("_suppressed"):
                base_row["score_used"] = False
                base_row["score_suppression_reason"] = rel["match_type"]
                diagnostic_suppressed_matches.append(base_row)

        if best_match is not None:
            provisional_matches.append(best_match)

    used_matches, cap_suppressed_matches = apply_gene_hpo_cap(provisional_matches)

    for row in used_matches:
        row["match_score"] = row["match_score_raw"]

    for row in cap_suppressed_matches + diagnostic_suppressed_matches:
        row["match_score"] = 0.0

    match_rows = used_matches + cap_suppressed_matches + diagnostic_suppressed_matches
    scoring_rows = [r for r in match_rows if r.get("score_used", False)]
    matched_gene_source_meta = summarize_matched_gene_source_metadata(scoring_rows)

    total_match_score = sum(r["match_score"] for r in scoring_rows)
    best_source_weight = max([r["source_weight"] for r in scoring_rows], default=0.0)

    matched_patient_hpo_ids = {r["patient_hpo_id"] for r in scoring_rows}
    matched_gene_hpo_ids = {r["gene_hpo_id"] for r in scoring_rows}
    matched_patient_terms = [r["patient_hpo_term"] for r in scoring_rows]
    match_types_seen = {r["match_type"] for r in scoring_rows}

    shared_systems_seen = set()
    patient_systems_seen = set()
    gene_systems_seen = set()

    for r in scoring_rows:
        if r["shared_hpo_systems"]:
            shared_systems_seen.update(r["shared_hpo_systems"].split(";"))
        if r["patient_hpo_systems"]:
            patient_systems_seen.update(r["patient_hpo_systems"].split(";"))
        if r["gene_hpo_systems"]:
            gene_systems_seen.update(r["gene_hpo_systems"].split(";"))

    n_patient_hpo_terms = int(patient_terms["patient_hpo_id"].nunique()) if not patient_terms.empty else 0
    n_gene_hpo_terms = int(gene_terms["gene_hpo_id"].nunique()) if not gene_terms.empty else 0
    n_matched_hpo_terms = len(matched_patient_hpo_ids)

    coverage = n_matched_hpo_terms / n_patient_hpo_terms if n_patient_hpo_terms > 0 else 0.0
    gene_specificity = len(matched_gene_hpo_ids) / n_gene_hpo_terms if n_gene_hpo_terms > 0 else 0.0
    normalized_match_score = total_match_score / n_patient_hpo_terms if n_patient_hpo_terms > 0 else 0.0

    n_exact = sum(1 for r in scoring_rows if r["match_type"] == "exact_hpo_id")
    n_hierarchy_direct = sum(
        1 for r in scoring_rows
        if r["match_type"] in {"patient_descendant_of_gene", "gene_descendant_of_patient"}
    )
    n_hierarchy_shared = sum(1 for r in scoring_rows if r["match_type"] == "shared_hpo_ancestor")
    n_similar = sum(1 for r in scoring_rows if r["match_type"] in {"exact_term_text", "similar_hpo_term"})
    n_system = sum(
        1 for r in scoring_rows
        if r["match_type"].startswith("same_system") or r["match_type"] == "same_organ_system"
    )

    n_suppressed_broad_hpo_matches = sum(
        1 for r in diagnostic_suppressed_matches
        if str(r.get("score_suppression_reason", "")).endswith("_suppressed")
    )
    n_suppressed_cap_matches = len(cap_suppressed_matches)

    base_hpo_score = (
        normalized_match_score * 100
        + coverage * 20
        + gene_specificity * 5
        + n_exact * 8
        + n_hierarchy_direct * 4
        + n_hierarchy_shared * 1.5
        + n_similar * 1.0
        + n_system * 0.2
    )

    event_stats = event_stats or default_event_stats()
    symptom_gate = symptom_gate_from_match_counts(n_exact, n_hierarchy_direct, n_hierarchy_shared, n_similar, n_system)
    independent_event_bonus = independent_event_bonus_from_stats(event_stats, symptom_gate)
    final_score = base_hpo_score + independent_event_bonus

    if n_matched_hpo_terms == 0:
        priority_label = "BROAD_HPO_ONLY" if n_suppressed_broad_hpo_matches > 0 else "NO_MATCH"
    elif n_exact >= 2 and coverage >= 0.15:
        priority_label = "HIGH"
    elif n_exact >= 1 and (n_hierarchy_direct + n_hierarchy_shared) >= 1 and coverage >= 0.15:
        priority_label = "HIGH_HIERARCHY"
    elif n_exact >= 1:
        priority_label = "MODERATE_HIGH"
    elif n_hierarchy_direct >= 3 and coverage >= 0.25:
        priority_label = "MODERATE_HIGH_HIERARCHY_ONLY"
    elif n_hierarchy_direct >= 1 or n_hierarchy_shared >= 2:
        priority_label = "MODERATE"
    elif n_similar >= 1:
        priority_label = "LOW_SIMILAR_TERM"
    elif n_system >= 2:
        priority_label = "LOW_ORGAN_SYSTEM_MATCH"
    else:
        priority_label = "LOW"

    summary = {
        "patient_id": patient_id,
        "Gene_name": gene_name,
        "ranking_model_version": RANKING_MODEL_VERSION,
        "final_patient_hpo_score": final_score,
        "base_hpo_score": base_hpo_score,
        "symptom_gate": symptom_gate,
        "raw_independent_event_count": int(event_stats.get("raw_independent_event_count", 0)),
        "broad_span_adjusted_independent_event_count": float(event_stats.get("broad_span_adjusted_independent_event_count", 0.0)),
        "broad_span_event_count": int(event_stats.get("broad_span_event_count", 0)),
        "event_id_source": event_stats.get("event_id_source", ""),
        "independent_event_bonus": independent_event_bonus,
        "priority_label": priority_label,
        "total_match_score": total_match_score,
        "normalized_match_score": normalized_match_score,
        "coverage_fraction": coverage,
        "gene_specificity_fraction": gene_specificity,
        "n_patient_hpo_terms": n_patient_hpo_terms,
        "n_patient_hpo_terms_before_redundancy_pruning": original_patient_hpo_term_count,
        "n_redundant_patient_hpo_terms_pruned": n_redundant_patient_hpo_terms_pruned,
        "n_gene_hpo_terms": n_gene_hpo_terms,
        "n_matched_hpo_terms": n_matched_hpo_terms,
        "n_exact_hpo_matches": n_exact,
        "n_hpo_direct_hierarchy_matches": n_hierarchy_direct,
        "n_hpo_shared_ancestor_matches": n_hierarchy_shared,
        "n_similar_term_matches": n_similar,
        "n_same_system_matches": n_system,
        "n_suppressed_broad_hpo_matches": n_suppressed_broad_hpo_matches,
        "n_suppressed_cap_matches": n_suppressed_cap_matches,
        "matched_patient_hpo_ids": ";".join(sorted(matched_patient_hpo_ids)) if matched_patient_hpo_ids else ".",
        "matched_gene_hpo_ids": ";".join(sorted(matched_gene_hpo_ids)) if matched_gene_hpo_ids else ".",
        "matched_hpo_ids": ";".join(sorted(matched_patient_hpo_ids)) if matched_patient_hpo_ids else ".",
        "matched_hpo_terms": "; ".join(sorted(set(matched_patient_terms))) if matched_patient_terms else ".",
        "match_types": ";".join(sorted(match_types_seen)) if match_types_seen else ".",
        "patient_hpo_systems": ";".join(sorted(x for x in patient_systems_seen if x)) if patient_systems_seen else ".",
        "gene_hpo_systems": ";".join(sorted(x for x in gene_systems_seen if x)) if gene_systems_seen else ".",
        "shared_hpo_systems": ";".join(sorted(x for x in shared_systems_seen if x)) if shared_systems_seen else ".",
        "n_shared_hpo_systems": len([x for x in shared_systems_seen if x]),
        "best_source_weight": best_source_weight,
        **matched_gene_source_meta,
    }

    return summary, match_rows


def build_hpo_rankings(sv_gene, patient_hpo, gene_hpo, ancestor_distances, term_depth, hpo_names):
    """
    Scores only genes actually affected in each patient/sample.

    This is more appropriate for SV interpretation than ranking every gene in the database.
    """
    patient_groups = {pid: sub.copy() for pid, sub in patient_hpo.groupby("patient_id", dropna=False)}
    gene_groups = {gene: sub.copy() for gene, sub in gene_hpo.groupby("Gene_name", dropna=False)}
    information_content = build_hpo_information_content(gene_hpo, ancestor_distances)
    sample_event_stats, nat_event_stats, anc_event_stats = build_group_event_stats(sv_gene)

    summary_rows = []
    match_rows = []

    candidate_pairs = (
        sv_gene[["patient_id", "Gene_name_expanded"]]
        .drop_duplicates()
        .sort_values(["patient_id", "Gene_name_expanded"])
    )

    for _, pair in candidate_pairs.iterrows():
        pid = str(pair["patient_id"])
        gene = str(pair["Gene_name_expanded"]).upper()
        pterms = patient_groups.get(pid, pd.DataFrame())
        gterms = gene_groups.get(gene, pd.DataFrame())
        gene_source_meta = summarize_gene_hpo_metadata(gterms)
        ev = sample_event_stats.get((pid, gene), default_event_stats())

        if pterms.empty and gterms.empty:
            summary = {
                "patient_id": pid,
                "Gene_name": gene,
                "final_patient_hpo_score": 0.0,
                "base_hpo_score": 0.0,
                "symptom_gate": 0.0,
                "raw_independent_event_count": ev.get("raw_independent_event_count", 0),
                "broad_span_adjusted_independent_event_count": ev.get("broad_span_adjusted_independent_event_count", 0.0),
                "broad_span_event_count": ev.get("broad_span_event_count", 0),
                "event_id_source": ev.get("event_id_source", "none"),
                "independent_event_bonus": 0.0,
                "priority_label": "NO_PATIENT_OR_GENE_HPO",
                "total_match_score": 0.0,
                "normalized_match_score": 0.0,
                "coverage_fraction": 0.0,
                "gene_specificity_fraction": 0.0,
                "n_patient_hpo_terms": 0,
                "n_gene_hpo_terms": 0,
                "n_matched_hpo_terms": 0,
                "n_exact_hpo_matches": 0,
                "n_hpo_direct_hierarchy_matches": 0,
                "n_hpo_shared_ancestor_matches": 0,
                "n_similar_term_matches": 0,
                "n_same_system_matches": 0,
                "n_suppressed_broad_hpo_matches": 0,
                "n_suppressed_cap_matches": 0,
                "matched_patient_hpo_ids": ".",
                "matched_gene_hpo_ids": ".",
                "matched_hpo_ids": ".",
                "matched_hpo_terms": ".",
                "match_types": ".",
                "patient_hpo_systems": ".",
                "gene_hpo_systems": ".",
                "shared_hpo_systems": ".",
                "n_shared_hpo_systems": 0,
                "best_source_weight": 0.0,
            }
            summary.update(gene_source_meta)
            summary_rows.append(summary)
            continue

        if pterms.empty:
            summary = {
                "patient_id": pid,
                "Gene_name": gene,
                "final_patient_hpo_score": 0.0,
                "base_hpo_score": 0.0,
                "symptom_gate": 0.0,
                "raw_independent_event_count": ev.get("raw_independent_event_count", 0),
                "broad_span_adjusted_independent_event_count": ev.get("broad_span_adjusted_independent_event_count", 0.0),
                "broad_span_event_count": ev.get("broad_span_event_count", 0),
                "event_id_source": ev.get("event_id_source", "none"),
                "independent_event_bonus": 0.0,
                "priority_label": "NO_PATIENT_HPO",
                "total_match_score": 0.0,
                "normalized_match_score": 0.0,
                "coverage_fraction": 0.0,
                "gene_specificity_fraction": 0.0,
                "n_patient_hpo_terms": 0,
                "n_gene_hpo_terms": gterms["gene_hpo_id"].nunique() if not gterms.empty else 0,
                "n_matched_hpo_terms": 0,
                "n_exact_hpo_matches": 0,
                "n_hpo_direct_hierarchy_matches": 0,
                "n_hpo_shared_ancestor_matches": 0,
                "n_similar_term_matches": 0,
                "n_same_system_matches": 0,
                "n_suppressed_broad_hpo_matches": 0,
                "n_suppressed_cap_matches": 0,
                "matched_patient_hpo_ids": ".",
                "matched_gene_hpo_ids": ".",
                "matched_hpo_ids": ".",
                "matched_hpo_terms": ".",
                "match_types": ".",
                "patient_hpo_systems": ".",
                "gene_hpo_systems": list_unique_limited(gterms["gene_hpo_term"]) if not gterms.empty else ".",
                "shared_hpo_systems": ".",
                "n_shared_hpo_systems": 0,
                "best_source_weight": 0.0,
            }
            summary.update(gene_source_meta)
            summary_rows.append(summary)
            continue

        if gterms.empty:
            summary = {
                "patient_id": pid,
                "Gene_name": gene,
                "final_patient_hpo_score": 0.0,
                "base_hpo_score": 0.0,
                "symptom_gate": 0.0,
                "raw_independent_event_count": ev.get("raw_independent_event_count", 0),
                "broad_span_adjusted_independent_event_count": ev.get("broad_span_adjusted_independent_event_count", 0.0),
                "broad_span_event_count": ev.get("broad_span_event_count", 0),
                "event_id_source": ev.get("event_id_source", "none"),
                "independent_event_bonus": 0.0,
                "priority_label": "GENE_NOT_IN_HPO_DB",
                "total_match_score": 0.0,
                "normalized_match_score": 0.0,
                "coverage_fraction": 0.0,
                "gene_specificity_fraction": 0.0,
                "n_patient_hpo_terms": pterms["patient_hpo_id"].nunique(),
                "n_gene_hpo_terms": 0,
                "n_matched_hpo_terms": 0,
                "n_exact_hpo_matches": 0,
                "n_hpo_direct_hierarchy_matches": 0,
                "n_hpo_shared_ancestor_matches": 0,
                "n_similar_term_matches": 0,
                "n_same_system_matches": 0,
                "n_suppressed_broad_hpo_matches": 0,
                "n_suppressed_cap_matches": 0,
                "matched_patient_hpo_ids": ".",
                "matched_gene_hpo_ids": ".",
                "matched_hpo_ids": ".",
                "matched_hpo_terms": ".",
                "match_types": ".",
                "patient_hpo_systems": list_unique_limited(pterms["patient_hpo_term"]),
                "gene_hpo_systems": ".",
                "shared_hpo_systems": ".",
                "n_shared_hpo_systems": 0,
                "best_source_weight": 0.0,
            }
            summary.update(gene_source_meta)
            summary_rows.append(summary)
            continue

        summary, matches = score_gene_for_patient_long(
            patient_id=pid,
            gene_name=gene,
            patient_terms=pterms,
            gene_terms=gterms,
            ancestor_distances=ancestor_distances,
            term_depth=term_depth,
            hpo_names=hpo_names,
            event_stats=ev,
            information_content=information_content,
        )
        summary.update(gene_source_meta)
        summary_rows.append(summary)
        match_rows.extend(matches)

    ranked = pd.DataFrame(summary_rows)
    matches = pd.DataFrame(match_rows)

    if not ranked.empty:
                                                                                
                                                                      
        if "ranking_model_version" not in ranked.columns:
            ranked["ranking_model_version"] = RANKING_MODEL_VERSION
        else:
            ranked["ranking_model_version"] = ranked["ranking_model_version"].fillna(RANKING_MODEL_VERSION)
        if "n_patient_hpo_terms_before_redundancy_pruning" not in ranked.columns:
            ranked["n_patient_hpo_terms_before_redundancy_pruning"] = ranked.get("n_patient_hpo_terms", 0)
        else:
            ranked["n_patient_hpo_terms_before_redundancy_pruning"] = (
                ranked["n_patient_hpo_terms_before_redundancy_pruning"]
                .fillna(ranked.get("n_patient_hpo_terms", 0))
            )
        if "n_redundant_patient_hpo_terms_pruned" not in ranked.columns:
            ranked["n_redundant_patient_hpo_terms_pruned"] = 0
        else:
            ranked["n_redundant_patient_hpo_terms_pruned"] = (
                ranked["n_redundant_patient_hpo_terms_pruned"].fillna(0)
            )

        ranked = ranked.sort_values(
            [
                "patient_id",
                "final_patient_hpo_score",
                "base_hpo_score",
                "independent_event_bonus",
                "n_exact_hpo_matches",
                "n_hpo_direct_hierarchy_matches",
                "n_hpo_shared_ancestor_matches",
                "coverage_fraction",
                "n_matched_hpo_terms",
                "broad_span_adjusted_independent_event_count",
            ],
            ascending=[True, False, False, False, False, False, False, False, False, False],
        )

    return ranked, matches, sample_event_stats, nat_event_stats, anc_event_stats



def build_missing_gene_reports(sv_gene, gene_hpo):
    """
    Report genes observed in the SV table that are absent from the gene HPO DB
    after the selected gene-HPO similarity filter.

    This is intentionally non-fatal: each missing gene receives a
    GENE_NOT_IN_HPO_DB row in the ranked output, and the original SV entries
    are written for manual review.

    Suggestion:
      Inspect this output before interpreting negative HPO results. Some genes
      may be absent because of symbol mismatches, pseudogene/IGH/KIR nomenclature,
      or because the selected --min-gene-similarity threshold filtered them out.
    """
    if sv_gene.empty:
        return pd.DataFrame(), pd.DataFrame()

    sv = sv_gene.copy()
    sv["Gene_name_expanded"] = sv["Gene_name_expanded"].map(lambda x: clean_gene(x) if clean_str(x) != "." else ".")

    if gene_hpo.empty or "Gene_name" not in gene_hpo.columns:
        gene_hpo_genes = set()
    else:
        gene_hpo_genes = set(gene_hpo["Gene_name"].dropna().map(clean_gene).tolist())

    missing = sv[
        (sv["Gene_name_expanded"].fillna(".") != ".")
        & (~sv["Gene_name_expanded"].isin(gene_hpo_genes))
    ].copy()

    if missing.empty:
        return pd.DataFrame(), pd.DataFrame()

    missing["missing_gene_reason"] = "not_present_in_gene_hpo_after_similarity_filter"
    missing["suggested_action"] = (
        "Check gene symbol aliases/nomenclature, then rerun with curated aliases or a lower "
        "--min-gene-similarity threshold if appropriate."
    )

    preferred = [
        "Gene_name_expanded",
        "Gene_name_original_field",
        "missing_gene_reason",
        "suggested_action",
        "sample_id",
        "patient_id",
        "patient_mapping_status",
        "sv_gene_row_id",
        "sv_original_row",
        "gene_split_index",
        "gene_split_total",
        "gene_was_split_from_multigene_field",
        "sample_base",
        "Nationality",
        "Ancestry",
        "Gender",
        "_sv_key",
        "chrom",
        "pos",
        "end",
        "sv_id",
        "AnnotSV_ID",
        "raw_svtype",
        "collapsed_svclass",
        "svlen_abs",
        "candidate_tier",
        "functional_tier",
        "Location",
        "Location2",
        "BAM_QC",
        "BAM_SVQ",
        "BAM_SVQ_num",
        "BAM_SUP",
        "BAM_DP",
        "repeat_or_segdup_flag",
        "external_common_flag",
        "high_confidence_DEL_INS_event",
        "ACMG_class",
        "AnnotSV_ranking_score",
        "global_recurrence_class",
        "nationality_recurrence_class",
    ]

    cols = [c for c in preferred if c in missing.columns]
    cols += [c for c in missing.columns if c not in cols]
    missing = missing[cols]

    summary = (
        missing.groupby("Gene_name_expanded", dropna=False)
        .agg(
            missing_sv_gene_rows=("sv_gene_row_id", "nunique"),
            unique_samples=("sample_id", "nunique"),
            unique_patients=("patient_id", "nunique"),
            unique_svs=("_sv_key", "nunique"),
            original_gene_fields=("Gene_name_original_field", list_unique_limited),
            nationalities=("Nationality", list_unique_limited) if "Nationality" in missing.columns else ("Gene_name_expanded", "count"),
            ancestries=("Ancestry", list_unique_limited) if "Ancestry" in missing.columns else ("Gene_name_expanded", "count"),
            recurrence_classes=("global_recurrence_class", list_unique_limited) if "global_recurrence_class" in missing.columns else ("Gene_name_expanded", "count"),
            example_sv_keys=("_sv_key", list_unique_limited),
        )
        .reset_index()
    )

    summary["missing_gene_reason"] = "not_present_in_gene_hpo_after_similarity_filter"
    summary = summary.sort_values(["unique_samples", "unique_svs", "missing_sv_gene_rows"], ascending=[False, False, False])

    return missing, summary

def merge_rankings_with_sv(ranked, sv_gene, nat_event_stats, anc_event_stats):
    """
    Merge HPO ranking back to every affected SV-gene row.

    The original SV table often already has a column named Gene_name. To avoid
    pandas creating Gene_name_x/Gene_name_y suffixes, the ranking column is
    renamed before merging.
    """
    sv_keep = sv_gene.copy()

    if "patient_id" not in sv_keep.columns:
        sv_keep["patient_id"] = sv_keep["sample_id"]

    ranked_for_merge = ranked.copy()
    if "Gene_name" in ranked_for_merge.columns:
        ranked_for_merge = ranked_for_merge.rename(columns={"Gene_name": "Gene_name_ranked"})
    else:
        ranked_for_merge["Gene_name_ranked"] = pd.Series(dtype="object")

    merged = sv_keep.merge(
        ranked_for_merge,
        left_on=["patient_id", "Gene_name_expanded"],
        right_on=["patient_id", "Gene_name_ranked"],
        how="left",
    )

                                                                              
    merged["Gene_name"] = merged["Gene_name_expanded"].fillna(merged.get("Gene_name_ranked", "."))

                                                                          
    nat_events = []
    for (nat, gene), stats in nat_event_stats.items():
        nat_events.append({
            "Nationality": nat,
            "Gene_name": gene,
            **stats,
        })
    nat_events = pd.DataFrame(nat_events)
    if not nat_events.empty and "Nationality" in merged.columns:
        merged = merged.merge(nat_events, on=["Nationality", "Gene_name"], how="left")
    else:
        merged["nationality_gene_event_count"] = pd.NA
        merged["nationality_gene_sample_count"] = pd.NA

    anc_events = []
    for (anc, gene), stats in anc_event_stats.items():
        anc_events.append({
            "Ancestry": anc,
            "Gene_name": gene,
            **stats,
        })
    anc_events = pd.DataFrame(anc_events)
    if not anc_events.empty and "Ancestry" in merged.columns:
        merged = merged.merge(anc_events, on=["Ancestry", "Gene_name"], how="left")
    else:
        merged["ancestry_gene_event_count"] = pd.NA
        merged["ancestry_gene_sample_count"] = pd.NA

    for col in ["nationality_gene_event_count", "nationality_gene_sample_count", "ancestry_gene_event_count", "ancestry_gene_sample_count"]:
        if col in merged.columns:
            merged[col] = safe_num(merged[col]).fillna(0).astype(int)

    return merged


def build_sample_specific_summary(merged):
    if merged.empty:
        return pd.DataFrame()

    df = merged.copy()
    if "global_recurrence_class" in df.columns:
        df = df[df["global_recurrence_class"].fillna("") == "sample_specific"].copy()

    if df.empty:
        return pd.DataFrame()

    out = (
        df.groupby(["sample_id", "patient_id"], dropna=False)
        .agg(
            sample_specific_sv_gene_rows=("sv_gene_row_id", "nunique"),
            sample_specific_svs=("_sv_key", "nunique"),
            top_score=("final_patient_hpo_score", "max"),
            top_genes=("Gene_name", lambda x: list_unique_limited(df.loc[x.index].sort_values("final_patient_hpo_score", ascending=False)["Gene_name"])),
            priority_labels=("priority_label", list_unique_limited),
            matched_hpo_ids=("matched_hpo_ids", list_unique_limited),
            nationality=("Nationality", list_unique_limited) if "Nationality" in df.columns else ("patient_id", "count"),
            ancestry=("Ancestry", list_unique_limited) if "Ancestry" in df.columns else ("patient_id", "count"),
        )
        .reset_index()
    )

    return out.sort_values(["top_score", "sample_specific_svs"], ascending=[False, False])


def build_group_summary(merged, group_col):
    if merged.empty or group_col not in merged.columns:
        return pd.DataFrame()

    df = merged.copy()
    df["is_hpo_supported"] = ~df["priority_label"].fillna("").isin([
        "NO_MATCH", "NO_PATIENT_HPO", "NO_PATIENT_OR_GENE_HPO", "GENE_NOT_IN_HPO_DB", "BROAD_HPO_ONLY"
    ])
    df["is_strong_hpo_supported"] = df["priority_label"].fillna("").isin([
        "HIGH", "HIGH_HIERARCHY", "MODERATE_HIGH", "MODERATE_HIGH_HIERARCHY_ONLY"
    ])

    out = (
        df.groupby(group_col, dropna=False)
        .agg(
            sv_gene_rows=("sv_gene_row_id", "nunique"),
            unique_samples=("sample_id", "nunique"),
            unique_svs=("_sv_key", "nunique"),
            unique_genes=("Gene_name", "nunique"),
            hpo_supported_rows=("is_hpo_supported", "sum"),
            strong_hpo_supported_rows=("is_strong_hpo_supported", "sum"),
            max_hpo_score=("final_patient_hpo_score", "max"),
            median_hpo_score=("final_patient_hpo_score", "median"),
            top_genes=("Gene_name", lambda x: list_unique_limited(df.loc[x.index].sort_values("final_patient_hpo_score", ascending=False)["Gene_name"])),
            top_priority_labels=("priority_label", list_unique_limited),
            matched_hpo_ids=("matched_hpo_ids", list_unique_limited),
        )
        .reset_index()
    )

    out["hpo_supported_fraction"] = out["hpo_supported_rows"] / out["sv_gene_rows"].replace(0, pd.NA)
    out["strong_hpo_supported_fraction"] = out["strong_hpo_supported_rows"] / out["sv_gene_rows"].replace(0, pd.NA)
    out = out.sort_values(["strong_hpo_supported_rows", "hpo_supported_rows", "max_hpo_score"], ascending=[False, False, False])
    return out


def build_recurrence_hpo_summary(merged):
    if merged.empty:
        return pd.DataFrame()

    group_cols = []
    for c in ["global_recurrence_class", "nationality_recurrence_class", "ancestry_recurrence_class"]:
        if c in merged.columns:
            group_cols.append(c)

    rows = []
    for c in group_cols:
        for value, sub in merged.groupby(c, dropna=False):
            rows.append({
                "recurrence_level": c,
                "recurrence_class": value,
                "sv_gene_rows": len(sub),
                "unique_samples": sub["sample_id"].nunique(),
                "unique_svs": sub["_sv_key"].nunique(),
                "unique_genes": sub["Gene_name"].nunique(),
                "max_hpo_score": safe_num(sub["final_patient_hpo_score"]).max(),
                "median_hpo_score": safe_num(sub["final_patient_hpo_score"]).median(),
                "hpo_supported_rows": int((~sub["priority_label"].fillna("").isin([
                    "NO_MATCH", "NO_PATIENT_HPO", "NO_PATIENT_OR_GENE_HPO", "GENE_NOT_IN_HPO_DB", "BROAD_HPO_ONLY"
                ])).sum()),
                "strong_hpo_supported_rows": int((sub["priority_label"].fillna("").isin([
                    "HIGH", "HIGH_HIERARCHY", "MODERATE_HIGH", "MODERATE_HIGH_HIERARCHY_ONLY"
                ])).sum()),
                "top_genes": list_unique_limited(sub.sort_values("final_patient_hpo_score", ascending=False)["Gene_name"]),
            })

    return pd.DataFrame(rows)


def build_run_summary(sv_df, sv_gene, patient_hpo, gene_hpo, ranked, merged, matches):
    rows = [
        {"metric": "script_version", "value": SCRIPT_VERSION},
        {"metric": "ranking_model_version", "value": RANKING_MODEL_VERSION},
        {"metric": "input_sv_rows", "value": len(sv_df)},
        {"metric": "expanded_sv_gene_rows", "value": len(sv_gene)},
        {"metric": "unique_samples_in_sv_table", "value": sv_gene["sample_id"].nunique() if not sv_gene.empty else 0},
        {"metric": "unique_patients_in_sv_table", "value": sv_gene["patient_id"].nunique() if not sv_gene.empty and "patient_id" in sv_gene.columns else 0},
        {"metric": "unique_genes_in_sv_table", "value": sv_gene["Gene_name_expanded"].nunique() if not sv_gene.empty else 0},
        {"metric": "patient_hpo_rows_after_filter", "value": len(patient_hpo)},
        {"metric": "unique_patients_with_hpo_after_filter", "value": patient_hpo["patient_id"].nunique() if not patient_hpo.empty else 0},
        {"metric": "gene_hpo_rows_after_filter", "value": len(gene_hpo)},
        {"metric": "unique_genes_with_hpo_after_filter", "value": gene_hpo["Gene_name"].nunique() if not gene_hpo.empty else 0},
        {"metric": "ranked_patient_gene_rows", "value": len(ranked)},
        {"metric": "long_match_rows", "value": len(matches)},
        {"metric": "sv_gene_rows_with_hpo_score_gt_0", "value": int((safe_num(merged.get("final_patient_hpo_score", pd.Series(dtype=float))).fillna(0) > 0).sum()) if not merged.empty else 0},
    ]

    if not merged.empty and "priority_label" in merged.columns:
        for cls, n in merged["priority_label"].fillna("NA").value_counts().items():
            rows.append({"metric": f"priority_label::{cls}", "value": int(n)})

    return pd.DataFrame(rows)


                                                                        
          
                                                                        
def plot_bar_counts(series, title, xlabel, ylabel, output_png, max_items=25):
    import matplotlib.pyplot as plt

    s = series.dropna().astype(str).value_counts().head(max_items)
    if s.empty:
        return False
    fig = plt.figure(figsize=(12, max(5, len(s) * 0.35)))
    ax = fig.add_subplot(111)
    s.sort_values().plot(kind="barh", ax=ax)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.tight_layout()
    fig.savefig(win_long_path(output_png), dpi=200)
    plt.close(fig)
    return True


def plot_top_gene_scores(merged, output_png, top_n=30):
    import matplotlib.pyplot as plt

    if merged.empty or "final_patient_hpo_score" not in merged.columns:
        return False

    df = merged.copy()
    df["final_patient_hpo_score"] = safe_num(df["final_patient_hpo_score"]).fillna(0.0)
    gene_scores = (
        df.groupby("Gene_name")
        .agg(max_score=("final_patient_hpo_score", "max"), samples=("sample_id", "nunique"))
        .reset_index()
        .sort_values(["max_score", "samples"], ascending=[False, False])
        .head(top_n)
    )

    if gene_scores.empty:
        return False

    fig = plt.figure(figsize=(12, max(5, len(gene_scores) * 0.35)))
    ax = fig.add_subplot(111)
    gene_scores.sort_values("max_score").plot(kind="barh", x="Gene_name", y="max_score", legend=False, ax=ax)
    ax.set_title(f"Top {len(gene_scores)} genes by maximum patient HPO score")
    ax.set_xlabel("Maximum patient HPO score")
    ax.set_ylabel("Gene")
    fig.tight_layout()
    fig.savefig(win_long_path(output_png), dpi=200)
    plt.close(fig)
    return True


def plot_score_vs_recurrence(merged, output_png):
    import matplotlib.pyplot as plt

    if merged.empty or "final_patient_hpo_score" not in merged.columns:
        return False

    df = merged.copy()
    df["final_patient_hpo_score"] = safe_num(df["final_patient_hpo_score"]).fillna(0.0)
    df["raw_independent_event_count"] = safe_num(df.get("raw_independent_event_count", pd.Series([0] * len(df)))).fillna(0.0)

    if df.empty:
        return False

    fig = plt.figure(figsize=(9, 6))
    ax = fig.add_subplot(111)
    ax.scatter(df["raw_independent_event_count"], df["final_patient_hpo_score"], alpha=0.6)
    ax.set_title("HPO score versus sample-level independent event count")
    ax.set_xlabel("Sample-level independent event count")
    ax.set_ylabel("Final patient HPO score")
    fig.tight_layout()
    fig.savefig(win_long_path(output_png), dpi=200)
    plt.close(fig)
    return True


def plot_group_hpo_fraction(group_summary, group_col, output_png, top_n=25):
    import matplotlib.pyplot as plt

    if group_summary.empty or "strong_hpo_supported_fraction" not in group_summary.columns:
        return False

    df = group_summary.copy()
    df["strong_hpo_supported_fraction"] = safe_num(df["strong_hpo_supported_fraction"]).fillna(0.0)
    df = df.sort_values("strong_hpo_supported_fraction", ascending=False).head(top_n)

    if df.empty:
        return False

    fig = plt.figure(figsize=(12, max(5, len(df) * 0.35)))
    ax = fig.add_subplot(111)
    df.sort_values("strong_hpo_supported_fraction").plot(
        kind="barh",
        x=group_col,
        y="strong_hpo_supported_fraction",
        legend=False,
        ax=ax,
    )
    ax.set_title(f"Strong HPO-supported SV-gene fraction by {group_col}")
    ax.set_xlabel("Strong HPO-supported fraction")
    ax.set_ylabel(group_col)
    fig.tight_layout()
    fig.savefig(win_long_path(output_png), dpi=200)
    plt.close(fig)
    return True


def generate_plots(merged, nationality_summary, ancestry_summary, outdir, top_n=30):
    plots_dir = ensure_dir(Path(outdir) / "plots")

    made = []
    if not merged.empty:
        if plot_top_gene_scores(merged, plots_dir / "top_genes_by_hpo_score.png", top_n=top_n):
            made.append("plots/top_genes_by_hpo_score.png")
        if "priority_label" in merged.columns and plot_bar_counts(
            merged["priority_label"],
            "Priority label counts",
            "SV-gene rows",
            "Priority label",
            plots_dir / "priority_label_counts.png",
        ):
            made.append("plots/priority_label_counts.png")
        if "match_types" in merged.columns and plot_bar_counts(
            merged["match_types"],
            "Match-type pattern counts",
            "SV-gene rows",
            "Match-type pattern",
            plots_dir / "match_type_counts.png",
        ):
            made.append("plots/match_type_counts.png")
        if plot_score_vs_recurrence(merged, plots_dir / "hpo_score_vs_recurrence.png"):
            made.append("plots/hpo_score_vs_recurrence.png")

    if not nationality_summary.empty and "Nationality" in nationality_summary.columns:
        if plot_group_hpo_fraction(nationality_summary, "Nationality", plots_dir / "strong_hpo_fraction_by_nationality.png", top_n=top_n):
            made.append("plots/strong_hpo_fraction_by_nationality.png")

    if not ancestry_summary.empty and "Ancestry" in ancestry_summary.columns:
        if plot_group_hpo_fraction(ancestry_summary, "Ancestry", plots_dir / "strong_hpo_fraction_by_ancestry.png", top_n=top_n):
            made.append("plots/strong_hpo_fraction_by_ancestry.png")

    return made


def write_analysis_notes(outdir):
    notes = """# Analysis notes and suggestions

## Interpretation tiers

The output column `priority_label` is deliberately conservative.

Recommended interpretation:
- HIGH / HIGH_HIERARCHY / MODERATE_HIGH:
  strongest candidates to inspect first.
- MODERATE:
  plausible hierarchy-supported candidates.
- LOW_SIMILAR_TERM / LOW_ORGAN_SYSTEM_MATCH:
  exploratory only.
- BROAD_HPO_ONLY:
  not considered strong evidence; broad/root HPO terms were suppressed.
- GENE_NOT_IN_HPO_DB:
  gene was affected by an SV but absent from the gene-HPO source.
- NO_PATIENT_HPO:
  the sample/patient has no usable HPO terms after filtering.

## Similarity threshold suggestions

For your files named `*_rejected_low_similarity.tsv`:
- Use `--min-patient-similarity 0 --min-gene-similarity 0` for exploratory analysis.
- Do not overinterpret low-similarity matches.
- Rerun with accepted/high-similarity files or thresholds >=0.7 before making final claims.

## HPO hierarchy suggestions

The script suppresses very broad HPO terms such as:
- HP:0000118 Phenotypic abnormality
- broad system roots such as cardiovascular, nervous system, skeletal, etc.

This reduces false high scores from broad ontology ancestors.

The v3p5 ranking model also:
- weights scored matches by information content estimated from the supplied
  gene-HPO corpus;
- removes redundant patient ancestor terms when a recorded descendant is
  already present;
- writes the specificity weight and evidence HPO ID for every long-form match.

Because this changes score magnitude and ordering, do not compare v3p5 numeric
scores directly with earlier v3p4 output.

## Recurrence suggestions

Sample-specific, nationality-level, and ancestry-level recurrence are reported.
Use recurrence as context, not as proof:
- high recurrence within one nationality can reflect small denominator effects;
- repeat/segmental-duplication loci should be manually inspected;
- recurrence boosts are symptom-gated so recurrence cannot dominate a no-HPO-match candidate.

## Plot suggestions

Inspect:
- plots/top_genes_by_hpo_score.png
- plots/priority_label_counts.png
- plots/strong_hpo_fraction_by_nationality.png
- plots/strong_hpo_fraction_by_ancestry.png
- plots/hpo_score_vs_recurrence.png
- 12_missing_genes_not_in_gene_hpo_with_original_sv_entries.tsv
- 13_missing_genes_not_in_gene_hpo_summary.tsv

## Gene-HPO database/source columns added in version 3

The main merged output `06_sv_gene_patient_hpo_ranked_merged.tsv` now includes:
- `gene_hpo_database_sources`: all source databases supporting the gene after filtering, e.g. HGMD, ClinGen_curation, sysndd.
- `gene_hpo_best_similarity`, `gene_hpo_mean_similarity`, `gene_hpo_min_similarity`, `gene_hpo_max_similarity`: per-gene HPO mapping similarity summaries.
- `gene_hpo_similarity_by_hpo_id`: compact per-HPO similarity and database source listing.
- `gene_hpo_similarity_by_database`: database-level counts and similarity summaries.
- `matched_gene_hpo_database_sources` and `matched_gene_hpo_similarity_by_hpo_id`: source/similarity restricted to scored HPO matches for that patient-gene pair.

Suggestion: review the missing-gene files for IGH/KIR/pseudogene/LOC symbols, aliases, and genes lost by the --min-gene-similarity threshold.

For publication, regenerate plots after final thresholds and manually curated HPO inputs.
"""
    write_text(Path(outdir) / "ANALYSIS_NOTES.md", notes)


def run_hpo_analysis(args, sv_tsv_override=None):
    print(f"Running HPO analysis version: {SCRIPT_VERSION}")

    outdir = ensure_dir(Path(args.hpo_outdir).resolve())

    sv_path = Path(sv_tsv_override or args.sv_tsv)
    sv_df = read_tsv(sv_path, "SV TSV")

    patient_hpo = load_patient_hpo_any(args)
    gene_hpo = load_gene_hpo_any(args)

    sv_gene = expand_sv_genes(sv_df, args.sv_gene_col, args.sv_sample_col)
    sv_gene = apply_sample_map(
        sv_gene=sv_gene,
        sample_map_path=args.sample_map,
        map_sample_col=args.map_sample_col,
        map_patient_col=args.map_patient_col,
    )

    if args.patient:
        keep_patient = clean_str(args.patient)
        sv_gene = sv_gene[sv_gene["patient_id"] == keep_patient].copy()
        patient_hpo = patient_hpo[patient_hpo["patient_id"] == keep_patient].copy()

    ancestor_distances = None
    term_depth = None
    hpo_names = None

    if not args.disable_hierarchy:
        parents, hpo_names = load_hpo_obo_graph(args.hpo_obo)
        ancestor_distances = make_ancestor_distance_lookup(parents)
        term_depth = make_term_depth_lookup(ancestor_distances)
        print(f"Loaded HPO OBO terms: {len(hpo_names):,}")
    else:
        print("HPO hierarchy disabled.")

    ranked, matches, sample_event_stats, nat_event_stats, anc_event_stats = build_hpo_rankings(
        sv_gene=sv_gene,
        patient_hpo=patient_hpo,
        gene_hpo=gene_hpo,
        ancestor_distances=ancestor_distances,
        term_depth=term_depth,
        hpo_names=hpo_names,
    )

    merged = merge_rankings_with_sv(ranked, sv_gene, nat_event_stats, anc_event_stats)
    sample_specific_summary = build_sample_specific_summary(merged)
    nationality_summary = build_group_summary(merged, "Nationality")
    ancestry_summary = build_group_summary(merged, "Ancestry")
    recurrence_summary = build_recurrence_hpo_summary(merged)
    missing_gene_entries, missing_gene_summary = build_missing_gene_reports(sv_gene, gene_hpo)
    run_summary = build_run_summary(sv_df, sv_gene, patient_hpo, gene_hpo, ranked, merged, matches)

    if not missing_gene_entries.empty:
        extra_summary = pd.DataFrame([
            {"metric": "missing_genes_not_in_gene_hpo_db", "value": missing_gene_entries["Gene_name_expanded"].nunique()},
            {"metric": "missing_gene_sv_entries", "value": len(missing_gene_entries)},
            {"metric": "missing_gene_unique_svs", "value": missing_gene_entries["_sv_key"].nunique() if "_sv_key" in missing_gene_entries.columns else 0},
            {"metric": "missing_gene_unique_samples", "value": missing_gene_entries["sample_id"].nunique() if "sample_id" in missing_gene_entries.columns else 0},
        ])
        run_summary = pd.concat([run_summary, extra_summary], ignore_index=True)

    write_tsv(sv_gene, outdir / "01_sv_gene_expanded.tsv")
    write_tsv(patient_hpo, outdir / "02_patient_hpo.normalized.tsv")
    write_tsv(gene_hpo, outdir / "03_gene_hpo.normalized.tsv")
    write_tsv(matches, outdir / "04_patient_gene_hpo_matches_long.tsv")
    write_tsv(ranked, outdir / "05_patient_gene_hpo_ranked.tsv")
    write_tsv(merged, outdir / "06_sv_gene_patient_hpo_ranked_merged.tsv")
    write_tsv(sample_specific_summary, outdir / "07_sample_specific_hpo_summary.tsv")
    write_tsv(nationality_summary, outdir / "08_nationality_level_hpo_summary.tsv")
    write_tsv(ancestry_summary, outdir / "09_ancestry_level_hpo_summary.tsv")
    write_tsv(recurrence_summary, outdir / "10_recurrence_hpo_summary.tsv")
    write_tsv(run_summary, outdir / "11_run_summary.tsv")
    write_tsv(missing_gene_entries, outdir / "12_missing_genes_not_in_gene_hpo_with_original_sv_entries.tsv")
    write_tsv(missing_gene_summary, outdir / "13_missing_genes_not_in_gene_hpo_summary.tsv")

    plots = []
    if not args.no_plots:
        plots = generate_plots(
            merged=merged,
            nationality_summary=nationality_summary,
            ancestry_summary=ancestry_summary,
            outdir=outdir,
            top_n=args.plot_top_n,
        )

    write_analysis_notes(outdir)

    print("Done HPO analysis.")
    print(f"SV rows: {len(sv_df)}")
    print(f"Expanded SV-gene rows: {len(sv_gene)}")
    print(f"Patient HPO rows after filter: {len(patient_hpo)}")
    print(f"Gene HPO rows after filter: {len(gene_hpo)}")
    print(f"Ranked patient-gene rows: {len(ranked)}")
    print(f"Long match rows: {len(matches)}")
    print(f"Missing genes not in gene HPO DB after filtering: {missing_gene_summary['Gene_name_expanded'].nunique() if not missing_gene_summary.empty else 0}")
    print(f"Missing-gene SV entries written: {len(missing_gene_entries)}")
    if "priority_label" in merged.columns and not merged.empty:
        print("\nPriority labels:")
        print(merged["priority_label"].fillna("NA").value_counts().to_string())
    if plots:
        print("\nPlots:")
        for p in plots:
            print(f"  {p}")
    print(f"\nOutput directory: {outdir}")
    print("Main result: 06_sv_gene_patient_hpo_ranked_merged.tsv")
    print("Missing gene report: 12_missing_genes_not_in_gene_hpo_with_original_sv_entries.tsv")
    print("Missing gene summary: 13_missing_genes_not_in_gene_hpo_summary.tsv")
    print("Analysis notes: ANALYSIS_NOTES.md")


                                                                        
     
                                                                        
def add_filter_args(parser):
    parser.add_argument("-i", "--input", required=True, help="Input carrier-level TSV.")
    parser.add_argument("-o", "--outdir", default="clinical_svq_filtered_split", help="Filter output directory.")
    parser.add_argument("--min-bam-svq", type=float, required=True, help="Minimum BAM_SVQ threshold.")
    parser.add_argument("--location-cols", nargs="+", default=["Location"], help="Location-like columns to search.")
    parser.add_argument("--location-pattern", default="exon", help="Regex pattern for location filter.")
    parser.add_argument(
        "--tier-regex",
        default=r"(?i)\b(?:tier|teir)[ _-]?[123]\b|TIER_?[123]|TIER[ _-]?[123]",
        help="Regex for candidate_tier. Default matches Tier/Teir 1-3.",
    )
    parser.add_argument("--high-sample-frequency", type=float, default=0.05, help="Frequency cutoff.")
    parser.add_argument("--total-samples", type=int, default=None, help="Optional true cohort denominator.")
    parser.add_argument("--gene-col", default="Gene_name", help="SV gene column.")


def add_hpo_args(parser, require_sv=True):
    if require_sv:
        parser.add_argument("--sv-tsv", required=True, help="Filtered SV TSV.")
    else:
        parser.add_argument("--sv-tsv", default=None, help="Filtered SV TSV; run-all uses filter output if omitted.")

    hpo_group = parser.add_argument_group("HPO inputs")
    hpo_group.add_argument("--patient-hpo-json", default=None, help="Patient HPO JSON from uniform HPO mapping.")
    hpo_group.add_argument("--patient-hpo-tsv", default=None, help="Patient HPO TSV, e.g. patient_hpo_rejected_low_similarity.tsv.")
    hpo_group.add_argument("--gene-hpo-json", default=None, help="Gene HPO JSON from uniform HPO mapping.")
    hpo_group.add_argument("--gene-hpo-tsv", default=None, help="Gene HPO TSV, e.g. gene_hpo_rejected_low_similarity.tsv.")
    hpo_group.add_argument("--hpo-obo", default=r"resources\hp.obo", help="HPO OBO file, e.g. resources\\hp.obo.")
    hpo_group.add_argument("--disable-hierarchy", action="store_true", help="Disable HPO hierarchy matching.")
    hpo_group.add_argument("--min-patient-similarity", type=float, default=0.0, help="Patient HPO similarity threshold.")
    hpo_group.add_argument("--min-gene-similarity", type=float, default=0.0, help="Gene HPO similarity threshold.")
    hpo_group.add_argument(
        "--include-nonbest-hpo-candidates",
        action="store_true",
        help=(
            "Score alternative non-best mappings from long HPO TSVs. By default, "
            "rows with best_for_phrase/is_best_for_phrase=false are excluded."
        ),
    )

    col_group = parser.add_argument_group("Column names")
    col_group.add_argument("--sv-sample-col", default="sample_base", help="Sample column in SV TSV.")
    col_group.add_argument("--sv-gene-col", default="Gene_name", help="Gene column in SV TSV.")
    col_group.add_argument("--patient-id-col", default="patient_id", help="Patient ID column in patient HPO TSV.")
    col_group.add_argument("--patient-hpo-id-col", default="best_candidate_hpo_id", help="HPO ID column in patient HPO TSV.")
    col_group.add_argument("--patient-hpo-term-col", default="best_candidate_term", help="HPO term column in patient HPO TSV.")
    col_group.add_argument("--patient-similarity-col", default="best_candidate_similarity", help="Similarity column in patient HPO TSV.")
    col_group.add_argument("--gene-hpo-gene-col", default="Gene_name", help="Gene column in gene HPO TSV.")
    col_group.add_argument("--gene-hpo-id-col", default="best_candidate_hpo_id", help="HPO ID column in gene HPO TSV.")
    col_group.add_argument("--gene-hpo-term-col", default="best_candidate_term", help="HPO term column in gene HPO TSV.")
    col_group.add_argument("--gene-similarity-col", default="best_candidate_similarity", help="Similarity column in gene HPO TSV.")
    col_group.add_argument("--sample-map", default=None, help="Optional TSV mapping sample_base to patient_id.")
    col_group.add_argument("--map-sample-col", default="sample_base", help="Sample column in sample map.")
    col_group.add_argument("--map-patient-col", default="patient_id", help="Patient ID column in sample map.")

    parser.add_argument("--patient", default=None, help="Optional single patient_id to analyze.")
    parser.add_argument("--hpo-outdir", required=True, help="HPO analysis output directory.")
    parser.add_argument("--no-plots", action="store_true", help="Do not generate PNG plots.")
    parser.add_argument("--plot-top-n", type=int, default=30, help="Top N items for plots.")


def main():
    parser = argparse.ArgumentParser(
        description="Windows-safe SV filtering + HPO hierarchy patient-gene analysis."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_filter = sub.add_parser("filter-svs", help="Filter SV table and write split outputs.")
    add_filter_args(p_filter)

    p_hpo = sub.add_parser("hpo-rank", help="Run HPO hierarchy analysis on a filtered SV TSV.")
    add_hpo_args(p_hpo, require_sv=True)

    p_all = sub.add_parser("run-all", help="Filter SV table, then run HPO hierarchy analysis.")
    add_filter_args(p_all)
    add_hpo_args(p_all, require_sv=False)

    args = parser.parse_args()

    if args.command == "filter-svs":
        filter_sv_table(args)
    elif args.command == "hpo-rank":
        run_hpo_analysis(args)
    elif args.command == "run-all":
        filtered_path = filter_sv_table(args)
        run_hpo_analysis(args, sv_tsv_override=filtered_path)
    else:
        raise ValueError(f"Unknown command: {args.command}")


if __name__ == "__main__":
    main()
