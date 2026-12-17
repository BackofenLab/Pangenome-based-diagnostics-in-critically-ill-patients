#!/usr/bin/env python3
"""Compile source-listed gene–phenotype records from five curated resources."""

import argparse
import hashlib
import io
import json
import platform
import re
from pathlib import Path

import pandas as pd


DATABASES = {
    "ClinGen_VCEP_erepo-tabbed_pathogenecity.tsv": "ClinGen_VCEP",
    "DDG2P.tsv": "DDG2P",
    "sysndd_entity_table_tab.tsv": "sysndd",
    "ClinGen_gene_curation_list_GRCh38.tsv": "ClinGen_curation",
    "OMIM_gene_phenotype.tsv": "OMIM",
}


def clean_text(x):
    """Normalize text fields."""
    if pd.isna(x):
        return ""

    x = str(x).strip()

    if x.lower() in {"", "nan", "none", "#n/a", "na", "n/a", "."}:
        return ""

    x = re.sub(r"\s+", " ", x)
    return x


def clean_gene(x):
    """Normalize gene names."""
    x = clean_text(x)
    x = x.replace('"', "").replace("'", "").strip()
    return x


def split_semicolon_values(x):
    """Split semicolon-separated phenotype strings."""
    x = clean_text(x)
    if not x:
        return []

    parts = re.split(r"\s*;\s*", x)
    return [clean_text(p) for p in parts if clean_text(p)]


def make_rows(df, gene_col, phenotype_cols, database_name):
    """
    Convert a dataframe into standardized rows:
    Gene_name, clinical_phenotypes, database_name
    """
    rows = []

    if gene_col not in df.columns:
        raise ValueError(f"{database_name}: required gene column not found: {gene_col}")
    if not any(col in df.columns for col in phenotype_cols):
        raise ValueError(f"{database_name}: no expected phenotype columns found")

    for _, row in df.iterrows():
        gene = clean_gene(row.get(gene_col, ""))

        if not gene:
            continue

        phenotypes = []

        for col in phenotype_cols:
            if col not in df.columns:
                continue

            value = clean_text(row.get(col, ""))

            if not value:
                continue

            phenotypes.extend(split_semicolon_values(value))

        phenotypes = sorted(set(p for p in phenotypes if p))

        if not phenotypes:
            continue

        for phenotype in phenotypes:
            rows.append(
                {
                    "Gene_name": gene,
                    "clinical_phenotypes": phenotype,
                    "database_name": database_name,
                }
            )

    return pd.DataFrame(rows, columns=["Gene_name", "clinical_phenotypes", "database_name"])


def read_standard_tsv(path):
    """Read a regular TSV file."""
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        engine="python",
        on_bad_lines="error",
    )


def read_clingen_curation(path):
    """
    ClinGen_gene_curation_list_GRCh38.tsv has metadata/comment lines first.
    The real header starts with '#Gene Symbol'.
    """
    lines = Path(path).read_text(encoding="utf-8-sig").splitlines()

    header_index = None
    for i, line in enumerate(lines):
        if line.startswith("#Gene Symbol"):
            header_index = i
            break

    if header_index is None:
        raise ValueError(f"Could not find '#Gene Symbol' header in {path}")

    header = lines[header_index].lstrip("#").split("\t")
    data_lines = lines[header_index + 1 :]

    content = "\t".join(header) + "\n" + "\n".join(line for line in data_lines if line.strip())
    return pd.read_csv(
        io.StringIO(content), sep="\t", dtype=str, keep_default_na=False,
        engine="python", on_bad_lines="error",
    )


def process_clingen_vcep(path, database_name):
    df = read_standard_tsv(path)

    gene_col = "HGNC Gene Symbol"

    phenotype_candidates = [
        "Disease",
        "Disease Name",
        "Disease Mondo Id",
        "Disease MONDO ID",
        "MONDO Disease",
        "Summary of interpretation",
    ]

    phenotype_cols = [c for c in phenotype_candidates if c in df.columns]

    return make_rows(df, gene_col, phenotype_cols, database_name)


def process_ddg2p(path, database_name):
    df = read_standard_tsv(path)

    gene_col = "Gene Symbol"
    phenotype_cols = ["Phenotypes", "Description"]

    return make_rows(df, gene_col, phenotype_cols, database_name)


def process_omim(path, database_name):
    df = read_standard_tsv(path)

    gene_col = "Gene"
    phenotype_cols = ["Phenotype"]

    return make_rows(df, gene_col, phenotype_cols, database_name)


def process_sysndd(path, database_name):
    df = read_standard_tsv(path)

    gene_col = "symbol"

    phenotype_cols = [
        "disease_ontology_name",
        "synopsis",
    ]

    return make_rows(df, gene_col, phenotype_cols, database_name)


def process_clingen_curation(path, database_name):
    df = read_clingen_curation(path)

    if "Gene Symbol" not in df.columns:
        raise ValueError(f"{database_name}: required column Gene Symbol not found")
    phenotype_columns = {"Loss phenotype OMIM ID", "Triplosensitive phenotype OMIM ID",
                         "Haploinsufficiency Description", "Triplosensitivity Description"}
    if not phenotype_columns.intersection(df.columns):
        raise ValueError(f"{database_name}: no expected dosage phenotype columns found")
    rows = []

    for _, row in df.iterrows():
        gene = clean_gene(row.get("Gene Symbol", ""))

        if not gene:
            continue

        phenotypes = []

        loss_omim = clean_text(row.get("Loss phenotype OMIM ID", ""))
        triplo_omim = clean_text(row.get("Triplosensitive phenotype OMIM ID", ""))

        hi_desc = clean_text(row.get("Haploinsufficiency Description", ""))
        ts_desc = clean_text(row.get("Triplosensitivity Description", ""))

        if loss_omim:
            phenotypes.append(f"Loss phenotype OMIM ID: {loss_omim}")

        if triplo_omim:
            phenotypes.append(f"Triplosensitive phenotype OMIM ID: {triplo_omim}")

        # Use dosage descriptions only when neither phenotype OMIM identifier is available.
        if not phenotypes:
            if hi_desc:
                phenotypes.append(f"Haploinsufficiency: {hi_desc}")
            if ts_desc:
                phenotypes.append(f"Triplosensitivity: {ts_desc}")

        phenotypes = sorted(set(p for p in phenotypes if p))

        for phenotype in phenotypes:
            rows.append(
                {
                    "Gene_name": gene,
                    "clinical_phenotypes": phenotype,
                    "database_name": database_name,
                }
            )

    return pd.DataFrame(rows, columns=["Gene_name", "clinical_phenotypes", "database_name"])


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def compile_master(input_dir, output_file, aggregate=False):
    input_dir = Path(input_dir)
    output_file = Path(output_file)
    manifest_path = output_file.with_suffix(output_file.suffix + ".manifest.json")
    missing = [input_dir / name for name in DATABASES
               if not (input_dir / name).is_file() or (input_dir / name).stat().st_size == 0]
    if missing:
        raise FileNotFoundError("Required source files missing or empty: " + ", ".join(map(str, missing)))
    if output_file.exists() or manifest_path.exists():
        raise FileExistsError("Output or manifest exists; specify a new output file.")
    all_tables = []
    source_metadata = {}

    for filename, database_name in DATABASES.items():
        path = input_dir / filename

        print(f"Processing {filename} as {database_name}")

        if filename == "ClinGen_VCEP_erepo-tabbed_pathogenecity.tsv":
            df = process_clingen_vcep(path, database_name)

        elif filename == "DDG2P.tsv":
            df = process_ddg2p(path, database_name)

        elif filename == "sysndd_entity_table_tab.tsv":
            df = process_sysndd(path, database_name)

        elif filename == "ClinGen_gene_curation_list_GRCh38.tsv":
            df = process_clingen_curation(path, database_name)

        elif filename == "OMIM_gene_phenotype.tsv":
            df = process_omim(path, database_name)

        else:
            continue

        if df.empty:
            raise ValueError(f"{database_name}: no extracted gene–phenotype records")
        source_metadata[database_name] = {
            "filename": filename, "size_bytes": path.stat().st_size,
            "sha256": sha256(path), "extracted_records": len(df),
        }
        all_tables.append(df)

    if not all_tables:
        raise ValueError("No input files were found or processed.")

    master = pd.concat(all_tables, ignore_index=True)

    master["Gene_name"] = master["Gene_name"].map(clean_gene)
    master["clinical_phenotypes"] = master["clinical_phenotypes"].map(clean_text)
    master["database_name"] = master["database_name"].map(clean_text)

    master = master[
        (master["Gene_name"] != "")
        & (master["clinical_phenotypes"] != "")
        & (master["database_name"] != "")
    ]

    # Remove exact duplicate rows
    master = master.drop_duplicates(
        subset=["Gene_name", "clinical_phenotypes", "database_name"]
    )

    # Aggregate unique phenotype strings per gene and source for the study configuration.
    if aggregate:
        master = (
            master.groupby(["Gene_name", "database_name"], as_index=False)
            .agg(
                clinical_phenotypes=(
                    "clinical_phenotypes",
                    lambda x: "; ".join(sorted(set(x))),
                )
            )
        )

        master = master[["Gene_name", "clinical_phenotypes", "database_name"]]

    master = master.sort_values(
        by=["Gene_name", "database_name", "clinical_phenotypes"]
    )

    output_file.parent.mkdir(parents=True, exist_ok=True)
    master.to_csv(output_file, sep="\t", index=False)
    for name in source_metadata:
        sub = master[master["database_name"] == name]
        source_metadata[name]["output_records"] = len(sub)
        source_metadata[name]["unique_gene_identifiers"] = sub["Gene_name"].nunique()
    manifest = {
        "sources": source_metadata, "aggregate_by_gene_and_source": aggregate,
        "output_filename": output_file.name, "output_rows": len(master),
        "output_unique_gene_identifiers": master["Gene_name"].nunique(),
        "output_sha256": sha256(output_file),
        "python_version": platform.python_version(), "pandas_version": pd.__version__,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print("\nCompleted.")
    print(f"Rows written: {len(master)}")
    print(f"Output file: {output_file}")


def main():
    parser = argparse.ArgumentParser(
        description="Compile gene-phenotype-database master table from multiple TSV databases."
    )

    parser.add_argument(
        "-i",
        "--input-dir", "--input_dir",
        dest="input_dir",
        default=".",
        help="Directory containing input TSV files. Default: current directory",
    )

    parser.add_argument(
        "-o",
        "--output",
        default="master_gene_phenotype_database.tsv",
        help="Output TSV file name",
    )

    parser.add_argument(
        "--aggregate",
        action="store_true",
        help="Aggregate phenotypes into one row per Gene_name/database_name",
    )

    args = parser.parse_args()

    compile_master(
        input_dir=args.input_dir,
        output_file=args.output,
        aggregate=args.aggregate,
    )


if __name__ == "__main__":
    main()