# Disease-gene catalogue construction

This workflow compiles gene–phenotype records from five curated resources, resolves gene identifiers, and produces reference-specific gene-body coordinates for GRCh38 and T2T-CHM13 v2.0. It generates the input catalogue and mapping audit required by the downstream ROH gene analysis.

The Human Gene Mutation Database (HGMD) is excluded. No clinical data, source database exports or generated gene–phenotype tables are distributed.

## Requirements

Python 3.9 or later and pandas:

```bash
python -m pip install -r requirements.txt
```

All input and output locations are supplied by command-line arguments. The programs do not download data or modify source files.

## Source files

Place the following files in a local directory, for example `data/sources/`.

| File | Source | Required source fields |
| --- | --- | --- |
| `ClinGen_VCEP_erepo-tabbed_pathogenecity.tsv` | ClinGen Evidence Repository | HGNC Gene Symbol; Disease or other supported phenotype fields; Summary of interpretation if present |
| `DDG2P.tsv` | NHS Genomic Medicine Service PanelApp DDG2P, v7.0 | Gene Symbol; Phenotypes and/or Description |
| `sysndd_entity_table_tab.tsv` | SysNDD | symbol; disease_ontology_name and/or synopsis |
| `ClinGen_gene_curation_list_GRCh38.tsv` | ClinGen dosage sensitivity | #Gene Symbol; loss/triplosensitivity phenotype OMIM IDs and/or dosage descriptions |
| `OMIM_gene_phenotype.tsv` | Internally curated OMIM-derived table | Gene; Phenotype |

The input filenames reproduce the historical names, including the spelling of the ClinGen VCEP file. Source versions, stated acquisition dates, verification status and known checksums are recorded in [resource_provenance.tsv](resource_provenance.tsv). Historical input checksums are provided separately in [historical_input_checksums.tsv](historical_input_checksums.tsv).

Gene symbols and phenotype strings are normalized and empty or duplicate records are removed. Phenotype descriptions and associated evidence text are preserved by source. The compiler does not filter assertion confidence, retraction, dosage score, panel rating or SysNDD evidence category; the catalogue records source representation, not a pathogenic-only or uniformly validated gene set. The internally curated OMIM-derived table requires confirmation of its upstream version and curation provenance.

## 1. Compile source records

Run from the module root:

```bash
python compile_master_gene_phenotypes.py \
    --input-dir data/sources \
    --output results/master_gene_phenotype_database.tsv \
    --aggregate
```

Use `--aggregate` to reproduce the study's one-row-per-gene-per-source representation. The output columns are `Gene_name`, `clinical_phenotypes` and `database_name`. A companion manifest records input filenames, SHA-256 checksums, byte sizes, extraction and output counts, Python/pandas versions and the aggregation setting. All five source files are required; malformed or missing inputs terminate execution. Output files are not overwritten.

## 2. Build the disease-gene coordinate catalogue

Supply GENCODE v49 GRCh38 annotation, the corresponding transferred GENCODE v49 CHM13 annotation, matching reference FASTA indexes, and the HGNC complete-set TSV for approved-symbol and alias resolution. The HGNC table requires the columns `symbol`, `alias_symbol` and `prev_symbol`. If available, its `status` column is used to restrict records to approved symbols.

```bash
python build_disease_gene_catalogue.py \
    --input results/master_gene_phenotype_database.tsv \
    --grch38 data/annotations/gencode.v49.annotation.gtf.gz \
    --chm13 data/annotations/gencode.v49.chm13v2.gff3_polished \
    --grch38-fai data/references/GRCh38.fa.fai \
    --chm13-fai data/references/CHM13.fa.fai \
    --hgnc data/hgnc_complete_set.txt \
    --out results/Disease_gene_database_V1
```

The builder also accepts a historical three-column CSV master table. Legacy HGMD records, if present, are explicitly excluded. Unknown source labels trigger an error. Reuse an existing transferred annotation only if its reference build and provenance have been validated; this module does not perform coordinate transfer.

## Identifier resolution and coordinate mapping

The builder parses gene and pseudogene records, normalizes recognized Ensembl stable identifiers, checks intervals against the reference FASTA indexes and retains original identifiers in audit tables. Exact approved HGNC symbols take precedence, followed by unambiguous aliases that do not conflict with exact GRCh38 annotation symbols. Ambiguous symbols and competing canonical loci are flagged, not arbitrarily selected.

Native GRCh38 gene coordinates are accepted only for an unambiguous canonical locus with a stable Ensembl identifier. Paired CHM13 coordinates require a unique canonical locus with the same stable identifier and chromosome. Symbol-only mappings, competing loci and cross-chromosome matches are withheld from paired sets. Gene bodies are represented as 0-based half-open intervals. Sequence identity and transfer quality are not independently validated by this builder; the downstream ROH gene pipeline applies its separate annotation-quality and callability criteria.

## Outputs

| Directory or file | Contents |
| --- | --- |
| `01_clean/` | Cleaned non-HGMD records and source-specific cleanup counts |
| `02_annotation/` | Annotation quality-control and rejection tables |
| `03_mapping_audit/` | Original identifiers, mapping status, candidate coordinates and records requiring review |
| `04_database/` | Master disease-gene coordinates, normalized phenotype evidence and selected reference coordinates |
| `05_bed/` | Accepted, paired autosomal and canonical BED6 coordinate sets |
| `run_manifest.json` | Input filenames, sizes, SHA-256 checksums, mapping policy and summary counts |

For downstream ROH analysis set the gene-analysis configuration fields `master`, `evidence`, `audit` and `candidates` to the corresponding build outputs. Retain the same HGNC and reference annotation inputs.

## Tests

```bash
python -m unittest -v test_catalogue
```

Synthetic end-to-end testing covers five-source compilation, HGMD exclusion, aggregation, alias resolution, exact stable-ID mapping, review states, coordinate conversion and reproduction of paired BED sets. See [METHODS.md](METHODS.md) for the corresponding study methods and historical catalogue summary. Source databases must be obtained independently under the applicable terms of access.
