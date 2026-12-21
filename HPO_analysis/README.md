# HPO and structural-variant analysis code

## Installation

Python 3.10 or later is required. Create a virtual environment and install the dependencies for each stage:

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# Linux/macOS: source .venv/bin/activate
python -m pip install -r 01_hpo_mapping/requirements.txt
python -m pip install -r 02_patient_clustering/requirements.txt
python -m pip install -r 03_sv_hpo/requirements.txt
python -m pip install pronto
```

The HPO mapping stage may require model weights, an ontology index, and a compatible compute environment. External services and credentials are not supplied.

## Workflow

1. `01_hpo_mapping/` contains ontology mapping and database-building code.
2. `02_patient_clustering/` benchmarks phenotype similarities and performs hierarchical clustering. A small synthetic test is shown below.
3. `03_sv_hpo/` contains the precomputed-cluster SV analysis engine and input QC. It requires a complete annotated and quality-scored SV table, HPO and gene annotations, pathway mappings, a GTF, metadata, and clustering outputs. Supply these separately and configure paths before execution.

```bash
python 02_patient_clustering/hpo_patient_clustering_pipeline.py --hpo-long examples/patient_hpo.csv --obo examples/synthetic_hpo.obo --outdir example_output --n-bootstrap 5
```

The example files are synthetic schema illustrations, not clinical or genomic data. The SV example is intentionally incomplete and does not constitute a runnable end-to-end SV input. Results require appropriate reference databases and validated inputs. No cohort data, patient identifiers, source results, reference databases, model files, or credentials are distributed in this package.
