# Assembly-derived ROH and autozygosity analysis

This repository module contains workflows for identifying candidate runs of homozygosity (ROHs) from phased genome assemblies, comparing GRCh38 and T2T-CHM13, and characterizing the genes represented within ROHs. The study configuration uses 22 individuals, 44 haplotype assemblies and three heterozygosity thresholds (0, 50 and 100 SNVs per callable Mb).

## Workflow

| Directory | Analysis |
| --- | --- |
| [01_ROH_detection](01_ROH_detection/) | Dipcall-based diploid variant calling, callable-region filtering, window-level heterozygosity and candidate ROH detection. |
| [02_ROH_characterization](02_ROH_characterization/) | ROH burden, callable-normalized autozygosity proxy, reciprocal reference concordance and chromosome painting. |
| [03_ROH_gene_analysis](03_ROH_gene_analysis/) | ROH–gene intersections, curated disease-gene catalogue membership, seven-state reference comparison and conditional genomic permutation tests. |
| [examples](examples/) | Synthetic cohort and metadata templates. |

## Installation

A Linux compute environment, Python 3.9 or later, Bash, GNU make, Perl, SAMtools and the dipcall kit are required for variant calling; downstream analyses use Python alone.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Install [dipcall](https://github.com/lh3/dipcall) with its bundled dependencies and ensure `run-dipcall` is available on the command search path. The Python requirements specify minimum compatible versions, not the historical versions used to generate study results. Record tool versions and input resource releases/checksums when executing the workflows.

## Input preparation

Execute the following examples from the root of this module. Prepare a local `data/` directory containing:

- Phased FASTA files named `<sample>.hap1.fa` and `<sample>.hap2.fa` (compressed FASTA and `.fasta` extensions are also supported).
- GRCh38 and T2T-CHM13 v2.0 reference FASTAs and indexes.
- Reciprocal GRCh38–CHM13 chain files.
- A cohort text file and sample metadata TSV. The files in `examples/` illustrate their schemas; replace the synthetic entries with authorized inputs.
- Reference-specific GENCODE v49 annotations (native GRCh38 and transferred CHM13) and the resolved disease-gene catalogue with its evidence, mapping-audit and candidate tables and HGNC mapping.

No genomic or clinical data, reference databases, model outputs or chain files are included. The catalogue construction is an upstream input, not implemented in this module.

## Execution

Run variant calling and candidate detection independently for both references:

```bash
for ref in GRCh38 CHM13; do
    python 01_ROH_detection/assembly_roh.py \
        --ref "data/references/${ref}.fa" \
        --assemblies data/assemblies \
        --cohort data/cohort.txt \
        --out "results/ROH_pilot_${ref}" \
        --threads 24
done
```

Characterize ROH burden and compare jointly callable homologous space:

```bash
python 02_ROH_characterization/analyze_roh.py \
    --root results \
    --forward-chain data/chains/grch38-chm13v2.chain \
    --reverse-chain data/chains/chm13v2-grch38.chain \
    --metadata data/patient_metadata.tsv \
    --out results/ROH_characterization \
    --expected-samples 22 --threshold 50 --primary-only-plots
```

Configure and run gene analysis:

```bash
cp 03_ROH_gene_analysis/config.example.json 03_ROH_gene_analysis/config.json
# Set the input paths in config.json to match the local data.
bash 03_ROH_gene_analysis/run.sh 03_ROH_gene_analysis/config.json
```

See the module READMEs for input schemas, parameters, pilot analyses, methods and outputs. The two downstream stages can run independently from existing ROH summaries, BEDs and window tables; gene analysis does not require the reciprocal chain outputs.

## Tests

```bash
(cd 01_ROH_detection && python -m unittest -v test_roh)
(cd 02_ROH_characterization && python -m unittest -v test_concordance)
(cd 03_ROH_gene_analysis && python test_pipeline.py)
```

Tests use synthetic data only. Full-scale analyses require the study inputs and external tools.

## Interpretation

Candidate ROHs are a proxy for autozygosity, not independently established identity by descent. Genomic regions without sufficient callability remain non-evaluable. Disease-gene catalogue membership and permutation results describe gene representation; they do not establish variant pathogenicity, gene–disease causation or diagnostic yield. See [METHODS.md](METHODS.md) for a consolidated methodological description.
