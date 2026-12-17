# Haplotype-resolved chromosome painting and comparative reference coverage

A portable workflow for independently aligning haplotype assemblies to CHM13 and GRCh38, assigning contigs to chromosomes, visualizing alignment spans, and quantifying reference-dependent representation.

## Requirements

Linux or another Bash-compatible environment (Bash 4 or later), samtools, minimap2, and Python with NumPy and Matplotlib. The supplied Python dependency versions were tested on synthetic inputs. The versions of samtools and minimap2 used for the manuscript analysis should be obtained from the production environment and recorded; the environment file does not pin these two tools to an unverified version.

```bash
conda env create -f environment.yml
conda activate chromosome-painting
```

For downstream analysis of existing PAFs only, install the Python requirements into an appropriate Python environment (Python 3.11 recommended):

```bash
python -m pip install -r requirements.txt
```

## Inputs and directory layout

Run commands from the data directory. All default paths are relative to that directory. The scripts may be kept in the same directory or invoked by a relative path from it.

```text
chromosome_painting_release/
  make_primary_fa.sh
  make_haplotype_reference_pafs.sh
  make_chromosome_painting.py
  run_chromosome_painting.sh
  assemblies.tsv                 # supply locally
  sample_metadata.tsv            # optional, supply locally
  references/                    # supply locally
  assemblies/                    # supply locally
  paf/                           # generated or existing
  examples/
  tests/
```

The assembly manifest is tab-separated, with the first three columns named `sample`, `hap`, and `fasta`. The hap column uses `1` or `2`. FASTA paths in the manifest are relative to the working directory. Sample identifiers must be unique for each haplotype and use letters, numbers, underscores, dots or hyphens. See `examples/assemblies.example.tsv`.

The optional metadata table accepts `sample` or `rwgs_id` as its identifier column. Supported columns are `nationality`, `ancestry`, `region`, `cluster`, `sex`, `cluster_signature`, `n_hpo_terms`, `age_at_presentation_days`, and `clinical_pathology`. Only grouping variables are needed for stratified plots. If region is missing, a limited nationality-to-region lookup is applied; for other nationalities supply region explicitly. Missing metadata are labeled Unknown. Group-specific plot modes without any known metadata are skipped. The example uses fictional sample identifiers and group labels.

## 1. Prepare primary references

Provide reference FASTAs containing chromosomes `chr1`–`chr22`, `chrX` and `chrY` (including a Y-containing CHM13 reference).

```bash
bash make_primary_fa.sh references/hs1.fa references/hg38.fa .
```

The script creates `CHM13.primary.fa`, `GRCh38.primary.fa`, their FASTA indexes, and chromosome ID lists. It rejects missing chromosomes and existing output FASTAs. Record the exact reference releases and checksums from the analysis environment.

## 2. Align haplotype assemblies to both references

```bash
THREADS_PER_JOB=16 JOBS=2 PRESET=asm20 \
  bash make_haplotype_reference_pafs.sh assemblies.tsv \
  CHM13.primary.fa GRCh38.primary.fa paf
```

`JOBS` controls concurrent alignments; allocate at least `JOBS × THREADS_PER_JOB` CPU threads plus overhead and sufficient memory. `INDEX_BATCH` defaults to 8G so the human primary reference can be indexed in one batch. The preset and index batch setting are used when constructing the indexes and during mapping. Secondary alignment reporting is disabled. The script requires a fresh output directory to avoid mixing outputs from distinct runs. It verifies all job exit statuses, retains per-haplotype PAFs and logs, and combines only manifest-listed PAFs after successful jobs. Empty PAFs are allowed; in the downstream combined-PAF analysis absence of a sample/haplotype record is treated as missing, not as evidence of zero coverage.

The PAF query names are rewritten to `SAMPLE_hapN|CONTIG`. If using other naming conventions, provide `--contig-map` with columns `contig`, `sample`, `haplotype`. PanSN-style identifiers are also supported.

### Existing PAFs

Steps 1–2 do not need to be rerun when compatible primary FASTA indexes and PAF files already exist. For original alignments generated using a prebuilt index without the mapping preset, inspect minimap2 logs for overridden indexing parameters before deciding whether a uniform rerun is necessary. A new index built by this release may alter mappings relative to the earlier run. Do not mix PAFs from different alignment configurations in a single analysis.

## 3. Run downstream analysis

```bash
bash run_chromosome_painting.sh
```

The runner automatically loads `sample_metadata.tsv` if present. Additional arguments override defaults. To use different input names, pass `--chm13-paf`, `--grch38-paf`, `--chm13-fai`, `--grch38-fai`, and `--manifest` explicitly, or invoke the Python script directly.

```bash
bash run_chromosome_painting.sh \
  --modes cohort nationality ancestry \
  --sort-by nationality --overlap overlay \
  --columns 8 --panels-per-page 24 \
  --outdir painting_grouped

bash run_chromosome_painting.sh \
  --modes chromosome comparison --chromosomes chr22 \
  --overlap separate --min-aligned-bp 1000 \
  --outdir painting_chr22

python make_chromosome_painting.py --help
```

Use a new output directory for each parameter set to avoid retaining old figures. Default plotting modes: individual, sample, cohort, nationality, region, ancestry, cluster, sex, comparison, chromosome, heatmap. The `all` option selects every applicable mode. Filters include sample, haplotype, chromosome, nationality, ancestry, region, cluster and sex. Multiple values within a filter are alternatives; separate filters are combined using AND. `--chromosomes` restricts plots and paired coverage output; reference-specific coverage and placement tables retain all reference chromosomes.

## Default analysis parameters

| Parameter | Default |
|---|---|
| Reference chromosomes | 1–22, X, Y |
| minimap2 preset | asm20 |
| Secondary reporting | disabled |
| Minimum MAPQ | 10 |
| Unknown MAPQ (255) | excluded |
| Minimum block span (both sides) | 1 bp |
| Additional PAF identity filter | disabled |
| Placement | best chromosome by union query span |
| Painting threshold | 10,000 bp union reference span per contig/chromosome |
| Coverage threshold | no extra contig-size threshold |
| Overlap rendering | stacked lanes |
| Chromosome-scale classification | query coverage ≥95%, reference coverage ≥90%, query endpoints reached |
| Figures | PNG (300 dpi), SVG (editable text), PDF (embedded TrueType fonts) |

## Outputs

- `tables/*_contig_placements.tsv`: one row per retained contig/chromosome pair; query and reference union spans, fractions, chromosome-scale status, best-placement and plotted flags.
- `tables/*_alignment_blocks.tsv`: retained PAF blocks with zero-based half-open query/reference coordinates, strand, MAPQ, placement flags and color.
- `tables/*_chromosome_coverage.tsv`: sample/haplotype/chromosome union coverage for selected placements, all placements and plotted contigs; missing observations are distinguished from zero coverage.
- `tables/paired_chromosome_coverage.tsv`: paired CHM13 and GRCh38 coverage fractions and CHM13 minus GRCh38 difference in percentage points; missing comparisons are `nan`.
- `tables/contig_colors.tsv`: contig-color lookup shared across references within the analysis run.
- `tables/sample_haplotypes.tsv`, `group_counts.tsv`, `paf_qc.tsv`: availability, grouping and alignment record counts.
- `tables/run_parameters.json`: downstream command-line configuration and Python library versions.
- Plot subdirectories named after the requested modes. Optional full metadata export requires `--export-metadata`.

## Interpretation and limitations

See `METHODS.md` for a concise implementation-based description. PAF intervals are alignment spans, not CIGAR-resolved base-by-base coverage. Secondary alignments suppressed upstream cannot be recovered. The chromosome-scale classification is not validation of telomere-to-telomere completeness. Reference chromosomes differ in length and sequence content, so proportional coverage differences do not establish which reference or assembly is biologically superior. Sex chromosomes require sex- and haplotype-aware interpretation. Nationality and supplied ancestry labels are descriptive metadata, not genetically inferred ancestry. Stratification is descriptive and is not an inferential statistical analysis.

## Validation

```bash
python tests/test_smoke.py
```

The synthetic downstream test exercises all 11 plot modes, overlapping intervals, a discontinuous contig, MAPQ filtering, missing haplotype observations, and paired coverage. Shell scripts can be checked with `bash -n`. Real reference extraction and alignment require samtools, minimap2 and the production FASTAs; the synthetic test does not execute these external tools.

## Data availability and privacy

Reference and assembly FASTAs, PAFs, real patient metadata, and cohort outputs are not distributed with this code. Obtain them through the applicable authorized data-access procedures. Routine tables and figures can themselves contain sample identifiers and group metadata; review them before public release. The example files contain synthetic data only. Do not publish patient-level clinical metadata or restricted genomic data without the relevant permissions. Add the manuscript-specific code availability statement, repository DOI and license only after these have been established by the authors.
