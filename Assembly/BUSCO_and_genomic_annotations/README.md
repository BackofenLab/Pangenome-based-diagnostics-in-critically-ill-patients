# Reference-coordinate annotation and complex-region coverage

This workflow evaluates phased genome assemblies against T2T-CHM13 and GRCh38, quantifies assembly-level BUSCO completeness, and optionally measures graph-walk coordinate retention and coverage within GIAB difficult-region annotations. No genomic or individual-level data are distributed with this package.

## Requirements

- Bash, Python 3.9 or later, minimap2, samtools, bedtools and standard Unix utilities for assembly alignment and annotation coverage.
- BUSCO and a mammalian lineage dataset (`mammalia_odb12.2` by default) for the optional assembly completeness analysis.
- Matplotlib for optional regional plots (`python -m pip install -r requirements.txt`).

Record the installed software versions and reference/annotation checksums for each analysis. The code does not download inputs. Use consistent reference FASTA, FAI, annotation and BED coordinate systems. Paths in the examples are relative to the working directory.

## Inputs and setup

Prepare an assembly manifest with the first three columns `sample`, `hap`, `fasta` (tab-separated). Use `assembly_manifest.example.tsv` as a template, replace its synthetic identifiers and file paths, and save it locally as `assembly_manifest.tsv`. Haplotype labels must be 1 or 2. Sample identifiers must contain only letters, digits, periods, underscores and hyphens, beginning with a letter or digit. Run all example commands from the package directory.

The annotation analysis supports the T2T-CHM13 v2.0 RefSeq/Liftoff v5.2 GFF3 and GRCh38 GENCODE v49 GTF. Both are parsed on chr1–22, chrX and chrY, preserving annotation identifiers and biotype labels. Supply the corresponding FASTAs; the filenames below are illustrative.

```bash
export CHM13_REF_FASTA=inputs/references/CHM13.fa
export GRCh38_REF_FASTA=inputs/references/GRCh38.fa
export CHM13_ANNOTATION=inputs/annotations/chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz
export GRCh38_ANNOTATION=inputs/annotations/gencode.v49.annotation.gtf.gz
export OUT=results/annotation_coverage
export THREADS=16 MAPQ=10 SORT_THREADS=4 SORT_MEM=512M
bash run_annotation_coverage.sh assembly_manifest.tsv gene
python annotation_coverage.py aggregate --results "$OUT" --output "$OUT/comparison"
```

Use a new output directory when changing assemblies, references, annotations or alignment settings. `RESUME=1 bash run_annotation_coverage.sh assembly_manifest.tsv gene` skips completed records after checking identifiers and output row counts; it does not verify input content or alignment parameters. Use only with unchanged inputs and settings. `REFERENCES=CHM13` or `REFERENCES=GRCh38` limits a run to one reference. Aggregation reads all matching summary tables in the output directory, so do not mix cohorts in that directory.

### Assembly completeness

```bash
export LINEAGE=mammalia_odb12.2
bash run_annotation_coverage.sh assembly_manifest.tsv busco
```

BUSCO runs independently on each assembly, not on reconstructed graph paths. Supply an installed lineage path or a valid BUSCO lineage identifier.

### Optional graph-walk retention

Supply tab-separated W metadata for both references, without a header: `sample`, `hap`, `contig`, `start`, `end`. Coordinates are zero-based, half-open, and must refer to the assembly contig named in the input FASTA. Records are selected by sample/haplotype pairs in the manifest.

```bash
python annotation_coverage.py retention --manifest assembly_manifest.tsv \
  --chm13-w inputs/graphs/CHM13.W.metadata.tsv \
  --grch38-w inputs/graphs/GRCh38.W.metadata.tsv \
  --output "$OUT/retention_by_haplotype.tsv"
```

### Complex-region coverage

Prepare GIAB v3.6 stratification BED files under `inputs/giab/CHM13/` and `inputs/giab/GRCh38/`. For each reference, the expected compressed BED names are `{REF}_{SUFFIX}.bed.gz`, with suffixes:

| Category | Suffix |
|---|---|
| Segmental duplications | segdups |
| Tandem repeats | AllTandemRepeats |
| Satellites | satellites_slop5 |
| Low mappability | lowmappabilityall |
| All difficult regions | alldifficultregions |
| Not in all difficult regions | notinalldifficultregions |

Use the exact reference-specific GIAB files, renamed locally as required; no liftover is performed. Create FAI files if needed:

```bash
samtools faidx "$CHM13_REF_FASTA"
samtools faidx "$GRCh38_REF_FASTA"
python complex_region_coverage.py \
  --bed-root inputs/giab \
  --chm13-fai "${CHM13_REF_FASTA}.fai" \
  --grch38-fai "${GRCh38_REF_FASTA}.fai" \
  --outdir results/complex_regions
```

To add assembly-alignment coverage, append `--coverage-root "$OUT" --expected-haplotypes N` to the Python command, replacing `N` with the number of manifest data rows. Both references must have the same sample/haplotype sets and the specified number of covered BED files. `--allow-incomplete-coverage` is intended only for exploratory runs (matching sets are still required). An optional `--with-walks --chm13-gfa inputs/graphs/CHM13.gfa.gz --grch38-gfa inputs/graphs/GRCh38.gfa.gz` scans reference W records whose sample field is CHM13 or GRCh38. `--chrom-stats` accepts a chromosome-level graph statistics TSV with graph and chromosome columns. `--no-plots` disables plotting.

## Outputs

| Output | Interpretation |
|---|---|
| `annotation/` | Reference-specific gene and transcript BEDs, exon/CDS unions, annotation metadata and parsing QC |
| `genes/{REF}/` | Sorted/indexed BAMs, merged alignment BEDs, per-feature coverage, biotype summaries and haplotype summaries |
| `comparison/` | Aggregated gene/transcript and biotype summaries |
| `busco/` | Assembly-level BUSCO outputs |
| `retention_by_haplotype.tsv` | Contig and W-coordinate retention, with a separate issues table |
| `01_bed_input_qc.tsv`–`05_difficult_non_difficult_partition_qc.tsv` | Regional annotation QC, chromosome/reference totals, overlaps and partition diagnostics |
| `06_graph_reference_W_region_presence.tsv` and `06b_graph_reference_W_input_qc.tsv` | Optional reference W coordinate presence and scan QC |
| `07_graph_chromosome_context_NOT_region_specific.tsv` | Optional whole-chromosome graph context |
| `08_coverage_per_haplotype_region_coverage.tsv`–`10_coverage_input_qc.tsv` | Optional alignment-based regional coverage and summaries |
| `*.svg`, `*.png` | Regional plots, when enabled |

## Interpretation

Annotation coverage is the fraction of a reference feature covered by the union of primary and supplementary assembly alignment blocks. Alignments are generated with minimap2 `asm5`, excluding unmapped and secondary records and applying MAPQ ≥10 by default. `bedtools bamtobed -splitD` splits skipped and deleted reference segments; overlapping blocks are merged. Exon and CDS unions are computed independently for each gene across its transcripts. Missing exon/CDS annotations are reported as NA. The protein-coding CDS summary uses all annotated protein-coding genes as its denominator, including genes without annotated CDS (which cannot meet the recovery threshold). Summaries include coverage thresholds of 50%, 90% and 99% where applicable.

Reference-specific annotations differ in gene counts, copies, identifiers and biotypes. These metrics do not establish matched-gene recovery, sequence accuracy, functional integrity or graph-specific reconstruction. GIAB categories can overlap, so their totals must not be added as independent fractions. Regional differences between references are not matched-locus comparisons. GFA W spans indicate coordinate presence only; joined chromosome-level graph statistics do not describe regional graph topology.

## Validation and release scope

Run `python smoke_test.py` after installing matplotlib to test the Python analyses on synthetic inputs. The test covers GFF3/GTF parsing, exon merging, coverage summarization, aggregation, manifest-selected W retention, 24-chromosome GIAB interval analysis, optional GFA W scanning and plotting. Shell syntax and Python command-line interfaces were checked. Full genome alignment and BUSCO execution were not tested in the release environment. The manuscript figure-generation workflow and external chromosome-statistics generation are not included in the supplied source archive and are not provided here.

Generated outputs and runtime logs can contain input identifiers and paths. Review them separately before publication; only the code, documentation and synthetic manifest are intended for distribution.
