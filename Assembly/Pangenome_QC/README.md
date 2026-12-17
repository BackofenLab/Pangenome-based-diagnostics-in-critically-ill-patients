# Quality control of reference-anchored pangenome graphs

This workflow compares T2T-CHM13- and GRCh38-anchored Minigraph-Cactus pangenomes constructed from the same 22 individuals and 44 phased haplotype assemblies. The analysis is restricted to the 24 primary nuclear chromosomes (chr1–22, chrX and chrY). It quantifies graph sequence content, topology, cohort membership, represented haplotype span, chromosome-level graph expansion and reference-relative coverage.

## Requirements

- Linux, Bash, GNU coreutils, awk, gzip and standard command-line utilities.
- `vg` and `samtools` for primary-chromosome graph extraction and chromosome-level statistics.
- Python 3.9 or later, NumPy, pandas and Matplotlib.
- ODGI and minimap2 for the optional graph-path extraction and alignment stage.

Install the Python dependencies in an activated analysis environment:

```bash
python3 -m pip install -r requirements.txt
```

The input graphs must contain explicit segment sequences and GFA 1.1 W records. The workflow expects reference sample names `CHM13` and `GRCh38`, cohort sample names beginning with `RWGS-`, and haplotype labels `1` and `2`. Reference FASTAs must contain the corresponding primary chromosomes under `chr1`–`chr22`, `chrX` and `chrY` identifiers for the core chromosome comparison. FASTA indices are generated or refreshed with `samtools faidx` as needed; the FASTA directory must permit index creation. Human-scale graphs require substantial RAM, disk space and runtime. Use a separate output directory for each run.

## Input configuration

Copy the configuration template and set the input paths:

```bash
cp config.example.sh config.sh
```

| Variable | Description |
|---|---|
| `CHM13_GBZ`, `GRCH38_GBZ` | Full Minigraph-Cactus GBZ outputs |
| `CHM13_REF`, `GRCH38_REF` | Matching native reference FASTAs |
| `RESULTS` | Fresh output directory |
| `CHM13_EXISTING_GFA`, `GRCH38_EXISTING_GFA` | Optional existing primary normalized GFA.gz files, both or neither |
| `CHM13_OG`, `GRCH38_OG` | Optional ODGI graphs containing cohort paths |
| `CHM13_PAF`, `GRCH38_PAF` | Optional existing alignments with CIGAR tags |
| `CHM13_PATH_MAP`, `GRCH38_PATH_MAP` | Query-to-sample/haplotype TSVs corresponding exactly to the PAFs |
| `THREADS`, `ODGI_THREADS` | Alignment and graph-path extraction resources |
| `MIN_MAPQ`, `MIN_ALN_BP`, `DENOMINATOR` | Shared completeness filters and denominator |
| `NA_ROWS` | Optional TSV identifying non-applicable chromosome–haplotype combinations |

Use absolute paths. Existing GFAs and ODGI graphs must derive from the same GBZs specified in the configuration. Existing PAFs must originate from the corresponding graph and reference with compatible mapping settings. Exact sequence-length accounting checks do not establish complete graph identity. Provide matching provenance and checksums for reused inputs.

## Execution

### Core graph QC

```bash
bash run_qc.sh config.sh core
```

Primary chromosome extraction is skipped if both existing GFAs are supplied. Chromosome components are extracted again for independent chromosome-resolved statistics. A nonzero exit status indicates an incomplete analysis; a fresh results directory is required to repeat the core run.

### Reference-relative chromosome completeness

Provide both ODGI graphs or matching PAF/path-map inputs (one input mode per reference) in `config.sh`. ODGI graphs must preserve the sample and haplotype path identities. For ODGI versions that do not support GFA W records directly, convert W records to P records with a compatible `vg convert -W` implementation before ODGI graph construction; verify the resulting path names with `odgi paths -i graph.og -L`.

```bash
bash run_qc.sh config.sh completeness
```

Alternatively, `bash run_qc.sh config.sh all` executes core and completeness consecutively. Completeness defaults are `asm20`, CIGAR-bearing PAF, secondary alignments disabled, a 4G minimap2 index batch, MAPQ ≥5, alignment block length ≥1,000 bp, and full reference chromosome length as denominator. The optional `nonN` denominator excludes reference N positions from both numerator and denominator. Use the same definition for both references.

The optional `NA_ROWS` file has the header `sample_id`, `chromosome`, `haplotype` (tab-separated); the haplotype can be `1`, `2`, `hap1`, `hap2`, or `both`. Supply a curated list of non-applicable chromosome–haplotype combinations rather than inferring them from zero coverage. Missing graph haplotypes, explicitly non-applicable entries and measured zeros are distinct.

### Additional per-sample QC

```bash
bash run_qc.sh config.sh sample-qc
```

This optional metadata-based module requires unique sample/haplotype/source-contig keys. If W records are split across multiple intervals of the same source contig, use the nonredundant stage-04 tables instead; do not remove or collapse records arbitrarily. Optional unique visited-node statistics are available through `python3 scripts/06_per_sample_qc.py --help` and require both GFAs and adequate scratch storage.

## Workflow and outputs

| Stage | Script | Output directory |
|---|---|---|
| 01 | `01_primary_graphs.sh` | `01_primary/`: primary GFA.gz, extraction QC, checksums |
| 02 | `02_cohort_check.sh` | `02_cohort/`: cohort W metadata, membership lists and validation |
| 03 | `03_graph_stats.py` | `03_graph_stats/`: whole-graph metric/value tables |
| 04 | `04_walk_coverage.py` | `04_walk_coverage/`: contig and haplotype unioned spans, paired comparison, QC |
| 05 | `05_chromosome_comparison.sh` | `05_chromosomes/`: chromosome metrics and sequence accounting |
| 06 | `06_per_sample_qc.py` | `06_per_sample/`: optional metadata and visited-node QC |
| 07 | `07_chromosome_completeness.py` | `07_completeness/`: chromosome coverage and alignment intermediates |
| 08 | `08_summary_plots.py` | `08_summary/`: consolidated TSV, PNG and editable-text SVG figures |

Execution logs and software version reports are stored in the results directory. `CORE_COMPLETE` and `COMPLETENESS_COMPLETE` indicate successful completion of the corresponding workflow modes. Sample-level outputs and logs may contain study identifiers or local paths and should be handled in accordance with the applicable data access conditions.

## Metric definitions

| Metric | Definition |
|---|---|
| Graph sequence size | Sum of explicit segment sequence lengths |
| ACGT sequence size | Sum of A, C, G and T bases in graph segments |
| Raw W span | Sum of valid W-record end-minus-start coordinates, including reference walks unless restricted to the cohort |
| Represented source span | Union of overlapping and adjacent W intervals per sample, haplotype and source contig |
| Graph expansion | Graph ACGT bp divided by native reference non-N bp |
| Graph compactness | Cohort represented source span within a chromosome component divided by its graph ACGT bp |
| Reference-relative completeness | Union of reference bases covered by CIGAR M, = or X operations divided by the specified reference denominator |

Graph-node N50 and W-span N50 are not assembly-contig N50. Represented source span is not original assembly completeness or unique biological sequence. Chromosome-component represented spans need not sum to the genome-wide nonredundant union if source intervals occur in multiple components. Reference-relative completeness describes graph-embedded haplotype paths, not sequences absent from the graph. The core workflow excludes independent assembly QC, sequence novelty, divergent-region analysis, gene recovery and structural variant annotation.

## Validation

Run the synthetic smoke test from the package directory:

```bash
python3 tests/test_qc.py
```

The test uses synthetic GFA records and CIGAR strings to check cohort equivalence, graph sequence accounting, interval unions, invalid-coordinate rejection and CIGAR-aware coverage. It does not require the cohort data or human-scale GBZ/ODGI files. To reproduce the study results, execute the workflow using the study inputs and matching software releases, compare the emitted metrics against the reported tables, and retain the input checksums, configuration and software version reports. The methodological definitions are given in `METHODS.md`.
