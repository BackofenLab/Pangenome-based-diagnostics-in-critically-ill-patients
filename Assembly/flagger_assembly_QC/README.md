# Read-based assembly quality assessment using Flagger

This module assesses haplotype-resolved assemblies using Oxford Nanopore sequencing reads and HMM-Flagger v1.2.0. The execution workflow maps proband reads to the combined diploid assembly and reports predicted assembly states in native assembly coordinates. It does not align assemblies to GRCh38 or T2T-CHM13.

## Requirements

- Linux, Bash 4+, GNU coreutils, and Python 3.9+
- Singularity and the Flagger v1.2.0 SIF image containing bam2cov and hmm_flagger
- The matching ONT R10 model parameter file (alpha_ont_r10.tsv)
- gfatools, minimap2, and samtools
- SLURM for array submission (optional for a single local task)
- Two sequence-containing haplotype GFAs and original ONT FASTQ files per sample

Obtain the Flagger image and parameter file from the original software distribution and use the software revisions appropriate to the analysis being reproduced. Neither software binaries nor model files are redistributed here.

## Recommended execution order

### 1. Prepare the task manifest

Provide a tab-separated file with this header and one row per sample:

```tsv
sample_id	hap1_gfa	hap2_gfa	read_paths
SAMPLE_001	assemblies/SAMPLE_001/sample.asm.dip.hap1.p_ctg.gfa	assemblies/SAMPLE_001/sample.asm.dip.hap2.p_ctg.gfa	reads/SAMPLE_001.fastq.gz
```

See `tasks.example.tsv`. Relative input paths are interpreted relative to the manifest. Multiple read files may be comma-separated. Use unique sample identifiers containing letters, digits, underscores, hyphens or periods (starting with a letter or digit). Haplotype contig identifiers must be unique across both input assemblies. The runner retains the original assembly contig names and coordinates.

Alternatively, build the task manifest from hifiasm trio output directories and a reads manifest (see `reads.example.tsv`):

```bash
bash build_trio_flagger_tasks.sh assemblies reads.tsv tasks.tsv
```

The helper scans one subdirectory per sample, requires one `*.asm.dip.hap1.p_ctg.gfa` and one `*.asm.dip.hap2.p_ctg.gfa`, and reports excluded samples in `tasks.issues.tsv`. Review that report and the cohort count before proceeding. Its generated paths are locally resolved at runtime; no fixed machine paths are included in the repository.

### 2. Run Flagger

Activate the software environment before submitting. Provide the task manifest, container, ONT R10 parameter file, and results directory:

```bash
N=$(awk 'END {print NR-1}' tasks.tsv)
sbatch --array=1-${N}%2 run_trio_flagger_array.sbatch \
    tasks.tsv containers/flagger_v1.2.0.sif config/alpha_ont_r10.tsv results
```

Adjust the SLURM partition, memory, wall time, concurrency and CPU allocation to the execution environment. The original defaults are retained: 60 mapping/Flagger threads, 16 sorting threads, 100 GB requested memory, and a 72-hour time limit. Mapping and sorting run concurrently; allocate sufficient CPU and memory on the node or reduce SORT_THREADS as appropriate. For a single local task, use:

```bash
SLURM_ARRAY_TASK_ID=1 SLURM_CPUS_PER_TASK=16 SORT_THREADS=4 \
    bash run_trio_flagger_array.sbatch tasks.tsv \
    containers/flagger_v1.2.0.sif config/alpha_ont_r10.tsv results
```

The runner converts GFAs to FASTA, concatenates the two phased assemblies, maps reads using minimap2 (map-ont), sorts and indexes alignments, generates coverage with bam2cov, and executes HMM-Flagger with the supplied alpha model, `--labelNames Err,Dup,Hap,Col` and `--windowLen 8000`. When both corresponding hifiasm lowQ BEDs exist, they are included in annotation; otherwise only the whole-genome baseline is used.

The combined final prediction BED is split into original haplotype contigs (the historical output suffixes paternal/maternal refer to hap1/hap2; confirm the parental assignment of input GFAs before interpreting these names).

The optional conservative assembly-self-homology filtering is disabled by default. To enable it, set RUN_CONSERVATIVE=1 and FLAGGER_FILTER_SCRIPT to the installed filter script path inside the container. This optional analysis does not replace the primary prediction.

Re-running the same task may reuse validated intermediate outputs. The runner records a signature derived from input file paths, sizes, modification times, and selected parameters; this is not a content checksum. Use a new results directory if tools, inputs or analysis settings change. FORCE=1 permits deletion of existing derived outputs when the recorded signature changes.

### 3. Summarize assembly quality

```bash
bash run_flagger_summary_pipeline.sh results summary trio
```

For earlier runs in which each haplotype was processed separately and results were stored as SAMPLE_001_hap1, SAMPLE_001_hap2, use the separate layout:

```bash
python summarize_flagger_results.py --root legacy_results --outdir summary_legacy --layout per-haplotype
```

For strict validation, add `--strict` to the Python command. The primary percentages are calculated against the full length of the respective haplotype assembly, not against the classified span. Assembly intervals are checked for invalid coordinates, unknown states, overlaps and incomplete classification. Review missing inputs, sample completeness, and validation flags before reporting statistics. Global QC flags are heuristic summaries, not clinical or universal quality standards.

## Outputs

| File | Description |
| --- | --- |
| results/SAMPLE_ID/mapping/*.bam | ONT read-to-assembly alignment |
| results/SAMPLE_ID/coverage_file.cov.gz | Coverage input for HMM-Flagger |
| results/SAMPLE_ID/hmm_flagger_outputs/final_flagger_prediction.bed | Combined assembly-state predictions |
| results/SAMPLE_ID/hmm_flagger_outputs/final_flagger_prediction.paternal.bed | Hap1 predictions |
| results/SAMPLE_ID/hmm_flagger_outputs/final_flagger_prediction.maternal.bed | Hap2 predictions |
| results/SAMPLE_ID/provenance.tsv | Run inputs and software information |
| summary/flagger_assembly_qc_summary.tsv | Per-haplotype base-level QC |
| summary/flagger_state_summary_long.tsv | State-specific counts and percentages |
| summary/flagger_validation_issues.tsv | Validation issues |
| summary/flagger_sample_completeness.tsv | Haplotype-pair completeness |

Hap indicates an assembly interval classified as haploid coverage; Col, Dup and Err indicate collapsed, duplicated and erroneous states, respectively. Unknown and unclassified intervals are tracked separately.

## Validation

```bash
python3 -m unittest -v test_workflow
```

Synthetic tests verify task creation, both summary layouts, percentage calculations, input validation and shell syntax. They do not execute Flagger or validate biological accuracy.

## Data availability

No individual-level reads, assemblies, patient identifiers, model files or results are included. Generated manifests and logs may contain local paths and sample identifiers and should not be committed to a public repository.
