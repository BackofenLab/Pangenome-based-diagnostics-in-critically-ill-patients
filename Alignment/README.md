# ONT read concatenation and reference alignment

Portable scripts for combining unaligned, quality-filtered Oxford Nanopore BAM files by sample and independently aligning them to GRCh38 and T2T-CHM13. Input sample identifiers, data locations and reference paths are provided at runtime.

## Requirements

- Bash 4.3 or later and GNU coreutils, findutils and awk
- Python 3 (standard library only)
- SAMtools with `cat`, `view --no-PG`, `quickcheck -u`, `sort` and `index`
- Dorado with the minimap2 `lr:hq` preset and `-Y` option available through `--mm2-opts`
- Modkit with `modbam check-tags --head --mapped-only` (optional if the check is disabled)
- Reference FASTA files for the exact GRCh38 and T2T-CHM13 releases used

The historical software versions were not provided. The scripts record installed tool versions at execution; these logs should not be substituted for versions used in an earlier analysis.

## 1. Prepare the input manifest

Copy `samples.example.tsv` to `samples.tsv` and replace the example identifiers and directory paths. The file is tab-delimited, with columns `sample_id` and `bam_directory`. List one directory per row; repeat sample IDs for independent sequencing runs. Paths are interpreted relative to the working directory (or may be supplied by the operator as absolute paths). Each directory is searched non-recursively for BAM files. Use distinct directories containing only the intended quality-filtered, unaligned input BAMs; overlapping or copied reads are not deduplicated.

## 2. Concatenate BAM files

```bash
bash combine_bams.sh samples.tsv combined_bams
```

To process a single sample:

```bash
bash combine_bams.sh samples.tsv combined_bams SAMPLE_001
```

For each sample, input BAMs are listed in version-sorted order, checked for basic file integrity, and concatenated with `samtools cat`. The supplied header helper combines compatible read-group and program records across inputs; conflicting identifiers or incompatible sequence dictionaries are rejected rather than silently discarded. It does not modify read records. The combined BAM, header, input list and execution log are retained.

## 3. Align to both reference genomes

Run independently with the appropriate reference FASTA and distinct output directory:

```bash
bash align_ont_bams.sh combined_bams references/GRCh38.fa GRCh38 alignments/GRCh38
bash align_ont_bams.sh combined_bams references/T2T-CHM13.fa CHM13 alignments/CHM13
```

The alignment uses `dorado aligner` with `--mm2-opts '-x lr:hq -Y'`, followed by coordinate sorting, indexing and SAMtools integrity checks. Modified-base annotations are carried through the alignment workflow. Modkit checks up to the first 10,000 mapped alignment records in each sorted BAM; this is a limited integrity check, not random sampling or exhaustive validation. Modkit warnings are reported separately and do not invalidate otherwise successful alignments.

The supplied historical script documents these options for GRCh38; using the same options for CHM13 in this portable workflow assumes those were the intended settings. Verify this against the historical CHM13 alignment commands before attributing these settings to the completed study.

## Resource settings

Defaults match the supplied scripts. Set environment variables before invoking the relevant command to override them.

| Variable | Concatenation | Alignment |
|---|---:|---:|
| `MAX_JOBS` | 4 | 3 |
| `DORADO_THREADS` | — | 20 |
| `SORT_THREADS` | — | 20 |
| `SORT_MEM_PER_THREAD` | — | 2G |
| `MODKIT_THREADS` | — | 8 |
| `MODKIT_CHECK_READS` | — | 10000 |
| `RUN_MODKIT_CHECK` | — | 1 |
| `KEEP_UNSORTED` | — | 0 |

Example: `MAX_JOBS=2 DORADO_THREADS=12 SORT_THREADS=12 bash align_ont_bams.sh combined_bams references/GRCh38.fa GRCh38 alignments/GRCh38`

Each invocation recomputes selected samples rather than automatically reusing intermediate or final files. Use distinct output directories for different references or analysis versions. Do not run multiple jobs targeting the same output directory concurrently. Treat a nonzero exit status or missing completion marker as an unsuccessful run, even if an earlier output file remains on disk.

## Outputs and provenance

- `combined_bams/<sample_id>/<sample_id>_combined.bam`
- `combined_bams/<sample_id>/bam_list.txt`, `combined_header.sam`, `concatenation.log`
- `alignments/<reference>/<sample_id>/<sample_id>.<reference>.aligned.sorted.bam` and `.bai`
- Per-sample alignment, sorting, indexing and modified-base check logs
- Reference-specific `software_versions.txt`, `run_parameters.tsv` and `alignment_summary.tsv`

Record the input releases, reference versions, checksums and basecalling configuration separately. BAM integrity checks assess header/EOF consistency, not all read records. The workflow does not perform basecalling, methylation calling, or variant calling.

## Differences from the supplied scripts

- Runtime configuration replaces hard-coded locations and cohort identifiers.
- `samtools quickcheck -u` is used for unaligned BAMs, which need not have reference targets in their headers.
- A combined header explicitly preserves compatible read-group and program definitions from multiple runs. Original `samtools cat` behavior may have used only the first input header, depending on tool version. This header improvement can alter metadata relative to the historical BAMs. Conflicting header definitions require review before concatenation.
- Temporary outputs are checked before publication; job failures are propagated and software versions and parameters are logged.
- Automatic reuse of existing alignment intermediates is removed to avoid accidentally reusing files generated against a different reference or configuration.

These are cleaned, portable versions of the supplied workflow, not byte-for-byte copies of the historical scripts. Alignment settings are unchanged. Historical runs must be documented according to the software and commands actually used.
