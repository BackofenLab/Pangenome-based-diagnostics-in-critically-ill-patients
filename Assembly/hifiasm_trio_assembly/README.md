# Trio-based haplotype-resolved assembly using hifiasm

This workflow generates parentally phased genome assemblies from proband Oxford Nanopore long reads and parental Illumina short-read sequencing data. Parental k-mer databases are generated using Yak and supplied to hifiasm in trio mode.

## Requirements

- Linux, Bash, GNU coreutils, and gzip
- SAMtools for parental CRAM decoding and FASTQ conversion
- Yak for parental k-mer counting
- hifiasm with support for ONT sequencing and trio phasing
- SLURM (optional, for HPC execution)
- Proband ONT reads in FASTQ or FASTQ.gz format
- Paternal and maternal CRAM files
- The exact reference FASTA used to encode parental CRAMs, with a FASTA index

Use the software versions recorded in the original analysis. Activate the required software environment before executing the scripts. The CRAM reference is used only for decoding parental sequencing reads; the assembly itself is de novo.

## Execution

The workflow performs the following steps:

1. Convert paternal CRAM to FASTQ and construct the paternal Yak k-mer database.
2. Convert maternal CRAM to FASTQ and construct the maternal Yak k-mer database.
3. Assemble the proband ONT reads with hifiasm using both parental k-mer databases.

Index the CRAM reference if needed:

```bash
samtools faidx data/references/GRCh38.fa
```

Run from this directory:

```bash
bash run_trio_hifiasm.sh \
    SAMPLE_001 \
    data/proband.fastq.gz \
    data/father.cram \
    data/mother.cram \
    data/references/GRCh38.fa \
    results \
    32
```

For HPC execution, the equivalent SLURM submission is:

```bash
sbatch run_trio_hifiasm.slurm \
    SAMPLE_001 \
    data/proband.fastq.gz \
    data/father.cram \
    data/mother.cram \
    data/references/GRCh38.fa \
    results
```

The example paths are placeholders. The default SLURM resources are 32 CPUs, 400 GB memory, and 48 hours; adjust these to match local resources. If submitting outside this directory, set HIFIASM_RUNNER to the path of run_trio_hifiasm.sh. The workflow refuses to overwrite an existing sample output directory.

## Core parameters

| Tool | Parameters |
| --- | --- |
| Yak | `count -k31 -b37 -tTHREADS` |
| hifiasm | `--ont -o PREFIX -t THREADS -1 paternal.yak -2 maternal.yak` |

The parental CRAM conversion uses the supplied reference, read-name collation, and export of primary reads (excluding secondary and supplementary alignments). Both mates are written to a single FASTQ per parent for k-mer counting.

## Outputs

Results are written under `results/SAMPLE_001/`:

| File or directory | Description |
| --- | --- |
| parental/*.fq.gz | Parental short reads |
| parental/*.yak | Parental k-mer databases |
| assembly/SAMPLE_001.asm.dip.hap1.p_ctg.gfa | Haplotype 1 primary contigs |
| assembly/SAMPLE_001.asm.dip.hap2.p_ctg.gfa | Haplotype 2 primary contigs |
| assembly/ | Other native hifiasm output files |
| run_parameters.tsv | Runtime inputs and parameters |
| logs/ | Software information and execution logs |
| DONE | Completion marker after both haplotype GFA files exist |

The parental assignment follows the supplied -1 (father) and -2 (mother) order. Confirm the assignment with the appropriate downstream phasing assessment before biological interpretation.

For workflows requiring FASTA rather than GFA, convert the sequence-containing primary contig graphs with gfatools, for example:

```bash
gfatools gfa2fa results/SAMPLE_001/assembly/SAMPLE_001.asm.dip.hap1.p_ctg.gfa > SAMPLE_001.hap1.fa
gfatools gfa2fa results/SAMPLE_001/assembly/SAMPLE_001.asm.dip.hap2.p_ctg.gfa > SAMPLE_001.hap2.fa
```

## Validation

Run `python3 -m unittest -v test_workflow` with Python 3.9 or later. Tests use synthetic inputs and mock executables to verify orchestration and argument passing. They do not measure assembly accuracy or run real hifiasm.

## Data availability

Individual-level sequencing data, genome assemblies and parental k-mer databases are not distributed with this repository. Runtime manifests and logs may contain local paths and sample identifiers and should not be committed to a public repository.
