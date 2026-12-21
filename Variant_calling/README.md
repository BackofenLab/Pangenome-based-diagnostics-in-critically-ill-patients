
# Structural variant calling and comparison

This directory contains the computational workflows used for read-based and assembly-based structural variant (SV) discovery and comparative analysis across GRCh38 and T2T-CHM13 reference genomes.

Structural variants were identified using Sniffles2 and SWave and compared with structural variant catalogues from the Human Pangenome Reference Consortium (HPRC).

## Directory structure

| Directory | Description |
| --- | --- |
| [sniffle](sniffle/) | Read-based structural variant discovery and cohort-level joint calling using Sniffles2. |
| [swave](swave/) | Assembly-based structural variant discovery and genotyping using SWave and Minigraph pangenome graphs. |
| [three_way_comparison](three_way_comparison/) | Comparison of Sniffles2, SWave, and HPRC structural variant catalogues, including concordance assessment and identification of HPRC-negative structural variants. |

## Recommended execution order

1. [sniffle](sniffle/)
2. [swave](swave/)
3. [three_way_comparison](three_way_comparison/)

Sniffles2 and SWave are independent variant-calling workflows and can be executed in parallel. The three-way comparison should be performed once the corresponding SV callsets and HPRC variant catalogues are available.

## Input requirements

- Long-read alignments against GRCh38 and T2T-CHM13.
- Haplotype-resolved genome assemblies.
- Reference genome FASTA files.
- Reference-matched HPRC structural variant catalogues.

## Execution

Refer to the README files within each subdirectory for software dependencies, input requirements, configuration parameters, and detailed execution instructions.

## Data availability

Individual-level sequencing data, genome assemblies, and structural variant callsets are not distributed with this repository.
