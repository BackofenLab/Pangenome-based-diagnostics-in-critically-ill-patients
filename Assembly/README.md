
# Assembly and pangenome analysis

This directory contains the computational workflows used for pangenome graph construction, graph quality assessment, genome assembly completeness evaluation, and genomic characterization of haplotype-resolved assemblies generated from critically ill paediatric patients.

The analyses support the comparative evaluation of GRCh38 and T2T-CHM13 reference genomes.

## Directory structure

| Directory | Description |
| --- | --- |
| [pangenome_construction](pangenome_construction/) | Reference-based pangenome graph construction using Minigraph-Cactus and haplotype-resolved genome assemblies. |
| [Pangenome_QC](Pangenome_QC/) | Pangenome graph quality control, structural validation, and summary statistics. |
| [BUSCO_and_genomic_annotations](BUSCO_and_genomic_annotations/) | BUSCO-based assembly completeness assessment, reference-coordinate genomic annotation, and coverage assessment of complex genomic regions. |

## Recommended execution order

1. [pangenome_construction](pangenome_construction/)
2. [Pangenome_QC](Pangenome_QC/)
3. [BUSCO_and_genomic_annotations](BUSCO_and_genomic_annotations/)

This order reflects the recommended organization of the analyses rather than a strictly sequential pipeline. Assembly completeness assessment and genomic annotation can be performed independently of pangenome graph construction, provided that the required inputs are available.

## Input requirements

Depending on the analysis, the workflows require:

- Haplotype-resolved genome assemblies in FASTA format.
- GRCh38 and T2T-CHM13 reference genomes.
- Sample and haplotype identifiers.
- Pangenome graphs generated using Minigraph-Cactus.
- Appropriate BUSCO lineage datasets.
- Reference-specific genomic annotation resources.

## Software and execution

The workflows are implemented primarily in Bash and Python and use established genome analysis tools, including Minigraph-Cactus and BUSCO.

Refer to the README files within each subdirectory for software dependencies, input formats, configuration parameters, and execution instructions, where available.

## Data availability

Individual-level genome assemblies and sequencing data are not distributed with this repository.
