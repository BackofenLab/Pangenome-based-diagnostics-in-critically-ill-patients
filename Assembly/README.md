
# Assembly and pangenome analysis

This directory contains the computational workflows used for trio-based haplotype-resolved genome assembly, read-based assembly quality assessment, pangenome graph construction, graph quality control, assembly completeness evaluation, and genomic characterization of assemblies generated from critically ill paediatric patients.

The analyses support the comparative evaluation of GRCh38 and T2T-CHM13 reference genomes.

## Directory structure

| Directory | Description |
| --- | --- |
| [hifiasm_trio_assembly](hifiasm_trio_assembly/) | Trio-based haplotype-resolved genome assembly using proband Oxford Nanopore long reads, parental Illumina short reads, Yak k-mer databases, and hifiasm. |
| [flagger_assembly_QC](flagger_assembly_QC/) | Read-based quality assessment of haplotype-resolved assemblies using Flagger, including classification of correctly assembled, collapsed, duplicated, and erroneous genomic regions. |
| [pangenome_construction](pangenome_construction/) | Reference-based pangenome graph construction using Minigraph-Cactus and haplotype-resolved genome assemblies. |
| [Pangenome_QC](Pangenome_QC/) | Pangenome graph quality control, structural validation, and summary statistics. |
| [BUSCO_and_genomic_annotations](BUSCO_and_genomic_annotations/) | BUSCO-based assembly completeness assessment, reference-coordinate genomic annotation, and coverage assessment of complex genomic regions. |

## Recommended execution order

1. [hifiasm_trio_assembly](hifiasm_trio_assembly/)
2. [flagger_assembly_QC](flagger_assembly_QC/)
3. [pangenome_construction](pangenome_construction/)
4. [Pangenome_QC](Pangenome_QC/)
5. [BUSCO_and_genomic_annotations](BUSCO_and_genomic_annotations/)

This order reflects the recommended organization of the analyses rather than a strictly sequential pipeline. Following the generation of haplotype-resolved genome assemblies, read-based assembly quality assessment, assembly completeness evaluation, genomic annotation, and pangenome graph construction can be performed independently, provided that their respective input requirements are satisfied.

## Input requirements

Depending on the analysis, the workflows require:

- Proband Oxford Nanopore long-read sequencing data.
- Paternal and maternal Illumina short-read sequencing data.
- Reference FASTA files for parental CRAM decoding.
- Parental Yak k-mer databases generated during trio-based assembly.
- Haplotype-resolved genome assemblies in FASTA or GFA format.
- GRCh38 and T2T-CHM13 reference genomes.
- Sample and haplotype identifiers.
- Pangenome graphs generated using Minigraph-Cactus.
- Flagger model parameter files appropriate for the sequencing technology.
- Appropriate BUSCO lineage datasets.
- Reference-specific genomic annotation resources.

## Software and execution

The workflows are implemented primarily in Bash and Python and use established genome analysis tools, including:

- hifiasm
- Yak
- Minigraph-Cactus
- Flagger
- BUSCO
- Minimap2
- SAMtools
- gfatools

Refer to the README files within each subdirectory for software dependencies, input formats, configuration parameters, and detailed execution instructions, where available.

## Data availability

Individual-level clinical data, sequencing reads, genome assemblies, and parental k-mer databases are not distributed with this repository.
