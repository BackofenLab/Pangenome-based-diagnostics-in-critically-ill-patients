# Pangenome-based diagnostics in critically ill patients

This repository contains the computational workflows used to investigate the added value of pangenome-based genomic analysis in critically ill, undiagnosed paediatric patients. The workflows compare the GRCh38 and telomere-to-telomere (T2T-CHM13) reference genomes using Oxford Nanopore long-read sequencing, haplotype-resolved assemblies, pangenome graphs, structural variants (SVs), and Human Phenotype Ontology (HPO) annotations.

## Repository structure

| Directory | Description |
| --- | --- |
| [Alignment](Alignment/) | ONT read concatenation and alignment to GRCh38 and T2T-CHM13. |
| [Assembly](Assembly/) | Minigraph-Cactus pangenome construction, graph quality control, BUSCO completeness, and reference-coordinate annotation and complex-region coverage. |
| [Contig_chromosome_painting](Contig_chromosome_painting/) | Haplotype-resolved chromosome painting and comparative reference coverage. |
| [Variant_calling](Variant_calling/) | Sniffles2 cohort-level SV calling and comparison of Sniffles2, SWave and Human Pangenome Reference Consortium (HPRC) SV catalogues. |
| [HPO_analysis](HPO_analysis/) | Read-based SV validation, HPO mapping, phenotype-based patient clustering, integrated SV–HPO analysis, and visualization. |
| [ROH_analysis](ROH_analysis/) | Assembly-derived ROH detection using dipcall, autozygosity estimation, cross-reference concordance, chromosome painting, disease-gene representation, and permutation-based enrichment analysis. |
| [Alphagenome](Alphagenome/) | bash script used to create the Alphagenome analysis files. Requires API input |

## Getting started

The workflows are modular and are implemented primarily in Python and Bash. Each module provides scripts and, where available, installation instructions, configuration templates, and example inputs.

Consult the README files within the respective directories for software dependencies, input requirements, and execution instructions. Reference genomes, annotation databases, sequencing data, and intermediate files must be supplied separately.

## Data availability

Individual-level clinical and genomic data are not distributed with this code repository.

