
# Pangenome-based diagnostics in critically ill patients

This repository contains the computational workflows used to investigate the added value of pangenome-based genomic analysis in critically ill, undiagnosed paediatric patients. The workflows compare the GRCh38 and telomere-to-telomere (T2T-CHM13) reference genomes using Oxford Nanopore long-read sequencing, haplotype-resolved assemblies, pangenome graphs, structural variants (SVs), and Human Phenotype Ontology (HPO) annotations.

## Repository structure

| Directory | Description |
| --- | --- |
| [Alignment](Alignment/) | ONT read concatenation and alignment to GRCh38 and T2T-CHM13. |
| [Assembly](Assembly/) | Minigraph-Cactus pangenome construction, graph quality control, BUSCO completeness, reference-coordinate annotation, and complex-region coverage assessment. |
| [Contig_chromosome_painting](Contig_chromosome_painting/) | Haplotype-resolved chromosome painting and comparative reference coverage. |
| [Variant_calling](Variant_calling/) | Sniffles2 cohort-level SV calling and comparison of Sniffles2, SWave, and Human Pangenome Reference Consortium (HPRC) SV catalogues. |
| [HPO_analysis](HPO_analysis/) | Read-based SV validation, HPO mapping, phenotype-based patient clustering, integrated SV–HPO analysis, and visualization. |
| [ROH_analysis](ROH_analysis/) | Assembly-derived ROH detection using dipcall, autozygosity estimation, cross-reference concordance, chromosome painting, disease-gene representation, and permutation-based enrichment analysis. |
| [Alphagenome](Alphagenome/) | Bash script for generating input files for AlphaGenome analysis. Access to the AlphaGenome API is required for prediction. |

## Recommended workflow execution order

The repository is organized into modular workflows. To reproduce the complete analysis, the modules should be executed in the following recommended order.

| Step | Directory | Purpose | Prerequisites |
| --- | --- | --- | --- |
| 1 | [Alignment](Alignment/) | Prepare and align ONT sequencing reads against GRCh38 and T2T-CHM13. | Raw ONT sequencing reads and reference genomes. |
| 2 | [Assembly](Assembly/) | Construct pangenome graphs and perform assembly and graph quality assessment. | Haplotype-resolved genome assemblies and reference genomes. |
| 3 | [Contig_chromosome_painting](Contig_chromosome_painting/) | Assign assembled contigs to chromosomes and compare reference coverage. | Haplotype-resolved genome assemblies. |
| 4 | [Variant_calling](Variant_calling/) | Perform SV calling and compare read-based and assembly-based SV catalogues with HPRC. | Read alignments, assembly-derived SV inputs, and HPRC resources, as applicable. |
| 5 | [HPO_analysis](HPO_analysis/) | Integrate structural variant information with patient phenotypes and perform read-based validation. | SV callsets, read alignments, and patient HPO annotations. |
| 6 | [ROH_analysis](ROH_analysis/) | Detect runs of homozygosity, estimate autozygosity, and assess disease-gene representation. | Haplotype-resolved assemblies, reference genomes, and disease-gene annotation resources. |
| 7 | [Alphagenome](Alphagenome/) | Generate input files for AlphaGenome analysis of selected variants. | Candidate variants and access to the AlphaGenome API for prediction. |

### Workflow dependencies

The order above describes the recommended sequence for reproducing the complete study. However, several modules can be executed independently or in parallel once their required inputs are available.

- Alignment should be completed before read-based SV calling.
- Assembly-derived analyses require haplotype-resolved genome assemblies.
- Contig chromosome painting and ROH analysis can be performed independently once the assemblies are available.
- Read-based and assembly-based SV calling can be performed in parallel.
- Integrated SV–HPO analysis requires the relevant SV callsets, read alignments, and phenotype annotations.
- AlphaGenome analysis can be performed once the variants of interest have been identified.

## Getting started

The workflows are modular and are implemented primarily in Python and Bash. Each module provides scripts and, where available, installation instructions, configuration templates, and example inputs.

Consult the README files within the respective directories for software dependencies, input requirements, configuration parameters, and detailed execution instructions.

Reference genomes, annotation databases, sequencing data, and intermediate files must be supplied separately.

## Data availability

Individual-level clinical and genomic data are not distributed with this code repository.
