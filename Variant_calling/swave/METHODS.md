# Graph-based structural variant analysis

For Minigraph-based SV analysis, reference-anchored pangenome graphs are constructed from phased genome assemblies using Minigraph (`-cxggs`), with the corresponding reference FASTA provided first, followed by the haplotype assemblies. Graph-node sequences are extracted using gfatools (`gfa2fa`). Where generated explicitly, sample and reference graph-bubble mappings are obtained using Minigraph (`-xasm --call`).

Structural variants are called from each reference-anchored graph using Swave (Wang et al., 2026), specifying the assembly manifest, native reference and Minigraph GFA (`call --gfa_source minigraph`). Both multiallelic and split sample-level VCF outputs are retained. Where nucleotide-resolved alleles are required, Swave's `convert_seq` routine converts graph-path alleles using the native GFA and reference FASTA. Optional VCF compression and indexing are performed using BGZIP and TABIX.

The workflow is executed independently for GRCh38 and T2T-CHM13. The wrapper does not apply additional variant filtering or normalization; any downstream filtering or harmonization is documented separately.

## Reproducibility

The distributed wrapper implements the recovered Minigraph/Swave calling command and optional sequence conversion. The full-cohort historical invocation, precomputation settings, exact graph inputs and executed software revisions must be reconciled with production logs before these details are reported as completed study methods. The run manifest records versions and commands for new executions; it does not establish historical software versions.

Reference: Wang S, Xu T, Zhang P, et al. *Nature Genetics* 58, 664–672 (2026). https://doi.org/10.1038/s41588-026-02538-6
