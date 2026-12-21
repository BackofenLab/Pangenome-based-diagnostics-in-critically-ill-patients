
# Pangenome construction

This workflow constructs reference-based pangenome graphs from haplotype-resolved genome assemblies using Minigraph-Cactus v3.3.0. The analysis can be performed independently for GRCh38 and T2T-CHM13.

## Requirements

- Minigraph-Cactus v3.3.0 Singularity container
- Singularity
- Haplotype-resolved genome assemblies in FASTA format
- Reference genome in FASTA format
- `assemblies.seqfile` containing assembly identifiers and FASTA file paths

## Usage

```bash
bash run_cactus.sh <reference> <run_directory> <container> [new|restart]
```

The reference identifier must match its corresponding entry in `assemblies.seqfile`, which must be located in the run directory.

### Example

```bash
bash run_cactus.sh GRCh38 ./GRCh38_run cactus_v3.3.0.sif new

bash run_cactus.sh CHM13 ./CHM13_run cactus_v3.3.0.sif new
```

To resume an interrupted workflow, replace `new` with `restart`.

Separate run directories must be used for each reference.

## Configuration

The workflow is configured to use a maximum of 60 CPU cores. Core allocations for individual Minigraph-Cactus stages can be modified directly in the script.

The following optional environment variables can be used to configure storage paths:

- `CACTUS_TMPBASE`: temporary working directory.
- `CACTUS_BIND_ROOT`: common directory containing the input assemblies and reference genomes that must be accessible within the container.

## Output

Results are written to `output_v2/` within the specified run directory and include:

- Pangenome graphs in GFA format.
- Graph indexes in GBZ format.
- Graph-derived variant callsets in VCF format.

The workflow jobstore is retained to support restarting interrupted analyses.
