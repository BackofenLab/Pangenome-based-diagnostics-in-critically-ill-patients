# Graph-based structural variant calling with Swave

This module runs Swave on Minigraph pangenome graphs constructed from haplotype-resolved assemblies. The same workflow can be applied independently to GRCh38 and T2T-CHM13, using the corresponding native reference FASTA and graph. Graph-node FASTA sequences are generated, with optional precomputation of Minigraph bubble-call BEDs. Optional postprocessing converts path-encoded VCF alleles to nucleotide sequences and creates compressed, indexed VCFs.

## Software requirements

- Linux and Python 3.9 or later
- [Swave](https://github.com/songbowang125/Swave), installed in its upstream software environment
- [Minigraph](https://github.com/lh3/minigraph) and [gfatools](https://github.com/lh3/gfatools)
- BGZIP and TABIX (HTSlib) if compressed, indexed VCFs are requested
- Git for recording the Swave checkout revision, where available

Obtain the Swave source and install its environment using the upstream instructions:

```bash
mkdir -p tools
git clone https://github.com/songbowang125/Swave.git tools/Swave
cd tools/Swave
conda env create -f environment.yml
conda activate Swave-env
python Swave.py -h
cd ../..
```

Install Minigraph and gfatools in the same execution environment. Use the actual Swave revision and tool versions from the analysis being reproduced; a current checkout is not necessarily identical to the historical version. The wrapper checks the required Swave subcommands and flags before running and records the installed tool provenance.

## Inputs

Prepare:

- A GRCh38 or T2T-CHM13 FASTA corresponding to the desired native coordinate system.
- Two haplotype FASTAs per sample.
- A headerless, tab-separated assembly manifest. The three fields are sample identifier, haplotype 1 FASTA path, and haplotype 2 FASTA path. See `assemblies.example.tsv`.
- Optionally, an existing Minigraph GFA generated from exactly those inputs in the intended assembly order.

Example:

```tsv
SAMPLE_001	data/assemblies/SAMPLE_001.hap1.fa	data/assemblies/SAMPLE_001.hap2.fa
SAMPLE_002	data/assemblies/SAMPLE_002.hap1.fa	data/assemblies/SAMPLE_002.hap2.fa
```

Relative FASTA paths are interpreted relative to the manifest's directory. The wrapper writes a separate runtime manifest with resolved absolute paths, as required by Swave. Every sample identifier and FASTA path must be unique, and FASTA basenames must be distinct because Minigraph BED filenames use these basenames. Avoid whitespace in file paths and colons in reference-contig identifiers.

No patient identifiers, assemblies, references, graphs or variant results are included. The example is a schema template, not an executable dataset.

## Execution

Run the following examples from this module's directory with the Swave environment activated. Set the path to the established Swave checkout and prepare the local manifest and FASTAs.

### Input preflight

```bash
python run_swave.py \
    --swave tools/Swave/Swave.py \
    --manifest assemblies.tsv \
    --reference data/references/CHM13.fa \
    --out results/CHM13 \
    --check-only
```

The check validates file availability, sample and haplotype uniqueness, program availability and Swave argument compatibility. It does not construct a graph or create the output directory.

### 1. Construct the graph and call SVs

```bash
python run_swave.py \
    --swave tools/Swave/Swave.py \
    --manifest assemblies.tsv \
    --reference data/references/CHM13.fa \
    --out results/CHM13 \
    --threads 16 \
    --precompute-beds
```

The reference is the first Minigraph FASTA input; the haplotype files follow in manifest order. The underlying operations are:

```bash
minigraph -t 16 -cxggs reference.fa hap1.fa hap2.fa ... > pangenome.gfa
gfatools gfa2fa pangenome.gfa > pangenome.gfa.gfa2fa.fa
```

When `--precompute-beds` is set, the wrapper runs Minigraph with `-xasm --call` on the reference and each haplotype. Otherwise, Swave handles its required bubble-call preprocessing. The thread count is passed to the explicit Minigraph commands, not to an unverified Swave thread option.

The calling command uses the following Swave arguments:

```bash
python Swave.py call \
    --input_path assemblies.tsv \
    --ref_path reference.fa \
    --gfa_source minigraph \
    --gfa_path pangenome.gfa \
    --output_path results
```

The wrapper uses the generated runtime manifest and appropriately resolved paths.

### 2. Reuse an existing graph

```bash
python run_swave.py \
    --swave tools/Swave/Swave.py \
    --manifest assemblies.tsv \
    --reference data/references/CHM13.fa \
    --graph data/graphs/CHM13/pangenome.gfa \
    --out results/CHM13_existing_graph
```

The provided graph must be an uncompressed Minigraph GFA. It is linked into the output directory; its original file is not copied. If existing Minigraph `--call` BEDs are available, use `--bed-dir data/graphs/CHM13/beds` with `--graph`. Each BED must correspond to this exact GFA and be named by appending `.bed` to its FASTA basename, including the reference BED.

A separate output directory is required for GRCh38 or any changed input or option. The wrapper does not infer a graph's reference build or confirm its cohort membership.

### 3. Optional sequence conversion and indexing

The native Swave VCFs can contain graph paths in REF and ALT. To convert the multiallelic VCF to nucleotide sequences and generate BGZF-compressed, tabix-indexed outputs, add:

```bash
--convert multiallelic --compress
```

to either calling command. Use `--convert split` for the split VCF, `--convert both` for both files, or omit `--convert` to preserve only the original graph-based VCFs.

The sequence-conversion command is:

```bash
python Swave.py convert_seq \
    --vcf_path swave.sample_level.vcf \
    --gfa_path pangenome.gfa \
    --ref_path reference.fa
```

The original VCFs are retained. The wrapper does not apply additional quality filters, genotype recoding, allele normalization or coordinate liftover. Compression is lossless; tabix indexing requires position-sorted records and will fail on incompatible ordering rather than silently changing the VCF. No benchmarking-specific or PanGenie-specific options are applied.

## Outputs

| File | Description |
| --- | --- |
| `pangenome.gfa` | Constructed or linked Minigraph graph |
| `pangenome.gfa.gfa2fa.fa` | Graph-node sequences |
| `assemblies.tsv` | Runtime manifest containing resolved input paths |
| `*.fa.bed` / `*.fasta.bed` | Minigraph bubble-call BEDs, when precomputed |
| `swave.log` | Swave execution log |
| `swave.sample_level.vcf` | Native multiallelic SV VCF |
| `swave.sample_level.split.vcf` | Split SV VCF |
| `*.converted.vcf` | Optional allele-sequence VCF |
| `*.vcf.gz` and `*.vcf.gz.tbi` | Optional compressed and indexed outputs |
| `workflow.log` | Workflow commands and external tool messages |
| `run_manifest.json` | Input provenance, parameters, command list, software version outputs and execution status |

Supply `--sha256-inputs` to record SHA-256 checksums for genome FASTAs, reused graphs and BED inputs. Computing checksums adds I/O for large cohorts. The runtime manifest and run records contain local paths and sample IDs and should not be committed to a public repository.

## Validation

```bash
python -m unittest -v test_workflow
```

Tests validate orchestration, relative manifest paths, input checks, graph reuse, optional conversion and compression using synthetic files and mock external programs. They do not measure Swave calling accuracy or replace a test with the actual graph and installed tool revisions.

## Citation

Wang S, Xu T, Zhang P, et al. Population-level structural variant characterization using pangenome graphs. *Nature Genetics* 58, 664–672 (2026). https://doi.org/10.1038/s41588-026-02538-6

Swave source: https://github.com/songbowang125/Swave

The upstream software is not redistributed in this module.
