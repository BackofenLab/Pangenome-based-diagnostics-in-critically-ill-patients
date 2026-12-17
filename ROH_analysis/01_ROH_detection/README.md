# Candidate ROH detection from phased assemblies

## Inputs and requirements

The workflow uses dipcall to call diploid variants against one reference from two phased assembly FASTAs per sample. It does not use raw reads, population SNP panels, parental genotypes, SV classifications or HPRC filtering.

Requirements: Python 3.9+, dipcall kit (including bundled tools), SAMtools, GNU make, Bash, Perl, gzip, sort and Matplotlib (optional for plots). Install the Python dependencies with `python -m pip install -r requirements.txt`.

The input cohort file contains one unique sample identifier per line. The assembly directory must contain exactly one FASTA per sample and haplotype, named `<sample>.hap1.fa` and `<sample>.hap2.fa` (also supported: `.fa.gz`, `.fasta`, `.fasta.gz`). Use the matching reference FASTA; an index is generated with SAMtools if absent.

## Execution

From this module directory:

```bash
python assembly_roh.py \
    --ref ../data/references/CHM13.fa \
    --assemblies ../data/assemblies \
    --cohort ../data/cohort.txt \
    --out ../results/ROH_pilot_CHM13 \
    --threads 24
```

Use a separate output directory for GRCh38. The dipcall executable defaults to `run-dipcall` from PATH; alternatively specify its location with `--dipcall`. The caller processes one sample at a time with make -j2 (up to two alignments, each using the configured thread count). Completion markers and input signatures support restarts with unchanged inputs. Allocate resources for both alignments and large dipcall intermediates.

Use `--sample SAMPLE_001` to select an identifier from the cohort, `--stage calls` to call variants only, or `--no-plots` to skip plotting. Use a fresh output directory for a selected subset or changed analysis parameters.

To summarize existing dipcall results without new alignments:

```bash
python assembly_roh.py \
    --ref ../data/references/CHM13.fa \
    --cohort ../data/cohort.txt \
    --stage summary \
    --dipcall-dir ../results/ROH_pilot_CHM13/dipcall \
    --out ../results/ROH_CHM13_summary
```

The existing dipcall directory must contain `<sample>/<sample>.dip.bed` and `<sample>/<sample>.dip.vcf.gz`. Reference and sample identity must match. Existing provenance markers are checked when present.

## Method

1. Dipcall aligns both haplotypes to the same reference and produces a diploid VCF and diploid confident-region BED. Analysis is restricted to autosomes (chr1–22).
2. Merge callable BED intervals and subtract optional reference-coordinate masks (`--mask`) and reference-coordinate spans of filtered, missing/non-diploid and non-simple-SNV VCF records. Count distinct heterozygous A/C/G/T SNV positions from dipcall PASS or unflagged (.) records only within the remaining callable regions. Homozygous alternate alleles are not heterozygous. The conservative SNV-based screen can fragment candidates near indels/SVs. The workflow reports VCF FILTER counts and rejects samples with zero detected heterozygous SNVs in callable or eligible regions.
3. Divide reference autosomes into nonoverlapping 100 kb windows. Retain windows with at least 95% callable bases and no uncallable gap longer than 10 kb. Heterozygous density equals the count divided by callable bases, multiplied by one million. Candidate ROHs comprise consecutive eligible windows at or below the specified density threshold, not bridging a gap longer than 10 kb even across adjacent window boundaries. Minimum span is 1 Mb.
4. Evaluate thresholds 0, 50 and 100 heterozygous SNVs per callable Mb; 50 is the primary descriptive threshold. Window boundaries are approximate and the physical span may include small tolerated uncallable gaps.
5. The primary fraction is ROH callable bases divided by callable bases in eligible windows. Fractions normalized by all filtered callable bases and by reference autosomal span are also reported. Physical lengths are stratified into 1–<5, 5–<10 and ≥10 Mb.

Candidate ROHs are not confirmed identity-by-descent regions. Consensus errors, misphasing, repeat collapse and low callability can affect detection. The thresholds are exploratory, not validated clinical standards.

## Outputs

- `patient_ROH_summary.tsv`: per sample and threshold, ROH counts and length classes, callability and normalized fractions.
- `cohort_statistics.tsv`: descriptive statistics.
- `ROH_segments.tsv`: each candidate, coordinates, callable length and SNV count.
- `bed/*.ROH.{0,50,100}.bed`: ROH intervals; `bed/*.callable.bed`: filtered callable intervals. Coordinates are 0-based half-open.
- `windows/*.windows.tsv`: every window, including non-evaluable windows.
- `figures/`: candidate ROH burden, threshold sensitivity and chromosome painting (PNG/SVG). The gray background in the detection-stage chromosome plot denotes reference extent, not callability.
- `run_parameters.json`: parameters and sample provenance.

## Tests

Run `python -m unittest -v test_roh`. Synthetic tests cover interval merging and subtraction, heterozygote counting, VCF FILTER handling and gaps.
