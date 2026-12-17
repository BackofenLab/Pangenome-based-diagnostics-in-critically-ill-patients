# Sniffles2 multisample SV calling

This workflow generates a joint cohort SV callset from sample-level Sniffles2 SNF files, independently for each reference genome. The script sorts, compresses, indexes and annotates the joint VCF using BCFtools. No reference-specific paths or sample identifiers are embedded in the code.

## Requirements

- Bash and standard Unix command-line utilities
- Sniffles2 (`sniffles`)
- BCFtools (`bcftools`), including the `fill-tags` plugin

Use the software versions from the executed study analysis. The script records the installed versions at runtime; historical versions are not specified here.

## Inputs and execution

Prepare a Sniffles2-compatible SNF input manifest for each reference. All SNF files in a given manifest must originate from the same reference genome and the intended cohort. The workflow begins with existing SNF files; individual-sample SV calling and SNF generation are not included.

```bash
THREADS=64 bash run_sniffles2_cohort.sh \
    manifests/chm13.snf.tsv chm13 results/sniffles2_chm13

THREADS=64 bash run_sniffles2_cohort.sh \
    manifests/grch38.snf.tsv grch38 results/sniffles2_grch38
```

The reference label is used for output naming only; it does not select or verify the reference sequence. SNF input lists determine the reference and sample composition. The executable names may be overridden using the `SNIFFLES` and `BCFTOOLS` environment variables. `THREADS` defaults to 64 and is passed to Sniffles2 and BCFtools indexing, as in the supplied workflow.

## Outputs

For each reference label, the output directory contains:

| File suffix | Contents |
| --- | --- |
| `.unsorted.vcf` | Native multisample Sniffles2 output |
| `.vcf.gz` | Coordinate-sorted, BGZF-compressed cohort VCF |
| `.vcf.gz.tbi` | Tabix index of the sorted VCF |
| `.tags.vcf.gz` | Final cohort VCF annotated with AC, AN, AF and NS |
| `.tags.vcf.gz.tbi` | Tabix index of the annotated VCF |
| `.log` | Software versions, run settings, progress and basic QC summaries |

AC denotes alternate allele count, AN the total number of called alleles, AF alternate allele frequency and NS the number of samples with data. The annotations are computed from the multisample VCF genotypes. No extra SV filtering or genotype imputation is applied by this script.

The logged VCF record count is not necessarily the number of distinct ALT alleles or normalized SV events. Verify the output sample identities against the intended cohort and retain the reference-specific SNF manifest, input checksums, upstream calling settings and software versions for reproducibility.

## Implementation notes

The cleaned script retains the supplied joint calling, sorting, indexing and INFO-tag calculation commands. It uses a plain intermediate VCF, as in the second supplied script. Intermediate files are staged in a temporary directory; outputs are retained after successful validation. Existing outputs are not automatically reused or overwritten, so revised SNF inputs require a new output directory. This avoids inadvertently reusing an earlier cohort callset after an individual sample has been regenerated. The example annotation preview consumes the complete query stream rather than using `head` under `pipefail`.

The supplied historical scripts were for CHM13; the GRCh38 example applies the same procedure to a separate reference-specific SNF manifest. Verify this against the historical GRCh38 commands before describing both workflows as identical in a publication.
