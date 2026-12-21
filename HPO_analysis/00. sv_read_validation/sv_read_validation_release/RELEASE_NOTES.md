# Portable source release

Original analytical version: 1.0.0.

Changes: removed fixed server paths, fixed sample lists, original run examples and cached test metadata; required explicit input paths; made sample-column recognition depend on discovered BAM sample identifiers; added a configurable BAM filename suffix; replaced the site-specific SLURM partition and invocation; removed paths from the run summary and recorded CLI parameters; disabled reuse of the unkeyed RepeatMasker pickle cache in the CLI; added generic documentation and a privacy-oriented ignore file.

The original CIGAR, read-evidence, repeat intersection, scoring, plotting, genotype parser and worker modules are unchanged. The portable input discovery may differ if a sample lacks a BAM; supply the complete intended cohort for reproduction. No actual samples, reference genomes, annotations or run outputs are distributed. No software license was supplied with the original archive; establish the appropriate license before public distribution.

Validation: Python compilation and the original scoring unit test passed in the preparation environment. pysam was not installed, so the CIGAR tests and end-to-end BAM processing could not be executed here. The original production results were not rerun or independently validated.
