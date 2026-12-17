# Assembly-derived ROH and cross-reference concordance

## Scope

Four panels: (A) patient-specific ROH-derived autozygosity estimate, (B) physical ROH burden by length class, (C) base-level concordance within the reciprocally mapped jointly eligible callable autosomal space, (D) chromosome painting with non-evaluable windows marked. No new dipcall calls, variant annotation or gene analysis.

## Requirements

Python 3.9+ with NumPy, pandas and Matplotlib >=3.6 (`python -m pip install -r requirements.txt`). Use an existing conda environment if these are installed. Run on a compute node. The chain parser stores alignment blocks in memory; memory and runtime depend on the input chains. No internet access is required.

## Run

Run from the root of the ROH workflow module. Provide the original candidate ROH outputs in `results/ROH_pilot_GRCh38/` and `results/ROH_pilot_CHM13/`, including the patient summaries, segment tables, parameter JSON, callable BEDs and window tables. The two chain files must correspond to the same native reference builds used for detection.

```bash
python -u 02_ROH_characterization/analyze_roh.py \
  --root results \
  --forward-chain data/chains/grch38-chm13v2.chain \
  --reverse-chain data/chains/chm13v2-grch38.chain \
  --metadata data/patient_metadata.tsv \
  --out results/ROH_characterization \
  --expected-samples 22 --threshold 50 --dpi 600 --primary-only-plots
```

Omit `--primary-only-plots` to render combined figures for all three thresholds; statistics are always generated for all thresholds. Set `--expected-samples` for studies with a different cohort size. Metadata requires `sample_id` and `nationality`; `genetic_ancestry` is optional and is never imputed from nationality. Geographic groups correspond to nationality-based groupings, with unrecognized values labeled Unknown. Use authorized metadata only.

## Methods

ROH estimates are derived from precomputed dipcall-based 100-kb windows, using a minimum callable fraction of 0.95 and thresholds of 0, 50 and 100 heterozygous SNVs per callable Mb. The provisional primary threshold is 50. Only autosomal ROHs with physical span at least 1 Mb are included. Each patient's ROH intervals are intersected with callable bases within eligible windows, and the number of resulting bases is divided by the total eligible callable autosomal bases. Alternative fractions normalized by all filtered callable bases and by reference autosomal span are retained. The physical lengths of ROHs are stratified into 1–<5, 5–<10 and ≥10 Mb. ROH-based autozygosity is a proxy for identity by descent, not proof of it.

For concordance, each ungapped block in both reciprocal chain files is represented in a canonical GRCh38 coordinate system, including the orientation and affine mapping to CHM13. Blocks must agree base-for-base in both chain directions; bases represented by more than one chain block in either assembly or direction are excluded. Remaining mappings are verified to be one-to-one. CHM13 eligible callable intervals and ROH-callable intervals are projected to GRCh38 using the retained blocks, and the jointly eligible callable domain is obtained by intersecting the projected intervals with GRCh38 eligible callable intervals. ROH intersection and union sizes are then computed within this domain; Jaccard similarity is intersection divided by union. No ROH in either reference yields an undefined Jaccard rather than a value of 1; absence of shared callable bases is separately recorded. This conservative comparison excludes chain gaps, ambiguous mappings and regions outside the jointly callable domain. It is not a full measure of all reference-specific ROHs.

All patients are retained; QC strata are defined using the lower of the two eligible callable fractions (high ≥80%, moderate ≥70% and <80%, low <70%). These are proposed technical sensitivity cutoffs rather than clinical standards. Cohort statistics are reported for all patients and both QC-filtered cohorts. Figure labels mark low-coverage patients with an asterisk. In the chromosome painting, gray denotes eligible windows without a detected ROH and dark gray denotes non-evaluable windows; small uncallable gaps within eligible windows are not displayed separately. ROHs are displayed as physical spans, and chromosome-relative positions are normalized to a common plotting axis solely for visualization, not for estimating cross-reference overlap.

## Outputs

- `patient_autozygosity.tsv`: per-patient, reference, threshold statistics; additional ≥1, 2, 4, 5, 8, 10 and 16 Mb metrics.
- `reference_concordance.tsv`: shared callable size, ROH intersection/union, Jaccard, reciprocal overlap, shared-space FROH, status.
- `patient_metadata_qc.tsv`: nationality, optional genetic ancestry, geographic group and QC.
- `cohort_statistics.tsv`: all and QC-filtered descriptive statistics.
- `reciprocal_mapping_blocks.tsv.gz`: retained one-to-one alignment blocks.
- `analysis_parameters.json`: analytical settings.
- `ROH_four_panels_threshold_50.{png,svg,pdf}` and primary individual `panel_A` through `panel_D` files. Additional combined threshold figures if requested.

## Validation and limitations

The script checks reference orientation using chromosome 1 lengths, chromosome sizes between chain files, sample grids, window bounds, and agreement of segment and callable-base totals with input summaries. Inconsistent inputs terminate execution. Synthetic tests cover interval operations, reverse-strand mapping, reciprocal chain blocks and sample ordering. Run `python -m unittest -v test_concordance` from this module directory. Actual dataset validation is performed during execution. No inference of genetic ancestry from nationality is made.
