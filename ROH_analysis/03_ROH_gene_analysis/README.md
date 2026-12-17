# ROH gene analysis: gene inventory, seven-state comparison and genomic permutations

## Scope

Use existing GENCODE v49 GRCh38 and transferred CHM13 gene annotations, a resolved disease-gene catalogue excluding HGMD, and the dipcall-derived ROH segment tables, eligible windows and callable BEDs. No new variant calls, gene-disease discovery, or pathogenicity claims. The inventory includes all autosomal gene/pseudogene features, including non-coding genes. Statistical analyses use a matched, unambiguous protein-coding subset. All coordinates in output are 0-based half-open. Inputs are never overwritten.

## Configuration and execution

Python 3.9+ with NumPy, pandas and Matplotlib is required (`python -m pip install -r requirements.txt`). The analysis uses a serial, vectorized implementation; runtime and memory depend on the input genome annotations, cohort and permutation count.

Execute the commands below from the root of the ROH workflow module.

1. Copy the configuration template:

```bash
cp 03_ROH_gene_analysis/config.example.json 03_ROH_gene_analysis/config.json
```

Set paths to the input reference annotations, FAI files, disease-gene catalogue, evidence and mapping-audit tables, HGNC mapping, ROH summaries, segment tables, parameters, callable BEDs, windows and metadata. `base_dir` is relative to the configuration file's directory (or can be an operator-supplied absolute directory). `{base}` expands to this directory; `{sample}` expands to the sample identifier. The template assumes the filenames documented in the root README and a 22-individual cohort. Adjust `expected_samples` for different cohort sizes. Metadata requires `sample_id` and `nationality`; `genetic_ancestry` is optional and not imputed. No chain files are required for the gene-ID comparison, which is not an interval homology analysis.

2. Pilot (200 permutations, separate output):

```bash
bash 03_ROH_gene_analysis/run.sh 03_ROH_gene_analysis/config.json \
    --permutations 200 --out results/ROH_gene_pilot
```

3. Full study configuration (10,000 null layouts requested per patient/reference/model at threshold 50):

```bash
bash 03_ROH_gene_analysis/run.sh 03_ROH_gene_analysis/config.json
```

4. Inventory only (no permutations):

```bash
bash 03_ROH_gene_analysis/run.sh 03_ROH_gene_analysis/config.json \
    --stage inventory --out results/ROH_gene_inventory
```

The analysis rejects nonempty output directories. Descriptive analyses and detailed plots use thresholds 0, 50 and 100 by default; permutations and the combined A–D figure use threshold 50. Additional permutation thresholds can be configured at increased computational cost.

## Inputs and matching

- Parse feature types `gene` and `pseudogene`; extract canonical autosomal coordinates, symbol, biotype, raw gene ID, Ensembl stable ID and transfer attributes. Validate FAI bounds. Collapse duplicate loci with the same stable/raw identity and coordinates, but retain multiple loci. Count distinct stable gene keys, or locus-specific keys when no stable ID exists. Separate locus and distinct-key counts. A gene with several loci can be counted in more than one length class; these are not necessarily additive. Gene body spans include introns, not just coding bases.
- Catalogue membership is by resolved stable Ensembl ID in the existing master table (including genes that have an accepted native mapping but no paired CHM13 mapping). Evidence text is preserved in a normalized separate table keyed by `catalogue_key`. Candidate ambiguous symbols and stable IDs from the mapping audit, candidate-coordinate records and HGNC are conservatively marked unresolved unless a resolved catalogue match exists. A symbol-only conflict is not automatically a non-catalogue gene. Genes missing a stable ID are unresolved. Non-catalogue means no resolved match in these five sources, not no disease association. HGMD is excluded and the script rejects unexpected source labels.
- Paired universe: exactly one autosomal locus per stable ID per reference, same chromosome, biotype and resolved membership. Primary universe: paired protein-coding genes with reported CHM13 transfer coverage and sequence identity >=0.95 (missing quality excluded). Validate resolved disease-gene coordinates against current annotations. This is a gene-ID match, not proof of basewise homology. Native annotation quality and actual transferred sequences have not independently been validated. Other genes remain in the descriptive inventory.
- Verify original ROH parameters, patient/threshold grid, reference lengths, window tiling, callable counts, ROH counts and span, callable bases in ROHs, and eligibility. Any incompatible inputs stop the analysis rather than silently changing the ROHs. Physical overlap and full containment in a single ROH are both reported. For primary counts, a gene must be fully contained in one ROH and have >=95% of its gene body covered by callable bases within eligible windows. All annotated overlap counts also retain partial overlaps and non-evaluable loci. Cross-reference status uses the seven mutually exclusive classes described below. A positive hit requires both full containment and evaluability in its own reference.



### Required disease-gene catalogue tables

The resolved catalogue is an external input. At minimum, the workflow uses the following columns (tab-separated):

| Configuration key | Required columns |
| --- | --- |
| `master` | `catalogue_key`, `gene_symbol`, `original_identifiers`, `sources`, `n_sources`, `n_phenotype_records`, `mapping_status`, `GRCh38_chrom`, `GRCh38_start0`, `GRCh38_end0`, `CHM13_chrom`, `CHM13_start0`, `CHM13_end0` |
| `evidence` | `catalogue_key`, `original_gene`, `source`; additional evidence columns are retained. |
| `audit` | `original_gene`, `resolved_symbol`, `ensembl_id`, `mapping_status`, `HGNC_alias_candidates` |
| `candidates` | `original_gene`, `ensembl_id` |
| `hgnc` | `symbol`, `ensembl_gene_id` |

Catalogue coordinates are 0-based half-open. Catalogue source names must match `OMIM`, `DDG2P`, `sysndd`, `ClinGen_curation` or `ClinGen_VCEP`. The transferred annotation must include numerical sequence coverage and identity attributes for the primary universe. The synthetic fixture in `test_pipeline.py` illustrates the expected schema, not a biological dataset.

## Statistical design

Two conditional spatial null models are implemented. They are exploratory conditional models of gene representation, not disease risk, causal tests, nor calibrated genome-wide models of ROH formation.

- `length_matched`: preserve each patient's ROH count, exact individual physical spans, original chromosome, non-overlap, and eligible window endpoints. Candidate intervals must consist entirely of eligible windows and match the observed interval's average eligible-callable fraction within 0.01 (absolute). Preserve the observed interval as a candidate. The original maximum gap topology, fine-scale sequence accessibility, recombination, ancestry, centromere distance, and linkage are **not explicitly matched**; eligibility itself retains the original eligibility filtering. This null tests whether gene counts are unusual conditional on these constraints.
- `density_matched`: additionally match each observed segment's count of fully contained eligible primary genes within max(2 genes, 20% of observed count). This is approximate gene-density matching, not exact conditioning. The main composition endpoint is catalogue fraction (conditional on at least one primary gene), with count endpoints also available. Catalogue and non-catalogue fractions are complementary; no separate fraction test for the latter. Counts can answer different questions from proportions.
- Draw candidates in fixed length-descending order, uniformly from allowed candidate starts by rejection of overlaps with already placed intervals. Touching intervals are allowed as distinct labelled segments. This sequential-placement null is not uniform over all joint configurations. Drop incomplete layouts; do not silently relax constraints. Support audit includes requested/completed draws, unique layouts (identical-chromosome/length labels canonicalized), and per-segment candidate counts. Default minimum completion 95%, >=100 unique layouts. Nulls failing support checks have no individual p-value; they are excluded from cohort tests and omissions are reported. This cutoff is operational rather than a clinical or calibrated statistical standard. No-ROH patients have deterministic zero counts, no patient-level enrichment test, but are valid zero contributions to aggregate counts. No test when fraction denominator is zero. Inspect `n_valid_metric` for proportion tests. Do not interpret low-support nulls as evidence of absence of enrichment.
- Empirical tails with plus-one correction; two-sided p= min(1, 2*min(tails)); BH correction within each model/metric family across both references, all requested permutation thresholds and patients (separate cohort correction families). Null quantiles are prediction ranges under the specified null, not confidence intervals. Minimum attainable p depends on successful draws. Fold enrichment undefined when expected count is zero. A pilot is only for QC.
- Cohort sums count gene-patient occurrences, not unique genes pooled across patients; catalogue fraction = sum catalogue counts / sum all primary counts. Each patient contributes independent randomized placements; GRCh38 and CHM13 are tested separately, never pooled as 44 independent patients. Report all, >=70% and >=80% eligible in both reference strata, with exact included/omitted sample IDs. If any intended patients are omitted, the test is for the included subset. 70/80 are provisional technical thresholds. Reference comparison is paired and descriptive, no ancestry association test.
- Optional gene recurrence: from length-matched nulls, estimate per-patient inclusion probability for each eligible primary gene. Cohort recurrence uses >=70%-eligible patients with all B placements completed (plus no-ROH patients); report exact cohort and per-gene evaluable count. Accumulate null gene-patient occurrences at each independent iteration; compute one-sided empirical recurrence p-values and BH across tested genes, references and thresholds. Individual inclusion probabilities are model-based probabilities, not p-values or probabilities of pathogenicity. With 10,000 draws and many genes, FDR power is limited; treat recurrence as exploratory. No unaffected ancestry-matched controls; no claim that enrichment indicates disease association.

## Outputs

- `00_all_gene_annotations/`: complete annotation TSV.gz and BED8 (custom columns chrom/start/end/locus_id/symbol/stable_id/biotype/membership; not standard BED6), paired universe, annotation QC, full phenotype evidence.
- `01_gene_ROH_overlap/`: all, catalogue, non_catalogue and unresolved gene-locus overlaps; per-segment links with coordinates and length class; phenotype evidence for overlapping catalogue genes (join on catalogue_key, preserving one-to-many provenance).
- `02_patient_statistics/`: counts per patient/reference/threshold (all overlap, fully contained, eligible primary), length bins, biotype and mutually exclusive source-combination counts. Individual database counts are retained in a clearly named NONEXCLUSIVE table and must not be summed.
- `03_permutation_analysis/`: patient null distributions, patient and cohort enrichment tables, candidate support, inclusion probabilities, gene recurrence, parameters. Null rows are complete accepted draws only. If inventory stage, permutation tables are absent.
- `04_reference_comparison/`: paired stable-ID comparisons for genes with any overlap in either reference; concordance counts include seven categories. Full primary gene states are also saved, including pairs with no overlaps. This is distinct from reciprocal basewise ROH concordance.
- `05_figures/`: combined A–D and individual PNG/SVG/PDF, supplementary all-annotated-gene count figure. A = primary catalogue composition; B = primary gene burden vs total physical ROH span; C = catalogue fraction vs density-matched null mean/95% null range; D = top recurrent primary genes, descriptive paired status. Top genes selected by observed distinct patient recurrence in either reference, not significance. Database names in brackets identify catalogue genes; low-QC patients marked * in patient labels; nationality grouping retained. The all-gene figure separately shows comprehensive overlap counts.
- `06_QC/`: metadata and permutation support. `run_config.json` records expanded config; original inputs are not changed.

## Validation

Run `python test_pipeline.py` from the gene analysis module directory. The synthetic end-to-end test includes all 22 autosomes, two references, one synthetic sample, zero and nonzero ROH thresholds, resolved catalogue membership, both null models, inclusion probabilities, seven-state comparisons and figure export. Inspect permutation support and observed/expected distributions before interpreting cohort results. ROHs incompatible with the contiguous eligible-window assumption cause execution to terminate.

## Seven-state classification

| Code | GRCh38 | CHM13 | State | Color |
|---|---|---|---|---|
| 0 | Evaluable, negative | Evaluable, negative | Neither | Light grey |
| 1 | Evaluable, positive | Evaluable, negative | GRCh38 only | Blue |
| 2 | Evaluable, negative | Evaluable, positive | CHM13 only | Orange |
| 3 | Evaluable, positive | Evaluable, positive | Both | Green |
| 4 | Evaluable, positive | Not evaluable | GRCh38 positive / CHM13 not evaluable | Navy |
| 5 | Not evaluable | Evaluable, positive | CHM13 positive / GRCh38 not evaluable | Dark orange-brown |
| 6 | No evaluable positive | No evaluable positive, at least one unknown | Indeterminate | Dark grey |

Negative means not meeting the full-containment ROH criterion, not proof of heterozygosity. Not evaluable refers to gene-level callability, not absence of a gene in a reference. These seven states apply to the paired gene universe, not to genes with no corresponding annotation. The primary heatmap is restricted to matched coding genes with transfer QC. Classes 4 and 5 are one-reference positive detections under limited comparability, NOT confirmed reference discordance. Only codes 1 and 2 contribute to the jointly evaluable directional difference. Jaccard uses codes 1/2/3 only and is undefined when their union is empty. The gene-level comparison is not basewise reciprocal liftOver concordance.

Reference comparison outputs:
- `04_reference_comparison/primary_gene_states.tsv.gz`: one row per patient, threshold, primary stable ID, including original evaluability and full-containment flags, positive flags, source information and state.
- `04_reference_comparison/patient_primary_state_counts.tsv`: counts for all seven classes, jointly evaluable positive Jaccard, direction of reference discordance and total detected gene union. The script asserts the state totals equal the primary universe and the reference-specific positive totals equal the overlap-derived burdens.
- `04_reference_comparison/state_definitions.tsv`: code/color/label key.
- `05_figures/panel_D_threshold_<t>_database_sources.*`: source-labelled seven-class heatmaps for configured thresholds, with labels and cell state TSVs.
- `07_detailed_figures/threshold_<t>/`: detailed source combinations, gene burden per patient/per ROH/per Mb, length classes, biotypes, threshold sensitivity, unique gene union, seven-state counts and catalogue/non-catalogue comparison, saved permutation plots at tested thresholds only.
- `19_seven_class_reference_comparison.*` and `20_seven_class_catalogue_composition.*`: mutually exclusive gene-patient states, not summed across patients to claim distinct genes.

## Deduplication rules

Deduplicate primary counts by stable Ensembl ID per patient/reference or within each cohort reference union. Each gene belongs to exactly one exclusive source combination. The cohort union across references is a distinct-ID set, not the sum of the reference counts. A gene detected in different patients in the two references can be shared in the cohort union without being concordant within any individual. Cohort distinct gene counts by positive state are NONADDITIVE because the same gene can have different states in different patients. All-gene descriptive counts without stable IDs use reference-local locus keys; no unsupported cross-reference collapse is attempted. Permutation tests retain their original per-patient counts and gene-patient occurrence aggregation; a deduplicated cohort-union null would be a different model and is not implemented.

## Plot only / restart

The full `run.sh` calls the inventory/statistics script followed by detailed plots. Use `--skip-detailed-plots` to generate only the base outputs. If the analysis completes but the plotting stage fails, do not repeat permutations; run the plot-only command on the finished output:

```bash
for t in 0 50 100; do
  python -u 03_ROH_gene_analysis/plot_roh_gene_details.py --run-dir results/ROH_gene_analysis --threshold "$t" --dpi 300
done
```

The plot-only script requires the saved seven-state comparison tables. For the heatmap alone use `python -u 03_ROH_gene_analysis/replot_panel_D_sources.py --run-dir results/ROH_gene_analysis --threshold 50 --dpi 600`. `--plot-dpi` on run.sh overrides detailed plot resolution, not the main figure DPI in config. All input paths are in config.json; validate metadata before analysis. No raw dipcall or large alignment outputs are used. The input disease catalogue is not modified.

The full wrapper also exports `05_figures/legend_seven_classes.png`, `.svg`, and `.pdf`, a standalone schematic for all seven comparison states. It can be redrawn independently with `python 03_ROH_gene_analysis/plot_state_legend.py --out results/legend_seven_classes --dpi 600`.
