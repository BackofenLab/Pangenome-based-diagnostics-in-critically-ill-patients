# Scoring specification (original v1.0.0)

This specification follows `svvalidator/scoring.py`, `evidence.py`, `cigar.py`, `utils.py` and `repeats.py`. Defaults are defined in `config.py`. No scoring changes were introduced in the portable release.

## 1. Read evidence

- Search interval: candidate interval ±5,000 bp, truncated at the chromosome start. Maximum 5,000 fetched records per event/sample (before filtering). Unmapped and secondary reads are excluded. Supplementary alignments are retained.
- CIGAR DEL/INS: minimum event size 30 bp; length tolerance L = max(20, floor(0.30 × absolute SV length)); start within 80 bp; DEL end within max(80,L) bp. First matching event per alignment is retained.
- SA support: inversion requires same chromosome and opposite strand, with SA start within max(1,000, 5 × breakpoint tolerance) bp of either candidate breakpoint; DUP/CNV require same chromosome and strand and SA start within the interval extended by 2,000 bp on both sides; BND/TRA/TRANSLOCATION require a different chromosome; other classes require same chromosome and SA start within the interval extended by 2,000 bp. These are broad signatures, not complete allele reconstruction. No SA-tag MAPQ cutoff is applied here.
- Alternative-support records are deduplicated by query name, retaining highest alignment MAPQ. Reference-spanning reads are deduplicated by name and exclude alternative-support names. Reference span includes the candidate interval (or insertion breakpoint) plus 50 bp on each side. VAF = ALT / (ALT + REF); missing if denominator is zero.
- DEL/INS anchors are contiguous CIGAR M/=/X runs adjacent to the event. For SA support both anchors use the same query alignment length; candidate coordinates and length are reused (BND/TRA second coordinate may be the SA position). The breakpoint and length MADs for these classes are therefore not independent estimates of breakpoint precision.
- Depth ratio for DEL/DUP/CNV = mean inside depth divided by mean of available left/right 1-kb flank depths. For widths ≤20 kb, base coverage is obtained using pysam count_coverage with base-quality threshold zero and read_callback="all"; for longer intervals, 2,000 evenly spaced points are sampled and overlap counts obtained with bam.count. This latter measure is approximate. AS, NM and an identity proxy are reported but not directly weighted in validity.

## 2. Sample validity

Let clip(x) restrict a finite value to [0,1] and return zero if nonfinite. MAD means median absolute deviation from the median, without scaling. Let n be alternative-support reads, v be read VAF, q be median supporting MAPQ, b be the mean of finite left/right breakpoint MADs, m be the SV-length MAD, l be absolute called SV length (minimum 1), aL and aR be median left and right anchors, d be the local depth ratio, and p and r be forward/reverse support counts.

| Component | Definition | DEL/INS weight | Other SV weight |
|---|---|---:|---:|
| Support | 1 − exp(−n/4) | 0.20 | 0.18 |
| VAF | clip(v/0.45) | 0.10 | 0.08 |
| MAPQ | clip(q/60) | 0.15 | 0.17 |
| Breakpoint consistency | exp(−b/20) | 0.20 | 0.16 |
| Length consistency | exp(−m/max(5,0.05l)) | 0.10 | 0.06 |
| Anchors | clip(min(aL,aR)/500) | 0.15 | 0.18 |
| Strand balance | 2 min(p,r)/(p+r) | 0.05 | 0.07 |
| Depth | DEL: clip((1−d)/0.5); DUP/CNV: clip((d−1)/0.5); otherwise 0.5 | 0.05 | 0.10 |

Missing VAF, MAPQ, consistency or anchors score zero; missing strand balance or depth contributes 0.5. The sample score is 100 times the weighted sum. It is zero for no alternative reads, capped at 39 for one and 54 for two reads; non-DEL/INS scores are additionally capped at 59 with fewer than four reads.

Evidence classes are evaluated in this order:

- STRONG: n ≥3, sample score ≥70 and median support MAPQ ≥20.
- MODERATE: n ≥2 and sample score ≥50.
- WEAK: n ≥2.
- SINGLE_READ: n =1.
- REFERENCE_OR_NO_SIGNAL: otherwise.

Sample confidence labels (separate from evidence classes): VERY_HIGH ≥85; HIGH ≥70; MODERATE ≥50; LOW >0; NO_SUPPORT otherwise. Scores are rounded to two decimals after class assignment.

## 3. Cohort validity and artefact risk

For each event, let N be the number of evaluated sample rows. Let C = caller-carrier fraction, S = STRONG fraction, A = fraction with any signal (STRONG/MODERATE/WEAK/SINGLE_READ), W = WEAK or SINGLE_READ fraction. Fractions use N, not 2N. Caller carriers are derived from the union of recorded carrier names and alternate-genotype fields on the representative row.

SV_VALIDITY_SCORE = median sample validity among STRONG or MODERATE samples; if none, median among samples with at least one ALT read; if none, zero.

RepeatMasker overlap fraction R is calculated after merging overlapping repeat intervals inside the candidate. INS uses a one-base interval at the insertion site. Breakpoint repeat factor B = 1 for both breakpoints overlapping repeats, 0.65 for one and 0 otherwise. F = max(R,B). For INS the same position is tested for both breakpoints.

For all samples with ALT reads, calculate the medians of breakpoint consistency, length consistency, MAPQ and anchor components (use zero if none). Let M be the median MAPQ component. Let ambiguity U = mean of one minus each of these four medians, restricted to [0,1]. Define widespread ambiguity V = max(W,A−S) and caller discordance D = |A−C|.

ARTIFACT_RISK_SCORE = 100 × (0.35 F U + 0.30 F V + 0.20 F A U + 0.10 D U + 0.05 (1−M)), clipped to [0,100].

Cross-sample breakpoint and length MADs are reported separately for samples with ≥2 ALT reads. They are not direct terms in this risk formula.

Event-level technical confidence (evaluated in order, before rounding):

| Tier | Validity | Artefact risk |
|---|---:|---:|
| VERY_HIGH | ≥80 | <25 |
| HIGH | ≥70 | <40 |
| MODERATE | ≥50 | <60 |
| LOW | Otherwise | Otherwise |

Additional descriptive priority = validity × (1−S)^2 × (1−artefact risk/100), clipped to [0,100]. It is not a pathogenicity score. Repeat overlap alone is not proof of artefact. The validator does not calculate BAM_SVQ or generate a REVIEW confidence tier; those are separate from the scores defined here.
