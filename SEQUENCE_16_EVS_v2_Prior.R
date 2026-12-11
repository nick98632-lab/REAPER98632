#!/usr/bin/env Rscript

PIPELINE_BUILD <- "SEQUENCE_JOURNAL_READY_2026-12-05_KP"

# =============================================================================
# SEQUENCE EVS manuscript pipeline: eigenvector splitting with view-specific
# power dispersion trends
# =============================================================================
# Run (from the repository folder):
#   Rscript SEQUENCE_16_power_trend_HC10_final.R                          (main analysis; validation off)
#   SEQUENCE_VALIDATION=1 Rscript SEQUENCE_16_power_trend_HC10_final.R   (with validation)
# Input: data/WTTS-Seq_2022.2_DE_raw_read_numbers.csv and
#   data/3aTWAS_genes_of_11_brain_disorders.csv; validation also reads
#   data/GSE151173_PAS_RAW_Table.txt.gz and
#   data/GSE100349_Expression_table_WTTS-seq_rat.txt.gz. Output:
#   exports/sequence_journal_ready (suffix _fixed5000 / _square for the
#   reference settings). The run writes to <output>_staging and replaces the
#   previous output only when it completes.
#
# ANALYSIS UNIT: each OrigID is one polyadenylation site (PAS). Gene symbols are
# annotation only. Comparisons: RT0 vs ZT6, RT2 vs ZT8, RT4 vs ZT10, RT8 vs ZT14
# (five animals per group). Views per comparison: Original (No EVS), EVS Lead
# (Leading Edge), EVS Rem (Remainder).
#
# ORDER OF THE ANALYSIS (per comparison, ten samples; PASs with zero reads in
# all ten are removed, no other filter):
#   1. Ranking: square root of DESeq2 normalized counts (SEQUENCE_RANK_ON); PCA within each condition; PASs ranked by
#      |PC1 loading|; ranks put on the half-normal scale
#      z = qnorm(1 - (rank - 0.5) / (2N)).
#   2. Split: Leading Edge = sqrt(z_trt^2 + z_ctl^2) >= R_k (circle) or the
#      union of the two top-k sets (square, the published rule). Remainder =
#      all other PASs.
#   3. k and p (SEQUENCE_EVS_K_METHOD=kp, default): Leading Edge = power mean
#      ((z_trt^p + z_ctl^p)/2)^(1/p) >= z(k). Corner k and curvature p are
#      chosen by the dispersion fit gain over a (k, p) grid, refined; then k is
#      moved, at that p, to the most BH calls within the band of k whose fit
#      gain is >= SEQUENCE_KP_FIT_BAND (0.99) of the maximum. The full fit-gain
#      grid is written as evidence (Table_EVS_KP_FitGain_*, Figure_EVS_KP_*).
#      SEQUENCE_EVS_K_METHOD = calls / pareto / fixed5000 give earlier rules.
#   4. DESeq2 on each view separately: own size factors, gene-wise dispersions,
#      own power trend, MAP dispersions, Wald test, BH within the view
#      (DESeq2 default independent filtering and Cook's flagging).
#   5. Shrinkage: apeglm (primary; SEQUENCE_SHRINK=ashr switches) and ashr are
#      both computed; each uses the Original's fitted prior for all three views.
#   6. Calls: Standard = BH < 0.10 and |shrunken LFC| >= 1; Strong = greaterAbs
#      (lfcThreshold 1) BH < 0.10 and |shrunken LFC| >= 1; Weak = lessAbs BH < 0.20,
#      |shrunken LFC| < 1 and HBFSS. HBFSS = |shrunken LFC| x [-log10(empirical p)]
#      > Htau = -log10(HCp), with empirical p from fdrtool (normal empirical
#      null) and HCp the higher-criticism threshold over the lowest 10% of
#      empirical p-values, per view.
#   0. Design checks before any analysis (Table_Design_Checks.csv).
#   7. Figures and tables; 3'aTWAS ortholog overlap.
#   8. Additional analyses: DESeq2-default and edgeR robust QL comparators,
#      the published analysis reproduced (raw- and normalized-count PCA, square
#      cut at k = 5,000; compared PAS by PAS, including the paper's Table 3),
#      APA (edgeR diffSpliceDGE), 3'aTWAS enrichment (Firth logistic),
#      40-sample time-course model, and validation (simulation, GSE151173
#      real-data null splits, leave one animal out per group, pooled-versus-
#      split bootstrap, external GSE100349 and GSE151173 replication, and the
#      yeast 48-replicate benchmark: data/WT_raw.tsv, data/Snf2_raw.tsv).
#   9. Run records (Run_Info: sessionInfo, package versions, input MD5s,
#      settings, renv.lock).
#
# ENVIRONMENT SETTINGS (defaults in brackets): SEQUENCE_EVS_K_METHOD [kp],
#   SEQUENCE_KP_FIT_BAND [0.99], SEQUENCE_EVS_SHAPE [power with kp], SEQUENCE_SHRINK [apeglm], SEQUENCE_EXTRA [1], SEQUENCE_VALIDATION [0, off],
#   SEQUENCE_SIM_REPS [10], SEQUENCE_SIM_BASE [RT4_ZT10], SEQUENCE_NULL_SPLITS
#   [60], SEQUENCE_STABILITY_SUBSETS [25], SEQUENCE_SPLIT_BOOT [19],
#   SEQUENCE_EXTERNAL [1], SEQUENCE_REPLICATION_SPLITS [10], SEQUENCE_YEAST [1],
#   SEQUENCE_YEAST_SUBSAMPLES [30], SEQUENCE_YEAST_NULL_SPLITS [30],
#   SEQUENCE_EXTERNAL_LIVER / SEQUENCE_EXTERNAL_WTTS [data/...],
#   (no further settings).
#
# METHODS TEXT: MANUSCRIPT_METHODS (below) is the manuscript Methods with its
# references; it is written to Methods_Manuscript.md in every run, followed by
# the settings and k of that run.
# =============================================================================

MANUSCRIPT_METHODS <- c(
  "# SEQUENCE EVS | Statistical methods",
  "",
  "**Eigenvector splitting with view-specific power dispersion trends**  ",
  "Methods accompanying `SEQUENCE_16_power_trend_HC10_final.R` (build SEQUENCE_JOURNAL_READY_2026-12-05_KP) · 5 December 2026",
  "",
  "This document describes the algorithm as implemented. Numerical results are written by the pipeline to the Summary_Tables folder and are not part of this text. The novel components are the eigenvector split (EVS) of the polyadenylation sites into a Leading Edge and a Remainder, the rule that chooses its corner k and curvature p from the dispersion structure and the number of discoveries, and the HBFSS score; the cited literature supports the constituent statistical methods, not EVS itself. Because EVS chooses its partition from the counts it tests, its false discovery rate (FDR) is not guaranteed by theory; it is assessed empirically by full-pipeline simulation and on real null data from an independent dataset (Validation).",
  "",
  "## Study design and input",
  "",
  "The data are the WTTS-Seq sleep-deprivation and recovery data of the published study (GEO GSE250324) [1, 2]. The analytical unit is a WTTS-Seq polyadenylation site (PAS), identified by OrigID [3]; gene symbols are annotations and are never used to collapse PASs before testing. The study is a 4 × 2 factorial time course: rats in recovery after sleep deprivation (R arms, treatment) sampled at 0, 2, 4 and 8 h of recovery, and undisturbed controls sampled at the same clock times (ZT6, ZT8, ZT10 and ZT14), five animals per arm (40 samples). Four prespecified pairwise comparisons are analysed: RT0 vs ZT6, RT2 vs ZT8, RT4 vs ZT10 and RT8 vs ZT14; the full design is also analysed jointly (Time-course model). Every step of a pairwise comparison uses only its ten samples. Within each comparison, PASs with zero reads in all ten samples are removed and every other PAS is retained; no further abundance filter is applied before testing. Rows with missing or non-numeric counts are removed; counts are checked to be finite and non-negative, and non-integer values would be rounded with a warning. Duplicate OrigIDs are made unique before analysis. Before any analysis, the pipeline checks that every arm has five distinct animals assigned to the right condition, that counts are non-negative integers and that the design matrix has full rank, and stops if any check fails. It also screens for duplicate or near-identical sequencing libraries (between-sample correlation of log counts of at least 0.9999 is flagged), which detects duplicated sequencing but does not by itself establish independence; independence rests on the design, one animal per sample. Reads, detected PASs and size factors per sample are tabulated.",
  "",
  "## Eigenvector ranking",
  "",
  "For ranking only, the comparison's ten samples are normalized by DESeq2's median-of-ratios size factors [4, 5] and square-root transformed (the choice of scale is explained under Ranking scale and negative binomial regimes). Within each condition, principal component analysis (centred, unscaled; prcomp) is applied to the five-sample PAS matrix and PASs are ranked by |PC1 loading|, rank 1 being the largest [6]. With N PASs in the comparison, each rank r is put on a common scale by the half-normal score z = Φ⁻¹(1 − (r − 0.5)/(2N)), so that z is largest for the top-ranked PAS.",
  "",
  "The Leading Edge is defined by two parameters, a corner k and a curvature p. With t = Φ⁻¹(1 − (k − 0.5)/(2N)), the score of rank k, a PAS is in the Leading Edge when the power mean of its two condition scores, M_p = ((z_trt^p + z_ctl^p)/2)^(1/p), is at least t [7]. M_p is the minimum for p → −∞, the geometric mean for p = 0, the quadratic mean for p = 2 and the maximum for p → +∞. Every boundary M_p = t passes through the corner (t, t), so for every p a PAS ranked within k in both conditions (joint) is in the Leading Edge and a PAS ranked below k in both conditions is in the Remainder. Only PASs ranked within k in one condition (disjoint) move with p: none join the Leading Edge for p → −∞, and all join for p → +∞, which is the published union of the two conditions' top-k sets (the square). For p = 2 the boundary is a quarter circle centred on the origin. All other PASs form the Remainder; the partition is exhaustive and disjoint. The ranking uses no condition contrast, test statistic, p-value or fold change, but it is computed from the counts that are tested.",
  "",
  "## Ranking scale and negative binomial regimes",
  "",
  "The scale on which PC1 is computed decides which PASs rank highest, because a PAS's loading grows with its variance on that scale. Under the negative binomial model a PAS with mean μ and dispersion α has count variance μ + αμ², and a transformation g changes this variance by approximately g′(μ)². On the count scale (normalized counts) the variance is μ + αμ², so ranking is dominated by the most abundant PASs. On the VST scale, which behaves like a logarithm at moderate and high counts, the variance is approximately 1/μ + α ≈ α, so ranking follows relative variability (dispersion) and the mean drops out. On the square-root scale the variance is approximately (1 + αμ)/4: the Poisson part of the variance becomes the same constant for every PAS, while the negative binomial excess remains proportional to the mean, so ranking follows dispersion times mean [8].",
  "",
  "The rationale for analysing the Leading Edge and the Remainder separately follows from the same model. The precision of a log₂ fold change depends on the squared coefficient of variation, 1/μ + α. For PASs with large means the counting term 1/μ is negligible and precision is set by the dispersion α, so an accurate dispersion trend is decisive; their gene-wise dispersion estimates are precise and rely little on the prior. For PASs with small means the counting term dominates, gene-wise dispersion estimates are noisy, and the trend and prior carry most of the information. A single trend fitted across both regimes places the prior centre poorly for both: it overstates the dispersion of abundant, less dispersed PASs, weakening their tests, and it shapes the low-mean part of the trend with PASs outside that range. Fitting each part's own trend and prior lets each regime be modelled on its own terms.",
  "",
  "The primary analysis ranks on the square-root scale, so that the Leading Edge is defined by dispersion times mean. Rankings on DESeq2's variance-stabilizing transformation (vst, blind = TRUE), on normalized counts and on raw counts are available as options (SEQUENCE_RANK_ON; see Software, output and reproducibility), each with its own choice of k and p; the reported results use the square-root ranking. For every analysis, Table_EVS_Trend_K reports the median mean, the median gene-wise dispersion and the median standard deviation, √(μ + αμ²), of the Leading Edge and of the Remainder, so that the regime each part occupies can be checked directly.",
  "",
  "## Dispersion model",
  "",
  "For PAS i in sample j, counts follow a negative binomial generalized linear model with mean μᵢⱼ = sⱼ qᵢⱼ, design ~ condition and variance μᵢⱼ + αᵢ μᵢⱼ² [4]. Gene-wise dispersions are estimated by Cox–Reid adjusted profile likelihood [9, 10]. The dispersion trend is α(μ̄) = a₀ + a₁ μ̄⁻ᵇ, where μ̄ is the PAS's mean of normalized counts. Substituted into the variance it gives μ + a₁μ²⁻ᵇ + a₀μ². With b = 1 this is DESeq2's parametric trend [4], in which a₁ is a variance component proportional to the mean (NB1) and a₀ one proportional to the squared mean (NB2) [11]. Estimating b lets the mean-dependent component take another power (the NB-P form [12]), so DESeq2's trend is the special case b = 1. The trend is fitted by DESeq2's rule for its parametric trend [4, 13]: the gamma deviance of the gene-wise estimates of at least 10⁻⁶ about the trend is minimized, PASs whose gene-wise-to-fitted ratio lies outside [10⁻⁴, 15] are excluded, and the fit is repeated until the excluded set no longer changes; three starting points (the b = 1 fit, b = 1.3 and b = 0.7) guard against a local minimum. A fit in which no start converges, or whose excluded set has not stabilized after 30 rounds, is flagged as non-converged; non-converged fits are not used to compare splits, and a view whose trend did not stabilize is marked in Table_Dispersion_Trends.",
  "",
  "The trend is fitted separately to each analysis view, so the Original, the Leading Edge and the Remainder each receive their own a₀, a₁ and b. For every view the b = 1 fit is computed alongside, and the reduction in deviance achieved by the free exponent (over the PASs inside the exclusion window of both fits) is reported with the coefficients in Table_Dispersion_Trends.csv; if the power fit fails, DESeq2's parametric trend is used and recorded. Final dispersions are DESeq2's maximum a posteriori estimates, shrunk toward the view's trend with the prior variance estimated from the deviations about that trend (Trend centre, below); PASs whose gene-wise estimate lies more than two residual standard deviations above the trend keep the gene-wise value [4].",
  "",
  "Trend centre. DESeq2's prior is normal on the log scale, log α_i ~ N(log α_tr(μ_i), τ²), so its centre is the median of the log dispersions, whereas the gamma-family fit places the trend at their arithmetic mean, higher by a factor of about e^(τ²/2) for a log-normal spread. The Cox–Reid adjusted estimates make the gene-wise dispersions approximately unbiased on the raw scale, which is the scale of this fit, so no correction for their sampling bias on the log scale (ψ(ν/2) − log(ν/2), about −0.13 for ν = 8 residual degrees of freedom) is required. With SEQUENCE_TREND_CENTRE = median, the fitted trend of each view is multiplied by e^(−τ²/2), with τ² the biological spread of the log dispersions about the trend, so that the trend sits at the centre of the prior. τ² is estimated as DESeq2 estimates its prior variance [4]: the squared median absolute deviation of the log residuals, log α̂_i − log α_tr(μ_i), minus the sampling variance of a log gene-wise estimate, trigamma(ν/2), with ν the residual degrees of freedom (ν = 8 and trigamma(4) = 0.284 for 5 versus 5). The same τ² is used as the prior variance in the shrinkage step, so that the trend and the width of the prior describe the same distribution. DESeq2 bounds its prior variance below at 0.25, a guard for designs with so few residual degrees of freedom that the estimate is not positive; the bound is not estimated from the data, so the estimate is used in its place. A τ² ≤ 0 is not a small spread but a failed estimate (the sampling variance exceeds the observed spread), and a view in which that occurs uses DESeq2's default prior variance; with ν = 8 this does not occur in any view (Table_Dispersion_Trends). The change matters only for a view whose τ² is below 0.25, where the bound would replace the estimate with a wider prior and shrink less than the data support. At 4 h this is the Leading Edge alone (τ² = 0.185), whose high-mean PASs scatter least about their trend; for the Original (0.54) and the Remainder (0.35) the prior variance is the value DESeq2 uses. The dispersion-outlier rule, which uses the observed spread, is unchanged, and the calls search of the k–p cut scores each candidate split with the same prior. This placement (median) is used for every view in the primary analysis; mean reproduces DESeq2's placement and prior variance. The two placements are compared on data where the truth is known (SEQUENCE_TREND_BENCH = 1; Original analysis only): 5-versus-5 yeast subsamples scored against the held-out replicates, yeast wild-type null splits and GSE151173 same-time-point null splits, reporting calls, false discovery proportion and power for each (Table_Trend_Centre_Benchmark). Each view's τ² and factor are written to Table_Dispersion_Trends.",
  "",
  "## Choice of k and p",
  "",
  "k and p are chosen per comparison in two stages: the dispersion structure chooses the curvature and the region of k, and within that region the k giving the most discoveries is taken.",
  "",
  "Dispersion fit. Size factors (median of ratios) and gene-wise dispersions are estimated on the ten samples, and PASs with gene-wise dispersion of at least 10⁻⁶ and a positive mean are used. For a candidate split, the trend above is fitted to all usable PASs, to the Leading Edge and to the Remainder, and each fit's loss is D = Σᵢ ρ(yᵢ/fᵢ), with yᵢ the gene-wise and fᵢ the fitted dispersion and ρ(r) = r − log r − 1 (the unit gamma deviance [13]) evaluated with r held to [10⁻⁴, 15]. This is the window used in fitting, so a PAS outside it adds a constant and influences no fit; at the fit's fixed point, D is the loss the trend fit minimizes. The fit gain is S(k, p) = D_all − D_LE − D_REM, the reduction in loss from describing the dispersions by two trends rather than one. S is evaluated on the grid k = 500, 1,000, …, min(15,000, ⌊N/2⌋) and p ∈ {−∞, −8, −4, −2, −1, −0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, +∞}; splits leaving fewer than 500 usable PASs on either side are excluded. Around the maximum, p is refined in steps of 0.1 between its grid neighbours (when finite), then k in steps of 100 and 25 at that p. The maximum gives the curvature p* and the fit-gain corner k_fit. The complete grid is written to Summary_Tables (Table_EVS_KP_FitGain) and shown in Figure_EVS_KP_FitGain: the fit-gain surface over (k, p) with the best fit marked (A), the fit gain over k at p* with the band shaded (B), and the BH calls of the candidate k values inside the band with the chosen k marked (C), so that both steps of the choice can be inspected.",
  "",
  "Discoveries. At p*, S is also evaluated for k in steps of 250, and the fit band is the contiguous range of k around k_fit whose fit gain is at least 99% of the maximum (SEQUENCE_KP_FIT_BAND; 1 uses the fit gain alone). Every candidate k is checked directly: its fit gain at p* is computed, and a candidate below 99% of the maximum is excluded even inside the band. For a candidate k that passes, the Leading Edge and the Remainder are each analysed exactly as described under Differential PAS abundance up to the BH step (own size factors, gene-wise dispersions, power trend, MAP dispersions, Wald test, BH within the part, with the Original's independent-filtering cut), and the PASs with BH-adjusted p < 0.10 in the two parts are counted together. A candidate is excluded if either part's power trend fails (no Nelder–Mead start converges), so that a failed or fallback trend cannot inflate the count. Starting from k_fit, k is evaluated on a grid of step 500 across the band, then moved from the best k to k − s or k + s while either gives more discoveries (the larger if both), with s = 250, 100, 50, 25, 10 and 5 in turn, never leaving the band. BH calls are counted rather than Standard calls because shrinkage at every candidate would be prohibitively slow; the counts with |MLE log₂FC| ≥ 1 are recorded alongside (Table_EVS_Calls_K_Scan). The chosen k, p*, k_fit, the band, the calls and the Leading Edge and Remainder sizes are written to Table_EVS_Trend_K. The chosen split is drawn as a split map (Figure_EVS_KP_Split): every PAS on the two conditions' |PC1| loadings (A) and on their rank scores (B), coloured by side and by joint or disjoint class, with the boundary M_p = t and its corner. Shrinkage and the Standard, Strong, Weak and HBFSS calls are computed only at the chosen split. Because the final k is chosen to maximize discoveries, the same rule is applied unchanged in every validation re-analysis, so that the estimated FDR includes the effect of this choice. Earlier rules can be run instead (SEQUENCE_EVS_K_METHOD = calls, pareto or fixed5000; fixed5000 is the published k = 5,000 square).",
  "",
  "## Differential PAS abundance",
  "",
  "For each comparison, three views are analysed with DESeq2: the Original (all PASs, no EVS), the Leading Edge and the Remainder [4]. Each view receives its raw counts and is analysed independently: its own median-of-ratios size factors, gene-wise dispersions, power trend and MAP dispersions, and a Wald test of the treatment coefficient (control as reference; betaPrior = FALSE). Benjamini–Hochberg (BH) adjustment is applied within each view [14], with DESeq2's default Cook's-distance flagging of outlying samples [15] and independent filtering on the mean of normalized counts [16]. Independent filtering removes low-mean PASs, which have little power, before BH; DESeq2 chooses the cut on the mean as the one that maximizes the number of BH discoveries at α. Chosen separately in each view, the cut depends on that view's mean distribution rather than on which PASs can be tested: the Leading Edge has few near-zero PASs, so the search continues into PASs with real power (at 4 h it cut the Leading Edge at a mean of 11.3, removing 31% of the part including 33 PASs with p < 0.01, against 1.8 in the Original and the Remainder). The cut is therefore chosen once per comparison, by DESeq2's own rule, on the Original (all PASs), and the same PASs (Original mean of normalized counts at or above the cut) are tested in every view; the Original's results are DESeq2's defaults. Standard, Strong and Weak each use the Original's cut for their own test, and the cuts are reported in Table_Independent_Filtering. Filtering does not affect HBFSS, which uses the empirical p-values of all PASs.",
  "",
  "Three tests are reported for every view. Standard: ordinary two-sided Wald test, BH < 0.10, and |shrunken log₂ fold change| ≥ 1. Strong: DESeq2's test of |log₂FC| > 1 (lfcThreshold = 1, altHypothesis = greaterAbs), BH < 0.10, and |shrunken log₂FC| ≥ 1 [4]. Weak: DESeq2's test of |log₂FC| < 1 (altHypothesis = lessAbs), whose p-value is the larger of the two one-sided p-values, an intersection–union test [17, 18]; Weak support requires BH < 0.20 and |shrunken log₂FC| < 1, and a final Weak call additionally requires HBFSS significance (below). Strong and Weak test composite null hypotheses on the effect size, following Love et al. [4]. Strong (H₀: |β| ≤ 1) rules an effect in: rejection shows that the change exceeds |log₂FC| = 1. Weak (H₀: |β| ≥ 1) rules an effect out: rejection shows that the change is too small to matter. Failure to reject either null is not evidence of the opposite; it means the data do not resolve whether the effect is above or below the boundary. Standard and Strong calls cannot overlap Weak calls, which the pipeline checks.",
  "",
  "Log₂ fold changes are shrunk for the effect gates, HBFSS and figures with apeglm; shrunken values never define p-values. apeglm uses a heavy-tailed Cauchy prior whose scale is estimated adaptively, designed to remove noise from imprecise estimates while preserving large differences, and outperforms DESeq2's original normal-prior shrinkage [19]. The prior is fitted separately in each view: the Original, the Leading Edge and the Remainder each fit their own apeglm prior scale from their own PASs, because a prior describes the distribution of effects in the data it is applied to, and the two parts of the split are distinct populations; with SEQUENCE_SHARED_PRIOR = 1, the scale fitted on the Original is instead reused for the Leading Edge and Remainder (apeAdapt = FALSE). The fitted scales are written to Table_Shrinkage_Prior.csv. apeglm assumes that the fold changes across PASs follow one unimodal, symmetric distribution [19]. Whether the two parts of the split are better described by separate Cauchy priors is tested for each comparison on the same data, the Leading Edge and Remainder maximum-likelihood log fold changes and standard errors: the Cauchy scale is fitted by maximum marginal likelihood (each PAS's estimate integrated over the prior on a grid), once for all PASs and once per part, and the gain in log likelihood is compared with χ² on 1 degree of freedom (Table_Cauchy_Prior_Fit). This comparison is descriptive; apeglm estimates its own scale by its adaptive method. As a sensitivity check (SEQUENCE_ASHR = 1), ashr shrinkage with a fitted mixture-of-normals prior (mixcompdist = normal, method = shrink, as in DESeq2's lfcShrink with type = ashr) [20] can be computed alongside, and Standard calls under it are then reported as Std_ashr. Shrinkage estimators are designed for estimating and ranking effect sizes rather than for testing; the Strong call is the formal test of |log₂FC| > 1. apeglm reports the posterior mode, found by numerical optimization (L-BFGS) [19]. At low counts, particularly with near-zero counts in one group, the posterior of the log₂ fold change under the Cauchy prior can have two peaks, one near zero (from the prior) and one near the maximum-likelihood estimate (from the data); apeglm's simulations did not include expected counts below 10 [19]. To check the reported mode, apeglm's objective is evaluated on a grid of log₂FC (−12 to 12 in steps of 0.05) for every PAS: the negative binomial log likelihood with the view's size factors and final dispersions, the Cauchy prior with the view's apeglm scale on the fold change, and apeglm's weak Normal(0, 15²) prior on the intercept (natural-log scale) [19]. At each fold change the intercept is maximized, so the highest point over the grid is apeglm's joint posterior mode; for posterior probabilities and the mean, the intercept is integrated out by the Laplace approximation, so these are approximate marginal posterior quantities. Every PAS is evaluated, because HBFSS uses empirical p-values and any PAS can reach a call. The calculation matches the two-group design used here (~ condition); a design with further covariates would require them to be integrated out as well. Where the posterior has two peaks (the second at least 10% as high as the first) and apeglm's estimate lies more than 0.5 log₂ units from the highest peak, the optimizer has returned the lower peak, and the shrunken fold change is set to the highest peak, the posterior mode that apeglm is defined to report. The value apeglm returned is kept (lfc_apeglm_optimizer) and the PAS is flagged (apeglm_mode_corrected). A second, related problem occurs when the posterior has a spike near zero from the prior and a broad hump from the data of nearly equal height: the mode then jumps from one to the other for a small change in dispersion, while the posterior itself changes little. The stability of the mode is therefore checked for every PAS by recomputing it with the PAS's final dispersion moved down and up by one posterior standard deviation of its logarithm, sqrt(1/(1/v_s + 1/τ²)), where v_s = ψ₁((m − p)/2) is the sampling variance of the log gene-wise estimate that DESeq2 uses [4] and τ² is the view's dispersion prior variance (Dispersion model). The perturbation is the uncertainty of the dispersion estimate itself, not a chosen tolerance. Where the mode moves by more than 0.5 log₂ units, the same tolerance as the two-peak correction, the mode does not describe the posterior reliably, and the shrunken fold change is set to apeglm's posterior mean (flagged apeglm_mode_unstable; the mode is kept as lfc_apeglm_mode). The posterior mean changes smoothly with the dispersion; it is the Bayes estimate under squared-error loss and the summary that DESeq2's lfcShrink reports with ashr [20]. PASs already corrected for two peaks keep the highest peak, because the mean of a two-peaked posterior falls between the peaks where there is little probability. All other PASs keep apeglm's mode. The rule uses only the posterior, never significance, and leaves p-values, BH and the HBFSS threshold unchanged; because at most unstable PASs the posterior mean lies further from zero than a mode at the spike, the rule mainly adds calls, so the Standard and HBFSS calls with the mode kept are also reported (standard_flag_mode_only, hbfss_flag_mode_only; Table_HBFSS_Groups) and their error rates are compared in the validation. For every PAS the full results also report P(|log₂FC| > 1), which integrates over both peaks, the posterior mean and the highest peak (post_p_abs_lfc_gt1, post_mean_lfc, post_mode_lfc, posterior_bimodal), and the modes at the lower and higher dispersion (post_mode_lfc_disp_low, post_mode_lfc_disp_high, post_mode_shift). At 4 h before this correction, 42 PASs in the Original and 35 under EVS had a reported |log₂FC| below 1 although more than 90% of their posterior probability lay beyond |log₂FC| = 1; all were BH-significant, and all but two had two-peaked posteriors. No PAS showed the reverse. A PAS whose fold change is not resolved above or below 2-fold at the 95% level, 0.05 < P(|log₂FC| > 1) < 0.95, is flagged (posterior_lfc_unresolved), the same logic as the Strong and Weak tests. With five animals per group most Standard calls are in this class, as expected when a point estimate passes |log₂FC| ≥ 1 without the posterior placing 95% of its mass beyond it; the flag does not mark a call as weak. Such a PAS with a single-peaked posterior can cross the threshold between analyses when its dispersion estimate changes; this is genuine sensitivity of the estimate, not an optimization error. For each comparison, the Standard calls that differ between the Original and EVS are attributed to a change in BH significance, a two-peak correction, an unstable mode reported as the posterior mean, a fold change not resolved at the 95% level, or another cause, and the number of Standard calls in each view whose fold change is not resolved is reported (Table_Shrinkage_Stability).",
  "",
  "## Empirical null, higher criticism and HBFSS",
  "",
  "Within each view, the finite Wald statistics are supplied to fdrtool (statistic = normal, cutoff method fndr), which fits an empirical null distribution and returns empirical p-values [21, 22]; these are kept separate from DESeq2's p-values. Higher criticism scores (fdrtool hc.score) are computed on the sorted empirical p-values and maximized over the smallest ⌈0.10 n⌉ of them [23, 24]; the empirical p-value at the maximum is the view's threshold HCp, cross-checked against fdrtool's hc.thresh (α₀ = 0.10). A non-positive maximum gives no threshold and no HBFSS calls in that view. For each PAS, HBFSS = |shrunken log₂FC| × [−log₁₀(empirical p)], and a PAS is HBFSS-significant when HBFSS > Hτ = −log₁₀(HCp) × c, with c = 1. HCp is used only to set Hτ and is not applied as a second gate. HBFSS is a prioritization score without a claimed FDR. Overlap is the number of HBFSS-significant PASs that also meet Standard, Strong or Weak support; it is a comparison quantity, not a separate test.",
  "",
  "Rationale for HBFSS. Selecting PASs by a p-value threshold combined with a separate fold-change threshold is ad hoc [25]. Xiao et al. instead combined fold change and statistical significance into a single score, the π-value (|log fold change| × [−log₁₀ p]), which, compared with existing methods, selected differentially expressed genes more robustly, with the largest area under the receiver operating characteristic curve, and which they also applied to gene set enrichment analysis [25]. HBFSS has the same form, with each component estimated from the data. The fold change is apeglm's Bayesian shrunken estimate, which pulls imprecise estimates toward zero so that noise cannot produce a high score. The p-value is taken against an empirical null, which corrects a theoretical null that is too narrow or too wide. The threshold Hτ is set by higher criticism from the view's own p-values. The boundary is therefore hyperbolic: a large effect passes with moderate significance, and a small effect only with strong significance, so the score is sensitive to large changes and specific for small ones. The shrinkage is designed to attenuate false discoveries, and the empirical null both false discoveries and false non-discoveries. No threshold is chosen for any data set; the design constants (c = 1, the higher-criticism search over the smallest 10% of p-values, α₀ = 0.10) are fixed in advance.",
  "",
  "Interpretation of the calls. Standard applies BH < 0.10 and |shrunken log₂FC| ≥ 1 as two separate thresholds, a rectangular rejection region in which a highly significant PAS whose shrunken log₂FC lies just below 1 is treated like a null PAS. HBFSS replaces the rectangle with the hyperbolic boundary |log₂FC| × [−log₁₀(empirical p)] = Hτ, on which significance and effect size trade off continuously. The composite-null tests then classify each HBFSS-significant PAS: Strong support (effect ruled in, |log₂FC| > 1), Weak support (effect ruled out as too small to matter; with HBFSS, a final Weak call), or neither. A PAS in the last group, flagged hbfss_unresolved in the full results, has an HBFSS signal and an effect size that the composite-null tests do not resolve: it is not shown to exceed |log₂FC| = 1, but it cannot be dismissed as too small to matter. The PASs that HBFSS adds to Standard are of two kinds, both at a corner of Standard's rectangle that the hyperbola does not cut: PASs borderline on fold change, which pass BH but whose shrunken |log₂FC| lies below 1 and which are not shown to be too small to matter (no Weak support); and PASs borderline on significance, whose shrunken |log₂FC| is at least 1 but whose BH-adjusted p is 0.10 or above. Both are flagged in the full results (hbfss_borderline_lfc, hbfss_borderline_sig), and each view's counts of Standard and HBFSS calls, their overlap, the two borderline groups, Strong, Weak and unresolved calls are written to Table_HBFSS_Groups.",
  "",
  "## PCA summaries",
  "",
  "PCA figures use the same matrix that EVS ranks (by default the square root of DESeq2 normalized counts), without further transformation. For the Original, Leading Edge and Remainder, PCA over all samples of the comparison reports the share of variance on PC1 and PC2, the PC1 eigenvalue relative to the Original's, the share of the Original's squared PC1 loadings carried by the view's PASs (Leading Edge and Remainder shares must sum to 100%, which the pipeline checks), and treatment–control separation in the PC1–PC2 plane (centroid distance divided by the pooled within-group root-mean-square distance).",
  "",
  "## Figures",
  "",
  "Volcano plots show the shrunken log₂ fold change against −log₁₀(empirical p) for every view of a comparison on a common vertical scale. Standard, Strong, Weak and HBFSS calls are drawn as separate markers (Standard green diamond, Strong red square, Weak blue triangle, HBFSS purple star); Standard, Strong and Weak calls are decided by their own DESeq2 tests and only placed on these axes for comparison. The HBFSS boundary, −log₁₀ p = Hτ/|log₂FC|, the HCp line and the |log₂FC| = 1 lines are drawn, and at most ten called PASs per panel are labelled by gene symbol. Further figures show the PCA summaries, each PAS's position on the two conditions' |PC1| loadings and on their rank scores, coloured by EVS class, with the chosen boundary and the ten Leading Edge Standard calls with the largest loading labelled by gene (Figure_EVS_KP_Split), discovery counts, 3′aTWAS overlap, APA (Figure A1), 3′aTWAS enrichment (Figure T1), the time-course model (Figure C1), the simulation (Figure V1) and the yeast ROC benchmark (Figure V4).",
  "",
  "## 3′aTWAS overlap",
  "",
  "Genes from the 3′UTR alternative polyadenylation transcriptome-wide association study (3′aTWAS) of 11 brain disorders [26] are mapped from human to rat with babelgene, which compiles orthology assertions from the HGNC Comparison of Orthology Predictions (at least one supporting source; all matches retained) [27]. Human symbols that match a rat WTTS gene symbol up to capitalization are added; every mapping records its source (babelgene or symbol). For every comparison and view, mapped genes are intersected with the Standard, Strong, Weak and HBFSS calls, and the tables report the human and rat symbols, the number of TWAS records and transcripts, the number of WTTS PASs in the gene and the supporting methods. Overlap is corroboration, not causal evidence, and no TWAS result is used to choose any setting.",
  "",
  "## Alternative polyadenylation",
  "",
  "APA is analysed separately from PAS abundance. Gene units are gene symbol, chromosome and strand, and PASs are ordered along the direction of transcription by peak coordinate. For each comparison, PASs of the Original analysis are used, with offsets from its DESeq2 size factors, in edgeR quasi-likelihood negative binomial models with robust dispersion estimation [28–32]. (i) Usage: for genes with at least two PASs, diffSpliceDGE tests each PAS against the gene's other PASs; gene-level p-values are Simes combinations [33], with BH across genes. (ii) Direction: within each gene, the two most used PASs with a mean normalized count of at least 5 each form a proximal/distal pair. RED is the treatment log₂ fold change of the distal PAS minus that of the proximal PAS, tested by diffSpliceDGE's gene-level test of the pair, with BH across genes (FDR < 0.10). Positive RED is a shift toward the distal site (longer 3′ end) and negative RED a shift toward the proximal site; whether either PAS lies in the Leading Edge is reported.",
  "",
  "## 3′aTWAS enrichment",
  "",
  "For each comparison, a gene-level outcome is regressed on the 3′aTWAS indicator (gene mapped from a 3′aTWAS gene, as above) by Firth's penalized-likelihood logistic regression (logistf), adjusting for log(1 + number of PASs) and log(1 + mean normalized count), with profile penalized-likelihood 95% intervals for the odds ratio [34, 35]. If logistf cannot be installed, ordinary logistic regression with Wald intervals is used and labelled as such. Outcomes are differential APA (any gene unit with Simes FDR < 0.10) and a Standard call at any PAS of the gene, for the Original and for EVS (Leading Edge or Remainder), on one background: rat genes with a human ortholog in babelgene, or every annotated gene if that list is unavailable. A test with fewer than 10 genes, or without both outcomes or both indicator values, is reported as not estimable. BH is applied across all comparisons and outcomes.",
  "",
  "## Time-course model",
  "",
  "All 40 samples are analysed in one DESeq2 model, ~ time + condition + time:condition, in which time is the recovery time point with its own control group [4]. Experiment-wide size factors, the power trend and MAP dispersions are estimated as above for all PASs with any reads. The time-varying recovery effect is the likelihood-ratio test against ~ time + condition. The recovery effect at each time is the Wald test of the condition coefficient plus that time's interaction coefficient. Each set of tests is BH-adjusted (BH < 0.10). This model uses one dispersion population and is not used to choose any EVS setting.",
  "",
  "## Comparator methods",
  "",
  "Each comparison is also analysed with DESeq2 at its default settings (DESeq: own size factors, parametric trend, MAP dispersions, Wald test, independent filtering and Cook's flagging, the primary shrinkage with its own fitted prior) [4, 19, 20] and with edgeR robust quasi-likelihood (TMM normalization, robust empirical Bayes dispersions, quasi-likelihood F-test) [28–32, 36]. Both receive the Standard rule (BH < 0.10 and |log₂FC| ≥ 1, with shrunken fold changes for DESeq2 and edgeR's unshrunken fold changes). Calls and their overlap with the Original and EVS Standard calls are reported; the comparators are also applied in every external analysis below.",
  "",
  "## Comparison with the published analysis",
  "",
  "The published analysis [1] is reproduced as published for every comparison, so that its sites can be compared with the current analysis PAS by PAS. Within each condition, PCA (centred, unscaled) is applied to the five samples; the 5,000 PASs with the largest |PC1 loading| per condition are taken, and the union of the two conditions' sets forms the Leading Edge (square cut), all other PASs the Remainder. PCA is applied to the raw counts, as in the published analysis. Each part is analysed with DESeq2 at its default settings and apeglm with its own adaptive prior [4, 19], and Standard = BH < 0.10 and |apeglm log₂FC| ≥ 1. DESeq2's default dispersion fit is parametric, which DESeq2 replaces by its local fit when the parametric fit fails; the fit actually used in each part is recorded. The published study reported the Remainder, the PASs left after the high-variation PC1 PASs were removed [1]; the Leading Edge is analysed and reported here for completeness. For each comparison, the Leading Edge size, Standard calls in each part and their overlap with the current Original and EVS Standard calls (shared, published only, current only) are reported, and the 11 sleep-pressure PASs in 3′aTWAS genes listed in Table 3 of the published study are traced through every analysis (Table_Published_Table3_Sites.csv).",
  "",
  "## Validation",
  "",
  "Every validation analysis re-runs the complete procedure on its own counts (square-root ranking, k and p by the selected rule, the split, the three DESeq2 analyses with shrinkage priors as in the primary analysis (each view its own by default), and the tests); no ranking, k or dispersion is reused from the observed data. Label permutation of the observed data is not used, because permuting animals within a comparison dilutes real treatment effects without removing them.",
  "",
  "(1) Simulation. Counts are drawn from the fitted Original model of one comparison (RT4 vs ZT10 by default): PAS means, size factors, and log dispersions drawn from a normal distribution centred on the fitted trend with the prior variance used in the analysis. A sample-level effect shared by the PASs of one gene (SD 0.10 on the log scale) induces dependence. Scenarios: no true changes; and 6% of PASs changed (|log₂FC| = 0.5, 1 and 2, 2% each, random sign) with one dispersion population, with the Leading Edge and Remainder trends as fitted, with continuous heterogeneity (an extra PAS-level log-dispersion shift, SD 0.8), and with the two populations assigned at random plus a latent sample factor on 10% of PASs that dominates PC1. Ten data sets per scenario by default. For the Original and EVS, the empirical FDR is the mean false discovery proportion of the Standard call (zero when there are no calls), with an empirical-Bernstein 95% interval, which keeps a non-zero width when every proportion is zero [37]. Power (share of true changes called) is reported overall and by effect size, with mean ± 1.96 SE; the same quantities are reported for BH < 0.10 without the fold-change gate, for HBFSS calls, and for Standard and HBFSS calls with the mode kept at unstable-mode PASs, so the effect of the posterior-mean rule on error and power is measured directly. The design follows Morris et al. [38].",
  "",
  "(2) Real-data null. Wild-type mouse liver 3′ mRNA-seq (GEO GSE151173; six animals at each of six time points) [39, 40]. At each time point the six animals are split three versus three in all 10 distinct ways (60 splits). Genotype, time and tissue are identical, so every call is false. Reported per split and summarized per time point for the Original, EVS and both comparators: Standard calls, BH calls and the share of p-values below 0.05, and, for the Original and EVS, HBFSS calls and the Standard and HBFSS calls with the mode kept at unstable-mode PASs.",
  "",
  "(3) Stability. For each comparison, every subset that leaves out one treated and one control animal (25 subsets) is re-analysed. Reported: k, Leading Edge size, its Jaccard similarity with the full-data Leading Edge, and the share of full-data EVS Standard calls reproduced (median and 2.5–97.5% range).",
  "",
  "(4) Pooled versus split. Whether the data support two dispersion populations at all is tested by a parametric bootstrap of the complete adaptive procedure, because k is chosen and the ranking is learned from the data, so the fit gain has no standard reference distribution [41]. The statistic T is the largest fit gain S(k, p) over a coarse grid with the primary analysis's power-mean boundary (k in steps of 500; p ∈ {−∞, 0, 1, 2, 3, 4, 8, +∞}), searched identically for the observed and every simulated data set. B data sets (19 by default) are simulated from the comparison's fitted Original model under one dispersion population: DESeq2's fitted means (so true condition effects are kept), size factors and design, with log dispersions drawn from a normal distribution centred on the Original trend with DESeq2's prior variance. Each data set is re-ranked (square-root ranking, per-condition PC1) and re-scanned over the same (k, p) grid; dispersions are simulated about the Original's trend with the prior variance used in the analysis. With B_ok successful replicates (at least 80% required), p = (1 + #{T* ≥ T_obs})/(B_ok + 1) [42], and two populations are supported when p ≤ 0.05. EVS is reported whatever the result.",
  "",
  "(5) External data. The frozen procedure, with nothing changed after these data were seen, and both comparators are applied to two independent public datasets. Sample identities, group sizes, unique PAS identifiers and integer counts are checked first. GEO GSE100349 (rat WTTS-seq, the same protocol and species as the primary study; Control versus OB, four animals per group; an unlabelled total row is removed) [43] has no known truth; reported are each method's calls, k* and the bootstrap test (4). GSE151173 wild-type ZT14 versus ZT02 (antiphase, prespecified) is analysed with all six animals per time point. It is also used for replication with independent animals: the animals are divided into two disjoint halves of three plus three (10 random divisions by default). Each method is applied to half A, and half B supplies a reference defined independently of EVS, the PASs called at BH < 0.10 by both DESeq2 default and edgeR. Reported for Standard and BH calls: the share of the reference recovered in half A, and the share of half-A calls with the same sign and p < 0.05 in half B under both comparators. The reference is built from conventional methods and can favour them; it is not ground truth.",
  "",
  "(6) Benchmark with independent truth. The 48-replicate yeast experiment (Saccharomyces cerevisiae wild type versus Δsnf2, gene-level counts for 7,126 features; ENA PRJEB5348) [44, 45] is used to measure false discoveries and power on real data. The replicates rejected by the original authors' quality control are removed (wild type 21, 22, 25, 28, 34 and 36; Δsnf2 6, 13, 25 and 35), leaving 42 and 44 clean replicates [44]. In each of 30 repetitions (default), five replicates per condition are drawn and every method is applied to them; the truth is defined from the held-out replicates (37 and 39), so it is independent of the data tested, as the genes at BH < 0.05 in both DESeq2 default and edgeR robust quasi-likelihood, with a large-effect subset at |log₂FC| ≥ 1. A call is false when its gene is not in the truth or its sign disagrees. Reported for Standard and BH calls: the empirical FDR (with an empirical-Bernstein interval [37]) and power overall and for large effects. For the Original and EVS, the same subsamples also evaluate HBFSS, in the manner of Xiao et al.'s receiver operating characteristic (ROC) comparison of the π-value [25]. Each gene is ranked by three scores: the HBFSS score relative to its view's threshold Hτ, significance alone (−log₁₀ p) and fold change alone (|shrunken log₂FC|); for each score the ROC curve (sensitivity, the share of true changes found, against 1 − specificity, the share of genes outside the truth that are called) and its area are averaged over subsamples (Table_Yeast_ROC, Table_Yeast_AUC). The Standard, BH and HBFSS calls are placed on the curves as operating points, and the share of false calls, sensitivity and specificity are reported for HBFSS calls, the calls HBFSS adds to Standard and their two borderline groups, and Weak calls, and for the calls with the mode kept at unstable-mode genes and the calls the posterior-mean rule adds (Table_Yeast_HBFSS_Groups; Figure V4). These show whether the PASs that HBFSS adds at the corners of Standard's rejection region are true changes. In addition, 30 sets of ten clean wild-type replicates are split five versus five, where every call is false. The truth is built from conventional methods and can favour them, and these data are whole-transcript gene counts with near-constant dispersion [44], so they test whether EVS keeps error control and power on data with little dispersion heterogeneity rather than its gains on PAS data.",
  "",
  "## Software, output and reproducibility",
  "",
  "The pipeline runs in R with DESeq2, apeglm, fdrtool, edgeR, logistf, babelgene and, optionally, ashr [4, 19–21, 27, 32, 34]. Settings are read from environment variables: SEQUENCE_EVS_K_METHOD (kp, default; calls; pareto; fixed5000), SEQUENCE_KP_FIT_BAND (0.99), SEQUENCE_COMPARISONS (all four by default; a subset is written to its own output folder), SEQUENCE_RANK_ON (sqrt, default: square root of DESeq2 normalized counts, on which a PAS's negative binomial variance is about (1 + αμ)/4 so that PC1 orders PASs by dispersion times mean; vst, DESeq2's blind variance-stabilizing transformation; norm, DESeq2 normalized counts; raw, raw counts, as in the published analysis) and SEQUENCE_SHARED_PRIOR (0, default: each view fits its own apeglm prior; 1 reuses the Original's for the Leading Edge and Remainder), SEQUENCE_ASHR (0; 1 adds ashr shrinkage as a sensitivity check), SEQUENCE_EXTRA (1; 0 skips the published reproduction, comparators, APA, 3′aTWAS enrichment and the time course), SEQUENCE_TREND_CENTRE (median, default; mean), SEQUENCE_TREND_BENCH (0; 1 runs the trend-centre benchmark, with SEQUENCE_TB_SUBSAMPLES and SEQUENCE_TB_NULL, 20 each), each non-default setting written to its own output folder, SEQUENCE_SHRINK (apeglm, default; ashr), SEQUENCE_EXTRA, SEQUENCE_VALIDATION (0, off; 1 runs the validation stages, which run after the additional analyses and so require SEQUENCE_EXTRA = 1), SEQUENCE_SIM_REPS (10), SEQUENCE_SIM_BASE (RT4_ZT10), SEQUENCE_NULL_SPLITS (60), SEQUENCE_STABILITY_SUBSETS (25), SEQUENCE_SPLIT_BOOT (19), SEQUENCE_EXTERNAL (1), SEQUENCE_REPLICATION_SPLITS (10), SEQUENCE_YEAST (1), SEQUENCE_YEAST_SUBSAMPLES (30), SEQUENCE_YEAST_NULL_SPLITS (30), SEQUENCE_EXTERNAL_LIVER and SEQUENCE_EXTERNAL_WTTS (paths of the GSE151173 and GSE100349 count tables). Random numbers use fixed seeds. Each run writes into a staging directory that replaces the previous output directory (exports/sequence_journal_ready, with suffixes for the reference settings) only after the run completes, so a failed run leaves earlier results intact. The directory holds per-view result tables for every PAS, significant-site and method-count tables, the k-search tables, the apeglm prior scales, figures, a self-contained figure gallery (one HTML file with every figure embedded) and two ZIP archives. A Run_Info folder records sessionInfo(), every loaded package with its version and source, the size and MD5 checksum of every input file, the settings, seed and run time, and an renv lockfile (renv.lock, restorable with renv::restore()) when renv is installed [46]. Raw data, annotations, TWAS inputs and code are never modified.",
  "",
  "## Limitations",
  "",
  "EVS chooses its partition and k from the counts it tests, and the Leading Edge and Remainder are BH-adjusted separately, so the nominal FDR of EVS is not guaranteed by theory; it rests on the empirical validation, whose precision depends on the number of simulated data sets and null splits. The simulation uses parameters fitted to one comparison. The real-data null comes from another species, tissue and protocol, with three animals per group. The external rat dataset has four animals per group and no known truth, and neither external dataset is a sleep-deprivation study, so they test error control and reproducibility rather than the biological findings. The pooled-versus-split bootstrap with 19 replicates can reach p = 0.05 only when no replicate equals or exceeds the observed statistic. For low-count PASs the posterior of the shrunken fold change can have two peaks, or a spike and a hump of nearly equal height; the mode apeglm's optimizer returns is checked and corrected, and an unstable mode is replaced by the posterior mean (Differential PAS abundance). The posterior-mean rule mainly adds calls; its effect on error is measured in the validation rather than guaranteed. PASs whose stable posterior lies across |log₂FC| = 1 remain sensitive to their dispersion estimate, and their Standard call can change between analyses (flagged, Table_Shrinkage_Stability). The time-course model uses one dispersion population. Without a transcript annotation, APA shifts are reported as distal/proximal switching rather than 3′UTR lengthening or shortening. The 10% and 20% FDR levels are prespecified. The corner k is chosen within the fit band by the number of BH discoveries (Choice of k and p), a rule applied identically in validation; no 3′aTWAS result, published site or other biological outcome was used to choose any setting.",
  "",
  "# References",
  "1. Flores CC, Pasetto NA, Wang H, Dimitrov AG, Davis JF, Jiang Z, Davis CJ, Gerstner JR. Sleep and diurnal alternative polyadenylation sites associated with human APA-linked brain disorders. npj Biological Timing and Sleep. 2024;1:11. https://doi.org/10.1038/s44323-024-00012-2",
  "2. NCBI Gene Expression Omnibus, accession GSE250324. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250324",
  "3. Zhou X, Li R, Michal JJ, Wu XL, Liu Z, Zhao H, Xia Y, Du W, Wildung MR, Pouchnik DJ, Harland RM, Jiang Z. Accurate profiling of gene expression and alternative polyadenylation with whole transcriptome termini site sequencing (WTTS-Seq). Genetics. 2016;203:683–697. https://doi.org/10.1534/genetics.116.188508",
  "4. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology. 2014;15:550. https://doi.org/10.1186/s13059-014-0550-8",
  "5. Anders S, Huber W. Differential expression analysis for sequence count data. Genome Biology. 2010;11:R106. https://doi.org/10.1186/gb-2010-11-10-r106",
  "6. Jolliffe IT, Cadima J. Principal component analysis: a review and recent developments. Philosophical Transactions of the Royal Society A. 2016;374:20150202. https://doi.org/10.1098/rsta.2015.0202",
  "7. Hardy GH, Littlewood JE, Pólya G. Inequalities. 2nd ed. Cambridge: Cambridge University Press; 1952.",
  "8. Anscombe FJ. The transformation of Poisson, binomial and negative-binomial data. Biometrika. 1948;35(3/4):246–254. https://doi.org/10.1093/biomet/35.3-4.246",
  "9. Cox DR, Reid N. Parameter orthogonality and approximate conditional inference. Journal of the Royal Statistical Society B. 1987;49:1–39. https://doi.org/10.1111/j.2517-6161.1987.tb01422.x",
  "10. McCarthy DJ, Chen Y, Smyth GK. Differential expression analysis of multifactor RNA-Seq experiments with respect to biological variation. Nucleic Acids Research. 2012;40:4288–4297. https://doi.org/10.1093/nar/gks042",
  "11. Cameron AC, Trivedi PK. Econometric models based on count data: comparisons and applications of some estimators and tests. Journal of Applied Econometrics. 1986;1:29–53. https://doi.org/10.1002/jae.3950010104",
  "12. Greene W. Functional form and heterogeneity in models for count data. Foundations and Trends in Econometrics. 2007;1:113–218. https://doi.org/10.1561/0800000008",
  "13. McCullagh P, Nelder JA. Generalized Linear Models. 2nd ed. London: Chapman & Hall; 1989.",
  "14. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B. 1995;57:289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x",
  "15. Cook RD. Detection of influential observation in linear regression. Technometrics. 1977;19:15–18. https://doi.org/10.1080/00401706.1977.10489493",
  "16. Bourgon R, Gentleman R, Huber W. Independent filtering increases detection power for high-throughput experiments. PNAS. 2010;107:9546–9551. https://doi.org/10.1073/pnas.0914005107",
  "17. Berger RL, Hsu JC. Bioequivalence trials, intersection–union tests and equivalence confidence sets. Statistical Science. 1996;11:283–319. https://doi.org/10.1214/ss/1032280304",
  "18. Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. Journal of Pharmacokinetics and Biopharmaceutics. 1987;15:657–680. https://doi.org/10.1007/BF01068419",
  "19. Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics. 2019;35:2084–2092. https://doi.org/10.1093/bioinformatics/bty895",
  "20. Stephens M. False discovery rates: a new deal. Biostatistics. 2017;18:275–294. https://doi.org/10.1093/biostatistics/kxw041",
  "21. Strimmer K. fdrtool: a versatile R package for estimating local and tail area-based false discovery rates. Bioinformatics. 2008;24:1461–1462. https://doi.org/10.1093/bioinformatics/btn209",
  "22. Efron B. Large-scale simultaneous hypothesis testing: the choice of a null hypothesis. Journal of the American Statistical Association. 2004;99:96–104. https://doi.org/10.1198/016214504000000089",
  "23. Donoho D, Jin J. Higher criticism for detecting sparse heterogeneous mixtures. Annals of Statistics. 2004;32:962–994. https://doi.org/10.1214/009053604000000265",
  "24. Donoho D, Jin J. Higher criticism thresholding: optimal feature selection when useful features are rare and weak. PNAS. 2008;105:14790–14795. https://doi.org/10.1073/pnas.0807471105",
  "25. Xiao Y, Hsiao TH, Suresh U, Chen HI, Wu X, Wolf SE, Chen Y. A novel significance score for gene selection and ranking. Bioinformatics. 2014;30(6):801–807. https://doi.org/10.1093/bioinformatics/btr671",
  "26. Cui Y, Arnold FJ, Peng F, Wang D, Li JS, Michels S, Wagner EJ, La Spada AR, Li W. Alternative polyadenylation transcriptome-wide association study identifies APA-linked susceptibility genes in brain disorders. Nature Communications. 2023;14:583. https://doi.org/10.1038/s41467-023-36311-8",
  "27. Dolgalev I. babelgene: gene orthologs for model organisms in a tidy data format. R package version 22.9; 2022. https://doi.org/10.32614/CRAN.package.babelgene",
  "28. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139–140. https://doi.org/10.1093/bioinformatics/btp616",
  "29. Lund SP, Nettleton D, McCarthy DJ, Smyth GK. Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. Statistical Applications in Genetics and Molecular Biology. 2012;11(5). https://doi.org/10.1515/1544-6115.1826",
  "30. Chen Y, Lun ATL, Smyth GK. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline. F1000Research. 2016;5:1438. https://doi.org/10.12688/f1000research.8987.2",
  "31. Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK. Robust hyperparameter estimation protects against hypervariable genes and improves power to detect differential expression. Annals of Applied Statistics. 2016;10:946–963. https://doi.org/10.1214/16-AOAS920",
  "32. Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. Nucleic Acids Research. 2025;53:gkaf018. https://doi.org/10.1093/nar/gkaf018",
  "33. Simes RJ. An improved Bonferroni procedure for multiple tests of significance. Biometrika. 1986;73:751–754. https://doi.org/10.1093/biomet/73.3.751",
  "34. Firth D. Bias reduction of maximum likelihood estimates. Biometrika. 1993;80:27–38. https://doi.org/10.1093/biomet/80.1.27",
  "35. Heinze G, Schemper M. A solution to the problem of separation in logistic regression. Statistics in Medicine. 2002;21:2409–2419. https://doi.org/10.1002/sim.1047",
  "36. Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biology. 2010;11:R25. https://doi.org/10.1186/gb-2010-11-3-r25",
  "37. Maurer A, Pontil M. Empirical Bernstein bounds and sample variance penalization. Proceedings of the 22nd Conference on Learning Theory (COLT). 2009. https://arxiv.org/abs/0907.3740",
  "38. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Statistics in Medicine. 2019;38:2074–2102. https://doi.org/10.1002/sim.8086",
  "39. Greenwell BJ, Beytebiere JR, Lamb TM, Bell-Pedersen D, Merlin C, Menet JS. Isoform-specific regulation of rhythmic gene expression by alternative polyadenylation. bioRxiv. 2020. https://doi.org/10.1101/2020.12.12.422514",
  "40. NCBI Gene Expression Omnibus GSE151173. Investigation of diurnal polyadenylation site usage reveals differential regulation in the transcription of gene isoforms (mouse liver 3′ mRNA-seq). https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151173",
  "41. McLachlan GJ. On bootstrapping the likelihood ratio test statistic for the number of components in a normal mixture. Journal of the Royal Statistical Society Series C (Applied Statistics). 1987;36:318–324. https://doi.org/10.2307/2347790",
  "42. Phipson B, Smyth GK. Permutation p-values should never be zero: calculating exact p-values when permutations are randomly drawn. Statistical Applications in Genetics and Molecular Biology. 2010;9:39. https://doi.org/10.2202/1544-6115.1585",
  "43. NCBI Gene Expression Omnibus GSE100349. WTTS-seq expression table, rat, Control and OB. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100349",
  "44. Gierliński M, Cole C, Schofield P, Schurch NJ, Sherstnev A, Singh V, Wrobel N, Gharbi K, Simpson GG, Owen-Hughes T, Blaxter M, Barton GJ. Statistical models for RNA-seq data derived from a two-condition 48-replicate experiment. Bioinformatics. 2015;31:3625–3630. https://doi.org/10.1093/bioinformatics/btv425",
  "45. Schurch NJ, Schofield P, Gierliński M, Cole C, Sherstnev A, Singh V, Wrobel N, Gharbi K, Simpson GG, Owen-Hughes T, Blaxter M, Barton GJ. How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? RNA. 2016;22:839–851. https://doi.org/10.1261/rna.053959.115",
  "46. Ushey K, Wickham H. renv: project environments. R package. https://doi.org/10.32614/CRAN.package.renv"
)

required_packages <- c(
  "DESeq2",
  "apeglm",
  "fdrtool",
  "ggplot2",
  "ggrepel",
  "dplyr",
  "tidyr",
  "gridExtra",
  "grid",
  "scales",
  "grDevices",
  "S4Vectors"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Required R package(s) are not installed: ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this manuscript pipeline."
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(fdrtool)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(gridExtra)
  library(grid)
  library(scales)
  library(grDevices)
})

options(stringsAsFactors = FALSE)

# =============================================================================
# SECTION 1 OF 5
# USER SETTINGS, METADATA, PATHS, AND GENERAL HELPERS
# =============================================================================

# -----------------------------------------------------------------------------
# User settings
# -----------------------------------------------------------------------------

count_file_candidates <- c(
  "WTTS-Seq_2022.2_DE_raw_read_numbers.csv",
  file.path("data", "WTTS-Seq_2022.2_DE_raw_read_numbers.csv"),
  "/root/REAPER98632/data/WTTS-Seq_2022.2_DE_raw_read_numbers.csv",
  "WTTS-Seq_2022.2_DE_raw_read_numbers(20260822-183312).csv",
  "/mnt/data/WTTS-Seq_2022.2_DE_raw_read_numbers(20260822-183312).csv"
)

twas_file_candidates <- c(
  "3aTWAS_genes_of_11_brain_disorders.csv",
  file.path("data", "3aTWAS_genes_of_11_brain_disorders.csv"),
  "/root/REAPER98632/data/3aTWAS_genes_of_11_brain_disorders.csv",
  "/mnt/data/3aTWAS_genes_of_11_brain_disorders.csv"
)

TWAS_TARGET_SPECIES <- "rat"
TWAS_ORTHOLOG_MIN_SUPPORT <- 1L

# DESeq2 Standard and Strong tests use Benjamini-Hochberg FDR 10%.
# Weak-CNH uses a more permissive BH screen and becomes a final Weak discovery
# only after independent HBFSS support. HBFSS uses no DESeq2 adjusted-p-value gate.
BH_FDR_STANDARD <- 0.10
BH_FDR_STRONG <- 0.10
BH_FDR_WEAK <- 0.20

lfc_boundary <- 1.0

# Higher Criticism searches only the lower tail of the ordered empirical-null
# p-value distribution. alpha0 = 0.10 means that the maximum HC score is sought
# only among the lowest 10% of empirical p-values. A non-positive maximum HC
# score yields no HC threshold and therefore no HBFSS discoveries in that view.
HC_ALPHA0 <- 0.10

if (!is.numeric(HC_ALPHA0) || length(HC_ALPHA0) != 1L ||
    !is.finite(HC_ALPHA0) || HC_ALPHA0 <= 0 || HC_ALPHA0 > 1) {
  stop("HC_ALPHA0 must be a single finite number in (0, 1].")
}

# Published reference cutoff (SEQUENCE_EVS_K_METHOD=fixed5000): the top 5,000
# |PC1 loadings| of each condition. The primary analysis chooses k* instead.
top_n_target <- 5000L

# EVS cutoff (SEQUENCE_EVS_K_METHOD):
#   pareto (default, primary): k chosen per comparison from the data. PASs are
#     ordered by |PC1 loading| of the ranking matrix within each condition. For each
#     candidate k the score is the gain in fit (gamma deviance of the gene-wise
#     dispersions) of separate power trends (a0 + a1*mean^-b) for the Leading
#     Edge and Remainder over one such trend (grid of 250, 25, then 1). At the peak, every usable
#     PAS is good (fits the Leading Edge trend better) or cost (fits the
#     Remainder trend better); walking down the ranking, cumulative good and cost
#     form a Pareto front and k* is its knee (pareto_knee). No p-value, fold
#     change or call count is used.
#   fixed5000 (published reference): the fixed top 5,000 per condition.
#   calls (default, primary): k and the Leading Edge shape are chosen per
#     comparison as the split that gives the most BH < 0.10 calls in the Leading
#     Edge and Remainder together, each part analysed exactly as in the final
#     analysis (own size factors, gene-wise dispersions, power trend, MAP
#     dispersions, Wald test, BH). The search is confined to the divergence
#     regime [c2, c1] found from the Leading Edge and Remainder dispersion
#     trends (evs_regimes): a grid of 500 across it, then moves to k - step or
#     k + step while either gives more calls, steps 250, 100, 50, 25, 10 and 5.
#     Both shapes are searched
#     (SEQUENCE_EVS_SHAPE = both); the shape with more calls is used (ties:
#     circle). Each side must hold at least 500 PASs.
#   kp (default, primary): the Leading Edge is every PAS whose power mean of
#     the two condition scores, ((z_trt^p + z_ctl^p) / 2)^(1/p), is at least
#     t = z(k). k is the corner: a PAS ranked k in both conditions lies on the
#     boundary, so PASs ranked within k in both conditions (joint) are always
#     in the Leading Edge and PASs ranked below k in both are always in the
#     Remainder; p sets how many PASs ranked high in only one condition
#     (disjoint) join the Leading Edge (p -> -Inf: none; p = 2: circle;
#     p -> +Inf: all, the square). (k, p) is chosen by the dispersion fit gain
#     over a grid, refined around its maximum (evs_kp_k); then, at that p, k is
#     moved by the most BH calls within the band of k whose fit gain is at least
#     SEQUENCE_KP_FIT_BAND (0.99) of the maximum (1 = fit gain only).
EVS_K_METHOD <- Sys.getenv("SEQUENCE_EVS_K_METHOD", unset = "kp")
if (!EVS_K_METHOD %in% c("kp", "calls", "pareto", "fixed5000")) stop("SEQUENCE_EVS_K_METHOD must be 'kp', 'calls', 'pareto' or 'fixed5000'.")
KP_FIT_BAND <- suppressWarnings(as.numeric(Sys.getenv("SEQUENCE_KP_FIT_BAND", "0.99")))
if (!is.finite(KP_FIT_BAND) || KP_FIT_BAND <= 0 || KP_FIT_BAND > 1) stop("SEQUENCE_KP_FIT_BAND must be in (0, 1].")
# PC1 ranking input (SEQUENCE_RANK_ON): sqrt (default; square root of DESeq2
# normalized counts), vst (blind VST), norm (DESeq2 median-of-ratios normalized
# counts) or raw (raw counts, as published). Under the negative binomial a
# PAS's variance is about alpha on the VST scale, (1 + alpha * mu) / 4 on the
# square-root scale and mu + alpha * mu^2 on the count scale, so the square-root
# ranking orders PASs by dispersion times mean.
RANK_ON <- Sys.getenv("SEQUENCE_RANK_ON", unset = "sqrt")
if (!RANK_ON %in% c("vst", "sqrt", "norm", "raw")) stop("SEQUENCE_RANK_ON must be 'vst', 'sqrt', 'norm' or 'raw'.")
# Shrinkage priors (SEQUENCE_SHARED_PRIOR): 0 (default) lets each view fit its
# own apeglm scale and ashr mixture, as plain DESeq2 / apeglm / ashr would; 1
# gives the Leading Edge and Remainder the Original's (output suffix _sharedprior).
SHARED_PRIOR <- identical(Sys.getenv("SEQUENCE_SHARED_PRIOR", "0"), "1")
# Trend centre (SEQUENCE_TREND_CENTRE): median (default) or mean (DESeq2's
# gamma-family placement, the arithmetic mean of the dispersions). median: the fitted trend
# multiplied by exp(-tau^2 / 2), tau^2 being DESeq2's prior variance of the log
# dispersions, so that the trend sits at the centre of the log-normal prior).
TREND_CENTRE <- Sys.getenv("SEQUENCE_TREND_CENTRE", unset = "median")
if (!TREND_CENTRE %in% c("mean", "median")) stop("SEQUENCE_TREND_CENTRE must be 'mean' or 'median'.")
# SEQUENCE_TREND_BENCH=1 runs the trend-centre benchmark (yeast subsamples with
# known truth, yeast and GSE151173 null splits; Original analysis only, both centres).
TREND_BENCH <- identical(Sys.getenv("SEQUENCE_TREND_BENCH", "0"), "1")
KP_P_GRID <- c(-Inf, -8, -4, -2, -1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, Inf)
# apeglm: the Original uses apeglm's adaptive prior; the Leading Edge and
# Remainder of the same comparison use that same prior (one prior estimated from
# all PASs), so a PAS's shrinkage does not depend on the subset it is in.
ape_prior_rows <- list()
# Shrinkage used for the effect gates, HBFSS and figures (SEQUENCE_SHRINK):
#   apeglm (default, primary): Cauchy prior; the Original's adaptive scale is
#     reused for the Leading Edge and Remainder (apeAdapt = FALSE).
#   ashr: adaptive shrinkage with a fitted mixture-of-normals prior (ashr::ash,
#     mixcompdist = "normal", method = "shrink", as in DESeq2's
#     lfcShrink(type = "ashr")); the Original's fitted mixture is reused for the
#     Leading Edge and Remainder (fixg = TRUE).
# apeglm is the shrinkage of every call. ashr is computed only on request
# (SEQUENCE_ASHR=1, or SEQUENCE_SHRINK=ashr), as a sensitivity check; then
# Std_ashr in the count tables gives the Standard calls under it.
SHRINK_METHOD <- Sys.getenv("SEQUENCE_SHRINK", unset = "apeglm")
if (!SHRINK_METHOD %in% c("ashr", "apeglm")) stop("SEQUENCE_SHRINK must be 'ashr' or 'apeglm'.")
ASHR_ON <- identical(SHRINK_METHOD, "ashr") || identical(Sys.getenv("SEQUENCE_ASHR", "0"), "1")
if (ASHR_ON && !requireNamespace("ashr", quietly = TRUE)) {
  message("Installing CRAN package 'ashr'...")
  suppressWarnings(try(utils::install.packages("ashr", repos = "https://cloud.r-project.org", quiet = TRUE), silent = TRUE))
  if (!requireNamespace("ashr", quietly = TRUE)) stop("The R package 'ashr' is required (install.packages('ashr')).")
}
SHRINK_LABEL <- SHRINK_METHOD
evs_k_cache <- list()

# EVS boundary shape (SEQUENCE_EVS_SHAPE). Both use the same per-condition PC1
# rankings; ranks are put on a common scale z = qnorm(1 - (rank - 0.5) / (2N)).
#   circle (default, primary): Leading Edge = combined z, sqrt(z_trt^2 +
#     z_untrt^2), at or beyond the radius R_k = qnorm(1 - (k - 0.5) / (2N)). The
#     circle passes through the square's k cuts, so every square Leading Edge PAS
#     is also in the circle's Leading Edge; the circle adds PASs that are
#     moderately high in both conditions. Joint = both z >= R_k / sqrt(2);
#     disjoint = the rest of the Leading Edge.
#   square: Leading Edge = top k in either condition (the published rule).
#   both (default with the calls method): both shapes are searched and the one
#     giving more calls is used for that comparison.
EVS_SHAPE <- Sys.getenv("SEQUENCE_EVS_SHAPE", unset = if (identical(EVS_K_METHOD, "calls")) "both" else "circle")
if (!EVS_SHAPE %in% c("square", "circle", "both", "power")) stop("SEQUENCE_EVS_SHAPE must be 'square', 'circle' or 'both'.")
if (identical(EVS_SHAPE, "both") && !identical(EVS_K_METHOD, "calls")) EVS_SHAPE <- "circle"
if (identical(EVS_K_METHOD, "kp")) EVS_SHAPE <- "power"
EVS_CALLS_MIN_SIDE <- 500L
EVS_CALLS_STEPS <- c(500L, 250L, 100L, 50L, 25L, 10L, 5L)

evs_rank_z <- function(r, n) stats::qnorm(1 - (r - 0.5) / (2 * n))
# Power mean of the two condition scores (both > 0): p = -Inf min, 0 geometric,
# 2 quadratic (circle), +Inf max (square).
evs_power_mean <- function(a, b, p) {
  if (p == Inf) return(pmax(a, b)); if (p == -Inf) return(pmin(a, b)); if (p == 0) return(sqrt(a * b))
  ((a^p + b^p) / 2)^(1 / p)
}
evs_le_mask <- function(r_trt, r_untrt, k, n, shape = EVS_SHAPE) {      # TRUE = Leading Edge
  if (identical(shape, "square")) return(r_trt <= k | r_untrt <= k)
  sqrt(evs_rank_z(r_trt, n)^2 + evs_rank_z(r_untrt, n)^2) >= evs_rank_z(k, n)
}
evs_entry_rank <- function(r_trt, r_untrt, n, shape = EVS_SHAPE) {     # smallest k at which a PAS enters the Leading Edge
  if (identical(shape, "square")) return(pmin(r_trt, r_untrt))
  sc <- sqrt(evs_rank_z(r_trt, n)^2 + evs_rank_z(r_untrt, n)^2)
  as.integer(pmin(pmin(r_trt, r_untrt), pmax(1, ceiling(0.5 + 2 * n * (1 - stats::pnorm(sc)) - 1e-9))))
}

figure_dpi <- 320

base_theme_size <- 10

n_top_labels_volcano <- 20L

# Manuscript export behavior. When TRUE, the script writes only the focused
# paper-ready figure panels into the manuscript output tree.
# Tables are deliberately concise: significant sites plus compact method/count
# summaries, with the unsplit Original dataset represented once.
EXPORT_ONLY_PAPER_FIGURES <- FALSE
EXPORT_SUPPORT_FIGURES <- TRUE
EXPORT_INDIVIDUAL_VIEW_FIGURES <- FALSE

# -----------------------------------------------------------------------------
# Statistical decision rules
# -----------------------------------------------------------------------------
#   Std       = ordinary DESeq2 Wald BH padj < 0.10 AND |shrunken LFC| >= 1
#   Strong    = DESeq2 greaterAbs(lfcThreshold = 1) BH padj < 0.10
#               AND |shrunken LFC| >= 1
#   Weak-CNH  = DESeq2 lessAbs(lfcThreshold = 1) BH padj < 0.20
#   HBFSS     = |shrunken LFC| * [-log10(empirical p)] > Htau
#   Weak      = Weak-CNH AND |shrunken LFC| < 1 AND HBFSS
#   Overlap   = HBFSS AND (Std OR Strong OR Weak-CNH)
#
# HCp is the higher-criticism empirical-p threshold used to calculate Htau.
# It is not applied again as a second HBFSS significance gate.
#
# -----------------------------------------------------------------------------
# Palette
# -----------------------------------------------------------------------------

plot_palette <- list(
  background = "#BDBDBD",
  threshold = "#A65628",
  hc = "#A65628",
  hbfss_line = "#6A3D9A",
  weak = "#4EA3F1",
  strong = "#E31A1C",
  standard = "#33A02C",
  hbfss = "#6A3D9A",
  overlap = "#54278F",
  control = "#4D4D4D",
  treatment = "#1F78B4",
  histogram = "#969696"
)

# -----------------------------------------------------------------------------
# Short names used in file exports
# -----------------------------------------------------------------------------

dataset_short <- c(
  raw_dataset = "Raw",
  leading_edge_dataset = "Lead",
  remainder_dataset = "Rem"
)

# EVS ranks PASs on the DESeq2 variance-stabilizing transformation (blind) of the
# full comparison matrix (EVS). DESeq2 always receives the raw-count subsets.
track_short <- c(vst_evs = "EVS")
track_abbr <- c(vst_evs = "EVS")
EVS_TRACKS_ALL <- names(track_short)
EVS_TRACKS <- "vst_evs"
ORIGINAL_TRACK <- "vst_evs"   # the Original (No EVS) analysis is run once, inside this track

analysis_view_levels <- c("Original (No EVS)",
                          as.vector(t(outer(unname(track_short[EVS_TRACKS]), c("Lead", "Rem"), paste))))
view_short <- stats::setNames(c("Orig", as.vector(t(outer(unname(track_abbr[EVS_TRACKS]), c("Lead", "Rem"), paste, sep = "-")))),
                              analysis_view_levels)
panel_ncol <- function(n) min(n, 6L)
panel_nrow <- function(n) ceiling(n / panel_ncol(n))

dataset_key_order <- c(
  "raw_dataset",
  "leading_edge_dataset",
  "remainder_dataset"
)

dataset_key_labels <- c(
  raw_dataset = "Original dataset",
  leading_edge_dataset = "Leading-edge dataset",
  remainder_dataset = "Remainder dataset"
)

# -----------------------------------------------------------------------------
# Embedded sample metadata
# -----------------------------------------------------------------------------

meta_all <- data.frame(
  id = c(
    "R0_1", "R0_2", "R0_3", "R0_4", "R0_5",
    "ZT6_1", "ZT6_2", "ZT6_3", "ZT6_4", "ZT6_5",
    "R2_1", "R2_2", "R2_3", "R2_4", "R2_5",
    "ZT8_1", "ZT8_2", "ZT8_3", "ZT8_4", "ZT8_5",
    "R4_1", "R4_2", "R4_3", "R4_4", "R4_5",
    "ZT10_1", "ZT10_2", "ZT10_3", "ZT10_4", "ZT10_5",
    "R8_1", "R8_2", "R8_3", "R8_4", "R8_5",
    "ZT14_1", "ZT14_2", "ZT14_3", "ZT14_4", "ZT14_5"
  ),
  condition = c(
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control"
  ),
  stringsAsFactors = FALSE
)

rownames(meta_all) <- meta_all$id

meta_all$condition <- factor(
  meta_all$condition,
  levels = c("control", "treatment")
)

levels(meta_all$condition) <- c("untrt", "trt")

# -----------------------------------------------------------------------------
# Four pairwise comparisons
# -----------------------------------------------------------------------------

comparison_table <- data.frame(
  comparison_name = c("RT0_ZT6", "RT2_ZT8", "RT4_ZT10", "RT8_ZT14"),
  group1_prefix   = c("R0", "R2", "R4", "R8"),
  group2_prefix   = c("ZT6", "ZT8", "ZT10", "ZT14"),
  stringsAsFactors = FALSE
)
# SEQUENCE_COMPARISONS (comma-separated, e.g. RT4_ZT10): run only these
# comparisons. A subset run writes to its own output folder (suffix _only_...)
# so it never replaces the full results.
RUN_COMPARISONS <- trimws(strsplit(Sys.getenv("SEQUENCE_COMPARISONS", ""), ",")[[1]])
RUN_COMPARISONS <- RUN_COMPARISONS[nzchar(RUN_COMPARISONS)]
if (length(RUN_COMPARISONS)) {
  bad <- setdiff(RUN_COMPARISONS, comparison_table$comparison_name)
  if (length(bad)) stop("SEQUENCE_COMPARISONS: unknown comparison(s) ", paste(bad, collapse = ", "),
                        "; use ", paste(comparison_table$comparison_name, collapse = ", "))
  comparison_table <- comparison_table[comparison_table$comparison_name %in% RUN_COMPARISONS, , drop = FALSE]
}

# -----------------------------------------------------------------------------
# Repository and file helpers
# -----------------------------------------------------------------------------

resolve_existing_file <- function(candidates, label) {
  hits <- candidates[file.exists(candidates)]

  if (length(hits) == 0L) {
    stop(
      "Could not find ", label, ". Tried: ",
      paste(candidates, collapse = " | ")
    )
  }

  normalizePath(hits[1], winslash = "/", mustWork = TRUE)
}

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) > 0L) {
    candidate <- sub("^--file=", "", file_arg[1])
    if (file.exists(candidate)) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  NA_character_
}

find_repo_root <- function() {
  candidates <- c(
    getwd(),
    dirname(getwd()),
    "/root/REAPER98632"
  )

  script_path <- get_script_path()

  if (!is.na(script_path)) {
    candidates <- c(dirname(script_path), candidates)
  }

  candidates <- unique(candidates[file.exists(candidates) | dir.exists(candidates)])

  for (cand in candidates) {
    if (dir.exists(file.path(cand, ".git"))) {
      return(normalizePath(cand, winslash = "/", mustWork = TRUE))
    }
  }

  for (cand in candidates) {
    if (file.exists(file.path(cand, "WTTS-Seq_2022.2_DE_raw_read_numbers.csv")) ||
        file.exists(file.path(cand, "data", "WTTS-Seq_2022.2_DE_raw_read_numbers.csv"))) {
      return(normalizePath(cand, winslash = "/", mustWork = TRUE))
    }
  }

  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

repo_root <- find_repo_root()

# The run writes into <final>_staging. Only after it completes is the previous
# final output replaced (end of this file), so a failed run leaves the earlier
# results intact. While the run is in progress, table and figure ZIPs of
# everything finished so far are refreshed in <final>_progress after the main
# analysis and after each additional stage. Nothing else under exports/ is
# touched.
final_output_dir <- file.path(
  repo_root,
  "exports",
  paste0(switch(EVS_K_METHOD, kp = "sequence_journal_ready", calls = "sequence_journal_ready_calls", pareto = "sequence_journal_ready_pareto",
                fixed5000 = "sequence_journal_ready_fixed5000"),
         if (identical(EVS_K_METHOD, "calls")) { if (EVS_SHAPE == "both") "" else paste0("_", EVS_SHAPE) }
         else if (identical(EVS_SHAPE, "square")) "_square" else "",
         if (!identical(RANK_ON, "sqrt")) paste0("_rank_", RANK_ON) else "",
         if (SHARED_PRIOR) "_sharedprior" else "",
         if (identical(TREND_CENTRE, "mean")) "_meancentre" else "",
         if (length(RUN_COMPARISONS)) paste0("_only_", paste(comparison_table$comparison_name, collapse = "_")) else "")
)
output_dir <- paste0(final_output_dir, "_staging")
progress_dir <- paste0(final_output_dir, "_progress")
RUN_STARTED <- Sys.time()

if (dir.exists(output_dir)) {
  unlink(output_dir, recursive = TRUE, force = TRUE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

paper_fig_dir <- file.path(output_dir, "Combined_Figures")
summary_table_dir <- file.path(output_dir, "Summary_Tables")
dir.create(paper_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_table_dir, recursive = TRUE, showWarnings = FALSE)

paper_registry <- list()

registry_key <- function(comparison_name, track_key) {
  paste(comparison_name, track_key, sep = "__")
}

should_write_figure <- function(path) {
  if (!isTRUE(EXPORT_ONLY_PAPER_FIGURES)) {
    return(TRUE)
  }

  target_dir <- normalizePath(
    paper_fig_dir,
    winslash = "/",
    mustWork = FALSE
  )

  path_dir <- normalizePath(
    dirname(path),
    winslash = "/",
    mustWork = FALSE
  )

  startsWith(path_dir, target_dir)
}



# -----------------------------------------------------------------------------
# Generic numeric and string helpers
# -----------------------------------------------------------------------------

assert_required_columns <- function(df, required_cols, object_name = "data frame") {
  missing_cols <- setdiff(required_cols, names(df))

  if (length(missing_cols) > 0L) {
    stop(
      "Missing required columns in ",
      object_name,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }
}

safe_neglog10 <- function(x, pseudocount = 1e-12) {
  -log10(pmax(x, pseudocount))
}

clip_probabilities <- function(x, eps = 1e-300) {
  x <- unname(as.numeric(x))

  if (!length(x)) {
    return(numeric(0))
  }

  bad <- !is.finite(x) | is.na(x)
  x[bad] <- NA_real_

  good <- !is.na(x)
  x[good] <- pmin(pmax(x[good], eps), 1 - 1e-12)

  x
}

finite_plot_df <- function(df, x_col, y_col) {
  keep <- is.finite(df[[x_col]]) &
    !is.na(df[[x_col]]) &
    is.finite(df[[y_col]]) &
    !is.na(df[[y_col]])

  df[keep, , drop = FALSE]
}

compact_title <- function(x, width = 54) {
  paste(strwrap(as.character(x), width = width), collapse = "\n")
}

compact_caption <- function(x, width = 118) {
  paste(strwrap(as.character(x), width = width), collapse = "\n")
}

save_csv <- function(df, path) {
  write.csv(df, file = path, row.names = FALSE)
}

save_grob <- function(g, path, width = 14.0, height = 8.5, dpi = figure_dpi, bg = "white") {
  if (!should_write_figure(path)) {
    return(invisible(NULL))
  }

  ggplot2::ggsave(
    filename = path,
    plot = g,
    width = width,
    height = height,
    dpi = dpi,
    units = "in",
    bg = bg,
    limitsize = FALSE
  )
}

pretty_dataset_type <- function(dataset_key) {
  switch(
    dataset_key,
    raw_dataset = "Original dataset",
    leading_edge_dataset = "Leading-edge dataset",
    remainder_dataset = "Remainder dataset",
    dataset_key
  )
}

pretty_dataset_label <- function(dataset_name) {
  parts <- strsplit(dataset_name, "_", fixed = TRUE)[[1]]

  if (length(parts) < 4L) {
    return(dataset_name)
  }

  comparison_name <- paste(parts[1], parts[2], sep = "_")

  if (length(parts) >= 5L && parts[3] %in% unname(track_short)) {
    track_label <- parts[3]
    dataset_key <- paste(parts[4:length(parts)], collapse = "_")
    return(paste(comparison_name, track_label, pretty_dataset_type(dataset_key), sep = " | "))
  }

  dataset_key <- paste(parts[3:length(parts)], collapse = "_")

  paste(comparison_name, pretty_dataset_type(dataset_key), sep = " | ")
}


make_design_formula <- function(coldata) {
  ~ condition
}

get_condition_coef <- function(dds) {
  rn <- DESeq2::resultsNames(dds)
  idx <- grep("^condition_", rn)

  if (length(idx) == 0L) {
    stop("Could not identify condition coefficient in resultsNames(dds).")
  }

  rn[idx[1]]
}



resolve_top_n_cutoff <- function(sorted_values_desc, top_n = top_n_target) {
  n_total <- length(sorted_values_desc)
  top_n <- as.integer(top_n)

  if (n_total == 0L) {
    stop("resolve_top_n_cutoff() received an empty vector.")
  }

  if (!is.finite(top_n) || is.na(top_n) || top_n < 1L) {
    stop("top_n must be a positive integer.")
  }

  # The EVS method is explicitly fixed at the requested top-N. Do not shrink N
  # to preserve a remainder or replace the rank rule with a loading-value cutoff.
  if (n_total < top_n) {
    stop(
      "EVS requires exactly ", top_n,
      " PAS features per condition, but only ", n_total,
      " features are available for ranking."
    )
  }

  list(
    top_n_actual = top_n,
    cutoff_value = sorted_values_desc[top_n],
    n_total = n_total
  )
}

run_empirical_null_fdrtool <- function(stat_vec, dataset_name) {
  stat_vec <- as.numeric(stat_vec)
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(stat_vec)]
  stat_vec <- unname(stat_vec)

  if (length(stat_vec) < 5L) {
    stop(sprintf("[%s] Fewer than 5 finite Wald statistics were available for fdrtool.", dataset_name))
  }

  fit <- fdrtool::fdrtool(
    stat_vec,
    statistic = "normal",
    plot = FALSE,
    verbose = FALSE,
    cutoff.method = "fndr"
  )
  fit$pval <- clip_probabilities(fit$pval)
  fit
}

safe_hc_thresh <- function(empirical_p, dataset_name) {
  sorted_empirical_p <- sort(
    clip_probabilities(empirical_p),
    na.last = NA,
    decreasing = FALSE
  )

  n_total <- length(sorted_empirical_p)

  if (n_total < 5L) {
    message(sprintf("[%s] Fewer than 5 empirical p-values were available for Higher Criticism.", dataset_name))
    return(NA_real_)
  }

  hc_scores <- suppressWarnings(
    tryCatch(
      fdrtool::hc.score(as.vector(sorted_empirical_p)),
      error = function(e) {
        message(
          sprintf(
            "[%s] hc.score failed: %s",
            dataset_name,
            conditionMessage(e)
          )
        )
        rep(NA_real_, n_total)
      }
    )
  )

  if (length(hc_scores) != n_total) {
    message(sprintf("[%s] Higher-Criticism score length mismatch.", dataset_name))
    return(NA_real_)
  }

  # Match fdrtool::hc.thresh(alpha0 = HC_ALPHA0): maximize HC only over the
  # lowest alpha0 fraction of ordered empirical p-values. The explicit score
  # calculation additionally permits the required positive-HC safeguard.
  n_search <- max(1L, min(n_total, ceiling(HC_ALPHA0 * n_total)))   # as fdrtool::hc.thresh (ceiling)
  search_idx <- seq_len(n_search)

  valid_idx <- search_idx[
    is.finite(hc_scores[search_idx]) &
      !is.na(hc_scores[search_idx]) &
      is.finite(sorted_empirical_p[search_idx]) &
      !is.na(sorted_empirical_p[search_idx]) &
      sorted_empirical_p[search_idx] > 0 &
      sorted_empirical_p[search_idx] < 1
  ]

  if (length(valid_idx) == 0L) {
    message(sprintf("[%s] No valid Higher-Criticism search points were available.", dataset_name))
    return(NA_real_)
  }

  best_idx <- valid_idx[which.max(hc_scores[valid_idx])]
  best_hc <- as.numeric(hc_scores[best_idx])
  hc_p <- as.numeric(sorted_empirical_p[best_idx])

  # Runtime consistency audit: when fdrtool::hc.thresh succeeds, our selected
  # lower-tail threshold must match hc.thresh(alpha0 = HC_ALPHA0). We calculate
  # scores explicitly only so that a non-positive maximum can be rejected.
  package_hc_p <- suppressWarnings(
    tryCatch(
      as.numeric(
        fdrtool::hc.thresh(
          as.vector(sorted_empirical_p),
          alpha0 = HC_ALPHA0,
          plot = FALSE
        )[1]
      ),
      error = function(e) NA_real_
    )
  )

  if (is.finite(package_hc_p) && !is.na(package_hc_p) &&
      !isTRUE(all.equal(hc_p, package_hc_p, tolerance = 1e-12))) {
    stop(
      sprintf(
        "[%s] Internal HC audit failed: explicit lower-tail HCp %.17g != fdrtool::hc.thresh(alpha0=%.3f) %.17g.",
        dataset_name,
        hc_p,
        HC_ALPHA0,
        package_hc_p
      )
    )
  }

  # A non-positive maximum indicates no excess of small empirical p-values in
  # the prespecified HC search region. In that case no HC/HBFSS threshold is
  # asserted for the dataset/view.
  if (!is.finite(best_hc) || is.na(best_hc) || best_hc <= 0) {
    message(
      sprintf(
        "[%s] No positive Higher-Criticism signal within the lowest %.1f%% of empirical p-values; HBFSS disabled for this view.",
        dataset_name,
        100 * HC_ALPHA0
      )
    )
    return(NA_real_)
  }

  if (!is.finite(hc_p) || is.na(hc_p) || hc_p <= 0 || hc_p >= 1) {
    return(NA_real_)
  }

  message(
    sprintf(
      "[%s] HC threshold: alpha0=%.3f, HCmax=%.6f, HCp=%.8g, search=%d/%d empirical p-values.",
      dataset_name,
      HC_ALPHA0,
      best_hc,
      hc_p,
      n_search,
      n_total
    )
  )

  hc_p
}

# -----------------------------------------------------------------------------
# Plotting conventions
# -----------------------------------------------------------------------------

condition_shapes <- c(
  untrt = 21,
  trt = 24
)

condition_fills <- c(
  untrt = plot_palette$control,
  trt = plot_palette$treatment
)

condition_labels <- c(
  untrt = "Control",
  trt = "Treatment"
)

significance_method_levels <- c(
  "Standard",
  "Strong",
  "Weak",
  "HBFSS"
)

significance_method_labels <- c(
  "Standard" = "Std",
  "Strong" = "Str",
  "Weak" = "Weak",
  "HBFSS" = "HBFSS"
)

significance_method_sizes <- c(
  "Standard" = 2.85,
  "Strong" = 3.15,
  "Weak" = 3.05,
  "HBFSS" = 2.55
)

significance_method_colors <- c(
  "Standard" = plot_palette$standard,
  "Strong" = plot_palette$strong,
  "Weak" = plot_palette$weak,
  "HBFSS" = plot_palette$hbfss
)

# Filled DESeq2 symbols plus a star for HBFSS keep the shared key visually
# obvious in every panel, including reduced mobile views and exported legends.
significance_method_shapes <- c(
  "Standard" = 18,
  "Strong" = 15,
  "Weak" = 17,
  "HBFSS" = 8
)

build_significance_plot_long <- function(df) {
  rows <- list()

  add_method <- function(flag_col, method_name) {
    keep <- !is.na(df[[flag_col]]) & df[[flag_col]]
    if (!any(keep)) return(NULL)
    out <- df[keep, , drop = FALSE]
    out$Method <- method_name
    out
  }

  rows[["Standard"]] <- add_method("standard_flag", "Standard")
  rows[["Strong"]] <- add_method("strong_cnh_flag", "Strong")
  rows[["Weak"]] <- add_method("weak_significant_flag", "Weak")
  rows[["HBFSS"]] <- add_method("hbfss_flag", "HBFSS")
  rows <- Filter(Negate(is.null), rows)

  if (!length(rows)) {
    out <- df[0, , drop = FALSE]
    out$Method <- factor(character(0), levels = significance_method_levels)
    return(out)
  }

  out <- dplyr::bind_rows(rows)
  out$Method <- factor(out$Method, levels = significance_method_levels)

  draw_rank <- c(HBFSS = 1L, Standard = 2L, Strong = 3L, Weak = 4L)
  out$.draw_rank <- unname(draw_rank[as.character(out$Method)])
  out <- out[order(out$.draw_rank), , drop = FALSE]
  out$.draw_rank <- NULL
  out
}

plot_expand_xy <- function() {
  list(
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.10))),
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12)))
  )
}

manuscript_theme <- function() {
  theme_bw(base_size = base_theme_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = base_theme_size + 1,
        hjust = 0.5,
        lineheight = 1.00,
        margin = margin(b = 4)
      ),
      plot.subtitle = element_text(
        size = base_theme_size - 1,
        hjust = 0.5,
        lineheight = 1.00,
        margin = margin(b = 5)
      ),
      plot.caption = element_text(
        size = base_theme_size - 3,
        hjust = 0.5,
        colour = "grey30",
        lineheight = 0.98,
        margin = margin(t = 6)
      ),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = margin(1, 1, 1, 1),
      legend.spacing.x = unit(4, "pt"),
      legend.spacing.y = unit(1, "pt"),
      legend.text = element_text(size = base_theme_size - 1),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      plot.margin = margin(10, 12, 10, 10)
    )
}

shared_panel_legend <- function(plot_obj) {
  g <- ggplotGrob(plot_obj + theme(legend.position = "bottom",
                                    legend.title = element_text(margin = margin(r = 12))))   # room so the bold title is not clipped
  guide_idx <- which(vapply(g$grobs, function(x) x$name, character(1)) == "guide-box")

  if (length(guide_idx) == 0L) {
    return(NULL)
  }

  g$grobs[[guide_idx[1]]]
}

# A panel's real data can legitimately have zero rows for a method (e.g. no
# Weak-CNH discoveries in a given view). When that happens to be true of the
# specific panel a legend gets borrowed from, ggplot silently omits that
# method's marker glyph from the legend key even with drop = FALSE. To
# guarantee every manuscript legend always shows all four method markers,
# build the shared legend from a small synthetic dataset that always
# contains exactly one row per method, rather than reusing a real panel.
build_full_method_legend <- function() {
  dummy <- data.frame(
    x = rep(0, length(significance_method_levels)),
    y = rep(0, length(significance_method_levels)),
    Method = factor(significance_method_levels, levels = significance_method_levels)
  )

  p <- ggplot(dummy, aes(x = x, y = y, color = Method, shape = Method, size = Method)) +
    geom_point(alpha = 0.98, stroke = 0.90) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          shape = unname(significance_method_shapes[significance_method_levels]),
          color = unname(significance_method_colors[significance_method_levels]),
          size = rep(3.4, length(significance_method_levels)),
          alpha = rep(1, length(significance_method_levels)),
          stroke = rep(0.85, length(significance_method_levels))
        )
      )
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      drop = FALSE,
      guide = "none"
    ) +
    scale_size_manual(
      values = significance_method_sizes,
      breaks = significance_method_levels,
      guide = "none"
    ) +
    manuscript_theme() +
    theme(legend.position = "bottom")

  shared_panel_legend(p)
}



strip_legend <- function(p) {
  p + theme(legend.position = "none")
}

assemble_one_legend_panel <- function(plot_list, panel_title, ncol = length(plot_list), width_legend = TRUE,
                                      legend_source = c("methods", "first_plot")) {
  legend_source <- match.arg(legend_source)
  plot_list <- Filter(Negate(is.null), plot_list)

  if (length(plot_list) == 0L) {
    return(NULL)
  }

  legend <- if (identical(legend_source, "first_plot")) {
    shared_panel_legend(plot_list[[1]])   # e.g. treatment/control key for PCA panels
  } else {
    build_full_method_legend()
  }
  no_legend <- lapply(plot_list, strip_legend)

  row <- do.call(
    gridExtra::arrangeGrob,
    c(no_legend, list(ncol = ncol))
  )

  if (is.null(legend)) {
    return(
      gridExtra::arrangeGrob(
        row,
        ncol = 1,
        top = grid::textGrob(
          panel_title,
          gp = grid::gpar(fontface = "bold", cex = 1.15)
        )
      )
    )
  }

  gridExtra::arrangeGrob(
    row,
    legend,
    ncol = 1,
    heights = c(12, 1.4),
    top = grid::textGrob(
      panel_title,
      gp = grid::gpar(fontface = "bold", cex = 1.15)
    )
  )
}

# Browsable index of every figure in the archive: Figure_Gallery.html sits at the
# top of the output folder and of SEQUENCE_ALL_FIGURES.zip and opens the PNGs by
# relative path, so it works straight from the unzipped folder in any browser.
# Figure gallery: one self-contained HTML file (every PNG embedded as base64),
# so it opens correctly anywhere: straight from the ZIP, on a phone, or after
# the folder is moved. Sections and time-point filters come from the file names.
gallery_b64 <- function(path) {
  r <- readBin(path, "raw", file.info(path)$size)
  if (requireNamespace("jsonlite", quietly = TRUE)) return(jsonlite::base64_enc(r))
  chars <- c(LETTERS, letters, 0:9, "+", "/"); n <- length(r); pad <- (3L - n %% 3L) %% 3L
  v <- as.integer(c(r, as.raw(rep(0L, pad)))); m <- matrix(v, nrow = 3L)
  x <- m[1, ] * 65536L + m[2, ] * 256L + m[3, ]
  out <- chars[rbind(x %/% 262144L, (x %/% 4096L) %% 64L, (x %/% 64L) %% 64L, x %% 64L) + 1L]
  if (pad) out[(length(out) - pad + 1L):length(out)] <- "="
  paste(out, collapse = "")
}
GALLERY_TEMPLATE <- c(
'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
'<title>EVS figures</title><style>',
'*{box-sizing:border-box;min-width:0}body{margin:0;background:#eef3f7;color:#0a2540;font:16px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}',
'header,main{padding:20px max(4vw,14px)}h1{font-weight:300;font-size:clamp(26px,4vw,40px);margin:0 0 6px}header p{margin:0;color:#4b627a;max-width:75ch}',
'.row{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-top:10px}.row label{font-size:13px;color:#4b627a;min-width:80px}',
'.chip{font:inherit;font-size:14px;border:1px solid #b9cbdb;background:#fff;color:#0a2540;border-radius:999px;padding:7px 14px;min-height:38px;cursor:pointer}',
'.chip[aria-pressed=true]{background:#1d6fb8;border-color:#1d6fb8;color:#fff}',
'section{margin-bottom:30px}h2{font-weight:600;font-size:19px;margin:0 0 10px}h2 small{font-weight:400;font-size:14px;color:#4b627a;margin-left:8px}',
'.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,320px),1fr));gap:14px}.grid.wide{grid-template-columns:repeat(auto-fill,minmax(min(100%,560px),1fr))}',
'.plate{display:flex;flex-direction:column;background:#fff;border-radius:6px;overflow:hidden;cursor:zoom-in;border:0;padding:0;font:inherit;text-align:left;box-shadow:0 4px 14px rgba(10,37,64,.13)}',
'.plate img{width:100%;height:auto;display:block}.plate span{padding:8px 10px;font-size:13px;color:#34495e;border-top:1px solid #e6edf3;overflow-wrap:anywhere}',
'.lb{position:fixed;inset:0;background:rgba(6,22,40,.95);display:none;flex-direction:column;z-index:10}.lb.open{display:flex}',
'.bar{display:flex;gap:8px;align-items:center;padding:10px 14px;color:#e8f1f8;font-size:14px}.bar b{flex:1;overflow-wrap:anywhere}',
'.bar button{font:inherit;min-height:44px;min-width:44px;border-radius:6px;border:1px solid #2c4d70;background:#0f3154;color:#e8f1f8;cursor:pointer;padding:0 12px}',
'.stage{flex:1;overflow:auto;display:flex;align-items:flex-start;justify-content:center;padding:0 12px 16px}.stage img{max-width:100%;height:auto;background:#fff}.stage.zoom img{max-width:none}',
'</style></head><body>',
'<header><h1>EVS figures</h1><p id="sub"></p><div class="row" id="secRow"><label>Figure</label></div><div class="row" id="cmpRow"><label>Comparison</label></div></header>',
'<main id="main"></main>',
'<div class="lb" id="lb" role="dialog" aria-modal="true"><div class="bar"><button id="prev" aria-label="Previous">&#8249;</button><b id="nm"></b><button id="zoom">Actual size</button><button id="next" aria-label="Next">&#8250;</button><button id="close" aria-label="Close">&#10005;</button></div><div class="stage" id="stage"><img id="big" alt=""></div></div>',
'<script>',
'const META=__META__;',
'const FIGS=__FIGS__;',
'const ORDER=["EVS split","k-p fit gain","Discovery counts","Volcano","PCA","PC1 evidence","3′aTWAS","HBFSS threshold","Validation","APA","3′aTWAS enrichment","Time course","Other"];',
'const WIDE=new Set(["k-p fit gain","Discovery counts","Volcano","PCA","3′aTWAS","Validation","APA","3′aTWAS enrichment","Time course"]);',
'const secOf=n=>/EVS_KP_Split/.test(n)?"EVS split":/EVS_KP_FitGain/.test(n)?"k-p fit gain":/Figure_V\\d/.test(n)?"Validation":/Figure_A1/.test(n)?"APA":/Figure_T1/.test(n)?"3′aTWAS enrichment":/Figure_C1/.test(n)?"Time course":/Volcano/.test(n)?"Volcano":/PCA_EVS/.test(n)?"PCA":/PC1_Evidence/.test(n)?"PC1 evidence":/TWAS/.test(n)?"3′aTWAS":/HBFSS/.test(n)?"HBFSS threshold":/Discovery/.test(n)?"Discovery counts":"Other";',
'const cmpOf=n=>{let m=n.match(/RT(\\d+)_ZT(\\d+)/)||n.match(/R(\\d+)_vs_ZT(\\d+)/);return m?"RT"+m[1]+"_ZT"+m[2]:""};',
'const figs=FIGS.map(x=>{const n=x.f.split("/").pop().replace(/\\.png$/i,"");return{f:x.f,d:x.d,n:n,sec:secOf(n),cmp:cmpOf(n)}});',
'const secs=[...ORDER.filter(s=>figs.some(x=>x.sec===s)),...[...new Set(figs.map(x=>x.sec))].filter(s=>!ORDER.includes(s))];',
'const CMPS=[...new Set(figs.map(x=>x.cmp).filter(Boolean))].sort((a,b)=>(+a.match(/RT(\\d+)/)[1])-(+b.match(/RT(\\d+)/)[1]));',
'const esc=s=>String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;","\\"":"&quot;"}[c]));',
'const label=x=>x.n.replace(/^Figure_/,"").replace(/_/g," ");',
'document.getElementById("sub").textContent=META.title+" · "+figs.length+" figures. Click a figure to open it full size; arrow keys step through, Esc closes.";',
'const st={sec:"All",cmp:"All"};let shown=[],cur=0;',
'const chips=(id,k,vals)=>{const row=document.getElementById(id);if(vals.length<2&&k==="cmp"){row.style.display="none";return}row.insertAdjacentHTML("beforeend",["All",...vals].map(v=>`<button class="chip" data-k="${k}" data-v="${esc(v)}" aria-pressed="${v==="All"}">${esc(v)}</button>`).join(""))};',
'const render=()=>{shown=[];let html="";for(const s of secs){if(st.sec!=="All"&&s!==st.sec)continue;const L=figs.filter(x=>x.sec===s&&(st.cmp==="All"||!x.cmp||x.cmp===st.cmp));if(!L.length)continue;',
'html+=`<section><h2>${esc(s)}<small>${L.length}</small></h2><div class="grid${WIDE.has(s)?" wide":""}">`+L.map(x=>{shown.push(x);return `<button class="plate" data-i="${shown.length-1}"><img loading="lazy" src="${x.d}" alt="${esc(x.n)}"><span>${esc(label(x))}</span></button>`}).join("")+"</div></section>"}',
'document.getElementById("main").innerHTML=html||"<p>No figures match these filters.</p>"};',
'const lb=document.getElementById("lb"),big=document.getElementById("big"),stage=document.getElementById("stage");',
'const open=i=>{if(!shown.length)return;cur=(i+shown.length)%shown.length;const x=shown[cur];big.src=x.d;big.alt=x.n;document.getElementById("nm").textContent=`${cur+1} / ${shown.length} · ${label(x)}`;lb.classList.add("open");stage.scrollTop=0};',
'const shut=()=>{lb.classList.remove("open");stage.classList.remove("zoom")};',
'document.addEventListener("click",e=>{const c=e.target.closest(".chip");if(c){st[c.dataset.k]=c.dataset.v;document.querySelectorAll(`.chip[data-k="${c.dataset.k}"]`).forEach(b=>b.setAttribute("aria-pressed",b===c));render();return}const p=e.target.closest(".plate");if(p)open(+p.dataset.i)});',
'document.getElementById("prev").onclick=()=>open(cur-1);document.getElementById("next").onclick=()=>open(cur+1);document.getElementById("close").onclick=shut;document.getElementById("zoom").onclick=()=>stage.classList.toggle("zoom");',
'document.addEventListener("keydown",e=>{if(!lb.classList.contains("open"))return;if(e.key==="Escape")shut();if(e.key==="ArrowLeft")open(cur-1);if(e.key==="ArrowRight")open(cur+1)});',
'chips("secRow","sec",secs);chips("cmpRow","cmp",CMPS);render();',
'</script></body></html>')

write_figure_gallery <- function(relative_files) {
  js_str <- function(x) paste0('"', gsub('"', '\\\\"', gsub("\\\\", "\\\\\\\\", x)), '"')
  figs <- vapply(relative_files, function(f) paste0('{"f":', js_str(f), ',"d":"data:image/png;base64,',
                                                    gallery_b64(file.path(output_dir, f)), '"}'), character(1))
  meta <- paste0('{"title":', js_str(sprintf("Build %s; k method %s", PIPELINE_BUILD, EVS_K_METHOD)), '}')
  html <- GALLERY_TEMPLATE
  html[html == "const META=__META__;"] <- paste0("const META=", meta, ";")
  html[html == "const FIGS=__FIGS__;"] <- paste0("const FIGS=[", paste(figs, collapse = ","), "];")
  path <- file.path(output_dir, "Figure_Gallery.html")
  con <- file(path, open = "w", encoding = "UTF-8"); writeLines(html, con, useBytes = FALSE); close(con)
  basename(path)
}

create_all_figures_zip <- function() {
  # The manuscript figure archive contains curated PNG panels only. Individual
  # per-view figures and duplicate PDF renditions remain available in the output
  # tree when generated, but are excluded from the archive to avoid redundancy.
  panel_patterns <- c(
    "/Panels/.*\\.png$",
    "/Combined_Figures/.*\\.png$",
    "/TWAS/figures/Figure_TWAS_Gene_Support\\.png$"
  )

  all_png <- list.files(
    output_dir,
    recursive = TRUE,
    full.names = TRUE,
    pattern = "\\.png$",
    ignore.case = TRUE
  )
  all_png <- all_png[file.info(all_png)$isdir %in% FALSE]

  normalized <- gsub("\\\\", "/", all_png)
  keep <- rep(FALSE, length(all_png))
  for (pat in panel_patterns) keep <- keep | grepl(pat, normalized)
  figure_files <- all_png[keep]

  # The global TWAS method-count figure is intentionally excluded because the
  # per-comparison five-view TWAS panels already contain the same count summary.
  figure_files <- figure_files[
    !grepl("Figure_TWAS_Method_Counts\\.png$", figure_files)
  ]

  if (!length(figure_files)) {
    stop("No curated manuscript PNG panels were found for SEQUENCE_ALL_FIGURES.zip.")
  }

  zip_path <- file.path(output_dir, "SEQUENCE_ALL_FIGURES.zip")
  if (file.exists(zip_path)) unlink(zip_path, force = TRUE)

  root_norm <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  file_norm <- normalizePath(figure_files, winslash = "/", mustWork = TRUE)
  relative_files <- substring(file_norm, nchar(root_norm) + 2L)
  relative_files <- sort(unique(relative_files))
  relative_files <- c(write_figure_gallery(relative_files), relative_files)   # gallery first in the ZIP

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)
  utils::zip(zipfile = basename(zip_path), files = relative_files, flags = "-q")

  if (!file.exists(zip_path)) stop("Figure ZIP creation failed: ", zip_path)
  normalizePath(zip_path, winslash = "/", mustWork = TRUE)
}

create_all_tables_zip <- function() {
  # The manuscript table archive contains the concise tables used to interpret
  # significance, EVS/PCA evidence, and 3'aTWAS overlap. Per-view working tables
  # remain in their comparison folders but are not duplicated in the archive.
  wanted <- character(0)

  add_if_exists <- function(path) {
    if (file.exists(path)) wanted <<- c(wanted, path)
  }

  add_if_exists(file.path(summary_table_dir, "Table_DE_Method_Counts.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_EVS_PCA_Evidence.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_EVS_Trend_K.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_Shrinkage_Prior.csv"))
  for (f in list.files(summary_table_dir, pattern = "^Table_EVS_(Trend_K_Scan|Calls_K_Scan|Calls_K_Bracket|Regimes|KP_FitGain)_.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  for (f in list.files(summary_table_dir, pattern = "^Table_EVS_Pareto_Front_.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  add_if_exists(file.path(output_dir, "Figure_Failures.csv"))
  add_if_exists(file.path(output_dir, "Additional_Analyses_Status.txt"))
  for (f in list.files(summary_table_dir, pattern = "^Table_(Validation|V2|V3|APA|TWAS_Enrichment|TimeCourse|Comparator|Split_Bootstrap|External|Design|Dispersion|Published|Yeast|Independent_Filtering|Trend_Centre|HBFSS_Groups|Cauchy_Prior|Shrinkage_Stability)_?.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  for (f in list.files(file.path(output_dir, "Run_Info"), full.names = TRUE)) add_if_exists(f)
  add_if_exists(file.path(output_dir, "Methods_Manuscript.md"))
  for (f in list.files(file.path(output_dir, "Full_Results"), pattern = "\\.csv\\.gz$", full.names = TRUE)) add_if_exists(f)

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    add_if_exists(file.path(
      output_dir,
      comparison_name,
      paste0("Table_", comparison_name, "_Significant_Sites_All_Views.csv")
    ))
    add_if_exists(file.path(
      output_dir,
      comparison_name,
      "Table_Method_Counts_All_Views.csv"
    ))
  }

  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Overlap_PAS.csv"))
  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Overlap_Genes.csv"))
  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Method_Counts.csv"))

  wanted <- sort(unique(wanted))
  if (!length(wanted)) stop("No manuscript tables were found for SEQUENCE_ALL_TABLES.zip.")

  zip_path <- file.path(output_dir, "SEQUENCE_ALL_TABLES.zip")
  if (file.exists(zip_path)) unlink(zip_path, force = TRUE)

  root_norm <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  file_norm <- normalizePath(wanted, winslash = "/", mustWork = TRUE)
  relative_files <- substring(file_norm, nchar(root_norm) + 2L)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)
  utils::zip(zipfile = basename(zip_path), files = relative_files, flags = "-q")

  if (!file.exists(zip_path)) stop("Table ZIP creation failed: ", zip_path)
  normalizePath(zip_path, winslash = "/", mustWork = TRUE)
}

# Writes table and figure ZIPs of everything completed so far to <final>_progress,
# with PROGRESS.txt naming the last completed stage. A failure here is reported
# and never stops the run.
checkpoint_zips <- function(label) {
  tryCatch({
    if (exists("extra_status") && length(extra_status))
      writeLines(extra_status, file.path(output_dir, "Additional_Analyses_Status.txt"))
    if (exists("figure_failures") && length(figure_failures))
      save_csv(do.call(rbind, figure_failures), file.path(output_dir, "Figure_Failures.csv"))
    dir.create(progress_dir, recursive = TRUE, showWarnings = FALSE)
    for (z in c(tryCatch(create_all_tables_zip(), error = function(e) NA_character_),
                tryCatch(create_all_figures_zip(), error = function(e) NA_character_))) {
      if (!is.na(z)) file.copy(z, file.path(progress_dir, basename(z)), overwrite = TRUE)
    }
    writeLines(c(paste0("Last completed stage: ", label),
                 paste0("Written: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
                 paste0("Elapsed: ", sprintf("%.1f h", as.numeric(difftime(Sys.time(), RUN_STARTED, units = "hours")))),
                 paste0("Build: ", PIPELINE_BUILD)),
               file.path(progress_dir, "PROGRESS.txt"))
    message("[checkpoint] ZIPs updated after: ", label, " -> ", progress_dir)
  }, error = function(e) message("[checkpoint] ZIP update failed after ", label, ": ", conditionMessage(e)))
  invisible(NULL)
}

# =============================================================================
# SECTION 2 OF 5
# IMPORT COUNT MATRIX AND ANNOTATION
# =============================================================================

count_file <- resolve_existing_file(count_file_candidates, "WTTS count file")
input_files_used <- list(WTTS_counts = count_file)   # checksummed in Run_Info

message("Using count file: ", count_file)
message("Repository root: ", repo_root)
message("Output directory: ", output_dir)

WTTS_Seq <- read.csv(
  count_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

WTTS_Seq <- as.data.frame(
  WTTS_Seq,
  stringsAsFactors = FALSE
)

WTTS_Seq$OrigID <- as.character(WTTS_Seq$OrigID)
WTTS_Seq$Symbol <- as.character(WTTS_Seq$Symbol)

assert_required_columns(
  WTTS_Seq,
  c("OrigID", "Symbol"),
  object_name = "WTTS count file"
)

assert_required_columns(
  WTTS_Seq,
  meta_all$id,
  object_name = "WTTS count file sample columns"
)

coerce_count_column <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(
        ",",
        "",
        trimws(as.character(x)),
        fixed = TRUE
      )
    )
  )
}

for (sid in meta_all$id) {
  WTTS_Seq[[sid]] <- coerce_count_column(WTTS_Seq[[sid]])
}

WTTS_Seq <- WTTS_Seq[
  !is.na(WTTS_Seq$OrigID) & nzchar(trimws(WTTS_Seq$OrigID)),
  ,
  drop = FALSE
]

sample_na <- rowSums(is.na(WTTS_Seq[, meta_all$id, drop = FALSE])) > 0

if (any(sample_na)) {
  message("Removing ", sum(sample_na), " rows with missing or nonnumeric sample counts.")
}

WTTS_Seq <- WTTS_Seq[!sample_na, , drop = FALSE]

WTTS_Seq$feature_id <- make.unique(as.character(WTTS_Seq$OrigID), sep = "_dup")
rownames(WTTS_Seq) <- WTTS_Seq$feature_id

OrigID_Symbol <- data.frame(
  feature_id = WTTS_Seq$feature_id,
  orig_id = WTTS_Seq$OrigID,
  gene_symbol = WTTS_Seq$Symbol,
  stringsAsFactors = FALSE
)

OrigID_Symbol$feature_id <- as.character(OrigID_Symbol$feature_id)
OrigID_Symbol$orig_id <- as.character(OrigID_Symbol$orig_id)
OrigID_Symbol$gene_symbol <- as.character(OrigID_Symbol$gene_symbol)

OrigID_Symbol <- OrigID_Symbol %>%
  dplyr::mutate(
    gene_symbol = dplyr::if_else(
      is.na(gene_symbol),
      "",
      trimws(gene_symbol)
    )
  ) %>%
  dplyr::arrange(
    feature_id,
    dplyr::desc(gene_symbol != ""),
    gene_symbol
  ) %>%
  dplyr::distinct(
    feature_id,
    .keep_all = TRUE
  ) %>%
  dplyr::mutate(
    gene_symbol = dplyr::na_if(gene_symbol, "")
  )




# -----------------------------------------------------------------------------
# Gene/PAS annotation used by the final 3'aTWAS analysis
# -----------------------------------------------------------------------------

valid_gene_symbol <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & nzchar(x) & x != "-" & grepl("[A-Za-z0-9]", x)
}

gene_key <- function(x) {
  x <- trimws(as.character(x))
  x[!valid_gene_symbol(x)] <- NA_character_
  toupper(x)
}

collapse_unique <- function(x, sep = "; ") {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  paste(sort(x), collapse = sep)
}

safe_min_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else min(x)
}

safe_max_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else max(x)
}

WTTS_gene_pas_summary <- OrigID_Symbol %>%
  dplyr::mutate(gene_key = gene_key(gene_symbol)) %>%
  dplyr::filter(!is.na(gene_key)) %>%
  dplyr::group_by(gene_key) %>%
  dplyr::summarise(
    WTTS_Gene = dplyr::first(gene_symbol[valid_gene_symbol(gene_symbol)]),
    WTTS_PAS_n = dplyr::n_distinct(orig_id),
    .groups = "drop"
  ) %>%
  dplyr::mutate(APA_multi_PAS = WTTS_PAS_n >= 2L)

# =============================================================================
# SECTION 3 OF 5
# EVS CONSTRUCTION AND EVS SUPPORT FIGURES
# =============================================================================

prepare_comparison_data <- function(comparison_name, group1_prefix, group2_prefix, WTTS_Seq, meta_all) {
  keep_ids <- grepl(paste0("^", group1_prefix, "_"), meta_all$id) |
    grepl(paste0("^", group2_prefix, "_"), meta_all$id)

  meta_sub <- meta_all[keep_ids, , drop = FALSE]

  coldata <- meta_sub[, c("condition"), drop = FALSE]

  sample_ids <- rownames(meta_sub)

  missing_samples <- setdiff(sample_ids, colnames(WTTS_Seq))

  if (length(missing_samples) > 0L) {
    stop(
      "Missing samples in WTTS file for ",
      comparison_name,
      ": ",
      paste(missing_samples, collapse = ", ")
    )
  }

  count_sub <- WTTS_Seq[, sample_ids, drop = FALSE]
  rownames(count_sub) <- rownames(WTTS_Seq)
  count_sub <- count_sub[rowSums(as.matrix(count_sub)) > 0, , drop = FALSE]

  stopifnot(all(colnames(count_sub) == rownames(coldata)))

  list(
    comparison_name = comparison_name,
    count_matrix = coerce_raw_count_matrix_for_deseq2(
      count_sub,
      context = paste0(comparison_name, " raw comparison matrix")
    ),
    coldata = coldata
  )
}


coerce_raw_count_matrix_for_deseq2 <- function(count_mat, context = "count matrix") {
  original_rownames <- rownames(count_mat)
  original_colnames <- colnames(count_mat)

  count_mat <- as.matrix(count_mat)

  if (!is.numeric(count_mat)) {
    suppressWarnings(storage.mode(count_mat) <- "numeric")
  }

  if (!is.numeric(count_mat)) {
    stop(context, " must be numeric raw counts before DESeq2.")
  }

  if (any(!is.finite(count_mat) | is.na(count_mat))) {
    stop(context, " contains NA or non-finite values after numeric coercion.")
  }

  if (any(count_mat < 0)) {
    stop(context, " contains negative values; DESeq2 requires non-negative counts.")
  }

  rounded <- round(count_mat)

  if (any(abs(count_mat - rounded) > 1e-6)) {
    warning(context, " contained non-integer values; values were rounded for DESeq2.")
  }

  if (any(rounded > .Machine$integer.max)) {
    stop(context, " contains counts larger than R integer storage can represent.")
  }

  storage.mode(rounded) <- "integer"
  rownames(rounded) <- original_rownames
  colnames(rounded) <- original_colnames

  rounded
}

make_rank_matrix_for_track <- function(count_matrix, coldata, track_key) {
  track_key <- match.arg(track_key, EVS_TRACKS_ALL)
  dds_v <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(count_matrix, context = "EVS pre-split full comparison matrix"),
    colData = coldata, design = make_design_formula(coldata))
  if (identical(RANK_ON, "raw"))
    return(list(rank_matrix = as.data.frame(DESeq2::counts(dds_v)), preprocessing_label = "Raw counts prior to EVS"))
  if (RANK_ON %in% c("norm", "sqrt")) {
    dds_v <- DESeq2::estimateSizeFactors(dds_v)
    nc <- DESeq2::counts(dds_v, normalized = TRUE)
    if (identical(RANK_ON, "sqrt"))
      return(list(rank_matrix = as.data.frame(sqrt(nc)),
                  preprocessing_label = "Square root of DESeq2 normalized counts prior to EVS"))
    return(list(rank_matrix = as.data.frame(nc),
                preprocessing_label = "DESeq2 median-of-ratios normalized counts prior to EVS"))
  }
  v <- tryCatch(DESeq2::vst(dds_v, blind = TRUE),
                error = function(e) DESeq2::varianceStabilizingTransformation(dds_v, blind = TRUE))
  list(rank_matrix = as.data.frame(SummarizedExperiment::assay(v)),
       preprocessing_label = "DESeq2 variance-stabilizing transformation (blind) prior to EVS")
}

compute_pc1_loading_table <- function(value_df, sample_names, top_n = top_n_target, preprocessing_label = "Normalized prior to EVS") {
  x <- as.matrix(value_df[, sample_names, drop = FALSE])
  storage.mode(x) <- "numeric"

  if (ncol(x) < 2L) {
    stop("EVS PCA requires at least two samples in each condition.")
  }

  # PCA of the condition's samples on the supplied matrix (the ranking matrix of the
  # full comparison; no further transformation), centred and unscaled. PASs are
  # ranked by |PC1 loading| (rank 1 = largest); top_n marks the top-k set.
  pca_fit <- stats::prcomp(
    t(x),
    center = TRUE,
    scale. = FALSE,
    rank. = 2
  )

  loading_abs <- abs(pca_fit$rotation[, 1])

  loading_tbl <- data.frame(
    feature_id = names(loading_abs),
    pc1_loading_abs = unname(loading_abs),
    stringsAsFactors = FALSE
  )

  loading_tbl <- loading_tbl[
    order(loading_tbl$pc1_loading_abs, decreasing = TRUE),
    ,
    drop = FALSE
  ]

  loading_tbl$rank <- seq_len(nrow(loading_tbl))

  cutoff_info <- resolve_top_n_cutoff(
    loading_tbl$pc1_loading_abs,
    top_n = top_n
  )

  loading_tbl$split_class <- ifelse(
    loading_tbl$rank <= cutoff_info$top_n_actual,
    "high_loading",
    "background_loading"
  )

  list(
    pca_fit = pca_fit,
    loading_table = loading_tbl,
    cutoff = cutoff_info$cutoff_value,
    top_n_used = cutoff_info$top_n_actual,
    preprocessing_label = preprocessing_label
  )
}

# Dispersion trend (every view and the choice of k):
#   alpha(mean) = a0 + a1 * mean^(-b), i.e. variance = mean + a1 * mean^(2 - b)
#   + a0 * mean^2. b = 1 is DESeq2's parametric trend (NB1 + NB2); b is
#   estimated (NB-P form), so each view's own fit decides how far it departs
#   from NB1 + NB2. Fitted by DESeq2's rule for its parametric trend: gamma
#   deviance of the gene-wise dispersions (>= 1e-6) is minimised, PASs whose
#   gene-wise/fitted ratio lies outside 1e-4..15 are removed and the fit is
#   repeated until that set no longer changes. Three starting points (the b = 1
#   fit, b = 1.3 and b = 0.7) guard against a local minimum.
#   Every comparison of fits (fit gain over k, the per-PAS Leading Edge versus
#   Remainder marks) uses the same loss as the fit: the unit deviance with the
#   ratio held to 1e-4..15 (trend_loss), so a PAS outside that window adds a
#   constant and pulls on no fit. At the fit's fixed point this is exactly the
#   loss the fit minimises.
trend_unit_dev <- function(y, f) y / f - log(y / f) - 1
trend_loss <- function(y, f) { r <- pmin(pmax(y / f, 1e-4), 15); r - log(r) - 1 }
trend_at <- function(co, x) co[1] + co[2] * x^(-co[3])

# b = 1 fit exactly as DESeq2's parametricDispersionFit (gamma GLM, identity link).
trend_params_b1 <- function(bm, ge) {
  if (length(ge) < 100L) return(NULL)
  co <- c(0.1, 1); keep <- rep(TRUE, length(ge))
  for (it in 1:20) {
    fit <- tryCatch(suppressWarnings(stats::glm(ge[keep] ~ I(1 / bm[keep]), family = stats::Gamma(link = "identity"),
                                                start = co)), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    old <- co; co <- unname(stats::coef(fit))
    if (!all(is.finite(co)) || any(co <= 0)) return(NULL)
    f <- co[1] + co[2] / bm
    keep <- ge / f > 1e-4 & ge / f < 15
    if (sum(keep) < 100L) return(NULL)
    if (sum(log(co / old)^2) < 1e-6) break
  }
  c(co, 1)
}

# Power trend: returns c(a0, a1, b), or NULL if the fit fails.
trend_params <- function(bm, ge) {
  if (length(ge) < 100L) return(NULL)
  b1 <- trend_params_b1(bm, ge)
  starts <- list(c(if (is.null(b1)) c(log(0.1), log(1)) else log(b1[1:2]), 0), c(log(0.05), log(5), log(1.3)),
                 c(log(0.1), log(1), log(0.7)))
  keep <- rep(TRUE, length(ge)); co <- NULL; stable <- FALSE
  for (it in 1:30) {
    obj <- function(p) sum(trend_unit_dev(ge[keep], exp(p[1]) + exp(p[2]) * bm[keep]^(-exp(p[3]))))
    fits <- lapply(starts, function(p) tryCatch(stats::optim(p, obj, method = "Nelder-Mead",
                                                              control = list(maxit = 5000, reltol = 1e-12)), error = function(e) NULL))
    fits <- Filter(function(z) !is.null(z) && z$convergence == 0L && is.finite(z$value) && all(is.finite(z$par)), fits)
    if (!length(fits)) return(NULL)                    # no start converged: the fit has failed
    best <- fits[[which.min(vapply(fits, function(z) z$value, numeric(1)))]]
    co <- exp(best$par); f <- trend_at(co, bm)
    nk <- is.finite(f) & f > 0 & ge / f > 1e-4 & ge / f < 15
    if (sum(nk) < 100L) return(NULL)
    if (identical(nk, keep)) { stable <- TRUE; break }
    keep <- nk; starts[[1]] <- best$par
  }
  attr(co, "converged") <- stable                      # FALSE: the excluded set never stabilised in 30 rounds
  co
}

# Total loss (trend_loss) of the gene-wise dispersions about the fitted power trend.
trend_deviance <- function(bm, ge) {
  co <- trend_params(bm, ge)
  if (is.null(co) || !isTRUE(attr(co, "converged"))) return(NA_real_)   # a non-converged fit is not compared
  d <- sum(trend_loss(ge, trend_at(co, bm)))
  if (is.finite(d)) d else NA_real_
}

# Fits the power trend to one DESeq2 view and installs it, with the prior
# variance for the MAP step (with the median centre, the view's estimated tau2;
# see below). The b = 1 fit is computed alongside and both
# are recorded (Table_Dispersion_Trends.csv): the deviance gain of the free
# exponent, on the PASs inside the outlier window of both fits, documents how
# far each view departs from NB1 + NB2. If the power fit fails, DESeq2's
# parametric trend is used and this is recorded.
dispersion_trend_rows <- list()
fit_view_trend <- function(dds, dataset_name, record = TRUE) {
  mc <- S4Vectors::mcols(dds); bm <- mc$baseMean; ge <- mc$dispGeneEst
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  co <- trend_params(bm[use], ge[use]); c1 <- trend_params_b1(bm[use], ge[use])
  if (is.null(co)) {
    message("[", dataset_name, "] power trend failed; DESeq2's parametric trend used instead")
    dds <- DESeq2::estimateDispersionsFit(dds, fitType = "parametric"); form <- "parametric (power fit failed)"
  } else {
    tau2 <- NA_real_; centre_factor <- 1
    if (identical(TREND_CENTRE, "median")) {
      m_s <- ncol(dds); p_s <- ncol(stats::model.matrix(DESeq2::design(dds), as.data.frame(SummarizedExperiment::colData(dds))))
      r <- log(ge[use]) - log(trend_at(co, bm[use]))
      # tau2 = biological spread of the log dispersions about the trend: the
      # observed robust variance, mad(r)^2, minus the sampling variance of a log
      # gene-wise estimate, trigamma(nu/2) (nu = samples - coefficients; 0.284 for
      # nu = 8). This is DESeq2's own prior-variance estimate without its floor
      # of 0.25, a guard for designs with so few residual degrees of freedom that
      # the difference is not positive.
      tau2 <- max(stats::mad(r[is.finite(r)])^2 - trigamma((m_s - p_s) / 2), 0)
      centre_factor <- exp(-tau2 / 2)
      conv <- attr(co, "converged"); co[1:2] <- co[1:2] * centre_factor; attr(co, "converged") <- conv
    }
    trend <- function(q) co[1] + co[2] * q^(-co[3])
    attr(trend, "coefficients") <- c(a0 = co[1], a1 = co[2], b = co[3]); attr(trend, "fitType") <- "power"
    DESeq2::dispersionFunction(dds) <- trend
    # The MAP shrinkage prior uses the same tau2 as the centre, so the trend and
    # the width of the prior describe the same distribution. DESeq2 would use
    # max(tau2, 0.25): this changes only a view whose tau2 is below 0.25 (at 4 h,
    # the Leading Edge, 0.185); where tau2 > 0.25 (Original, Remainder) the value
    # is the one DESeq2 uses. tau2 <= 0 is a failed estimate (sampling variance
    # exceeds the observed spread), not a small spread: that view keeps DESeq2's
    # default prior variance. The
    # dispersion-outlier rule is unchanged (it uses the observed spread, mad(r)^2).
    # The calls search in the k-p cut runs through this function, so candidate
    # splits are scored with the same prior.
    # estimateDispersionsMAP() recomputes (and floors) the prior variance unless
    # it is passed in, so the value is stored here and passed by map_dispersions().
    S4Vectors::metadata(dds)$evs_prior_var <-
      if (identical(TREND_CENTRE, "median") && is.finite(tau2) && tau2 > 0) tau2 else NULL
    form <- if (isTRUE(attr(co, "converged"))) "power" else "power (outlier set not stable after 30 rounds)"
    S4Vectors::metadata(dds)$evs_trend_form <- form
    if (!isTRUE(attr(co, "converged"))) message("[", dataset_name, "] WARNING: power-trend outlier set did not stabilise; flagged in Table_Dispersion_Trends")
    message(sprintf("[%s] power trend: a0 = %.4f, a1 = %.3f, b = %.3f (centre %s, factor %.3f)", dataset_name, co[1], co[2], co[3],
                    TREND_CENTRE, centre_factor))
  }
  if (record) {
    gain <- NA_real_; n_cmp <- NA_integer_
    if (!is.null(co) && !is.null(c1)) {
      y <- ge[use]; x <- bm[use]; co_fit <- co; co_fit[1:2] <- co[1:2] / centre_factor
      fp <- trend_at(co_fit, x); f1 <- trend_at(c1, x)
      w <- y / fp > 1e-4 & y / fp < 15 & y / f1 > 1e-4 & y / f1 < 15
      gain <- sum(trend_unit_dev(y[w], f1[w])) - sum(trend_unit_dev(y[w], fp[w])); n_cmp <- sum(w)
    }
    dispersion_trend_rows[[dataset_name]] <<- data.frame(Dataset = dataset_name, Trend_used = form, PAS_used = sum(use),
      a0 = if (is.null(co)) NA_real_ else co[1], a1 = if (is.null(co)) NA_real_ else co[2], b = if (is.null(co)) NA_real_ else co[3],
      a0_b1 = if (is.null(c1)) NA_real_ else c1[1], a1_b1 = if (is.null(c1)) NA_real_ else c1[2],
      Deviance_gain_free_b = gain, PAS_compared = n_cmp, Centre = TREND_CENTRE,
      Prior_var_tau2 = if (is.null(co)) NA_real_ else tau2, Centre_factor = if (is.null(co)) NA_real_ else centre_factor)
    save_csv(dplyr::bind_rows(dispersion_trend_rows), file.path(summary_table_dir, "Table_Dispersion_Trends.csv"))
  }
  dds
}

# MAP dispersions with the view's estimated prior variance (fit_view_trend);
# without one, DESeq2's own (floored) prior variance.
map_dispersions <- function(dds) {
  pv <- S4Vectors::metadata(dds)$evs_prior_var
  if (is.null(pv)) DESeq2::estimateDispersionsMAP(dds) else DESeq2::estimateDispersionsMAP(dds, dispPriorVar = pv)
}

# Pareto knee: keep the Pareto front of (cost, good)
# (lowest cost first; for equal cost the most good, then the largest k; only
# points that raise good), rescale both axes to 0-1, take the point farthest
# from the straight line joining the first and last front points; ties go to
# the most good, then the least cost, then the largest k.
pareto_knee <- function(k, good, cost) {
  d <- data.frame(k = k, good = good, cost = cost)
  d <- d[order(d$cost, -d$good, -d$k), , drop = FALSE]
  d <- d[!duplicated(d$cost), , drop = FALSE]
  prev_best <- c(-Inf, cummax(d$good)[-nrow(d)])
  fr <- d[d$good > prev_best, , drop = FALSE]
  fr <- fr[order(fr$cost, fr$good, fr$k), , drop = FALSE]
  if (nrow(fr) < 3L || diff(range(fr$good)) == 0 || diff(range(fr$cost)) == 0) return(NA_integer_)
  gn <- (fr$good - min(fr$good)) / diff(range(fr$good))
  cn <- (fr$cost - min(fr$cost)) / diff(range(fr$cost))
  x1 <- cn[1]; y1 <- gn[1]; x2 <- cn[length(cn)]; y2 <- gn[length(gn)]
  dist <- abs((y2 - y1) * cn - (x2 - x1) * gn + x2 * y1 - y2 * x1) / sqrt((y2 - y1)^2 + (x2 - x1)^2)
  cand <- fr[abs(dist - max(dist)) < 1e-12, , drop = FALSE]
  cand <- cand[order(-cand$good, cand$cost, -cand$k), , drop = FALSE]
  as.integer(cand$k[1])
}

# Three-segment least-squares fit of a 0/1 sequence; returns the two breakpoints
# (positions) between the segments.
evs_three_segments <- function(f, n_grid = 400L, min_len = 50L) {
  n <- length(f); cs <- c(0, cumsum(f)); cs2 <- c(0, cumsum(f^2))
  sse <- function(i, j) (cs2[j + 1] - cs2[i + 1]) - (cs[j + 1] - cs[i + 1])^2 / pmax(j - i, 1)
  grid <- unique(round(seq(min_len, n - min_len, length.out = n_grid))); best <- c(Inf, NA, NA)
  for (a in grid) {
    b <- grid[grid > a + min_len]; if (!length(b)) next
    v <- sse(0, a) + sse(a, b) + sse(b, n); i <- which.min(v)
    if (v[i] < best[1]) best <- c(v[i], a, b[i])
  }
  as.integer(best[2:3])
}

# Dispersion regimes along one shape's ranking. The power trend is fitted to all
# PASs and to each side of every candidate k; the fit gain peaks at k_peak. With
# the Leading Edge and Remainder trends at k_peak, each PAS is marked 1 if its
# gene-wise dispersion fits the Leading Edge trend better (lower gamma
# deviance), else 0. Walking down the ranking (entry rank), a three-segment fit
# of these marks gives two breakpoints: c2, the end of the Leading Edge regime,
# and c1, the start of the Remainder regime. Between them lies the divergence
# regime, where the cutoff is chosen.
evs_regimes <- function(r_t, r_u, n, bm, ge, use, shape, label) {
  entry <- evs_entry_rank(r_t, r_u, n, shape)
  k_max <- min(15000L, floor(n / 2))
  d_all <- trend_deviance(bm[use], ge[use])
  if (!is.finite(d_all)) stop("[", label, "] dispersion-trend fit for all PASs failed.")
  gain <- function(k) {
    le <- (entry <= k)[use]
    if (sum(le) < EVS_CALLS_MIN_SIDE || sum(!le) < EVS_CALLS_MIN_SIDE) return(NA_real_)
    v <- d_all - trend_deviance(bm[use][le], ge[use][le]) - trend_deviance(bm[use][!le], ge[use][!le])
    if (is.finite(v)) v else NA_real_
  }
  ks <- seq(250L, k_max, by = 250L); g <- vapply(ks, gain, numeric(1))
  if (!any(is.finite(g))) stop("[", label, "] no candidate k gave a valid trend fit (", shape, ").")
  k0 <- ks[which.max(g)]
  ks2 <- setdiff(seq(max(25L, k0 - 225L), min(k_max, k0 + 225L), by = 25L), ks)
  g2 <- vapply(ks2, gain, numeric(1))
  all_k <- c(ks, ks2); all_g <- c(g, g2); k_peak <- all_k[which.max(all_g)]
  le_pk <- (entry <= k_peak)[use]
  pL <- trend_params(bm[use][le_pk], ge[use][le_pk]); pR <- trend_params(bm[use][!le_pk], ge[use][!le_pk])
  if (is.null(pL) || is.null(pR)) stop("[", label, "] trend fit at the fit-gain peak failed (", shape, ").")
  delta <- trend_loss(ge[use], trend_at(pR, bm[use])) - trend_loss(ge[use], trend_at(pL, bm[use]))
  e <- entry[use]; o <- order(e); f <- as.numeric(is.finite(delta[o]) & delta[o] > 0)
  bp <- evs_three_segments(f)
  c2 <- as.integer(e[o][bp[1]]); c1 <- as.integer(e[o][bp[2]])
  list(k_peak = k_peak, c2 = c2, c1 = c1, k_max = k_max,
       share = c(mean(f[seq_len(bp[1])]), mean(f[(bp[1] + 1):bp[2]]), mean(f[(bp[2] + 1):length(f)])),
       gain_scan = data.frame(Shape = shape, k = all_k, Fit_gain = all_g)[order(all_k), ])
}

# k and shape (SEQUENCE_EVS_K_METHOD = calls). For each shape, c2 and c1 come
# from the dispersion trends (evs_regimes). Within [c2, c1], k is the split
# giving the most BH < 0.10 calls in the Leading Edge and Remainder together,
# each part analysed exactly as in run_core_analysis() up to the BH step. The
# search tries k on a 500 grid across the window, then moves to k - step or
# k + step while either gives more calls, with steps 250, 100, 50, 25, 10 and
# 5, never leaving the window. The shape with more calls is used (ties: circle).
# Returns k with attribute "shape".
evs_calls_k <- function(count_matrix, coldata, track_key, record, label, cmp_label, track_lab) {
  y <- coerce_raw_count_matrix_for_deseq2(count_matrix, context = paste0(label, " calls-k input"))
  rmat <- as.matrix(make_rank_matrix_for_track(y, coldata, track_key)$rank_matrix)
  ids <- rownames(rmat); n <- length(ids); y <- y[ids, , drop = FALSE]
  cond_rank <- function(smp) {
    pc <- stats::prcomp(t(rmat[, smp, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2)
    r <- integer(n); r[order(abs(pc$rotation[, 1]), decreasing = TRUE)] <- seq_len(n); r
  }
  r_t <- cond_rank(colnames(rmat)[coldata$condition == "trt"])
  r_u <- cond_rank(colnames(rmat)[coldata$condition == "untrt"])
  design <- make_design_formula(coldata)

  # Gene-wise dispersions of all PASs (for the regimes).
  dds0 <- DESeq2::DESeqDataSetFromMatrix(countData = y, colData = coldata, design = design)
  dds0 <- DESeq2::estimateSizeFactors(dds0)
  dds0 <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds0))
  bm <- S4Vectors::mcols(dds0)$baseMean; ge <- S4Vectors::mcols(dds0)$dispGeneEst
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  rm(dds0)

  ofk <- original_filter_keep(count_matrix, coldata)
  part_calls <- function(part_ids) {
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = y[part_ids, , drop = FALSE], colData = coldata, design = design)
    dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]
    dds <- DESeq2::estimateSizeFactors(dds)
    dds <- DESeq2::estimateDispersionsGeneEst(dds)
    dds <- fit_view_trend(dds, paste(label, "k scan"), record = FALSE)
    # A split where the power trend failed is not a valid candidate: a fallback
    # or failed trend could inflate the calls, which the search would then pick.
    if (!identical(S4Vectors::metadata(dds)$evs_trend_form, "power")) return(c(bh = NA, bh_lfc1 = NA))
    dds <- map_dispersions(dds)
    dds <- DESeq2::nbinomWaldTest(dds, betaPrior = FALSE)
    res <- DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), alpha = BH_FDR_STANDARD, pAdjustMethod = "BH")
    res <- apply_filter_keep(res, ofk$std$keep)      # the Original's independent-filtering cut, as in the final analysis
    sig <- !is.na(res$padj) & res$padj < BH_FDR_STANDARD
    c(bh = sum(sig), bh_lfc1 = sum(sig & abs(res$log2FoldChange) >= lfc_boundary))
  }
  scan <- data.frame(); bracket <- data.frame(); regimes <- data.frame(); gains <- data.frame()
  eval_k <- function(shape, k, lo, hi, step) {
    k <- as.integer(k)
    hit <- nrow(scan) > 0 && any(scan$Shape == shape & scan$k == k)
    if (hit) return(scan$Calls[scan$Shape == shape & scan$k == k][1])
    if (k < lo || k > hi) return(NA_real_)
    le <- evs_le_mask(r_t, r_u, k, n, shape)
    if (sum(le) < EVS_CALLS_MIN_SIDE || sum(!le) < EVS_CALLS_MIN_SIDE) return(NA_real_)
    a <- tryCatch(suppressMessages(part_calls(ids[le])), error = function(e) c(bh = NA, bh_lfc1 = NA))
    b <- tryCatch(suppressMessages(part_calls(ids[!le])), error = function(e) c(bh = NA, bh_lfc1 = NA))
    tot <- a[["bh"]] + b[["bh"]]                              # NA if either part's trend failed
    scan <<- rbind(scan, data.frame(Shape = shape, k = k, Leading_Edge = sum(le), Calls_LE = a[["bh"]], Calls_Rem = b[["bh"]],
                                    Calls = tot, Calls_LFC1 = a[["bh_lfc1"]] + b[["bh_lfc1"]], Step = step))
    message(sprintf("[%s] k scan %s k = %d: Leading Edge %d, BH calls %s (LE %s + Rem %s)", label, shape, k, sum(le),
                    tot, a[["bh"]], b[["bh"]]))
    tot
  }
  better <- function(x, y) is.finite(x) && (!is.finite(y) || x > y)
  search_shape <- function(shape) {
    rg <- evs_regimes(r_t, r_u, n, bm, ge, use, shape, label)
    lo <- min(rg$c2, rg$c1); hi <- max(rg$c2, rg$c1)
    message(sprintf("[%s] %s: fit-gain peak k = %d; Leading Edge regime to c2 = %d, divergence regime %d-%d, Remainder regime from c1 = %d (share fitting the Leading Edge trend %.2f / %.2f / %.2f)",
                    label, shape, rg$k_peak, rg$c2, lo, hi, rg$c1, rg$share[1], rg$share[2], rg$share[3]))
    regimes <<- rbind(regimes, data.frame(Shape = shape, k_peak = rg$k_peak, c2 = rg$c2, c1 = rg$c1,
                                          Share_LE_fit_LE_regime = rg$share[1], Share_LE_fit_divergence = rg$share[2],
                                          Share_LE_fit_Remainder_regime = rg$share[3]))
    gains <<- rbind(gains, rg$gain_scan)
    best_k <- NA_integer_; best <- NA_real_
    for (k in unique(c(seq(lo, hi, by = 500L), hi))) {      # grid across the divergence regime
      v <- eval_k(shape, k, lo, hi, "grid 500")
      if (better(v, best)) { best <- v; best_k <- as.integer(k) }
    }
    if (!is.finite(best)) return(list(k = NA_integer_, calls = NA_real_))
    for (st in setdiff(EVS_CALLS_STEPS, 500L)) {           # back and forth, finer each round, inside [c2, c1]
      repeat {
        k_lo <- best_k - st; k_hi <- best_k + st
        v_lo <- eval_k(shape, k_lo, lo, hi, paste("step", st)); v_hi <- eval_k(shape, k_hi, lo, hi, paste("step", st))
        move <- if (better(v_hi, best) && (!is.finite(v_lo) || v_hi >= v_lo)) "up" else if (better(v_lo, best)) "down" else "stay"
        bracket <<- rbind(bracket, data.frame(Shape = shape, Step = st, k_minus = k_lo, Calls_minus = v_lo, k = best_k,
                                              Calls_k = best, k_plus = k_hi, Calls_plus = v_hi, Move = move))
        message(sprintf("[%s] %s step %d: %d (%s calls) | k = %d (%s) | %d (%s) -> %s",
                        label, shape, st, k_lo, v_lo, best_k, best, k_hi, v_hi, move))
        if (move == "up") { best <- v_hi; best_k <- k_hi }
        else if (move == "down") { best <- v_lo; best_k <- k_lo }
        else break
      }
    }
    message(sprintf("[%s] %s: best k = %d with %s BH calls (window %d-%d)", label, shape, best_k, best, lo, hi))
    list(k = best_k, calls = best, c2 = rg$c2, c1 = rg$c1, k_peak = rg$k_peak)
  }
  shapes <- if (identical(EVS_SHAPE, "both")) c("circle", "square") else EVS_SHAPE
  found <- lapply(shapes, search_shape); names(found) <- shapes
  calls <- vapply(found, function(z) z$calls, numeric(1))
  if (!any(is.finite(calls))) stop("[", label, "] no candidate k could be analysed.")
  pick <- shapes[which.max(replace(calls, !is.finite(calls), -Inf))]   # ties: first listed (circle)
  best <- as.integer(found[[pick]]$k)
  message(sprintf("[%s] EVS k = %d, %s (%s BH calls)", label, best, pick, calls[[pick]]))
  if (record) {
    w <- function(d, nm) if (nrow(d)) utils::write.csv(cbind(Comparison = label, d),
                     file.path(summary_table_dir, paste0(nm, label, ".csv")), row.names = FALSE)
    w(scan[order(scan$Shape, scan$k), ], "Table_EVS_Calls_K_Scan_")
    w(bracket, "Table_EVS_Calls_K_Bracket_")
    w(regimes, "Table_EVS_Regimes_")
    w(gains, "Table_EVS_Trend_K_Scan_")
    get <- function(sh, el) if (sh %in% shapes && !is.null(found[[sh]][[el]])) found[[sh]][[el]] else NA
    k_tab <- file.path(summary_table_dir, "Table_EVS_Trend_K.csv")
    utils::write.csv(rbind(if (file.exists(k_tab)) utils::read.csv(k_tab) else NULL,
                           data.frame(Comparison = cmp_label, Track = track_lab, Method = EVS_K_METHOD, k_star = best,
                                      Shape = pick, Calls_at_k = calls[[pick]],
                                      Circle_c2 = get("circle", "c2"), Circle_c1 = get("circle", "c1"),
                                      Best_circle_k = get("circle", "k"), Best_circle_calls = get("circle", "calls"),
                                      Square_c2 = get("square", "c2"), Square_c1 = get("square", "c1"),
                                      Best_square_k = get("square", "k"), Best_square_calls = get("square", "calls"),
                                      Leading_Edge = sum(evs_le_mask(r_t, r_u, best, n, pick)), PAS = n,
                                      Candidates_evaluated = nrow(scan))),
                     k_tab, row.names = FALSE)
  }
  structure(best, shape = pick)
}


# k and p (SEQUENCE_EVS_K_METHOD = kp). Gene-wise dispersions of all PASs are
# estimated once. For each (k, p) on the grid (k = 500, 1,000, ..., k_max;
# p = KP_P_GRID), the Leading Edge is power mean >= z(k) and the fit gain is
# D_all - D_LE - D_REM (trend_deviance, the loss the trend fit minimises). The
# best pair is refined (k steps 100 then 25 around it; p steps 0.1 between its
# grid neighbours when finite). Then, at that p, the k band whose fit gain is
# within KP_FIT_BAND of the maximum is searched for the most BH calls (each part
# analysed as in run_core_analysis() up to BH; a split whose power trend fails
# is excluded), grid 500 across the band then steps 250, 100, 50, 25, 10, 5.
# Returns k with attributes shape = "power" and p.
evs_kp_k <- function(count_matrix, coldata, track_key, record, label, cmp_label, track_lab) {
  y <- coerce_raw_count_matrix_for_deseq2(count_matrix, context = paste0(label, " k-p input"))
  rmat <- as.matrix(make_rank_matrix_for_track(y, coldata, track_key)$rank_matrix)
  ids <- rownames(rmat); n <- length(ids); y <- y[ids, , drop = FALSE]
  cond_load <- function(smp) {
    pc <- stats::prcomp(t(rmat[, smp, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2)
    abs(pc$rotation[, 1])
  }
  rank_of <- function(l) { r <- integer(n); r[order(l, decreasing = TRUE)] <- seq_len(n); r }
  l_t <- cond_load(colnames(rmat)[coldata$condition == "trt"]); l_u <- cond_load(colnames(rmat)[coldata$condition == "untrt"])
  z_t <- evs_rank_z(rank_of(l_t), n)
  z_u <- evs_rank_z(rank_of(l_u), n)
  design <- make_design_formula(coldata)
  dds0 <- DESeq2::DESeqDataSetFromMatrix(countData = y, colData = coldata, design = design)
  dds0 <- DESeq2::estimateSizeFactors(dds0)
  dds0 <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds0))
  bm <- S4Vectors::mcols(dds0)$baseMean; ge <- S4Vectors::mcols(dds0)$dispGeneEst
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  rm(dds0)
  d_all <- trend_deviance(bm[use], ge[use])
  if (!is.finite(d_all)) stop("[", label, "] dispersion-trend fit for all PASs failed.")
  k_max <- min(15000L, floor(n / 2))
  le_of <- function(k, p) evs_power_mean(z_t, z_u, p) >= evs_rank_z(k, n)
  fits <- data.frame()
  gain_of <- function(k, p, stage) {
    hit <- nrow(fits) > 0 && any(fits$k == k & fits$p == p)
    if (hit) return(fits$Fit_gain[fits$k == k & fits$p == p][1])
    le <- le_of(k, p); lu <- le[use]
    g <- if (sum(lu) < EVS_CALLS_MIN_SIDE || sum(!lu) < EVS_CALLS_MIN_SIDE) NA_real_ else {
      v <- d_all - trend_deviance(bm[use][lu], ge[use][lu]) - trend_deviance(bm[use][!lu], ge[use][!lu])
      if (is.finite(v)) v else NA_real_
    }
    fits <<- rbind(fits, data.frame(k = as.integer(k), p = p, Leading_Edge = sum(le),
                                    Joint_LE = sum(z_t >= evs_rank_z(k, n) & z_u >= evs_rank_z(k, n)),
                                    Fit_gain = g, Stage = stage))
    g
  }
  message("[", label, "] k-p grid: fit gain for ", length(seq(500L, k_max, by = 500L)) * length(KP_P_GRID), " splits...")
  for (k in seq(500L, k_max, by = 500L)) for (p in KP_P_GRID) gain_of(k, p, "grid")
  if (!any(is.finite(fits$Fit_gain))) stop("[", label, "] no (k, p) split gave a valid trend fit.")
  best_of <- function() { ok <- is.finite(fits$Fit_gain); fits[ok, , drop = FALSE][which.max(fits$Fit_gain[ok]), ] }
  b <- best_of()
  # refine p between its grid neighbours (finite p only)
  if (is.finite(b$p)) {
    i <- match(b$p, KP_P_GRID); lo <- KP_P_GRID[max(1, i - 1)]; hi <- KP_P_GRID[min(length(KP_P_GRID), i + 1)]
    lo <- if (is.finite(lo)) lo else b$p - 4; hi <- if (is.finite(hi)) hi else b$p + 4
    for (p in unique(round(seq(lo, hi, by = 0.1), 1))) gain_of(b$k, p, "refine p")
  }
  b <- best_of()
  for (k in seq(max(500L, b$k - 500L), min(k_max, b$k + 500L), by = 100L)) gain_of(k, b$p, "refine k 100")
  b <- best_of()
  for (k in seq(max(25L, b$k - 100L), min(k_max, b$k + 100L), by = 25L)) gain_of(k, b$p, "refine k 25")
  b <- best_of(); p_best <- b$p; k_fit <- as.integer(b$k); g_max <- b$Fit_gain
  message(sprintf("[%s] best dispersion fit: k = %d, p = %s, Leading Edge %d, fit gain %.1f", label, k_fit, format(p_best), b$Leading_Edge, g_max))

  # k band at p_best: contiguous k around k_fit with fit gain >= KP_FIT_BAND * max
  for (k in seq(500L, k_max, by = 250L)) gain_of(k, p_best, "band scan")
  at_p <- fits[fits$p == p_best & is.finite(fits$Fit_gain), , drop = FALSE]; at_p <- at_p[order(at_p$k), ]
  inb <- at_p$Fit_gain >= KP_FIT_BAND * g_max; j <- match(k_fit, at_p$k)
  a <- j; while (a > 1 && inb[a - 1]) a <- a - 1
  z2 <- j; while (z2 < nrow(at_p) && inb[z2 + 1]) z2 <- z2 + 1
  band <- c(at_p$k[a], at_p$k[z2])
  message(sprintf("[%s] fit-gain band (>= %.3f of max) at p = %s: k %d-%d", label, KP_FIT_BAND, format(p_best), band[1], band[2]))

  ofk <- original_filter_keep(count_matrix, coldata)
  part_calls <- function(part_ids) {
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = y[part_ids, , drop = FALSE], colData = coldata, design = design)
    dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]
    dds <- DESeq2::estimateSizeFactors(dds)
    dds <- DESeq2::estimateDispersionsGeneEst(dds)
    dds <- fit_view_trend(dds, paste(label, "k scan"), record = FALSE)
    if (!identical(S4Vectors::metadata(dds)$evs_trend_form, "power")) return(c(bh = NA, bh_lfc1 = NA))
    dds <- map_dispersions(dds)
    dds <- DESeq2::nbinomWaldTest(dds, betaPrior = FALSE)
    res <- DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), alpha = BH_FDR_STANDARD, pAdjustMethod = "BH")
    res <- apply_filter_keep(res, ofk$std$keep)      # the Original's independent-filtering cut, as in the final analysis
    sig <- !is.na(res$padj) & res$padj < BH_FDR_STANDARD
    c(bh = sum(sig), bh_lfc1 = sum(sig & abs(res$log2FoldChange) >= lfc_boundary))
  }
  scan <- data.frame()
  eval_k <- function(k, step) {
    k <- as.integer(k)
    if (nrow(scan) && any(scan$k == k)) return(scan$Calls[scan$k == k][1])
    if (k < band[1] || k > band[2]) return(NA_real_)
    gk <- gain_of(k, p_best, "calls band check")            # every candidate must keep >= KP_FIT_BAND of the best fit
    if (!is.finite(gk) || gk < KP_FIT_BAND * g_max) {
      scan <<- rbind(scan, data.frame(k = k, p = p_best, Leading_Edge = NA, Calls_LE = NA, Calls_Rem = NA, Calls = NA,
                                      Calls_LFC1 = NA, Step = paste(step, "(below fit band)")))
      return(NA_real_)
    }
    le <- le_of(k, p_best)
    if (sum(le) < EVS_CALLS_MIN_SIDE || sum(!le) < EVS_CALLS_MIN_SIDE) return(NA_real_)
    A <- tryCatch(suppressMessages(part_calls(ids[le])), error = function(e) c(bh = NA, bh_lfc1 = NA))
    B <- tryCatch(suppressMessages(part_calls(ids[!le])), error = function(e) c(bh = NA, bh_lfc1 = NA))
    tot <- A[["bh"]] + B[["bh"]]                            # NA if either part's trend failed
    scan <<- rbind(scan, data.frame(k = k, p = p_best, Leading_Edge = sum(le), Calls_LE = A[["bh"]], Calls_Rem = B[["bh"]],
                                    Calls = tot, Calls_LFC1 = A[["bh_lfc1"]] + B[["bh_lfc1"]], Step = step))
    message(sprintf("[%s] calls k = %d (p = %s): Leading Edge %d, BH calls %s (LE %s + Rem %s)", label, k, format(p_best),
                    sum(le), tot, A[["bh"]], B[["bh"]]))
    tot
  }
  better <- function(x, y) is.finite(x) && (!is.finite(y) || x > y)
  best <- eval_k(k_fit, "fit best"); best_k <- k_fit
  if (band[2] > band[1]) {
    for (k in unique(c(seq(band[1], band[2], by = 500L), band[2]))) {
      v <- eval_k(k, "grid 500"); if (better(v, best)) { best <- v; best_k <- as.integer(k) }
    }
    for (st in setdiff(EVS_CALLS_STEPS, 500L)) repeat {
      v_lo <- eval_k(best_k - st, paste("step", st)); v_hi <- eval_k(best_k + st, paste("step", st))
      if (better(v_hi, best) && (!is.finite(v_lo) || v_hi >= v_lo)) { best <- v_hi; best_k <- best_k + st }
      else if (better(v_lo, best)) { best <- v_lo; best_k <- best_k - st }
      else break
    }
  }
  if (!is.finite(best)) { best_k <- k_fit; message("[", label, "] no valid calls count in the band; the fit-gain k is used") }
  le_final <- le_of(best_k, p_best)
  message(sprintf("[%s] EVS k = %d, p = %s: Leading Edge %d, Remainder %d (%s BH calls; fit-gain k %d)", label, best_k,
                  format(p_best), sum(le_final), sum(!le_final), best, k_fit))
  if (record) {
    fits <- fits[order(fits$p, fits$k), ]
    utils::write.csv(cbind(Comparison = label, fits), file.path(summary_table_dir, paste0("Table_EVS_KP_FitGain_", label, ".csv")), row.names = FALSE)
    if (nrow(scan)) utils::write.csv(cbind(Comparison = label, scan[order(scan$k), ]),
                                     file.path(summary_table_dir, paste0("Table_EVS_Calls_K_Scan_", label, ".csv")), row.names = FALSE)
    k_tab <- file.path(summary_table_dir, "Table_EVS_Trend_K.csv")
    utils::write.csv(rbind(if (file.exists(k_tab)) utils::read.csv(k_tab) else NULL,
                           data.frame(Comparison = cmp_label, Track = track_lab, Ranking = RANK_ON, Shared_prior = SHARED_PRIOR,
                                      Method = EVS_K_METHOD, k_star = best_k, p = p_best,
                                      Fit_gain_k = k_fit, Fit_gain_max = g_max,
                                      Fit_gain_at_k = fits$Fit_gain[fits$k == best_k & fits$p == p_best][1],
                                      Band_k_low = band[1], Band_k_high = band[2], Calls_at_k = best,
                                      Leading_Edge = sum(le_final), Remainder = sum(!le_final), PAS = n,
                                      Joint_LE = sum(z_t >= evs_rank_z(best_k, n) & z_u >= evs_rank_z(best_k, n)),
                                      Median_mean_LE = stats::median(bm[le_final]), Median_mean_REM = stats::median(bm[!le_final]),
                                      Median_dispersion_LE = stats::median(ge[le_final & use]),
                                      Median_dispersion_REM = stats::median(ge[!le_final & use]),
                                      Median_SD_LE = stats::median(sqrt(bm + ge * bm^2)[le_final & use]),
                                      Median_SD_REM = stats::median(sqrt(bm + ge * bm^2)[!le_final & use]))),
                     k_tab, row.names = FALSE)
    tryCatch(evs_kp_figure(fits, label, k_fit, p_best, best_k, scan, band, g_max), error = function(e) record_figure_failure(paste("k-p fit-gain figure", label), e))
    trt_lab <- unique(sub("_[0-9]+$", "", colnames(rmat)[coldata$condition == "trt"]))[1]
    ctl_lab <- unique(sub("_[0-9]+$", "", colnames(rmat)[coldata$condition == "untrt"]))[1]
    kp_split_inputs[[label]] <<- list(z_t = z_t, z_u = z_u, k = best_k, p = p_best, n = n, label = label, trt_lab = trt_lab,
                                      ctl_lab = ctl_lab, l_t = l_t, l_u = l_u, ids = ids, le_ids = ids[le_of(best_k, p_best)])
    tryCatch(evs_kp_split_figure(z_t, z_u, best_k, p_best, n, label, trt_lab, ctl_lab, l_t, l_u, ids),
             error = function(e) record_figure_failure(paste("k-p split map", label), e))
  }
  structure(best_k, shape = "power", p = p_best)
}

# Split map: every PAS on the two condition rank scores, coloured by side and
# joint/disjoint class, with the chosen power-mean boundary and its corner.
kp_split_inputs <- list()
evs_kp_split_figure <- function(z_t, z_u, k, p, n, label, trt_lab, ctl_lab, l_t = NULL, l_u = NULL, ids = NULL, sig_ids = NULL) {
  t <- evs_rank_z(k, n); zmax <- min(4.6, max(c(z_t, z_u)) + 0.1)
  le <- evs_power_mean(z_t, z_u, p) >= t
  jt <- z_t >= t & z_u >= t; jb <- z_t < t & z_u < t; dt <- !jt & !jb & z_t >= t; dc <- !jt & !jb & z_u >= t
  lev <- c("Remainder: joint", "Remainder: disjoint", "Leading Edge: disjoint, control-high",
           "Leading Edge: disjoint, treatment-high", "Leading Edge: joint")
  cls <- ifelse(le & jt, lev[5], ifelse(le & dt, lev[4], ifelse(le & dc, lev[3], ifelse(jb, lev[1], lev[2]))))
  cnt <- table(factor(cls, levels = lev))
  labs <- paste0(lev, "  ", format(as.integer(cnt), big.mark = ","))
  COL <- stats::setNames(c("#D0D0D0", "#9FB3C8", "#D9822B", "#2E6BBF", "#3B1F6E"), lev)
  d <- data.frame(x = z_u, y = z_t, cls = factor(cls, levels = lev)); d <- d[order(d$cls), ]
  curve <- if (p == Inf) data.frame(x = c(0, t, t), y = c(t, t, 0)) else if (p == -Inf) {
    rbind(data.frame(x = c(t, t), y = c(zmax, t)), data.frame(x = c(t, zmax), y = c(t, t)))
  } else if (p == 0) { xx <- seq(t^2 / zmax, zmax, length.out = 800); data.frame(x = xx, y = t^2 / xx)
  } else {
    # parametrised by angle so the curve is smooth to both ends; for p > 0 it
    # meets the axes exactly at t * 2^(1/p)
    if (p > 0) {
      th <- seq(0, pi / 2, length.out = 1500); r0 <- t * 2^(1 / p)
      data.frame(x = r0 * cos(th)^(2 / p), y = r0 * sin(th)^(2 / p))
    } else {
      xx <- exp(seq(log(t * 2^(1 / p) * 1.0005), log(zmax), length.out = 1500))
      yy <- suppressWarnings((2 * t^p - xx^p)^(1 / p)); ok <- is.finite(yy) & yy >= 0
      data.frame(x = xx[ok], y = pmin(yy[ok], zmax))
    }
  }
  ttl <- sprintf("%s: EVS split at corner k = %s, curvature p = %s", sub("_EVS$", "", label), format(k, big.mark = ","), format(p))
  sub_t <- sprintf("Leading Edge %s · Remainder %s of %s PASs\nJoint: within k in both conditions (always Leading Edge) or below k in both (always Remainder).\nDisjoint PASs join the Leading Edge outside the curve.",
                   format(sum(le), big.mark = ","), format(sum(!le), big.mark = ","), format(n, big.mark = ","))
  g <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = cls), size = 0.45, alpha = 0.85, stroke = 0) +
    ggplot2::annotate("segment", x = t, xend = t, y = t, yend = zmax, linetype = "dashed", linewidth = 0.35) +
    ggplot2::annotate("segment", x = t, xend = zmax, y = t, yend = t, linetype = "dashed", linewidth = 0.35) +
    ggplot2::geom_path(data = curve, ggplot2::aes(x, y), linewidth = 1.1, colour = "#111111") +
    ggplot2::annotate("point", x = t, y = t, colour = "#E0245E", size = 3) +
    ggplot2::annotate("label", x = t + 0.08, y = t - 0.08, hjust = 0, vjust = 1, size = 3.2, colour = "#E0245E", fontface = "bold",
                      label = sprintf("corner: rank %s in both conditions", format(k, big.mark = ",")), label.size = 0, fill = "white") +
    ggplot2::scale_colour_manual(values = COL, breaks = rev(lev), labels = rev(labs), name = NULL, drop = FALSE) +
    ggplot2::coord_equal(xlim = c(0, zmax), ylim = c(0, zmax), expand = FALSE) +
    ggplot2::labs(title = ttl, subtitle = sub_t, x = sprintf("Control (%s) |PC1| rank score (further out = higher rank)", ctl_lab),
                  y = sprintf("Treatment (%s) |PC1| rank score", trt_lab)) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#444444"),
                   legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
                   legend.background = ggplot2::element_rect(fill = grDevices::adjustcolor("white", 0.92), colour = "#DDDDDD"))
  fig_dir <- file.path(paper_fig_dir, "EVS_KP"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(l_t) || is.null(l_u)) {
    ggplot2::ggsave(file.path(fig_dir, paste0("Figure_EVS_KP_Split_", label, ".png")), g, width = 10, height = 10.6, dpi = 250, bg = "white")
    return(invisible(TRUE))
  }
  # Panel A: the same PASs on their |PC1| loadings (the scores the ranks come
  # from), same colours; the ten Leading Edge PASs with the largest loading in
  # either condition are labelled by gene symbol where one is annotated.
  dl <- data.frame(x = l_u, y = l_t, cls = factor(cls, levels = lev), id = if (is.null(ids)) NA_character_ else ids)
  sym <- OrigID_Symbol$gene_symbol[match(dl$id, OrigID_Symbol$feature_id)]
  # Labels: the ten Leading Edge Standard calls with the largest loading once the
  # analysis has run (sig_ids); before that, the ten largest loadings.
  cand <- if (is.null(sig_ids)) which(le) else which(le & dl$id %in% sig_ids)
  top <- cand[order(pmax(l_t, l_u)[cand], decreasing = TRUE)]
  top <- utils::head(top[!is.na(sym[top]) & valid_gene_symbol(sym[top]) & !grepl("^NEWGENE", sym[top])], 10)   # annotated genes only
  lab_note <- if (is.null(sig_ids)) "labelled: the ten Leading Edge PASs with the largest loading" else "labelled: the ten Leading Edge Standard calls with the largest loading"
  dl$lab <- NA_character_; dl$lab[top] <- sym[top]
  dl <- dl[order(dl$cls), ]
  lim_l <- max(c(l_t, l_u), na.rm = TRUE) * 1.05   # square-root axes: the dense centre is spread out and every PAS is shown
  gA <- ggplot2::ggplot(dl, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = cls), size = 0.45, alpha = 0.85, stroke = 0) +
    ggrepel::geom_text_repel(data = dl[!is.na(dl$lab), ], ggplot2::aes(label = lab), size = 3, fontface = "italic",
                             min.segment.length = 0, box.padding = 0.4, max.overlaps = Inf, seed = 1) +
    ggplot2::scale_colour_manual(values = COL, breaks = rev(lev), labels = rev(labs), name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(trans = "sqrt", limits = c(0, lim_l), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(trans = "sqrt", limits = c(0, lim_l), expand = c(0, 0)) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = "A  |PC1| loadings (square-root axes)", subtitle = paste0("Each PAS's loading on PC1 of each condition; ", lab_note),
                  x = sprintf("Control (%s) |PC1| loading", ctl_lab), y = sprintf("Treatment (%s) |PC1| loading", trt_lab)) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#444444"),
                   legend.position = "none")
  gB <- g + ggplot2::labs(title = "B  Rank scores and the split", subtitle = sub_t)
  top_t <- grid::textGrob(ttl, gp = grid::gpar(fontsize = 15, fontface = "bold"))
  g2 <- gridExtra::arrangeGrob(gA, gB, ncol = 2, top = top_t)
  ggplot2::ggsave(file.path(fig_dir, paste0("Figure_EVS_KP_Split_", label, ".png")), g2, width = 20, height = 10.8, dpi = 250, bg = "white")
  invisible(TRUE)
}

# Fit-gain surface over (k, p) and the two steps that choose k:
#  A  fit gain over the (k, p) grid; the outlined cell is the best fit;
#  B  step 1, fit gain over k at the chosen p, with the band (>= KP_FIT_BAND of
#     the maximum) shaded;
#  C  step 2, BH calls of the candidate k values inside the band; the chosen k
#     is the one with the most calls.
evs_kp_figure <- function(fits, label, k_fit, p_best, k_final, scan, band, g_max) {
  g <- fits[fits$Stage == "grid", , drop = FALSE]
  if (!nrow(g) || !any(is.finite(g$Fit_gain))) return(invisible(NULL))
  plab1 <- function(v) if (v == Inf) "+Inf (square)" else if (v == -Inf) "-Inf (joint only)" else if (v == 2) "2 (circle)" else format(v)
  plab <- function(p) vapply(p, plab1, character(1))
  p_grid <- sort(unique(g$p))
  g$p_lab <- factor(plab(g$p), levels = plab(p_grid))
  # best-fit cell: nearest grid column to p_best (p is refined in steps of 0.1) and nearest k row
  pf <- p_grid[is.finite(p_grid)]
  p_cell <- if (is.finite(p_best)) pf[which.min(abs(pf - p_best))] else p_best
  k_cell <- g$k[which.min(abs(g$k - k_fit))]
  xb <- match(plab1(p_cell), levels(g$p_lab)); kstep <- min(diff(sort(unique(g$k))))
  sub_a <- sprintf("Outlined: best fit, k = %s, p = %s%s. Grey: no valid trend fit (part too small).",
                   format(k_fit, big.mark = ","), format(p_best),
                   if (!identical(p_cell, p_best) || k_cell != k_fit) " (nearest grid cell)" else "")
  pA <- ggplot2::ggplot(g, ggplot2::aes(p_lab, k, fill = Fit_gain)) + ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "Fit gain", na.value = "grey85") +
    ggplot2::annotate("rect", xmin = xb - 0.5, xmax = xb + 0.5, ymin = k_cell - kstep / 2, ymax = k_cell + kstep / 2,
                      fill = NA, colour = "red", linewidth = 1.1) +
    ggplot2::scale_y_continuous(labels = scales::comma, expand = c(0, 0)) +
    ggplot2::labs(title = "A  Dispersion fit gain over corner k and curvature p", subtitle = sub_a,
                  x = "Curvature p (joint only <-> square)", y = "Corner k") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), panel.grid = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold"))
  pk <- fits[fits$p == p_best & is.finite(fits$Fit_gain), , drop = FALSE]
  pk <- pk[!duplicated(pk$k), , drop = FALSE]; pk <- pk[order(pk$k), , drop = FALSE]
  pB <- ggplot2::ggplot(pk, ggplot2::aes(k, Fit_gain)) +
    ggplot2::annotate("rect", xmin = band[1], xmax = band[2], ymin = -Inf, ymax = Inf, fill = "#16A085", alpha = 0.15) +
    ggplot2::geom_hline(yintercept = KP_FIT_BAND * g_max, linetype = "dotted", colour = "#16A085") +
    ggplot2::geom_line(colour = "#3B1F6E") + ggplot2::geom_point(size = 1, colour = "#3B1F6E") +
    ggplot2::annotate("point", x = k_fit, y = g_max, colour = "red", size = 2.6) +
    ggplot2::scale_x_continuous(labels = scales::comma) +
    ggplot2::labs(title = sprintf("B  Step 1: fit gain over k at p = %s", format(p_best)),
                  subtitle = sprintf("Red: best fit (k = %s). Shaded: band within %s%% of the best fit, k %s-%s.",
                                     format(k_fit, big.mark = ","), format(100 * KP_FIT_BAND),
                                     format(band[1], big.mark = ","), format(band[2], big.mark = ",")),
                  x = "Corner k", y = "Fit gain") +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  sc <- if (is.null(scan) || !nrow(scan)) data.frame() else scan[is.finite(scan$Calls), , drop = FALSE]
  sc <- sc[order(sc$k), , drop = FALSE]
  pC <- if (nrow(sc)) {
    ggplot2::ggplot(sc, ggplot2::aes(k, Calls)) +
      ggplot2::geom_line(colour = "grey55") + ggplot2::geom_point(size = 1.8, colour = "#3B1F6E") +
      ggplot2::annotate("point", x = k_final, y = sc$Calls[sc$k == k_final][1], colour = "#16A085", size = 3.4) +
      ggplot2::scale_x_continuous(labels = scales::comma, limits = band) +
      ggplot2::labs(title = "C  Step 2: BH calls (q < 0.10, both parts) inside the band",
                    subtitle = sprintf("Green: chosen k = %s, %s calls (the most in the band).",
                                       format(k_final, big.mark = ","), format(sc$Calls[sc$k == k_final][1], big.mark = ",")),
                    x = "Corner k", y = "BH calls") +
      ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  } else ggplot2::ggplot() + ggplot2::labs(title = "C  Step 2: no calls scan (single-point band)") + ggplot2::theme_void()
  fig_dir <- file.path(paper_fig_dir, "EVS_KP"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  right <- gridExtra::arrangeGrob(pB, pC, ncol = 1)
  g2 <- gridExtra::arrangeGrob(pA, right, ncol = 2, widths = c(1.25, 1),
                               top = grid::textGrob(sprintf("%s: choice of corner k and curvature p", sub("_EVS$", "", label)),
                                                    gp = grid::gpar(fontsize = 15, fontface = "bold")))
  ggplot2::ggsave(file.path(fig_dir, paste0("Figure_EVS_KP_FitGain_", label, ".png")), g2, width = 17, height = 8.5, dpi = 250, bg = "white")
  invisible(TRUE)
}

evs_cutoff_k <- function(count_matrix, coldata, track_key = "vst_evs", record = TRUE) {
  # record = FALSE (validation re-analyses): no cache, no tables written.
  if (identical(EVS_K_METHOD, "fixed5000")) return(top_n_target)
  key <- paste(track_key, paste(colnames(count_matrix), collapse = "|"))
  if (record && !is.null(evs_k_cache[[key]])) return(evs_k_cache[[key]])
  cmp_label <- paste(unique(sub("_[0-9]+$", "", colnames(count_matrix))), collapse = "_vs_")
  track_lab <- unname(track_short[track_key])
  label <- paste0(cmp_label, "_", track_lab)        # each track chooses its own k from its own ranking
  if (identical(EVS_K_METHOD, "kp")) {
    message("[", label, "] Choosing EVS corner k and curvature p by the dispersion fit gain...")
    best <- evs_kp_k(count_matrix, coldata, track_key, record, label, cmp_label, track_lab)
    if (record) evs_k_cache[[key]] <<- best
    return(best)
  }
  if (identical(EVS_K_METHOD, "calls")) {
    message("[", label, "] Choosing EVS k and shape by the most BH calls...")
    best <- evs_calls_k(count_matrix, coldata, track_key, record, label, cmp_label, track_lab)
    if (record) evs_k_cache[[key]] <<- best
    return(best)
  }
  message("[", label, "] Choosing EVS k by the dispersion trend...")

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(count_matrix, context = paste0(label, " trend-k input")),
    colData = coldata,
    design = make_design_formula(coldata)
  )
  dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  bm <- S4Vectors::mcols(dds)$baseMean
  ge <- S4Vectors::mcols(dds)$dispGeneEst
  rm <- as.matrix(make_rank_matrix_for_track(count_matrix, coldata, track_key)$rank_matrix)   # the ranking matrix (SEQUENCE_RANK_ON)
  norm <- rm[rownames(dds), colnames(dds), drop = FALSE]

  # The track's ranking: |PC1 loading| within each condition, as in compute_pc1_loading_table().
  cond_rank <- function(ids) {
    pc <- stats::prcomp(t(norm[, ids, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2)
    r <- integer(nrow(norm)); r[order(abs(pc$rotation[, 1]), decreasing = TRUE)] <- seq_len(nrow(norm)); r
  }
  r_trt   <- cond_rank(colnames(norm)[coldata$condition == "trt"])
  r_untrt <- cond_rank(colnames(norm)[coldata$condition == "untrt"])

  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  d_all <- trend_deviance(bm[use], ge[use])
  min_set <- 500L                                   # each side needs enough PASs for a stable trend
  score <- function(k) {
    le <- evs_le_mask(r_trt, r_untrt, k, nrow(norm))[use]
    if (sum(le) < min_set || sum(!le) < min_set) return(NA_real_)
    s <- d_all - trend_deviance(bm[use][le], ge[use][le]) - trend_deviance(bm[use][!le], ge[use][!le])
    if (is.finite(s)) s else NA_real_
  }
  if (!is.finite(d_all)) stop("[", label, "] dispersion-trend fit for all PASs failed; cannot choose k by the trend.")
  k_max <- min(15000L, floor(nrow(norm) / 2))
  scan <- data.frame(k = integer(0), score = numeric(0))
  run_grid <- function(ks) {
    ks <- setdiff(unique(as.integer(ks)), scan$k)
    if (length(ks)) scan <<- rbind(scan, data.frame(k = ks, score = vapply(ks, score, numeric(1))))
    ok <- is.finite(scan$score)
    if (!any(ok)) stop("[", label, "] no candidate k gave a valid trend fit.")
    scan$k[ok][which.max(scan$score[ok])]
  }
  best <- run_grid(seq(250L, k_max, by = 250L))
  best <- run_grid(seq(max(1L, best - 250L), min(k_max, best + 250L), by = 25L))
  best <- run_grid(seq(max(1L, best - 25L), min(k_max, best + 25L), by = 1L))
  scan <- scan[order(scan$k), ]
  message("[", label, "] Fit-gain peak k = ", best, " (score ", signif(max(scan$score, na.rm = TRUE), 6), ")")
  k_peak <- best

  {
    # Trends at the peak; each usable PAS is good (delta > 0) or cost (delta < 0).
    le_pk <- evs_le_mask(r_trt, r_untrt, k_peak, nrow(norm))[use]
    pL <- trend_params(bm[use][le_pk], ge[use][le_pk]); pR <- trend_params(bm[use][!le_pk], ge[use][!le_pk])
    if (is.null(pL) || is.null(pR)) stop("[", label, "] trend fit at the peak failed; cannot build the Pareto front.")
    delta <- trend_loss(ge[use], trend_at(pR, bm[use])) - trend_loss(ge[use], trend_at(pL, bm[use]))
    entry <- evs_entry_rank(r_trt, r_untrt, nrow(norm))[use]   # k at which the PAS enters the Leading Edge
    ks <- seq_len(k_max)
    good <- cumsum(tabulate(entry[is.finite(delta) & delta > 0 & entry <= k_max], nbins = k_max))
    cost <- cumsum(tabulate(entry[is.finite(delta) & delta < 0 & entry <= k_max], nbins = k_max))
    knee <- pareto_knee(ks, good, cost)
    if (is.na(knee)) stop("[", label, "] Pareto front is degenerate; cannot choose k.")
    best <- knee
    message("[", label, "] Pareto-knee EVS k* = ", best, " (trend peak ", k_peak, "; good ", good[best], ", cost ", cost[best], ")")
    if (record) utils::write.csv(data.frame(Comparison = label, k = ks, good = good, cost = cost),
                     file.path(summary_table_dir, paste0("Table_EVS_Pareto_Front_", label, ".csv")), row.names = FALSE)
  }
  if (!record) return(best)

  utils::write.csv(cbind(Comparison = label, scan),
                   file.path(summary_table_dir, paste0("Table_EVS_Trend_K_Scan_", label, ".csv")), row.names = FALSE)
  k_tab <- file.path(summary_table_dir, "Table_EVS_Trend_K.csv")
  utils::write.csv(rbind(if (file.exists(k_tab)) utils::read.csv(k_tab) else NULL,
                         data.frame(Comparison = cmp_label, Track = track_lab, Method = EVS_K_METHOD, k_star = best, k_peak = k_peak,
                                    Score_at_k_star = if (best %in% scan$k) scan$score[match(best, scan$k)] else score(best), Score_max = max(scan$score, na.rm = TRUE),
                                    Shape = EVS_SHAPE, Leading_Edge = sum(evs_le_mask(r_trt, r_untrt, best, nrow(norm))), PAS = nrow(norm))),
                   k_tab, row.names = FALSE)
  evs_k_cache[[key]] <<- best
  best
}

build_eigenvector_split <- function(count_matrix, coldata, track_key, record = TRUE) {
  track_key <- match.arg(track_key, EVS_TRACKS_ALL)
  evs_k <- evs_cutoff_k(count_matrix, coldata, track_key, record = record)   # k from this comparison's own ranking
  shape <- attr(evs_k, "shape"); if (is.null(shape)) shape <- if (identical(EVS_SHAPE, "both")) "circle" else EVS_SHAPE
  evs_p <- attr(evs_k, "p"); if (is.null(evs_p)) evs_p <- NA_real_
  evs_k <- as.integer(evs_k)

  # The EVS ranking matrix (of the full RT/ZT comparison) is used only to choose
  # feature IDs, via condition-specific PCA/PC1 eigenvectors. Downstream DESeq2
  # always receives the corresponding raw-count subset.
  raw_count_matrix <- coerce_raw_count_matrix_for_deseq2(
    count_matrix,
    context = paste0(track_key, " full comparison matrix before EVS")
  )

  rank_obj <- make_rank_matrix_for_track(
    count_matrix = raw_count_matrix,
    coldata = coldata,
    track_key = track_key
  )

  rank_matrix <- rank_obj$rank_matrix
  preprocessing_label <- rank_obj$preprocessing_label

  sample_ids <- colnames(raw_count_matrix)
  trt_ids <- sample_ids[coldata$condition == "trt"]
  untrt_ids <- sample_ids[coldata$condition == "untrt"]

  fit_trt <- compute_pc1_loading_table(
    rank_matrix,
    trt_ids,
    top_n = evs_k,
    preprocessing_label = preprocessing_label
  )

  fit_untrt <- compute_pc1_loading_table(
    rank_matrix,
    untrt_ids,
    top_n = evs_k,
    preprocessing_label = preprocessing_label
  )

  trt_high <- as.character(
    fit_trt$loading_table$feature_id[
      fit_trt$loading_table$rank <= evs_k
    ]
  )

  untrt_high <- as.character(
    fit_untrt$loading_table$feature_id[
      fit_untrt$loading_table$rank <= evs_k
    ]
  )

  if (length(trt_high) != evs_k || length(untrt_high) != evs_k) {
    stop("EVS failed to select exactly the top ", evs_k, " PAS features per condition.")
  }

  if (identical(shape, "power")) {
    # Power-mean boundary through the corner (z(k), z(k)): joint = ranked within
    # k in both conditions (always Leading Edge); disjoint PASs join the Leading
    # Edge when their power mean reaches t.
    all_ids <- rownames(raw_count_matrix); n_all <- length(all_ids)
    r_t <- fit_trt$loading_table$rank[match(all_ids, fit_trt$loading_table$feature_id)]
    r_u <- fit_untrt$loading_table$rank[match(all_ids, fit_untrt$loading_table$feature_id)]
    z_t <- evs_rank_z(r_t, n_all); z_u <- evs_rank_z(r_u, n_all); t_k <- evs_rank_z(evs_k, n_all)
    in_le <- evs_power_mean(z_t, z_u, evs_p) >= t_k
    is_joint <- z_t >= t_k & z_u >= t_k
    joint_ids <- all_ids[is_joint]
    disjoint_trt_ids <- all_ids[in_le & !is_joint & z_t >= z_u]
    disjoint_untrt_ids <- all_ids[in_le & !is_joint & z_t < z_u]
    leading_edge_ids <- all_ids[in_le]
  } else if (identical(shape, "square")) {
    # Supplied Figure 1 / Figure 1B classification.
    joint_ids <- intersect(trt_high, untrt_high)
    disjoint_trt_ids <- setdiff(trt_high, untrt_high)
    disjoint_untrt_ids <- setdiff(untrt_high, trt_high)
    leading_edge_ids <- union(trt_high, untrt_high)
  } else {
    # Circle: combined rank score against the radius through the k cuts.
    all_ids <- rownames(raw_count_matrix); n_all <- length(all_ids)
    r_t <- fit_trt$loading_table$rank[match(all_ids, fit_trt$loading_table$feature_id)]
    r_u <- fit_untrt$loading_table$rank[match(all_ids, fit_untrt$loading_table$feature_id)]
    z_t <- evs_rank_z(r_t, n_all); z_u <- evs_rank_z(r_u, n_all); R_k <- evs_rank_z(evs_k, n_all)
    in_le <- sqrt(z_t^2 + z_u^2) >= R_k
    is_joint <- in_le & z_t >= R_k / sqrt(2) & z_u >= R_k / sqrt(2)
    joint_ids <- all_ids[is_joint]
    disjoint_trt_ids <- all_ids[in_le & !is_joint & z_t >= z_u]
    disjoint_untrt_ids <- all_ids[in_le & !is_joint & z_t < z_u]
    leading_edge_ids <- all_ids[in_le]
  }
  remainder_ids <- setdiff(rownames(raw_count_matrix), leading_edge_ids)

  if (length(leading_edge_ids) == 0L) {
    stop("Leading-edge dataset is empty. Check sample mapping or EVS inputs.")
  }

  if (length(remainder_ids) == 0L) {
    stop("Remainder dataset is empty after the top-", evs_k, " EVS split.")
  }

  list(
    track_key = track_key,
    shape = shape,
    p = evs_p,
    preprocessing_label = preprocessing_label,
    rank_matrix = rank_matrix,
    fit_trt = fit_trt,
    fit_untrt = fit_untrt,
    trt_top_ids = trt_high,
    untrt_top_ids = untrt_high,
    joint_ids = joint_ids,
    disjoint_trt_ids = disjoint_trt_ids,
    disjoint_untrt_ids = disjoint_untrt_ids,
    leading_edge_ids = leading_edge_ids,
    remainder_ids = remainder_ids,
    downstream_deseq2_input = "raw-count feature subsets for DESeq2",
    raw_dataset = raw_count_matrix,
    leading_edge_dataset = raw_count_matrix[leading_edge_ids, , drop = FALSE],
    remainder_dataset = raw_count_matrix[remainder_ids, , drop = FALSE]
  )
}

# -----------------------------------------------------------------------------
# Fit of apeglm's Cauchy prior: one prior for all PASs vs one per part
# -----------------------------------------------------------------------------
# apeglm assumes the fold changes across PASs follow one unimodal, symmetric
# (Cauchy) distribution. This asks whether the Leading Edge and Remainder are
# better described by separate Cauchy priors. On the same data (each part's
# maximum-likelihood log fold changes and standard errors, natural-log scale),
# the Cauchy scale is fitted by maximum marginal likelihood, each PAS's estimate
# being integrated over the prior on a grid, (a) once for all PASs and (b) once
# per part; the gain in log likelihood is tested against chi-square with 1 df
# (one extra scale). The Original's single scale applied to each part is also
# reported. Descriptive: apeglm estimates its own scale by its adaptive method.
# Standard calls that differ between the Original and EVS, by cause: a two-peak
# correction on either side, an unstable mode reported as the posterior mean on
# either side, a fold change not resolved on either side of
# |log2FC| = 1 at the 95% level, a change in BH significance, or other.
shrinkage_stability_rows <- list()
shrinkage_stability_table <- function(analysis_results, comparison_name) {
  g <- function(nm) analysis_results[[nm]]$results
  o <- g("raw_dataset"); e <- dplyr::bind_rows(g("leading_edge_dataset"), g("remainder_dataset"))
  if (is.null(o) || !nrow(e)) return(invisible(NULL))
  ids <- intersect(o$feature_id, e$feature_id)
  o <- o[match(ids, o$feature_id), ]; e <- e[match(ids, e$feature_id), ]
  t1 <- function(x) !is.na(x) & x
  so <- t1(o$standard_flag); se <- t1(e$standard_flag); diff <- so != se
  corr <- t1(o$apeglm_mode_corrected) | t1(e$apeglm_mode_corrected)
  unst <- t1(o$apeglm_mode_unstable) | t1(e$apeglm_mode_unstable)
  unres <- t1(o$posterior_lfc_unresolved) | t1(e$posterior_lfc_unresolved)
  bh_o <- !is.na(o$padj) & o$padj < BH_FDR_STANDARD; bh_e <- !is.na(e$padj) & e$padj < BH_FDR_STANDARD
  cause <- ifelse(!diff, NA, ifelse(bh_o != bh_e, "BH significance changed",
                  ifelse(corr, "two-peak correction", ifelse(unst, "unstable mode (posterior mean)",
                  ifelse(unres, "fold change not resolved", "other")))))
  row <- data.frame(Comparison = comparison_name, Standard_Original = sum(so), Standard_EVS = sum(se), Shared = sum(so & se),
    Original_only = sum(so & !se), EVS_only = sum(se & !so),
    Diff_BH_significance = sum(cause %in% "BH significance changed"), Diff_two_peak_correction = sum(cause %in% "two-peak correction"),
    Diff_unstable_mode = sum(cause %in% "unstable mode (posterior mean)"),
    Diff_fold_change_not_resolved = sum(cause %in% "fold change not resolved"), Diff_other = sum(cause %in% "other"),
    Corrected_Original = sum(t1(o$apeglm_mode_corrected)), Corrected_EVS = sum(t1(e$apeglm_mode_corrected)),
    Unstable_mean_Original = sum(t1(o$apeglm_mode_unstable)), Unstable_mean_EVS = sum(t1(e$apeglm_mode_unstable)),
    Standard_unresolved_Original = sum(so & t1(o$posterior_lfc_unresolved)), Standard_unresolved_EVS = sum(se & t1(e$posterior_lfc_unresolved)),
    stringsAsFactors = FALSE)
  shrinkage_stability_rows[[comparison_name]] <<- row
  save_csv(dplyr::bind_rows(shrinkage_stability_rows), file.path(summary_table_dir, "Table_Shrinkage_Stability.csv"))
  invisible(row)
}

cauchy_prior_rows <- list()
cauchy_marginal_ll <- function(x, se, A, grid = seq(-15, 15, by = 0.02)) {
  pr <- 1 / (pi * A * (1 + (grid / A)^2)); dg <- grid[2] - grid[1]
  tot <- 0
  for (i in seq(1, length(x), by = 2000)) {
    j <- i:min(i + 1999, length(x))
    f <- stats::dnorm(outer(x[j], grid, "-") / se[j]) / se[j]
    tot <- tot + sum(log(pmax(as.vector(f %*% pr) * dg, 1e-300)))
  }
  tot
}
cauchy_best <- function(x, se) {
  o <- stats::optimize(function(a) -cauchy_marginal_ll(x, se, exp(a)), interval = log(c(0.005, 5)))
  c(scale = exp(o$minimum), ll = -o$objective)
}
cauchy_prior_fit_test <- function(analysis_results, comparison_name) {
  get_xs <- function(nm) {
    dds <- analysis_results[[nm]]$dds; if (is.null(dds)) return(NULL)
    r <- DESeq2::results(dds, contrast = c("condition", "trt", "untrt"))
    ok <- is.finite(r$log2FoldChange) & is.finite(r$lfcSE) & r$lfcSE > 0
    list(x = r$log2FoldChange[ok] * log(2), se = r$lfcSE[ok] * log(2))
  }
  le <- get_xs("leading_edge_dataset"); rem <- get_xs("remainder_dataset"); orig <- get_xs("raw_dataset")
  if (is.null(le) || is.null(rem)) return(invisible(NULL))
  one <- cauchy_best(c(le$x, rem$x), c(le$se, rem$se)); bl <- cauchy_best(le$x, le$se); br <- cauchy_best(rem$x, rem$se)
  gain <- bl[["ll"]] + br[["ll"]] - one[["ll"]]
  row <- data.frame(Comparison = comparison_name, PAS = length(le$x) + length(rem$x),
    Scale_one_prior = one[["scale"]], LogLik_one_prior = one[["ll"]],
    Scale_Leading_Edge = bl[["scale"]], Scale_Remainder = br[["scale"]], LogLik_own_priors = bl[["ll"]] + br[["ll"]],
    LogLik_gain = gain, LR_p = stats::pchisq(2 * gain, df = 1, lower.tail = FALSE),
    stringsAsFactors = FALSE)
  if (!is.null(orig)) {
    ao <- cauchy_best(orig$x, orig$se)[["scale"]]
    row$Scale_Original <- ao
    row$LogLik_LE_with_Original_scale <- cauchy_marginal_ll(le$x, le$se, ao)
    row$LogLik_Rem_with_Original_scale <- cauchy_marginal_ll(rem$x, rem$se, ao)
  }
  cauchy_prior_rows[[comparison_name]] <<- row
  save_csv(dplyr::bind_rows(cauchy_prior_rows), file.path(summary_table_dir, "Table_Cauchy_Prior_Fit.csv"))
  message(sprintf("[%s] Cauchy prior fit: per-part priors gain %.1f log-likelihood units (p = %.2g)", comparison_name, gain, row$LR_p))
  invisible(row)
}

# -----------------------------------------------------------------------------
# Posterior diagnostic for the apeglm fold change (reporting only; no call uses it)
# -----------------------------------------------------------------------------
# apeglm reports the posterior mode. At low counts, especially with near-zero
# counts in one group, the posterior of the log fold change under apeglm's
# Cauchy prior can have two peaks (one near 0, from the prior; one near the
# maximum-likelihood estimate, from the data) of similar height, and a small
# change in dispersion or prior scale moves the mode from one to the other.
# Here the one-dimensional posterior of each PAS's log2 fold change is computed
# on a grid: the negative binomial log likelihood of the counts (the view's size
# factors and final dispersions; the control-group mean profiled out) plus the
# log Cauchy prior with the view's apeglm scale. Reported per PAS: P(|log2FC| > 1)
# (both peaks integrated, so it does not jump between modes), the posterior mean,
# and whether the posterior has a second peak at least 10% as high as the first.
posterior_lfc_diagnostic <- function(dds, prior_scale_ln, rows, grid_log2 = seq(-12, 12, by = 0.05)) {
  k0 <- length(rows)
  out <- data.frame(feature_id = as.character(rows), post_p_abs_lfc_gt1 = rep(NA_real_, k0), post_mean_lfc = rep(NA_real_, k0),
                    post_mode_lfc = rep(NA_real_, k0), posterior_bimodal = rep(NA, k0),
                    post_mode_lfc_disp_low = rep(NA_real_, k0), post_mode_lfc_disp_high = rep(NA_real_, k0),
                    post_mode_shift = rep(NA_real_, k0), stringsAsFactors = FALSE)
  if (!length(rows) || !is.finite(prior_scale_ln) || prior_scale_ln <= 0) return(out)
  y <- DESeq2::counts(dds)[rows, , drop = FALSE]; s <- DESeq2::sizeFactors(dds)
  a <- DESeq2::dispersions(dds)[match(rows, rownames(dds))]
  x <- as.numeric(SummarizedExperiment::colData(dds)$condition == "trt")
  ok <- is.finite(a) & a > 0; a[!ok] <- 1
  S <- matrix(s, nrow(y), ncol(y), byrow = TRUE); Xm <- matrix(x, nrow(y), ncol(y), byrow = TRUE); A <- matrix(a, nrow(y), ncol(y))
  # apeglm's joint objective (lfcShrink): NB log likelihood + Cauchy prior on the
  # fold change + weak Normal(0, 15^2) prior on the intercept (natural-log scale).
  # For each fold change on the grid the intercept is maximized (profile: its
  # maximum over the grid is apeglm's joint MAP) and, for probabilities and the
  # mean, integrated out by the Laplace approximation (-0.5 log of its curvature).
  s2_int <- 15^2
  # Uncertainty of each final dispersion on the log scale: the MAP combines the
  # gene-wise estimate (sampling variance of its log, trigamma((m - p) / 2), the
  # value DESeq2 uses as the expected sampling variance) with the log-normal
  # prior (variance dispPriorVar, the view's tau^2), so the posterior SD of
  # log(dispersion) is sqrt(1 / (1/var_gw + 1/var_prior)).
  var_gw <- trigamma((ncol(y) - ncol(stats::model.matrix(DESeq2::design(dds), as.data.frame(SummarizedExperiment::colData(dds))))) / 2)
  var_pr <- attr(DESeq2::dispersionFunction(dds), "dispPriorVar")
  if (is.null(var_pr) || !is.finite(var_pr) || var_pr <= 0) var_pr <- S4Vectors::metadata(dds)$evs_prior_var
  if (is.null(var_pr) || !is.finite(var_pr) || var_pr <= 0) var_pr <- var_gw
  sd_log_disp <- sqrt(1 / (1 / var_gw + 1 / var_pr))
  cprior <- log1p((grid_log2 * log(2) / prior_scale_ln)^2)              # Cauchy prior on the natural-log fold change
  objective <- function(A) {
  prof <- marg <- matrix(NA_real_, nrow(y), length(grid_log2))
  for (g in seq_along(grid_log2)) {
    b <- grid_log2[g] * log(2); E <- S * exp(b * Xm)
    t <- log(pmax(rowSums(y), 0.5) / rowSums(E))               # Poisson start for the intercept
    for (it in 1:10) {                                          # Newton on the intercept, b fixed
      mu <- pmax(E * exp(t), 1e-300)
      gr <- rowSums((y - mu) / (1 + A * mu)) - t / s2_int
      h <- rowSums(mu * (1 + A * y) / (1 + A * mu)^2) + 1 / s2_int
      t <- t + pmax(pmin(gr / pmax(h, 1e-12), 5), -5)
    }
    mu <- pmax(E * exp(t), 1e-300); h <- rowSums(mu * (1 + A * y) / (1 + A * mu)^2) + 1 / s2_int
    prof[, g] <- rowSums(y * log(mu / (mu + 1 / A)) + (1 / A) * log((1 / A) / (mu + 1 / A))) - t^2 / (2 * s2_int)
    marg[, g] <- prof[, g] - 0.5 * log(h)
  }
  prof <- prof - cprior[col(prof)]; marg <- marg - cprior[col(marg)]
  prof[!is.finite(prof)] <- -Inf; marg[!is.finite(marg)] <- -Inf
  list(prof = prof, marg = marg)
  }
  ob <- objective(A); prof <- ob$prof; marg <- ob$marg
  # Mode stability: the joint mode recomputed with each dispersion moved down
  # and up by one posterior SD of its log. A shift of more than 0.5 log2 units
  # means the reported mode jumps between features of the posterior for a
  # change in dispersion within its own uncertainty.
  mode_at <- function(f) { pr <- objective(A * f)$prof; grid_log2[max.col(pr, ties.method = "first")] }
  out$post_mode_lfc_disp_low <- mode_at(exp(-sd_log_disp))
  out$post_mode_lfc_disp_high <- mode_at(exp(sd_log_disp))
  prof <- prof - apply(prof, 1, max); wp <- exp(prof)          # joint objective: mode and peaks
  marg <- marg - apply(marg, 1, max); w <- exp(marg); w <- w / rowSums(w)   # marginal posterior: probabilities, mean
  out$post_p_abs_lfc_gt1 <- rowSums(w[, abs(grid_log2) > 1, drop = FALSE])
  out$post_mean_lfc <- as.vector(w %*% grid_log2)
  out$post_mode_lfc <- grid_log2[max.col(wp, ties.method = "first")]   # the highest peak of apeglm's objective (joint MAP)
  pk <- function(v) { i <- which(diff(sign(diff(v))) == -2) + 1; sum(v[i] >= 0.1 * max(v)) >= 2 }
  out$posterior_bimodal <- apply(wp, 1, pk)
  out$post_mode_shift <- pmax(abs(out$post_mode_lfc_disp_low - out$post_mode_lfc), abs(out$post_mode_lfc_disp_high - out$post_mode_lfc))
  out[!ok, c("post_p_abs_lfc_gt1", "post_mean_lfc", "post_mode_lfc", "posterior_bimodal",
             "post_mode_lfc_disp_low", "post_mode_lfc_disp_high", "post_mode_shift")] <- NA
  attr(out, "sd_log_disp") <- sd_log_disp
  out
}

# -----------------------------------------------------------------------------
# Independent filtering: one threshold per comparison, set on the Original
# -----------------------------------------------------------------------------
# DESeq2's independent filtering picks, for each results() call, the baseMean
# cut that maximises the BH discoveries. Run per part, it chooses a different
# cut in each: at 4 h the Leading Edge, which has few near-zero PASs, was cut at
# baseMean 11.3 (31% of the part, including PASs with p < 0.001), the Original
# and Remainder at 1.8. The cut is therefore chosen once, by DESeq2's own rule,
# on the Original (all PASs of the comparison), and the same PASs (Original
# baseMean >= that cut) are tested in every part; DESeq2's per-part filtering is
# not used. Standard, Strong and Weak each take their own Original cut, since
# DESeq2 chooses one per test.
filter_keep_from_results <- function(res_list) {
  lapply(res_list, function(r) {
    thr <- S4Vectors::metadata(r)$filterThreshold
    thr <- if (is.null(thr) || !is.finite(thr)) -Inf else unname(thr)
    list(threshold = thr, keep = rownames(r)[!is.na(r$baseMean) & r$baseMean >= thr])
  })
}
apply_filter_keep <- function(r, keep) {
  use <- rownames(r) %in% keep & !is.na(r$pvalue)
  r$padj <- NA_real_
  r$padj[use] <- stats::p.adjust(r$pvalue[use], method = "BH")
  r
}
standard_results <- function(dds) {
  list(
    std = DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), alpha = BH_FDR_STANDARD, pAdjustMethod = "BH"),
    strong = DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), lfcThreshold = lfc_boundary,
                             altHypothesis = "greaterAbs", alpha = BH_FDR_STRONG, pAdjustMethod = "BH"),
    weak = DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), lfcThreshold = lfc_boundary,
                           altHypothesis = "lessAbs", alpha = BH_FDR_WEAK, pAdjustMethod = "BH"))
}
# The Original's cuts for a comparison, computed exactly as the Original view
# (needed before the Original view runs, by the calls search of the k-p cut).
orig_filter_cache <- list()
original_filter_keep <- function(count_matrix, coldata) {
  y <- coerce_raw_count_matrix_for_deseq2(count_matrix, context = "Original independent-filtering cut")
  y <- y[rowSums(y) > 0, , drop = FALSE]
  key <- paste(c(dim(y), sum(y), sum(y * seq_len(nrow(y))), colnames(y)), collapse = "|")
  if (!is.null(orig_filter_cache[[key]])) return(orig_filter_cache[[key]])
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = y, colData = coldata, design = make_design_formula(coldata))
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds))
  dds <- fit_view_trend(dds, "Original filter cut", record = FALSE)
  dds <- suppressMessages(map_dispersions(dds))
  dds <- suppressMessages(DESeq2::nbinomWaldTest(dds, betaPrior = FALSE))
  fk <- filter_keep_from_results(standard_results(dds))
  orig_filter_cache[[key]] <<- fk
  fk
}
independent_filter_rows <- list()
hbfss_group_rows <- list()

run_core_analysis <- function(count_mat, coldata, dataset_name, annot_df, write_full = TRUE, ape_prior_scale = NULL,
                              ash_g = NULL, filter_keep = NULL) {
  # filter_keep = NULL: the Original; DESeq2's independent filtering sets the cut.
  # Otherwise (a Leading Edge or Remainder): the Original's cuts (see above).
  design_formula <- make_design_formula(coldata)

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(
      count_mat,
      context = paste0(dataset_name, " DESeq2 input after EVS split")
    ),
    colData = coldata,
    design = design_formula
  )

  dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]

  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  # Power dispersion trend (a0 + a1 * mean^-b), fitted to this view's own PASs.
  dds <- fit_view_trend(dds, dataset_name, record = write_full)
  dds <- map_dispersions(dds)
  dds <- DESeq2::nbinomWaldTest(dds, betaPrior = FALSE)

  rl <- standard_results(dds)
  if (is.null(filter_keep)) {
    filter_keep_out <- filter_keep_from_results(rl)
  } else {
    for (nm_t in names(rl)) rl[[nm_t]] <- apply_filter_keep(rl[[nm_t]], filter_keep[[nm_t]]$keep)
    filter_keep_out <- filter_keep
  }
  res <- rl$std; res_strong <- rl$strong; res_weak <- rl$weak
  if (write_full) {
    independent_filter_rows[[dataset_name]] <<- data.frame(
      Dataset = dataset_name, Cut_source = if (is.null(filter_keep)) "own (DESeq2)" else "Original",
      BaseMean_cut_Std = filter_keep_out$std$threshold, BaseMean_cut_Strong = filter_keep_out$strong$threshold,
      BaseMean_cut_Weak = filter_keep_out$weak$threshold,
      PAS_with_p = sum(!is.na(res$pvalue)), PAS_tested_Std = sum(!is.na(res$padj)),
      PAS_filtered_Std = sum(!is.na(res$pvalue) & is.na(res$padj)))
    save_csv(dplyr::bind_rows(independent_filter_rows), file.path(summary_table_dir, "Table_Independent_Filtering.csv"))
  }

  res_all_df <- as.data.frame(res)
  res_all_df$feature_id <- as.character(rownames(res_all_df))

  valid_stat <- is.finite(res_all_df$stat) & !is.na(res_all_df$stat)

  stat_vec <- as.numeric(res_all_df$stat[valid_stat])
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(stat_vec)]

  if (length(stat_vec) < 5L) {
    stop(
      sprintf(
        "[%s] Fewer than 5 finite Wald statistics were available for fdrtool.",
        dataset_name
      )
    )
  }

  fdr_fit <- run_empirical_null_fdrtool(
    stat_vec,
    dataset_name = dataset_name
  )

  res_df <- res_all_df

  n_valid <- sum(valid_stat)

  if (length(fdr_fit$pval) != n_valid) {
    stop(sprintf("[%s] fdrtool empirical-p output length mismatch.", dataset_name))
  }

  # Preserve DESeq2's ordinary Wald pvalue and BH-adjusted padj exactly as
  # returned by DESeq2. Empirical p-values are stored in a separate column and
  # are used only for HBFSS/higher-criticism calculations and plotting.
  res_df$empirical_p <- NA_real_
  res_df$empirical_p[valid_stat] <- as.numeric(fdr_fit$pval)

  coef_name <- get_condition_coef(dds)

  if (is.null(ape_prior_scale)) {
    # apeglm's own adaptive prior, estimated from this view's MLE LFCs and SEs.
    shr_list <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm", returnList = TRUE)
    shr <- shr_list[[1]]
    ape_scale_used <- tryCatch(as.numeric(shr_list[[2]]$prior.control$prior.scale), error = function(e) NA_real_)
    ape_source <- "own adaptive prior"
  } else {
    # Shared prior: the adaptive prior estimated on the Original (all PASs) of this comparison.
    shr <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm", apeAdapt = FALSE,
                             prior.control = list(no.shrink = 1, prior.mean = 0, prior.scale = ape_prior_scale, prior.df = 1,
                                                  prior.no.shrink.mean = 0, prior.no.shrink.scale = 15))
    ape_scale_used <- ape_prior_scale
    ape_source <- "shared prior from the Original"
  }
  message(sprintf("[%s] apeglm prior scale (natural-log LFC) = %.4f (%s)", dataset_name, ape_scale_used, ape_source))

  # ashr on DESeq2's MLE log2 fold changes and standard errors (as in
  # lfcShrink(type = "ashr")). The Original fits the mixture prior; the Leading
  # Edge and Remainder reuse it unchanged.
  lfc_ashr <- rep(NA_real_, nrow(res)); names(lfc_ashr) <- rownames(res)
  ash_g_used <- NULL; ash_null <- NA_real_; ash_sd <- NA_real_; ash_k <- NA_integer_
  if (ASHR_ON) {
    ok_ash <- is.finite(res$log2FoldChange) & is.finite(res$lfcSE) & res$lfcSE > 0
    ash_fit <- if (is.null(ash_g)) {
      ashr::ash(res$log2FoldChange[ok_ash], res$lfcSE[ok_ash], mixcompdist = "normal", method = "shrink")
    } else {
      ashr::ash(res$log2FoldChange[ok_ash], res$lfcSE[ok_ash], mixcompdist = "normal", method = "shrink", g = ash_g, fixg = TRUE)
    }
    lfc_ashr[ok_ash] <- ashr::get_pm(ash_fit)
    ash_g_used <- ashr::get_fitted_g(ash_fit)
    ash_null <- sum(ash_g_used$pi[ash_g_used$sd == 0])
    ash_sd <- sqrt(sum(ash_g_used$pi * ash_g_used$sd^2)); ash_k <- sum(ash_g_used$pi > 1e-6)
  }
  if (write_full) {
    ape_prior_rows[[dataset_name]] <<- data.frame(Dataset = dataset_name, Source = ape_source,
      apeglm_prior_scale_ln = ape_scale_used, apeglm_prior_scale_log2 = ape_scale_used / log(2),
      ashr_null_weight = ash_null, ashr_prior_sd_log2 = ash_sd, ashr_components = ash_k,
      Primary_shrinkage = SHRINK_METHOD)
    save_csv(do.call(rbind, ape_prior_rows), file.path(summary_table_dir, "Table_Shrinkage_Prior.csv"))
  }

  shr_df <- as.data.frame(shr)
  shr_df$feature_id <- as.character(rownames(shr_df))

  res_df <- dplyr::left_join(
    res_df,
    shr_df[, c("feature_id", "log2FoldChange")],
    by = "feature_id",
    suffix = c("", "_shrunk")
  )

  colnames(res_df)[colnames(res_df) == "log2FoldChange_shrunk"] <- "lfc_shrunk"
  res_df$lfc_apeglm <- res_df$lfc_shrunk
  if (ASHR_ON) res_df$lfc_ashr <- unname(lfc_ashr[res_df$feature_id])
  if (identical(SHRINK_METHOD, "ashr")) res_df$lfc_shrunk <- res_df$lfc_ashr   # lfc_shrunk = primary shrinkage
  # Posterior of the apeglm fold change on a grid, for every PAS with a shrunken
  # fold change (HBFSS uses empirical p-values, so any PAS can reach a call). Where the posterior has two peaks and apeglm's
  # optimizer returned the lower one (its estimate more than 0.5 log2 units from
  # the highest peak), the shrunken fold change is replaced by the highest peak,
  # the posterior mode that apeglm is defined to report. The value apeglm returned
  # is kept in lfc_apeglm_optimizer and the PAS is flagged apeglm_mode_corrected.
  pd_rows <- res_df$feature_id[is.finite(res_df$lfc_apeglm) & res_df$feature_id %in% rownames(dds)]   # every PAS: HBFSS uses empirical p
  pdiag <- tryCatch(posterior_lfc_diagnostic(dds, ape_scale_used, pd_rows),
                    error = function(e) { message("[", dataset_name, "] posterior diagnostic failed: ", conditionMessage(e)); NULL })
  res_df$lfc_apeglm_optimizer <- res_df$lfc_apeglm
  res_df$apeglm_mode_corrected <- FALSE
  if (!is.null(pdiag)) {
    res_df <- dplyr::left_join(res_df, pdiag, by = "feature_id")
    fix <- !is.na(res_df$posterior_bimodal) & res_df$posterior_bimodal & is.finite(res_df$post_mode_lfc) &
      is.finite(res_df$lfc_apeglm) & abs(res_df$post_mode_lfc - res_df$lfc_apeglm) > 0.5
    res_df$lfc_apeglm[fix] <- res_df$post_mode_lfc[fix]
    res_df$apeglm_mode_corrected <- fix
    # Unstable mode: where moving the dispersion by one posterior SD of its log
    # (down or up) shifts the mode by more than 0.5 log2 units, the mode jumps
    # between the prior's spike near zero and the data's hump, so it does not
    # describe the posterior reliably. For these PASs (other than the two-peak
    # corrections above, which keep the highest peak) the shrunken fold change
    # is apeglm's posterior mean, which changes smoothly with the dispersion.
    # The rule uses only the posterior, never significance.
    res_df$lfc_apeglm_mode <- res_df$lfc_apeglm
    unst <- !fix & is.finite(res_df$post_mode_shift) & res_df$post_mode_shift > 0.5 & is.finite(res_df$post_mean_lfc) &
      is.finite(res_df$lfc_apeglm)
    res_df$lfc_apeglm[unst] <- res_df$post_mean_lfc[unst]
    res_df$apeglm_mode_unstable <- unst
    if (identical(SHRINK_METHOD, "apeglm")) res_df$lfc_shrunk <- res_df$lfc_apeglm
    message(sprintf("[%s] apeglm: %d PASs with two posterior peaks reported at the lower one; set to the highest peak", dataset_name, sum(fix)))
    message(sprintf("[%s] apeglm: %d PASs with an unstable mode (shift > 0.5 log2 at +/- %.3f SD of log dispersion); set to the posterior mean",
                    dataset_name, sum(unst), attr(pdiag, "sd_log_disp")))
  } else {
    res_df$lfc_apeglm_mode <- res_df$lfc_apeglm; res_df$apeglm_mode_unstable <- FALSE
  }
  # Posterior does not establish either side of |log2FC| = 1 at the 95% level
  # (same logic as Strong / Weak): the fold change is not resolved above or
  # below 2-fold. With few replicates most calls are in this class; a Standard
  # call here can change with a small change in its dispersion estimate.
  res_df$posterior_lfc_unresolved <- if ("post_p_abs_lfc_gt1" %in% names(res_df))
    !is.na(res_df$post_p_abs_lfc_gt1) & res_df$post_p_abs_lfc_gt1 > 0.05 & res_df$post_p_abs_lfc_gt1 < 0.95 else NA

  hc_p_threshold_dataset <- safe_hc_thresh(
    res_df$empirical_p,
    dataset_name = dataset_name
  )

  res_df$HBFSS <- abs(res_df$lfc_shrunk) *
    (-log10(pmax(res_df$empirical_p, 1e-300)))

  if (is.na(hc_p_threshold_dataset) ||
      !is.finite(hc_p_threshold_dataset) ||
      hc_p_threshold_dataset <= 0 ||
      hc_p_threshold_dataset > 1) {
    hbfss_threshold_dataset <- NA_real_
    res_df$HBFSS_core_pass <- FALSE
  } else {
    hbfss_threshold_dataset <- abs(log10(hc_p_threshold_dataset)) * lfc_boundary
    res_df$HBFSS_core_pass <- !is.na(res_df$HBFSS) &
      is.finite(res_df$HBFSS) &
      res_df$HBFSS > hbfss_threshold_dataset
  }

  res_df$regulation_direction <- ifelse(
    is.na(res_df$lfc_shrunk),
    NA_character_,
    ifelse(
      res_df$lfc_shrunk > 0,
      "upregulated",
      ifelse(res_df$lfc_shrunk < 0, "downregulated", "no_change")
    )
  )

  res_strong_df <- as.data.frame(res_strong)
  res_strong_df$feature_id <- as.character(rownames(res_strong_df))

  res_weak_df <- as.data.frame(res_weak)
  res_weak_df$feature_id <- as.character(rownames(res_weak_df))

  res_df <- dplyr::left_join(
    res_df,
    res_strong_df[, c("feature_id", "pvalue", "padj")],
    by = "feature_id",
    suffix = c("", "_strong")
  )

  res_df <- dplyr::left_join(
    res_df,
    res_weak_df[, c("feature_id", "pvalue", "padj")],
    by = "feature_id",
    suffix = c("", "_weak")
  )

  colnames(res_df)[colnames(res_df) == "pvalue_strong"] <- "pvalue_strong_effect"
  colnames(res_df)[colnames(res_df) == "padj_strong"] <- "padj_strong_effect"
  colnames(res_df)[colnames(res_df) == "pvalue_weak"] <- "pvalue_weak_effect"
  colnames(res_df)[colnames(res_df) == "padj_weak"] <- "padj_weak_effect"

  res_df$resGA_pvalue <- res_df$pvalue_strong_effect
  res_df$resGA_padj <- res_df$padj_strong_effect
  res_df$resLA_pvalue <- res_df$pvalue_weak_effect
  res_df$resLA_padj <- res_df$padj_weak_effect

  # Final decision flags. DESeq2 ordinary/greaterAbs/lessAbs p-values are
  # kept separate from empirical-null p-values. The manuscript Standard effect
  # combines the ordinary DESeq2 Wald/BH result with the prespecified effect
  # reporting boundary applied to the shrunken LFC.
  finite_lfc <- !is.na(res_df$lfc_shrunk) & is.finite(res_df$lfc_shrunk)
  abs_shrunk_lfc <- abs(res_df$lfc_shrunk)

  res_df$standard_flag <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$padj) &
    res_df$padj < BH_FDR_STANDARD
  # Standard under each shrinkage method (reporting only; standard_flag is the primary).
  std_with <- function(l) is.finite(l) & abs(l) >= lfc_boundary & !is.na(res_df$padj) & res_df$padj < BH_FDR_STANDARD
  res_df$standard_flag_apeglm <- std_with(res_df$lfc_apeglm)
  if (ASHR_ON) res_df$standard_flag_ashr <- std_with(res_df$lfc_ashr)

  res_df$strong_cnh_flag <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$resGA_padj) &
    res_df$resGA_padj < BH_FDR_STRONG

  res_df$weak_cnh_flag <- finite_lfc &
    abs_shrunk_lfc < lfc_boundary &
    !is.na(res_df$resLA_padj) &
    res_df$resLA_padj < BH_FDR_WEAK

  res_df$hbfss_flag <- finite_lfc &
    !is.na(res_df$HBFSS_core_pass) &
    res_df$HBFSS_core_pass
  # The same calls with the mode kept at unstable-mode PASs (two-peak corrections
  # applied), for reporting the effect of the posterior-mean rule; p-values,
  # BH and the HBFSS threshold are unchanged.
  lm0 <- if ("lfc_apeglm_mode" %in% names(res_df) && identical(SHRINK_METHOD, "apeglm")) res_df$lfc_apeglm_mode else res_df$lfc_shrunk
  res_df$standard_flag_mode_only <- is.finite(lm0) & abs(lm0) >= lfc_boundary & !is.na(res_df$padj) & res_df$padj < BH_FDR_STANDARD
  res_df$hbfss_flag_mode_only <- is.finite(lm0) & is.finite(hbfss_threshold_dataset) &
    abs(lm0) * (-log10(pmax(res_df$empirical_p, 1e-300))) > hbfss_threshold_dataset

  # lessAbs alone is not reported as differential expression. Final Weak is the
  # intersection of sub-boundary lessAbs evidence and HBFSS signal evidence.
  res_df$weak_significant_flag <- res_df$weak_cnh_flag & res_df$hbfss_flag

  res_df$standard_hbfss_overlap <- res_df$standard_flag & res_df$hbfss_flag
  # HBFSS signal whose effect size the composite-null tests do not resolve:
  # not ruled in (Strong support) and not ruled out as too small to matter
  # (Weak support). Borderline PASs just below |LFC| = 1 fall here.
  res_df$hbfss_unresolved_flag <- res_df$hbfss_flag & !res_df$strong_cnh_flag & !res_df$weak_cnh_flag
  # The two kinds of PAS that HBFSS adds to Standard, where the rectangle cuts
  # at a corner and the hyperbola does not:
  #   borderline on fold change: BH < 0.10 but |shrunken LFC| < 1, not shown
  #     to be too small to matter (no Weak support);
  #   borderline on significance: |shrunken LFC| >= 1 but BH >= 0.10 (or NA).
  bh_pass <- !is.na(res_df$padj) & res_df$padj < BH_FDR_STANDARD
  res_df$hbfss_borderline_lfc_flag <- res_df$hbfss_flag & bh_pass & finite_lfc & abs_shrunk_lfc < lfc_boundary & !res_df$weak_cnh_flag
  res_df$hbfss_borderline_sig_flag <- res_df$hbfss_flag & !bh_pass & finite_lfc & abs_shrunk_lfc >= lfc_boundary
  res_df$strong_hbfss_overlap <- res_df$strong_cnh_flag & res_df$hbfss_flag
  res_df$weak_hbfss_overlap <- res_df$weak_cnh_flag & res_df$hbfss_flag
  res_df$any_overlap <- res_df$hbfss_flag &
    (res_df$standard_flag | res_df$strong_cnh_flag | res_df$weak_cnh_flag)

  res_df$final_significant_flag <- res_df$standard_flag |
    res_df$strong_cnh_flag |
    res_df$weak_significant_flag |
    res_df$hbfss_flag

  # Standard/Strong are outside the |LFC|=1 reporting boundary, whereas final
  # Weak is inside it. These sets must therefore be disjoint by construction.
  if (any(res_df$standard_flag & res_df$weak_significant_flag, na.rm = TRUE)) {
    stop("Standard and Weak classifications overlapped in ", dataset_name)
  }
  if (any(res_df$strong_cnh_flag & res_df$weak_significant_flag, na.rm = TRUE)) {
    stop("Strong and Weak classifications overlapped in ", dataset_name)
  }
  if (any(res_df$weak_significant_flag & !res_df$hbfss_flag, na.rm = TRUE)) {
    stop("A final Weak PAS lacked HBFSS support in ", dataset_name)
  }

  # Exact decision-rule checks. These are runtime assertions only; they do not
  # create validation tables or alter the reported results.
  expected_standard <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$padj) &
    res_df$padj < BH_FDR_STANDARD

  expected_strong <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$resGA_padj) &
    res_df$resGA_padj < BH_FDR_STRONG

  expected_weak_cnh <- finite_lfc &
    abs_shrunk_lfc < lfc_boundary &
    !is.na(res_df$resLA_padj) &
    res_df$resLA_padj < BH_FDR_WEAK

  expected_weak <- expected_weak_cnh & res_df$hbfss_flag
  expected_overlap <- res_df$hbfss_flag &
    (expected_standard | expected_strong | expected_weak_cnh)

  stopifnot(identical(res_df$standard_flag, expected_standard))
  stopifnot(identical(res_df$strong_cnh_flag, expected_strong))
  stopifnot(identical(res_df$weak_cnh_flag, expected_weak_cnh))
  stopifnot(identical(res_df$weak_significant_flag, expected_weak))
  stopifnot(identical(res_df$any_overlap, expected_overlap))

  expected_hbfss <- abs(res_df$lfc_shrunk) *
    (-log10(pmax(res_df$empirical_p, 1e-300)))
  both_na <- is.na(expected_hbfss) & is.na(res_df$HBFSS)
  both_finite <- is.finite(expected_hbfss) & is.finite(res_df$HBFSS)
  close_enough <- rep(FALSE, length(expected_hbfss))
  close_enough[both_finite] <- abs(expected_hbfss[both_finite] - res_df$HBFSS[both_finite]) <=
    1e-12 * pmax(1, abs(expected_hbfss[both_finite]))
  if (!all(both_na | close_enough)) stop("HBFSS arithmetic validation failed for ", dataset_name)

  if (is.finite(hc_p_threshold_dataset) && !is.na(hc_p_threshold_dataset)) {
    expected_htau <- -log10(hc_p_threshold_dataset) * lfc_boundary
    if (!isTRUE(all.equal(hbfss_threshold_dataset, expected_htau, tolerance = 1e-12))) {
      stop("HBFSS threshold arithmetic validation failed for ", dataset_name)
    }
  }

  if (is.finite(hbfss_threshold_dataset) && !is.na(hbfss_threshold_dataset)) {
    expected_hbfss_flag <- finite_lfc & !is.na(res_df$HBFSS) &
      is.finite(res_df$HBFSS) & res_df$HBFSS > hbfss_threshold_dataset
    stopifnot(identical(res_df$hbfss_flag, expected_hbfss_flag))
  }

  base_mean_vec <- res_df$baseMean[!is.na(res_df$baseMean)]

  norm_counts <- as.data.frame(
    DESeq2::counts(dds, normalized = TRUE)
  )

  norm_counts$feature_id <- as.character(rownames(norm_counts))

  mm <- as.data.frame(S4Vectors::mcols(dds))
  mm$feature_id <- as.character(rownames(mm))

  disp_cols_available <- intersect(
    c(
      "feature_id",
      "dispGeneEst",
      "dispFit",
      "dispersion",
      "dispIter",
      "dispOutlier"
    ),
    colnames(mm)
  )

  disp_df <- mm[, disp_cols_available, drop = FALSE]

  annot_df$feature_id <- as.character(annot_df$feature_id)
  if (!"gene_symbol" %in% names(annot_df)) {
    annot_df$gene_symbol <- NA_character_
  }
  annot_df$gene_symbol <- as.character(annot_df$gene_symbol)

  annot_df <- annot_df %>%
    dplyr::mutate(
      gene_symbol = dplyr::if_else(
        is.na(gene_symbol),
        "",
        trimws(gene_symbol)
      )
    ) %>%
    dplyr::arrange(
      feature_id,
      dplyr::desc(gene_symbol != ""),
      gene_symbol
    ) %>%
    dplyr::distinct(
      feature_id,
      .keep_all = TRUE
    ) %>%
    dplyr::mutate(
      gene_symbol = dplyr::na_if(gene_symbol, "")
    )

  norm_counts <- norm_counts[!duplicated(norm_counts$feature_id), , drop = FALSE]
  disp_df <- disp_df[!duplicated(disp_df$feature_id), , drop = FALSE]

  final_df <- res_df %>%
    dplyr::left_join(annot_df, by = "feature_id") %>%
    dplyr::left_join(norm_counts, by = "feature_id") %>%
    dplyr::left_join(disp_df, by = "feature_id")

  final_df$neglog10_padj <- safe_neglog10(final_df$padj)
  final_df$neglog10_empirical_p <- safe_neglog10(final_df$empirical_p, pseudocount = 1e-300)  # same floor as HBFSS

  final_df$dataset_name <- dataset_name
  final_df$hc_p_threshold_dataset <- hc_p_threshold_dataset
  final_df$hbfss_threshold_dataset <- hbfss_threshold_dataset

  preferred_cols <- c(
    "dataset_name",
    "feature_id",
    "orig_id",
    "gene_symbol",
    "baseMean",
    "log2FoldChange",
    "lfc_shrunk",
    "regulation_direction",
    "stat",
    "pvalue",
    "padj",
    "empirical_p",
    "HBFSS",
    "hc_p_threshold_dataset",
    "hbfss_threshold_dataset",
    "resLA_pvalue",
    "resLA_padj",
    "resGA_pvalue",
    "resGA_padj",
    "weak_cnh_flag",
    "strong_cnh_flag",
    "standard_flag",
    "hbfss_flag",
    "weak_significant_flag",
    "final_significant_flag",
    "weak_hbfss_overlap",
    "strong_hbfss_overlap",
    "standard_hbfss_overlap",
    "any_overlap"
  )

  final_df <- final_df[
    ,
    c(
      intersect(preferred_cols, names(final_df)),
      setdiff(names(final_df), preferred_cols)
    ),
    drop = FALSE
  ]

  # Full per-PAS results for this view (every PAS tested, not only significant ones), so any
  # threshold can be compared exactly afterwards. Output only; no call depends on it.
  full_cols <- intersect(c("dataset_name", "feature_id", "gene_symbol", "baseMean", "log2FoldChange", "lfc_shrunk",
                           "lfc_apeglm", "lfc_ashr", "standard_flag_apeglm", "standard_flag_ashr",
                           "pvalue", "padj", "resGA_padj", "resLA_padj", "empirical_p", "HBFSS",
                           "standard_flag", "strong_cnh_flag", "weak_significant_flag", "hbfss_flag", "hbfss_unresolved_flag",
                           "hbfss_borderline_lfc_flag", "hbfss_borderline_sig_flag",
                           "dispGeneEst", "dispFit", "dispersion", "dispOutlier",
                           "post_p_abs_lfc_gt1", "post_mean_lfc", "post_mode_lfc", "posterior_bimodal",
                           "post_mode_lfc_disp_low", "post_mode_lfc_disp_high", "post_mode_shift",
                           "lfc_apeglm_optimizer", "apeglm_mode_corrected", "lfc_apeglm_mode", "apeglm_mode_unstable",
                           "standard_flag_mode_only", "hbfss_flag_mode_only", "posterior_lfc_unresolved"), names(final_df))
  if (write_full) {
    fl <- function(x) sum(!is.na(final_df[[x]]) & final_df[[x]])
    hbfss_group_rows[[dataset_name]] <<- data.frame(Dataset = dataset_name, HBFSS = fl("hbfss_flag"),
      Standard_and_HBFSS = sum(final_df$standard_flag & final_df$hbfss_flag, na.rm = TRUE),
      Standard_not_HBFSS = sum(final_df$standard_flag & !final_df$hbfss_flag, na.rm = TRUE),
      HBFSS_only = sum(final_df$hbfss_flag & !final_df$standard_flag, na.rm = TRUE),
      Borderline_fold_change = fl("hbfss_borderline_lfc_flag"), Borderline_significance = fl("hbfss_borderline_sig_flag"),
      Weak_too_small_to_matter = fl("weak_significant_flag"), Strong = fl("strong_cnh_flag"), Unresolved = fl("hbfss_unresolved_flag"),
      Two_peak_corrected = fl("apeglm_mode_corrected"), Unstable_mode_mean = fl("apeglm_mode_unstable"),
      Standard_mode_only = fl("standard_flag_mode_only"), HBFSS_mode_only = fl("hbfss_flag_mode_only"),
      Standard_gained_unstable_rule = sum(final_df$standard_flag & !final_df$standard_flag_mode_only, na.rm = TRUE),
      HBFSS_gained_unstable_rule = sum(final_df$hbfss_flag & !final_df$hbfss_flag_mode_only, na.rm = TRUE))
    save_csv(dplyr::bind_rows(hbfss_group_rows), file.path(summary_table_dir, "Table_HBFSS_Groups.csv"))
  }
  if (write_full) {
    full_dir <- file.path(output_dir, "Full_Results"); dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
    full_con <- gzfile(file.path(full_dir, paste0("Table_All_PAS_", dataset_name, ".csv.gz")), "w")
    utils::write.csv(final_df[, full_cols, drop = FALSE], full_con, row.names = FALSE); close(full_con)
  }

  list(
    dds = dds,
    results = final_df,
    base_mean_vec = base_mean_vec,
    hc_p_threshold = hc_p_threshold_dataset,
    hbfss_threshold = hbfss_threshold_dataset,
    ape_prior_scale = ape_scale_used,
    ash_g = ash_g_used,
    filter_keep = filter_keep_out
  )
}

build_final_volcano_df <- function(df, y_col = "neglog10_empirical_p") {
  df <- finite_plot_df(df, "lfc_shrunk", y_col)

  # Volcano labels are gene symbols only. Numeric PAS/feature identifiers are
  # never substituted into the figure when a gene symbol is absent.
  df$gene_symbol_plot <- if ("gene_symbol" %in% names(df)) {
    trimws(as.character(df$gene_symbol))
  } else {
    rep(NA_character_, nrow(df))
  }

  df$has_valid_gene_symbol <- !is.na(df$gene_symbol_plot) &
    nzchar(df$gene_symbol_plot) &
    grepl("[A-Za-z]", df$gene_symbol_plot) &
    !df$gene_symbol_plot %in% c("-", ".", "NA", "N/A")

  df[order(df$neglog10_empirical_p, na.last = TRUE), , drop = FALSE]
}

select_final_volcano_labels <- function(df, y_col, n_labels = n_top_labels_volcano) {
  if (!nrow(df)) return(df[0, , drop = FALSE])

  lab_df <- df[
    df$has_valid_gene_symbol &
      !is.na(df$final_significant_flag) &
      df$final_significant_flag,
    ,
    drop = FALSE
  ]

  if (!nrow(lab_df)) return(lab_df[0, , drop = FALSE])

  # Rank final discoveries by the evidence actually used on the HBFSS plotting
  # coordinates, then by effect magnitude. This does not change significance.
  emp <- suppressWarnings(as.numeric(lab_df$empirical_p))
  emp[!is.finite(emp)] <- Inf
  hscore <- suppressWarnings(as.numeric(lab_df$HBFSS))
  hscore[!is.finite(hscore)] <- -Inf

  ord <- order(emp, -hscore, -abs(lab_df$lfc_shrunk), na.last = TRUE)
  lab_df <- lab_df[ord, , drop = FALSE]
  lab_df <- lab_df[seq_len(min(as.integer(n_labels), nrow(lab_df))), , drop = FALSE]

  pas_id <- if ("orig_id" %in% names(lab_df)) {
    as.character(lab_df$orig_id)
  } else {
    as.character(lab_df$feature_id)
  }
  bad_pas <- is.na(pas_id) | !nzchar(trimws(pas_id))
  pas_id[bad_pas] <- as.character(lab_df$feature_id[bad_pas])

  gene_label <- as.character(lab_df$gene_symbol_plot)
  duplicate_gene <- duplicated(gene_label) | duplicated(gene_label, fromLast = TRUE)
  lab_df$plot_label <- ifelse(
    duplicate_gene,
    paste0(gene_label, " [", pas_id, "]"),
    gene_label
  )

  lab_df
}


make_hbfss_boundary_df <- function(plot_df, hbfss_threshold, y_limit) {
  if (!is.finite(hbfss_threshold) || is.na(hbfss_threshold) || hbfss_threshold < 0) {
    return(NULL)
  }

  x_max <- max(
    max(abs(plot_df$lfc_shrunk), na.rm = TRUE),
    lfc_boundary * 1.1
  )

  x_min <- max(0.05, hbfss_threshold / max(y_limit, 1e-6))

  x_abs <- seq(
    x_min,
    x_max,
    length.out = 600
  )

  # HBFSS significance is score-threshold driven. HCp is shown separately as a
  # reference line because it is used to calculate Htau, not as a second gate.
  y_curve <- hbfss_threshold / x_abs

  keep <- is.finite(y_curve) &
    y_curve >= 0 &
    y_curve <= y_limit

  if (!any(keep)) {
    return(NULL)
  }

  x_abs <- x_abs[keep]
  y_curve <- y_curve[keep]

  rbind(
    data.frame(x = -rev(x_abs), y = rev(y_curve), branch = "down"),
    data.frame(x = x_abs, y = y_curve, branch = "up")
  )
}

plot_final_volcano <- function(df, dataset_name, short_title = NULL, label_genes = TRUE, y_limit_override = NULL, n_labels = n_top_labels_volcano) {
  plot_df <- build_final_volcano_df(df, y_col = "neglog10_empirical_p")
  if (!nrow(plot_df)) stop("No finite volcano plotting rows for ", dataset_name)

  method_df <- build_significance_plot_long(plot_df)
  lab_df <- if (isTRUE(label_genes)) {
    select_final_volcano_labels(plot_df, y_col = "neglog10_empirical_p", n_labels = n_labels)
  } else {
    plot_df[0, , drop = FALSE]
  }

  hc_raw <- suppressWarnings(as.numeric(df$hc_p_threshold_dataset[1]))
  htau <- suppressWarnings(as.numeric(df$hbfss_threshold_dataset[1]))
  hc_y <- if (is.finite(hc_raw) && !is.na(hc_raw) && hc_raw > 0 && hc_raw <= 1) {
    safe_neglog10(hc_raw)
  } else NA_real_

  # A shared y_limit_override (computed once across every comparison/view)
  # keeps all manuscript volcano panels on the same vertical scale, so
  # significance magnitudes are visually comparable across timepoints
  # instead of each panel silently rescaling to its own local maximum.
  y_limit <- if (!is.null(y_limit_override) && is.finite(y_limit_override)) {
    y_limit_override
  } else {
    max(plot_df$neglog10_empirical_p, na.rm = TRUE) * 1.05
  }
  boundary_df <- make_hbfss_boundary_df(plot_df, htau, y_limit)

  std_n <- sum(df$standard_flag, na.rm = TRUE)
  str_n <- sum(df$strong_cnh_flag, na.rm = TRUE)
  wk_n <- sum(df$weak_significant_flag, na.rm = TRUE)
  hbfss_n <- sum(df$hbfss_flag, na.rm = TRUE)
  ovlp_n <- sum(df$any_overlap, na.rm = TRUE)

  count_text <- paste0(
    "Std=", std_n,
    "  Str=", str_n,
    "  Wk=", wk_n,
    "  HBFSS=", hbfss_n,
    "  Ovlp=", ovlp_n,
    if (is.finite(hc_raw) && !is.na(hc_raw)) paste0("  HCp=", signif(hc_raw, 3)) else "",
    if (is.finite(htau) && !is.na(htau)) paste0("  Hτ=", signif(htau, 3)) else ""
  )

  plot_title <- if (is.null(short_title)) {
    compact_title(pretty_dataset_label(dataset_name), width = 42)
  } else short_title

  p <- ggplot() +
    geom_point(
      data = plot_df,
      aes(x = lfc_shrunk, y = neglog10_empirical_p),
      color = plot_palette$background,
      shape = 16,
      size = 0.48,
      alpha = 0.22
    ) +
    geom_point(
      data = method_df,
      aes(
        x = lfc_shrunk,
        y = neglog10_empirical_p,
        color = Method,
        shape = Method,
        size = Method
      ),
      alpha = 0.98,
      stroke = 0.90
    ) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          shape = unname(significance_method_shapes[significance_method_levels]),
          color = unname(significance_method_colors[significance_method_levels]),
          size = rep(3.4, length(significance_method_levels)),
          alpha = rep(1, length(significance_method_levels)),
          stroke = rep(0.85, length(significance_method_levels))
        )
      )
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = "none"
    ) +
    scale_size_manual(
      values = significance_method_sizes,
      breaks = significance_method_levels,
      guide = "none"
    ) +
    geom_vline(
      xintercept = c(-lfc_boundary, lfc_boundary),
      linetype = "dashed",
      linewidth = 0.55,
      colour = plot_palette$threshold
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "solid",
      linewidth = 0.35,
      colour = "grey55"
    ) +
    labs(
      title = plot_title,
      x = paste(SHRINK_LABEL, "shrunken log2FC"),
      y = expression(-log[10]("Empirical p")),
      caption = compact_caption(count_text, width = 96)
    ) +
    coord_cartesian(clip = "off", ylim = c(0, y_limit)) +
    manuscript_theme() +
    plot_expand_xy() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.caption = element_text(
        size = base_theme_size - 2,
        hjust = 0.5,
        margin = margin(t = 4)
      ),
      plot.caption.position = "plot",
      plot.margin = margin(10, 12, 10, 10)
    )

  if (!is.na(hc_y) && is.finite(hc_y)) {
    p <- p + geom_hline(
      yintercept = hc_y,
      linetype = "dotted",
      linewidth = 0.65,
      color = plot_palette$hc
    )
  }

  if (!is.null(boundary_df)) {
    p <- p + geom_line(
      data = boundary_df,
      aes(x, y, group = branch),
      inherit.aes = FALSE,
      color = plot_palette$hbfss_line,
      linewidth = 0.80
    )
  }

  if (nrow(lab_df) > 0L) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_df,
      aes(x = lfc_shrunk, y = neglog10_empirical_p, label = plot_label),
      inherit.aes = FALSE,
      show.legend = FALSE,
      size = 2.05,
      color = "black",
      seed = 1,
      # A finite max.overlaps lets ggrepel silently drop the labels it
      # genuinely cannot place without collision, rather than forcing every
      # requested label onto the page and producing illegible overlapping
      # text in dense regions (this matters most in the narrow 5-panel
      # manuscript figures, where each subplot has limited width).
      max.overlaps = 15,
      force = 2.2,
      force_pull = 0.25,
      box.padding = 0.45,
      point.padding = 0.18,
      min.segment.length = 0,
      segment.alpha = 0.60,
      segment.size = 0.22
    )
  }

  p
}

figure_failures <- list()   # figure steps that failed; reported at the end of the run
record_figure_failure <- function(step, e) {
  msg <- conditionMessage(e)
  figure_failures[[length(figure_failures) + 1L]] <<- data.frame(Step = step, Error = msg, stringsAsFactors = FALSE)
  message("FIGURE FAILED [", step, "]: ", msg)
}


run_one_evs_track <- function(comparison_name, track_key, count_matrix, coldata, annot_df) {
  evs <- build_eigenvector_split(
    count_matrix = count_matrix,
    coldata = coldata,
    track_key = track_key
  )

  message(
    "EVS track ", unname(track_short[track_key]),
    ": k = ", evs$fit_trt$top_n_used, " (", EVS_K_METHOD, ", ", evs$shape, if (is.finite(evs$p)) paste0(", p = ", evs$p) else "", "); Leading Edge ", length(evs$leading_edge_ids),
    " PASs, Remainder ", length(evs$remainder_ids), "; Lead/Rem DESeq2 analyses use the raw-count subsets."
  )

  dataset_list <- list(
    raw_dataset = evs$raw_dataset,
    leading_edge_dataset = evs$leading_edge_dataset,
    remainder_dataset = evs$remainder_dataset
  )

  paper_registry[[registry_key(comparison_name, track_key)]] <<- list(
    comparison_name = comparison_name,
    track_key = track_key,
    evs = evs,
    dataset_list = dataset_list,
    coldata = coldata
  )



  # Original is independent of the EVS preprocessing path and is analyzed once.
  analysis_dataset_list <- dataset_list
  if (!identical(track_key, ORIGINAL_TRACK)) analysis_dataset_list$raw_dataset <- NULL

  analysis_results <- list()
  shared_scale <- NULL; shared_g <- NULL; orig_keep <- NULL
  # The Original runs first so its apeglm and ashr priors can be shared with the EVS views.
  for (nm in c(intersect("raw_dataset", names(analysis_dataset_list)), setdiff(names(analysis_dataset_list), "raw_dataset"))) {
    dataset_name <- paste(comparison_name, unname(track_short[track_key]), nm, sep = "_")
    fit <- run_core_analysis(
      count_mat = analysis_dataset_list[[nm]],
      coldata = coldata,
      dataset_name = dataset_name,
      annot_df = annot_df,
      ape_prior_scale = if (SHARED_PRIOR && !identical(nm, "raw_dataset")) shared_scale else NULL,
      ash_g = if (SHARED_PRIOR && !identical(nm, "raw_dataset")) shared_g else NULL,
      filter_keep = if (identical(nm, "raw_dataset")) NULL else orig_keep
    )
    if (identical(nm, "raw_dataset")) orig_keep <- fit$filter_keep
    if (identical(nm, "raw_dataset") && is.finite(fit$ape_prior_scale)) shared_scale <- fit$ape_prior_scale
    if (identical(nm, "raw_dataset")) shared_g <- fit$ash_g

    analysis_results[[nm]] <- list(
      dds = fit$dds,
      results = fit$results,
      dataset_mat = analysis_dataset_list[[nm]]
    )
  }

  tryCatch(shrinkage_stability_table(analysis_results, comparison_name),
           error = function(e) message("[", comparison_name, "] shrinkage stability table failed: ", conditionMessage(e)))
  tryCatch(cauchy_prior_fit_test(analysis_results, comparison_name),
           error = function(e) message("[", comparison_name, "] Cauchy prior fit test failed: ", conditionMessage(e)))
  reg <- paper_registry[[registry_key(comparison_name, track_key)]]
  reg$analysis_results <- analysis_results
  paper_registry[[registry_key(comparison_name, track_key)]] <<- reg
  TRUE
}

analysis_view_label <- function(track_key, dataset_key) {
  if (identical(dataset_key, "raw_dataset")) {
    return("Original (No EVS)")
  }

  paste0(
    unname(track_short[track_key]),
    " ",
    ifelse(dataset_key == "leading_edge_dataset", "Lead", "Rem")
  )
}

get_registered_result <- function(comparison_name, track_key, dataset_key) {
  obj <- paper_registry[[registry_key(comparison_name, track_key)]]

  if (is.null(obj) || is.null(obj$analysis_results) ||
      is.null(obj$analysis_results[[dataset_key]])) {
    return(NULL)
  }

  obj$analysis_results[[dataset_key]]$results
}

build_support_label <- function(df) {
  if (!nrow(df)) {
    return(character(0))
  }

  vapply(seq_len(nrow(df)), function(i) {
    tags <- character(0)

    if (isTRUE(df$standard_flag[i])) tags <- c(tags, "Std")
    if (isTRUE(df$strong_cnh_flag[i])) tags <- c(tags, "Strong")
    if (isTRUE(df$weak_significant_flag[i])) tags <- c(tags, "Weak")
    if (isTRUE(df$hbfss_flag[i])) tags <- c(tags, "HBFSS")

    if (!length(tags)) "" else paste(tags, collapse = "+")
  }, character(1))
}

comparison_analysis_views <- function() {
  data.frame(
    track_key = c(ORIGINAL_TRACK, rep(EVS_TRACKS, each = 2L)),
    dataset_key = c("raw_dataset", rep(c("leading_edge_dataset", "remainder_dataset"), times = length(EVS_TRACKS))),
    stringsAsFactors = FALSE
  )
}

analysis_view_folder_name <- function(track_key, dataset_key) {
  if (identical(dataset_key, "raw_dataset")) return("Original_No_EVS")
  paste0(
    unname(track_short[track_key]),
    "_",
    ifelse(dataset_key == "leading_edge_dataset", "Lead", "Rem")
  )
}

analysis_view_paths <- function(comparison_name, track_key, dataset_key) {
  base <- file.path(
    output_dir,
    comparison_name,
    analysis_view_folder_name(track_key, dataset_key)
  )
  fig <- file.path(base, "figures")
  tab <- file.path(base, "tables")
  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  dir.create(tab, recursive = TRUE, showWarnings = FALSE)
  list(base = base, figures = fig, tables = tab)
}

export_comparison_manuscript_tables <- function(comparison_name) {
  views <- comparison_analysis_views()
  comparison_counts <- list()
  comparison_sig_rows <- list()

  for (i in seq_len(nrow(views))) {
    track_key <- views$track_key[i]
    dataset_key <- views$dataset_key[i]
    df <- get_registered_result(comparison_name, track_key, dataset_key)
    if (is.null(df) || !nrow(df)) next

    paths <- analysis_view_paths(comparison_name, track_key, dataset_key)
    analysis_label <- analysis_view_label(track_key, dataset_key)
    hc <- suppressWarnings(as.numeric(df$hc_p_threshold_dataset[1]))
    htau <- suppressWarnings(as.numeric(df$hbfss_threshold_dataset[1]))

    method_counts <- data.frame(
      Comparison = comparison_name,
      Analysis = analysis_label,
      PAS_tested = nrow(df),
      Std = sum(df$standard_flag, na.rm = TRUE),
      Std_apeglm = sum(df$standard_flag_apeglm, na.rm = TRUE),
      Std_ashr = if (ASHR_ON) sum(df$standard_flag_ashr, na.rm = TRUE) else NA_integer_,
      Strong = sum(df$strong_cnh_flag, na.rm = TRUE),
      Weak = sum(df$weak_significant_flag, na.rm = TRUE),
      HBFSS = sum(df$hbfss_flag, na.rm = TRUE),
      Ovlp = sum(df$any_overlap, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    expected_overlap <- sum(
      df$hbfss_flag & (df$standard_flag | df$strong_cnh_flag | df$weak_cnh_flag),
      na.rm = TRUE
    )
    if (method_counts$Ovlp[1] != expected_overlap) {
      stop("Overlap-count export mismatch: ", comparison_name, " / ", analysis_label)
    }

    save_csv(method_counts, file.path(paths$tables, "Table_Method_Counts.csv"))
    comparison_counts[[length(comparison_counts) + 1L]] <- method_counts

    sig <- df[
      !is.na(df$final_significant_flag) & df$final_significant_flag,
      ,
      drop = FALSE
    ]

    expected_sig_n <- sum(df$final_significant_flag, na.rm = TRUE)
    if (nrow(sig) != expected_sig_n) {
      stop("Significant-PAS export mismatch: ", comparison_name, " / ", analysis_label)
    }

    if (nrow(sig)) {
      pas <- if ("orig_id" %in% names(sig)) as.character(sig$orig_id) else as.character(sig$feature_id)
      bad_pas <- is.na(pas) | !nzchar(trimws(pas))
      pas[bad_pas] <- as.character(sig$feature_id[bad_pas])

      gene <- if ("gene_symbol" %in% names(sig)) as.character(sig$gene_symbol) else rep(NA_character_, nrow(sig))
      gene[is.na(gene) | !nzchar(trimws(gene))] <- NA_character_

      sig_out <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_label,
        PAS = pas,
        Gene = gene,
        Direction = as.character(sig$regulation_direction),
        Shrunken_LFC = as.numeric(sig$lfc_shrunk),
        Std_p = as.numeric(sig$pvalue),
        Std_BH = as.numeric(sig$padj),
        Strong_p = as.numeric(sig$resGA_pvalue),
        Strong_BH = as.numeric(sig$resGA_padj),
        Weak_p = as.numeric(sig$resLA_pvalue),
        Weak_BH = as.numeric(sig$resLA_padj),
        EmpP = as.numeric(sig$empirical_p),
        HBFSS = as.numeric(sig$HBFSS),
        HCp = hc,
        Htau = htau,
        Std = as.logical(sig$standard_flag),
        Strong = as.logical(sig$strong_cnh_flag),
        Weak = as.logical(sig$weak_significant_flag),
        HBFSS_sig = as.logical(sig$hbfss_flag),
        Ovlp = as.logical(sig$any_overlap),
        Support = build_support_label(sig),
        stringsAsFactors = FALSE
      )

      sig_out <- sig_out[
        order(sig_out$EmpP, -sig_out$HBFSS, -abs(sig_out$Shrunken_LFC), na.last = TRUE),
        ,
        drop = FALSE
      ]
    } else {
      sig_out <- data.frame()
    }

    save_csv(sig_out, file.path(paths$tables, "Table_Significant_Sites.csv"))
    if (nrow(sig_out)) comparison_sig_rows[[length(comparison_sig_rows) + 1L]] <- sig_out

    # Individual view figures are optional. Journal-ready review uses the
    # comparison-level panels generated after all five analysis views are fit.
    if (isTRUE(EXPORT_INDIVIDUAL_VIEW_FIGURES)) {
      dataset_name <- paste(comparison_name, unname(track_short[track_key]), dataset_key, sep = "_")
      volcano <- plot_final_volcano(
        df,
        dataset_name = dataset_name,
        short_title = paste0(comparison_name, " | ", analysis_label),
        label_genes = TRUE
      )
      save_grob(volcano, file.path(paths$figures, "Volcano.png"), width = 8.2, height = 6.4)
      save_grob(volcano, file.path(paths$figures, "Volcano.pdf"), width = 8.2, height = 6.4)
    }
  }

  comparison_counts <- if (length(comparison_counts)) dplyr::bind_rows(comparison_counts) else data.frame()
  if (nrow(comparison_counts)) {
    save_csv(
      comparison_counts,
      file.path(output_dir, comparison_name, "Table_Method_Counts_All_Views.csv")
    )
  }

  comparison_sig <- if (length(comparison_sig_rows)) {
    dplyr::bind_rows(comparison_sig_rows)
  } else {
    data.frame()
  }
  save_csv(
    comparison_sig,
    file.path(
      output_dir,
      comparison_name,
      paste0("Table_", comparison_name, "_Significant_Sites_All_Views.csv")
    )
  )

  invisible(comparison_counts)
}

build_overall_manuscript_summary <- function() {
  rows <- list()
  views <- comparison_analysis_views()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- get_registered_result(comparison_name, track_key, dataset_key)
      if (is.null(df) || !nrow(df)) next

      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_view_label(track_key, dataset_key),
        PAS_tested = nrow(df),
        Std = sum(df$standard_flag, na.rm = TRUE),
        Std_apeglm = sum(df$standard_flag_apeglm, na.rm = TRUE),
        Std_ashr = if (ASHR_ON) sum(df$standard_flag_ashr, na.rm = TRUE) else NA_integer_,
        Strong = sum(df$strong_cnh_flag, na.rm = TRUE),
        Weak = sum(df$weak_significant_flag, na.rm = TRUE),
        HBFSS = sum(df$hbfss_flag, na.rm = TRUE),
        Ovlp = sum(df$any_overlap, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }

  if (!length(rows)) data.frame() else dplyr::bind_rows(rows)
}

write_methods_note <- function() {
  # The manuscript Methods (MANUSCRIPT_METHODS, top of this file), then the
  # settings and k of this run.
  k_tab <- file.path(summary_table_dir, "Table_EVS_Trend_K.csv")
  k_lines <- if (file.exists(k_tab)) {
    kt <- utils::read.csv(k_tab)
    if ("Fit_gain_k" %in% names(kt))
      sprintf("- %s: corner k = %s, p = %s (best fit k %s; fit band %s-%s; %s BH calls), Leading Edge %s, Remainder %s of %s PASs",
              kt$Comparison, format(kt$k_star, big.mark = ","), kt$p, format(kt$Fit_gain_k, big.mark = ","),
              format(kt$Band_k_low, big.mark = ","), format(kt$Band_k_high, big.mark = ","), kt$Calls_at_k,
              format(kt$Leading_Edge, big.mark = ","), format(kt$Remainder, big.mark = ","), format(kt$PAS, big.mark = ","))
    else if ("Calls_at_k" %in% names(kt))
      sprintf("- %s: k = %s, %s (%s BH calls; best circle k %s with %s, best square k %s with %s), Leading Edge %s of %s PASs",
              kt$Comparison, format(kt$k_star, big.mark = ","), kt$Shape, kt$Calls_at_k,
              format(kt$Best_circle_k, big.mark = ","), kt$Best_circle_calls, format(kt$Best_square_k, big.mark = ","),
              kt$Best_square_calls, format(kt$Leading_Edge, big.mark = ","), format(kt$PAS, big.mark = ","))
    else
    sprintf("- %s: k* = %s (fit-gain peak %s), Leading Edge %s of %s PASs", kt$Comparison,
            format(kt$k_star, big.mark = ","), format(kt$k_peak, big.mark = ","),
            format(kt$Leading_Edge, big.mark = ","), format(kt$PAS, big.mark = ","))
  } else sprintf("- k = %s per condition (fixed reference)", format(top_n_target, big.mark = ","))
  run_lines <- c("", "# Settings of this run", "",
                 paste0("- Build: ", PIPELINE_BUILD),
                 paste0("- k method: ", EVS_K_METHOD, "; Leading Edge shape: ",
                        if (identical(EVS_SHAPE, "both")) "circle or square, chosen per comparison" else if (identical(EVS_SHAPE, "power")) "power mean, curvature p chosen per comparison" else EVS_SHAPE,
                        "; primary shrinkage: ", SHRINK_METHOD, "; PC1 ranking on: ", RANK_ON,
                        "; Leading Edge / Remainder priors: ", if (SHARED_PRIOR) "shared from the Original" else "own"),
                 sprintf("- Standard BH < %.2f, Strong BH < %.2f, Weak BH < %.2f; |shrunken LFC| boundary %.1f; HC alpha0 %.2f",
                         BH_FDR_STANDARD, BH_FDR_STRONG, BH_FDR_WEAK, lfc_boundary, HC_ALPHA0),
                 k_lines)
  writeLines(c(MANUSCRIPT_METHODS, run_lines), file.path(output_dir, "Methods_Manuscript.md"), useBytes = TRUE)
  invisible(TRUE)
}

run_full_comparison_pipeline <- function(comparison_name, count_matrix, coldata, annot_df) {
  dir.create(file.path(output_dir, comparison_name), recursive = TRUE, showWarnings = FALSE)

  for (track_key in EVS_TRACKS) {
    message("Running ", comparison_name, " ", unname(track_short[track_key]))
    ok <- run_one_evs_track(
      comparison_name = comparison_name,
      track_key = track_key,
      count_matrix = count_matrix,
      coldata = coldata,
      annot_df = annot_df
    )
    if (!isTRUE(ok)) stop("Analysis track failed: ", comparison_name, " / ", track_key)
  }

  export_comparison_manuscript_tables(comparison_name)
  TRUE
}


# -----------------------------------------------------------------------------
# Paper-ready multi-comparison volcano panels
# -----------------------------------------------------------------------------

read_result_table_for_panel <- function(comparison_name, track_key, dataset_key) {
  df <- get_registered_result(
    comparison_name = comparison_name,
    track_key = track_key,
    dataset_key = dataset_key
  )

  if (is.null(df)) {
    warning(
      "Missing registered result for manuscript panel: ",
      comparison_name, " / ", track_key, " / ", dataset_key
    )
    return(NULL)
  }

  df
}


compute_global_volcano_y_limit <- function() {
  views <- comparison_analysis_views()
  running_max <- NA_real_

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      df <- read_result_table_for_panel(
        comparison_name = comparison_name,
        track_key = views$track_key[i],
        dataset_key = views$dataset_key[i]
      )
      if (is.null(df)) next

      plot_df <- tryCatch(
        build_final_volcano_df(df, y_col = "neglog10_empirical_p"),
        error = function(e) NULL
      )
      if (is.null(plot_df) || !nrow(plot_df)) next

      this_max <- suppressWarnings(max(plot_df$neglog10_empirical_p, na.rm = TRUE))
      if (is.finite(this_max)) {
        running_max <- if (is.na(running_max)) this_max else max(running_max, this_max)
      }
    }
  }

  if (is.na(running_max)) return(NULL)
  running_max * 1.05
}

save_paper_volcano_panels <- function() {
  dir.create(paper_fig_dir, recursive = TRUE, showWarnings = FALSE)
  views <- comparison_analysis_views()
  short_view <- view_short

  # Computed once so every comparison/view volcano in the manuscript shares
  # the same y-axis scale (see plot_final_volcano's y_limit_override).
  shared_y_limit <- compute_global_volcano_y_limit()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    plots <- list()
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- read_result_table_for_panel(comparison_name, track_key, dataset_key)
      if (is.null(df)) next
      analysis_label <- analysis_view_label(track_key, dataset_key)
      dataset_name <- paste(comparison_name, unname(track_short[track_key]), dataset_key, sep = "_")

      plots[[length(plots) + 1L]] <- plot_final_volcano(
        df = df,
        dataset_name = dataset_name,
        short_title = unname(short_view[analysis_label]),
        label_genes = TRUE,
        y_limit_override = shared_y_limit,
        n_labels = 10L
      ) +
        theme(
          plot.title = element_text(size = base_theme_size, face = "bold"),
          axis.title = element_text(size = base_theme_size - 1),
          axis.text = element_text(size = base_theme_size - 2),
          plot.caption = element_text(size = base_theme_size - 3)
        )
    }

    plots <- Filter(Negate(is.null), plots)
    if (!length(plots)) next

    panel <- assemble_one_legend_panel(
      plots,
      panel_title = paste0(comparison_name, " | significance across ", length(plots), " analysis views"),
      ncol = panel_ncol(length(plots))
    )

    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
    base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_Volcano_AllViews"))
    vw <- 5.0 * panel_ncol(length(plots)); vh <- 1.6 + 6.0 * panel_nrow(length(plots))
    save_grob(panel, paste0(base, ".png"), width = vw, height = vh)
    save_grob(panel, paste0(base, ".pdf"), width = vw, height = vh)
  }

  invisible(TRUE)
}

pca_variance_stats <- function(value_df, coldata) {
  x <- as.matrix(value_df)
  storage.mode(x) <- "numeric"

  common_samples <- intersect(colnames(x), rownames(coldata))
  x <- x[, common_samples, drop = FALSE]
  coldata_use <- coldata[common_samples, , drop = FALSE]

  keep <- rowSums(is.finite(x)) == ncol(x) & apply(x, 1, stats::var) > 0
  x_use <- x[keep, , drop = FALSE]

  if (nrow(x_use) < 2L || ncol(x_use) < 3L) return(NULL)

  # Full PCA is used here so PC1/PC2 explained-variance percentages use the
  # complete non-zero eigenspectrum rather than only the first two components.
  fit <- stats::prcomp(
    t(x_use),
    center = TRUE,
    scale. = FALSE
  )

  eig <- fit$sdev^2
  total_var <- sum(eig)
  if (!is.finite(total_var) || total_var <= 0) return(NULL)

  score_df <- data.frame(
    Sample = rownames(fit$x),
    PC1 = fit$x[, 1],
    PC2 = fit$x[, 2],
    Condition = factor(
      as.character(coldata_use[rownames(fit$x), "condition"]),
      levels = c("untrt", "trt")
    ),
    stringsAsFactors = FALSE
  )

  centroids <- stats::aggregate(cbind(PC1, PC2) ~ Condition, data = score_df, FUN = mean)
  centroid_distance <- NA_real_
  if (nrow(centroids) == 2L) {
    centroid_distance <- sqrt(
      (centroids$PC1[1] - centroids$PC1[2])^2 +
        (centroids$PC2[1] - centroids$PC2[2])^2
    )
  }

  centroid_lookup <- merge(
    score_df,
    centroids,
    by = "Condition",
    suffixes = c("", "_centroid"),
    sort = FALSE
  )
  within_distance <- sqrt(
    (centroid_lookup$PC1 - centroid_lookup$PC1_centroid)^2 +
      (centroid_lookup$PC2 - centroid_lookup$PC2_centroid)^2
  )
  within_group_rms <- sqrt(mean(within_distance^2, na.rm = TRUE))
  separation_ratio <- if (
    is.finite(centroid_distance) && is.finite(within_group_rms) && within_group_rms > 0
  ) {
    centroid_distance / within_group_rms
  } else {
    NA_real_
  }

  list(
    fit = fit,
    coldata = coldata_use,
    score_df = score_df,
    centroids = centroids,
    n_features_input = nrow(x),
    n_features_pca = nrow(x_use),
    pc1_var = eig[1],
    pc2_var = if (length(eig) >= 2L) eig[2] else NA_real_,
    total_var = total_var,
    pc1_fraction = eig[1] / total_var,
    pc2_fraction = if (length(eig) >= 2L) eig[2] / total_var else NA_real_,
    centroid_distance = centroid_distance,
    within_group_rms = within_group_rms,
    separation_ratio = separation_ratio
  )
}

pc1_loading_energy_pct <- function(original_fit, feature_ids) {
  if (is.null(original_fit) || is.null(original_fit$rotation) || !ncol(original_fit$rotation)) {
    return(NA_real_)
  }

  load <- original_fit$rotation[, 1]
  denom <- sum(load^2, na.rm = TRUE)
  if (!is.finite(denom) || denom <= 0) return(NA_real_)

  ids <- intersect(as.character(feature_ids), names(load))
  100 * sum(load[ids]^2, na.rm = TRUE) / denom
}

pca_track_matrix <- function(registry_obj, dataset_key) {
  if (is.null(registry_obj) || is.null(registry_obj$evs)) return(NULL)
  evs <- registry_obj$evs
  mat <- as.data.frame(evs$rank_matrix)

  if (identical(dataset_key, "raw_dataset")) return(mat)
  if (identical(dataset_key, "leading_edge_dataset")) {
    return(mat[evs$leading_edge_ids, , drop = FALSE])
  }
  if (identical(dataset_key, "remainder_dataset")) {
    return(mat[evs$remainder_ids, , drop = FALSE])
  }
  stop("Unknown PCA dataset key: ", dataset_key)
}

compute_pca_support_plot <- function(value_df, coldata, short_title,
                                     original_stats = NULL) {
  stats_obj <- pca_variance_stats(value_df, coldata)
  if (is.null(stats_obj)) return(NULL)

  pca_df <- stats_obj$score_df
  centroid_df <- stats_obj$centroids

  retained <- if (
    !is.null(original_stats) &&
      is.finite(original_stats$pc1_var) &&
      original_stats$pc1_var > 0
  ) {
    100 * stats_obj$pc1_var / original_stats$pc1_var
  } else {
    100
  }

  energy <- if (!is.null(original_stats)) {
    pc1_loading_energy_pct(original_stats$fit, rownames(value_df))
  } else {
    100
  }

  # Segments from each sample to its condition centroid visualize within-group
  # dispersion; centroid crosses summarize treatment/control separation.
  segment_df <- merge(
    pca_df,
    centroid_df,
    by = "Condition",
    suffixes = c("", "_centroid"),
    sort = FALSE
  )

  cap <- paste0(
    "n=", stats_obj$n_features_input,
    " | PC1=", round(100 * stats_obj$pc1_fraction, 1), "%",
    " | λ1=", round(retained, 1), "% Orig",
    " | E1=", round(energy, 1), "%",
    " | Sep=", ifelse(is.finite(stats_obj$separation_ratio),
                       format(round(stats_obj$separation_ratio, 2), trim = TRUE), "NA")
  )

  ggplot(
    pca_df,
    aes(PC1, PC2, label = Sample, shape = Condition, fill = Condition)
  ) +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey78") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey78") +
    geom_segment(
      data = segment_df,
      aes(
        x = PC1,
        y = PC2,
        xend = PC1_centroid,
        yend = PC2_centroid,
        color = Condition
      ),
      inherit.aes = FALSE,
      linewidth = 0.32,
      alpha = 0.42,
      show.legend = FALSE
    ) +
    geom_point(size = 2.9, colour = "white", stroke = 0.55) +
    geom_point(
      data = centroid_df,
      aes(PC1, PC2, color = Condition),
      inherit.aes = FALSE,
      shape = 4,
      stroke = 1.15,
      size = 3.5,
      show.legend = FALSE
    ) +
    ggrepel::geom_text_repel(
      size = 1.65,
      max.overlaps = 10,
      force = 0.9,
      box.padding = 0.16,
      point.padding = 0.08,
      min.segment.length = 0,
      segment.alpha = 0.45,
      segment.size = 0.16
    ) +
    scale_shape_manual(values = condition_shapes, labels = condition_labels, name = "Condition") +
    scale_fill_manual(values = condition_fills, labels = condition_labels, name = "Condition") +
    scale_color_manual(values = condition_fills, guide = "none") +
    labs(
      title = short_title,
      x = "PC1",
      y = "PC2",
      caption = cap
    ) +
    coord_cartesian(clip = "off") +
    manuscript_theme() +
    theme(
      legend.position = "bottom",
      plot.caption = element_text(size = base_theme_size - 3, hjust = 0.5),
      plot.margin = margin(8, 10, 8, 10)
    )
}

build_evs_pca_evidence_table <- function(comparison_name) {
  rows <- list()

  for (track_key in EVS_TRACKS) {
    obj <- paper_registry[[registry_key(comparison_name, track_key)]]
    if (is.null(obj) || is.null(obj$evs)) next

    original_mat <- pca_track_matrix(obj, "raw_dataset")
    original_stats <- pca_variance_stats(original_mat, obj$coldata)
    if (is.null(original_stats)) next

    track_rows <- list()

    for (dataset_key in c("raw_dataset", "leading_edge_dataset", "remainder_dataset")) {
      mat <- pca_track_matrix(obj, dataset_key)
      st <- pca_variance_stats(mat, obj$coldata)
      if (is.null(st)) next

      energy <- pc1_loading_energy_pct(original_stats$fit, rownames(mat))
      dataset_label <- c(
        raw_dataset = "Orig",
        leading_edge_dataset = "Lead",
        remainder_dataset = "Rem"
      )[[dataset_key]]

      track_rows[[dataset_key]] <- data.frame(
        Comparison = comparison_name,
        Track = unname(track_short[track_key]),
        Dataset = dataset_label,
        PAS_n = nrow(mat),
        PCA_PAS_n = st$n_features_pca,
        PC1_explained_pct = 100 * st$pc1_fraction,
        PC2_explained_pct = 100 * st$pc2_fraction,
        PC1_eigenvalue = st$pc1_var,
        PC1_eigenvalue_retained_pct = 100 * st$pc1_var / original_stats$pc1_var,
        Original_PC1_loading_energy_pct = energy,
        Centroid_distance_PC1_PC2 = st$centroid_distance,
        Within_group_RMS_PC1_PC2 = st$within_group_rms,
        Separation_ratio = st$separation_ratio,
        stringsAsFactors = FALSE
      )
    }

    track_tbl <- dplyr::bind_rows(track_rows)

    # Lead and Rem form a partition of the Original feature set. Their shares of
    # Original PC1 squared-loading energy must therefore sum to 100% apart from
    # floating-point tolerance. This assertion catches membership or ID errors.
    lr <- track_tbl[track_tbl$Dataset %in% c("Lead", "Rem"), , drop = FALSE]
    if (nrow(lr) == 2L && all(is.finite(lr$Original_PC1_loading_energy_pct))) {
      energy_sum <- sum(lr$Original_PC1_loading_energy_pct)
      if (abs(energy_sum - 100) > 1e-6) {
        stop(
          comparison_name, " ", unname(track_short[track_key]),
          ": Lead + Rem Original-PC1 loading energy did not sum to 100%."
        )
      }
    }

    rows[[length(rows) + 1L]] <- track_tbl
  }

  if (!length(rows)) data.frame() else dplyr::bind_rows(rows)
}

plot_evs_pca_evidence <- function(comparison_name) {
  tbl <- build_evs_pca_evidence_table(comparison_name)
  if (!nrow(tbl)) return(NULL)

  tbl$Dataset <- factor(tbl$Dataset, levels = c("Orig", "Lead", "Rem"))

  # Three directly interpretable quantities are shown together: PC1 explained
  # variance, PC1 eigenvalue retained relative to Orig, and the fraction of the
  # Original PC1 squared-loading energy contained in each feature subset.
  long <- tbl %>%
    dplyr::select(
      Comparison, Track, Dataset,
      PC1_explained_pct,
      PC1_eigenvalue_retained_pct,
      Original_PC1_loading_energy_pct
    ) %>%
    tidyr::pivot_longer(
      cols = c(
        PC1_explained_pct,
        PC1_eigenvalue_retained_pct,
        Original_PC1_loading_energy_pct
      ),
      names_to = "Metric",
      values_to = "Percent"
    ) %>%
    dplyr::mutate(
      Track = factor(Track, levels = unname(track_short[EVS_TRACKS])),
      Metric = factor(
        Metric,
        levels = c(
          "PC1_explained_pct",
          "PC1_eigenvalue_retained_pct",
          "Original_PC1_loading_energy_pct"
        ),
        labels = c("PC1 explained", "λ1 vs Orig", "Orig PC1 energy")
      )
    )

  ggplot(long, aes(Dataset, Percent, group = Metric, shape = Metric)) +
    geom_hline(yintercept = 100, linewidth = 0.3, linetype = "dashed", colour = "grey70") +
    geom_line(aes(linetype = Metric), linewidth = 0.55) +
    geom_point(size = 2.6) +
    ggrepel::geom_text_repel(
      aes(label = paste0(round(Percent, 1), "%")),
      size = 2.9,
      min.segment.length = 0.2,
      box.padding = 0.35,
      seed = 1
    ) +
    facet_wrap(~ Track, nrow = 1) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    labs(
      title = paste0(comparison_name, " | quantitative EVS/PC1 evidence"),
      x = NULL,
      y = "Percent",
      shape = NULL,
      linetype = NULL
    ) +
    manuscript_theme() +
    theme(legend.position = "bottom")
}

save_paper_pca_panels <- function() {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) return(invisible(FALSE))

  all_evidence <- list()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    plots <- list()

    for (track_key in EVS_TRACKS) {
      obj <- paper_registry[[registry_key(comparison_name, track_key)]]
      if (is.null(obj) || is.null(obj$evs)) next

      original_mat <- pca_track_matrix(obj, "raw_dataset")
      original_stats <- pca_variance_stats(original_mat, obj$coldata)
      if (is.null(original_stats)) next


      for (dataset_key in c("raw_dataset", "leading_edge_dataset", "remainder_dataset")) {
        mat <- pca_track_matrix(obj, dataset_key)
        ds_abbr <- c(
          raw_dataset = "Original (no EVS)",
          leading_edge_dataset = "EVS Leading Edge",
          remainder_dataset = "EVS Remainder"
        )[[dataset_key]]

        plots[[length(plots) + 1L]] <- compute_pca_support_plot(
          value_df = mat,
          coldata = obj$coldata,
          short_title = ds_abbr,
          original_stats = original_stats
        )
      }
    }

    plots <- Filter(Negate(is.null), plots)
    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

    if (length(plots)) {
      panel <- assemble_one_legend_panel(
        plots,
        panel_title = paste0(comparison_name, " | PCA structure before and after EVS"),
        ncol = 3,
        legend_source = "first_plot"
      )
      base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_PCA_EVS_AllTracks"))
      ph <- 1.2 + 4.8 * ceiling(length(plots) / 3)
      save_grob(panel, paste0(base, ".png"), width = 16.5, height = ph)
      save_grob(panel, paste0(base, ".pdf"), width = 16.5, height = ph)
    }

    evidence_tbl <- build_evs_pca_evidence_table(comparison_name)
    if (nrow(evidence_tbl)) {
      all_evidence[[comparison_name]] <- evidence_tbl
      save_csv(
        evidence_tbl,
        file.path(output_dir, comparison_name, paste0("Table_", comparison_name, "_EVS_PCA_Evidence.csv"))
      )
    }

    pevidence <- plot_evs_pca_evidence(comparison_name)
    if (!is.null(pevidence)) {
      base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_EVS_PC1_Evidence"))
      save_grob(pevidence, paste0(base, ".png"), width = 11.0, height = 5.2)
      save_grob(pevidence, paste0(base, ".pdf"), width = 11.0, height = 5.2)
    }
  }

  evidence_all <- if (length(all_evidence)) dplyr::bind_rows(all_evidence) else data.frame()
  if (nrow(evidence_all)) {
    save_csv(evidence_all, file.path(summary_table_dir, "Table_EVS_PCA_Evidence.csv"))
  }

  invisible(evidence_all)
}

build_discovery_long_table <- function(summary_df) {
  if (!is.data.frame(summary_df) || nrow(summary_df) == 0L) return(data.frame())

  rows <- lapply(seq_len(nrow(summary_df)), function(i) {
    sm <- summary_df[i, , drop = FALSE]
    data.frame(
      Comparison = sm$Comparison,
      Analysis = sm$Analysis,
      Method = factor(
        c("Standard", "Strong", "Weak", "HBFSS"),
        levels = significance_method_levels
      ),
      Count = as.numeric(c(sm$Std, sm$Strong, sm$Weak, sm$HBFSS)),
      Ovlp = as.numeric(sm$Ovlp),
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(rows)
}


save_discovery_count_panel <- function(summary_df) {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) return(invisible(FALSE))
  long_df <- build_discovery_long_table(summary_df)
  if (!nrow(long_df)) return(invisible(FALSE))

  long_df$Method <- factor(long_df$Method, levels = significance_method_levels)
  view_order <- analysis_view_levels
  long_df$Analysis <- factor(long_df$Analysis, levels = c(intersect(view_order, unique(long_df$Analysis)),
                                                          setdiff(unique(long_df$Analysis), view_order)))

  p <- ggplot(
    long_df,
    aes(Comparison, Count, color = Method, shape = Method)
  ) +
    geom_point(
      position = position_dodge(width = 0.58),
      size = 3.2,
      alpha = 0.98,
      stroke = 0.90
    ) +
    geom_text(
      aes(label = Count),
      position = position_dodge(width = 0.58),
      vjust = -0.65,
      size = 2.7,
      color = "black",
      show.legend = FALSE
    ) +
    facet_wrap(~ Analysis, scales = "free_y", ncol = panel_ncol(length(unique(long_df$Analysis)))) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(override.aes = list(size = 3.0, stroke = 0.95))
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method"
    ) +
    labs(
      title = "Significant PAS counts by method",
      x = NULL,
      y = "Significant PASs",
      caption = "Ovlp is reported separately; method totals are not mutually exclusive."
    ) +
    manuscript_theme() +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 35, hjust = 1),
      strip.text = element_text(face = "bold")
    )

  dn <- length(unique(long_df$Analysis)); dw <- 4.2 * panel_ncol(dn); dh <- 1.5 + 5.0 * panel_nrow(dn)
  save_grob(p, file.path(paper_fig_dir, "Figure_Manuscript_Discovery_Counts.png"), width = dw, height = dh)
  save_grob(p, file.path(paper_fig_dir, "Figure_Manuscript_Discovery_Counts.pdf"), width = dw, height = dh)
  invisible(TRUE)
}

save_paper_support_figures <- function(summary_df) {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) {
    return(invisible(FALSE))
  }

  support_steps <- list(
    PCA = function() save_paper_pca_panels(),
    Counts = function() save_discovery_count_panel(summary_df)
  )

  for (nm in names(support_steps)) {
    tryCatch(
      support_steps[[nm]](),
      error = function(e) record_figure_failure(paste0("Support figure ", nm), e)
    )
  }

  invisible(TRUE)
}


# =============================================================================
# FINAL 3'aTWAS ORTHOLOG COMPARISON
# =============================================================================

ensure_babelgene <- function() {
  if (requireNamespace("babelgene", quietly = TRUE)) {
    return(TRUE)
  }

  message("Installing CRAN package 'babelgene' for database-supported human-to-rat ortholog mapping...")
  suppressWarnings(
    try(
      utils::install.packages(
        "babelgene",
        repos = "https://cloud.r-project.org",
        quiet = TRUE
      ),
      silent = TRUE
    )
  )

  if (!requireNamespace("babelgene", quietly = TRUE)) {
    warning(
      "babelgene could not be installed. TWAS overlap will still run using direct case-insensitive human/rat symbol matches, but database-supported non-identical ortholog symbols cannot be added in this run."
    )
    return(FALSE)
  }

  TRUE
}

read_twas_study <- function(path) {
  twas <- utils::read.csv(
    path,
    skip = 1,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  assert_required_columns(
    twas,
    c("Disease", "PANEL", "Transcript ID", "Gene symbol", "3'aTWAS.Z", "3'aTWAS.P"),
    object_name = "3'aTWAS file"
  )

  twas %>%
    dplyr::transmute(
      Disease = trimws(as.character(Disease)),
      Panel = trimws(as.character(PANEL)),
      TWAS_Transcript = trimws(as.character(`Transcript ID`)),
      Human_TWAS_Gene = trimws(as.character(`Gene symbol`)),
      TWAS_Z = suppressWarnings(as.numeric(`3'aTWAS.Z`)),
      TWAS_P = suppressWarnings(as.numeric(`3'aTWAS.P`)),
      COLOC_PP4 = if ("COLOC.PP4" %in% names(twas)) suppressWarnings(as.numeric(COLOC.PP4)) else NA_real_
    ) %>%
    dplyr::filter(valid_gene_symbol(Human_TWAS_Gene))
}

build_twas_ortholog_map <- function(twas) {
  human_genes <- sort(unique(twas$Human_TWAS_Gene))

  # Direct symbol equivalence is retained for genes whose human symbol differs
  # from the rat WTTS symbol only by capitalization. This preserves obvious
  # one-to-one symbol matches and is combined with database-supported orthology.
  rat_symbols <- sort(unique(OrigID_Symbol$gene_symbol[valid_gene_symbol(OrigID_Symbol$gene_symbol)]))
  rat_lookup <- data.frame(
    gene_key = gene_key(rat_symbols),
    Rat_Ortholog = rat_symbols,
    stringsAsFactors = FALSE
  ) %>% dplyr::filter(!is.na(gene_key)) %>% dplyr::distinct(gene_key, .keep_all = TRUE)

  direct <- data.frame(
    Human_TWAS_Gene = human_genes,
    gene_key = gene_key(human_genes),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::inner_join(rat_lookup, by = "gene_key") %>%
    dplyr::transmute(
      Human_TWAS_Gene,
      Rat_Ortholog,
      Ortholog_support_n = NA_integer_,
      Ortholog_support = "case-insensitive symbol match",
      Mapping_source = "symbol"
    )

  babel <- data.frame()
  if (ensure_babelgene()) {
    orth <- tryCatch(
      babelgene::orthologs(
        genes = human_genes,
        species = TWAS_TARGET_SPECIES,
        human = TRUE,
        min_support = TWAS_ORTHOLOG_MIN_SUPPORT,
        top = FALSE
      ),
      error = function(e) {
        warning("babelgene ortholog mapping failed; continuing with direct symbol matches: ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(orth) && nrow(orth)) {
      orth <- as.data.frame(orth, stringsAsFactors = FALSE)
      assert_required_columns(
        orth,
        c("human_symbol", "symbol", "support_n"),
        object_name = "babelgene ortholog output"
      )

      babel <- data.frame(
        Human_TWAS_Gene = as.character(orth$human_symbol),
        Rat_Ortholog = as.character(orth$symbol),
        Ortholog_support_n = suppressWarnings(as.integer(orth$support_n)),
        Ortholog_support = if ("support" %in% names(orth)) as.character(orth$support) else NA_character_,
        Mapping_source = "babelgene",
        stringsAsFactors = FALSE
      ) %>%
        dplyr::filter(
          Human_TWAS_Gene %in% human_genes,
          valid_gene_symbol(Rat_Ortholog)
        )
    }
  }

  dplyr::bind_rows(babel, direct) %>%
    dplyr::mutate(gene_key = gene_key(Rat_Ortholog)) %>%
    dplyr::filter(!is.na(gene_key)) %>%
    dplyr::arrange(Human_TWAS_Gene, dplyr::desc(Ortholog_support_n), Mapping_source) %>%
    dplyr::distinct(Human_TWAS_Gene, Rat_Ortholog, .keep_all = TRUE)
}

build_twas_rat_metadata <- function(twas, mapping) {
  mapped <- twas %>%
    dplyr::left_join(mapping, by = "Human_TWAS_Gene") %>%
    dplyr::filter(!is.na(gene_key))

  mapped %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(
      Rat_Ortholog = dplyr::first(Rat_Ortholog[valid_gene_symbol(Rat_Ortholog)]),
      Human_TWAS_Genes = collapse_unique(Human_TWAS_Gene),
      TWAS_Diseases = collapse_unique(Disease),
      TWAS_n = dplyr::n(),
      TWAS_Panel_n = dplyr::n_distinct(Panel),
      TWAS_Transcript_n = dplyr::n_distinct(TWAS_Transcript),
      TWAS_APA = dplyr::n_distinct(TWAS_Transcript) >= 2L,
      TWAS_min_P = safe_min_numeric(TWAS_P),
      TWAS_max_abs_Z = safe_max_numeric(abs(TWAS_Z)),
      TWAS_max_COLOC_PP4 = safe_max_numeric(COLOC_PP4),
      Ortholog_support_n = safe_max_numeric(Ortholog_support_n),
      Ortholog_mapping_source = collapse_unique(Mapping_source),
      .groups = "drop"
    ) %>%
    dplyr::left_join(WTTS_gene_pas_summary, by = "gene_key")
}

collect_twas_analysis_results <- function() {
  views <- comparison_analysis_views()
  rows <- list()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- get_registered_result(comparison_name, track_key, dataset_key)
      if (is.null(df) || !nrow(df)) next

      pas <- if ("orig_id" %in% names(df)) as.character(df$orig_id) else as.character(df$feature_id)
      bad_pas <- is.na(pas) | !nzchar(trimws(pas))
      pas[bad_pas] <- as.character(df$feature_id[bad_pas])

      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_view_label(track_key, dataset_key),
        feature_id = as.character(df$feature_id),
        PAS = pas,
        WTTS_Gene = as.character(df$gene_symbol),
        gene_key = gene_key(df$gene_symbol),
        Shrunken_LFC = suppressWarnings(as.numeric(df$lfc_shrunk)),
        Std_p = suppressWarnings(as.numeric(df$pvalue)),
        Std_BH = suppressWarnings(as.numeric(df$padj)),
        Strong_p = suppressWarnings(as.numeric(df$resGA_pvalue)),
        Strong_BH = suppressWarnings(as.numeric(df$resGA_padj)),
        Weak_p = suppressWarnings(as.numeric(df$resLA_pvalue)),
        Weak_BH = suppressWarnings(as.numeric(df$resLA_padj)),
        EmpP = suppressWarnings(as.numeric(df$empirical_p)),
        HBFSS_score = suppressWarnings(as.numeric(df$HBFSS)),
        HCp = suppressWarnings(as.numeric(df$hc_p_threshold_dataset)),
        Htau = suppressWarnings(as.numeric(df$hbfss_threshold_dataset)),
        Std = !is.na(df$standard_flag) & df$standard_flag,
        Strong = !is.na(df$strong_cnh_flag) & df$strong_cnh_flag,
        Weak = !is.na(df$weak_significant_flag) & df$weak_significant_flag,
        HBFSS = !is.na(df$hbfss_flag) & df$hbfss_flag,
        Ovlp = !is.na(df$any_overlap) & df$any_overlap,
        stringsAsFactors = FALSE
      )
    }
  }

  if (!length(rows)) return(data.frame())
  dplyr::bind_rows(rows) %>% dplyr::filter(!is.na(gene_key))
}

build_twas_overlap_pas_table <- function(all_results, twas_rat_meta) {
  if (!nrow(all_results) || !nrow(twas_rat_meta)) return(data.frame())

  all_results %>%
    dplyr::filter(Std | Strong | Weak | HBFSS) %>%
    dplyr::inner_join(twas_rat_meta, by = "gene_key") %>%
    dplyr::mutate(
      Support = vapply(seq_len(dplyr::n()), function(i) {
        tags <- c(
          if (Std[i]) "Std" else NULL,
          if (Strong[i]) "Str" else NULL,
          if (Weak[i]) "Weak" else NULL,
          if (HBFSS[i]) "HBFSS" else NULL
        )
        paste(tags, collapse = "+")
      }, character(1)),
      Analysis = factor(Analysis, levels = analysis_view_levels)
    ) %>%
    dplyr::transmute(
      Comparison,
      Analysis = as.character(Analysis),
      Human_TWAS = Human_TWAS_Genes,
      Rat_Ortholog,
      TWAS_n,
      TWAS_Transcript_n,
      TWAS_APA,
      WTTS_PAS_n,
      WTTS_APA = APA_multi_PAS,
      WTTS_DE_PAS = PAS,
      Shrunken_LFC,
      Std, Strong, Weak, HBFSS, Ovlp,
      Support,
      Std_BH,
      Strong_BH,
      Weak_BH,
      EmpP,
      HBFSS_score
    ) %>%
    dplyr::arrange(
      Comparison,
      factor(Analysis, levels = analysis_view_levels),
      Rat_Ortholog,
      WTTS_DE_PAS
    )
}

build_twas_overlap_gene_table <- function(pas_table) {
  if (!nrow(pas_table)) return(data.frame())

  pas_table %>%
    dplyr::mutate(
      Std_flag = Std,
      Strong_flag = Strong,
      Weak_flag = Weak,
      HBFSS_flag = HBFSS,
      Ovlp_flag = Ovlp
    ) %>%
    dplyr::group_by(
      Comparison,
      Analysis,
      Human_TWAS,
      Rat_Ortholog,
      TWAS_n,
      TWAS_Transcript_n,
      TWAS_APA,
      WTTS_PAS_n,
      WTTS_APA
    ) %>%
    dplyr::summarise(
      Std = any(Std_flag, na.rm = TRUE),
      Strong = any(Strong_flag, na.rm = TRUE),
      Weak = any(Weak_flag, na.rm = TRUE),
      HBFSS = any(HBFSS_flag, na.rm = TRUE),
      Ovlp = any(Ovlp_flag, na.rm = TRUE),
      Std_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Std_flag]),
      Strong_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Strong_flag]),
      Weak_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Weak_flag]),
      HBFSS_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[HBFSS_flag]),
      WTTS_DE_PAS_n = dplyr::n_distinct(WTTS_DE_PAS),
      WTTS_DE_APA = dplyr::n_distinct(WTTS_DE_PAS) >= 2L,
      WTTS_DE_PAS_IDs = collapse_unique(WTTS_DE_PAS),
      Methods = paste(
        c(
          if (any(Std_flag, na.rm = TRUE)) "Std" else NULL,
          if (any(Strong_flag, na.rm = TRUE)) "Str" else NULL,
          if (any(Weak_flag, na.rm = TRUE)) "Weak" else NULL,
          if (any(HBFSS_flag, na.rm = TRUE)) "HBFSS" else NULL
        ),
        collapse = "+"
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      Comparison,
      factor(Analysis, levels = analysis_view_levels),
      Rat_Ortholog
    )
}

build_twas_overlap_summary <- function(gene_table) {
  if (!nrow(gene_table)) return(data.frame())

  gene_table %>%
    dplyr::group_by(Comparison, Analysis) %>%
    dplyr::summarise(
      Std = sum(Std, na.rm = TRUE),
      Strong = sum(Strong, na.rm = TRUE),
      Weak = sum(Weak, na.rm = TRUE),
      HBFSS = sum(HBFSS, na.rm = TRUE),
      Ovlp = sum(Ovlp, na.rm = TRUE),
      TWAS_APA = sum(TWAS_APA, na.rm = TRUE),
      WTTS_APA = sum(WTTS_APA, na.rm = TRUE),
      WTTS_DE_APA = sum(WTTS_DE_APA, na.rm = TRUE),
      .groups = "drop"
    )
}

plot_twas_gene_support <- function(gene_table, figure_dir) {
  if (!nrow(gene_table)) return(invisible(NULL))

  analysis_map <- view_short
  analysis_levels <- unname(analysis_map)

  method_rows <- list()
  for (method in c("Std", "Strong", "Weak", "HBFSS")) {
    keep <- !is.na(gene_table[[method]]) & gene_table[[method]]
    if (!any(keep)) next
    tmp <- gene_table[keep, , drop = FALSE]
    tmp$Method <- c(Std="Standard", Strong="Strong", Weak="Weak", HBFSS="HBFSS")[[method]]
    method_rows[[method]] <- tmp
  }
  if (!length(method_rows)) return(invisible(NULL))

  long <- dplyr::bind_rows(method_rows) %>%
    dplyr::mutate(
      Analysis = factor(unname(analysis_map[Analysis]), levels = analysis_levels),
      Method = factor(Method, levels = significance_method_levels),
      Gene_label = ifelse(
        toupper(Rat_Ortholog) == toupper(Human_TWAS),
        Rat_Ortholog,
        paste0(Rat_Ortholog, " [", Human_TWAS, "]")
      )
    )

  long$Gene_label <- factor(long$Gene_label, levels = rev(sort(unique(long$Gene_label))))

  p <- ggplot(long, aes(Analysis, Gene_label, color = Method, shape = Method)) +
    geom_point(aes(group = Method), position = position_dodge(width = 0.42), size = 2.7, alpha = 0.98, stroke = 0.85) +
    facet_wrap(~ Comparison, ncol = 2, scales = "free_y") +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(override.aes = list(size = 3.2, stroke = 0.95))
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method"
    ) +
    labs(
      title = "3'aTWAS ortholog genes identified in WTTS-Seq",
      x = NULL,
      y = "Rat ortholog [human TWAS]"
    ) +
    manuscript_theme() +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1),
      axis.text.y = element_text(size = 6.8),
      legend.position = "bottom",
      plot.margin = margin(10, 18, 10, 18)
    )

  max_genes <- max(table(long$Comparison))
  height <- min(24, max(8.0, 5.0 + 0.17 * max_genes))
  save_grob(p, file.path(figure_dir, "Figure_TWAS_Gene_Support.png"), width = 15.5, height = height)
  save_grob(p, file.path(figure_dir, "Figure_TWAS_Gene_Support.pdf"), width = 15.5, height = height)
  invisible(p)
}

plot_twas_view_counts <- function(summary_row, title) {
  if (!nrow(summary_row)) return(NULL)
  df <- data.frame(
    Method = factor(c("Standard", "Strong", "Weak", "HBFSS"), levels = significance_method_levels),
    n = c(summary_row$Std[1], summary_row$Strong[1], summary_row$Weak[1], summary_row$HBFSS[1]),
    stringsAsFactors = FALSE
  )

  ggplot(df, aes(Method, n, color = Method, shape = Method)) +
    geom_point(size = 3.2, stroke = 0.90) +
    geom_text(aes(label = n), vjust = -0.8, size = 3.0, show.legend = FALSE) +
    scale_color_manual(values = significance_method_colors, breaks = significance_method_levels,
                       labels = unname(significance_method_labels[significance_method_levels]), name = "Method") +
    scale_shape_manual(values = significance_method_shapes, breaks = significance_method_levels,
                       labels = unname(significance_method_labels[significance_method_levels]), name = "Method") +
    scale_x_discrete(labels = unname(significance_method_labels[significance_method_levels])) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.18))) +
    labs(
      title = compact_title(title, width = 42),
      subtitle = paste0("Ovlp=", summary_row$Ovlp[1],
                        "  TWAS-APA=", summary_row$TWAS_APA[1],
                        "  WTTS-DE-APA=", summary_row$WTTS_DE_APA[1]),
      x = NULL,
      y = "TWAS genes"
    ) +
    manuscript_theme() +
    theme(legend.position = "none", plot.margin = margin(10, 14, 10, 14))
}

export_twas_by_view <- function(pas_table, gene_table, summary_table) {
  views <- comparison_analysis_views()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      analysis_label <- analysis_view_label(track_key, dataset_key)
      paths <- analysis_view_paths(comparison_name, track_key, dataset_key)

      pas_sub <- if (nrow(pas_table)) {
        pas_table[
          pas_table$Comparison == comparison_name & pas_table$Analysis == analysis_label,
          ,
          drop = FALSE
        ]
      } else pas_table

      gene_sub <- if (nrow(gene_table)) {
        gene_table[
          gene_table$Comparison == comparison_name & gene_table$Analysis == analysis_label,
          ,
          drop = FALSE
        ]
      } else gene_table

      summary_sub <- summary_table[
        summary_table$Comparison == comparison_name & summary_table$Analysis == analysis_label,
        ,
        drop = FALSE
      ]

      save_csv(pas_sub, file.path(paths$tables, "Table_TWAS_PAS.csv"))
      save_csv(gene_sub, file.path(paths$tables, "Table_TWAS_Genes.csv"))

      if (isTRUE(EXPORT_INDIVIDUAL_VIEW_FIGURES)) {
        p <- plot_twas_view_counts(
          summary_sub,
          paste0(comparison_name, " | ", analysis_label, " | 3'aTWAS")
        )
        if (!is.null(p)) {
          save_grob(p, file.path(paths$figures, "TWAS_Overlap.png"), width = 7.2, height = 5.4)
          save_grob(p, file.path(paths$figures, "TWAS_Overlap.pdf"), width = 7.2, height = 5.4)
        }
      }
    }
  }

  invisible(TRUE)
}

save_twas_comparison_panels <- function(summary_table) {
  for (comparison_name in as.character(comparison_table$comparison_name)) {
    sub <- summary_table[summary_table$Comparison == comparison_name, , drop = FALSE]
    if (!nrow(sub)) next

    views <- analysis_view_levels
    plots <- lapply(views, function(v) {
      one <- sub[sub$Analysis == v, , drop = FALSE]
      if (!nrow(one)) return(NULL)
      short <- view_short[[v]]
      plot_twas_view_counts(one, short)
    })
    plots <- Filter(Negate(is.null), plots)
    if (!length(plots)) next

    panel <- assemble_one_legend_panel(
      lapply(plots, function(p) p + theme(legend.position = "bottom")),
      panel_title = paste0(comparison_name, " | 3'aTWAS overlap across ", length(plots), " views"),
      ncol = panel_ncol(length(plots))
    )
    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
    base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_TWAS_AllViews"))
    tw <- 4.0 * panel_ncol(length(plots)); th <- 1.0 + 5.0 * panel_nrow(length(plots))
    save_grob(panel, paste0(base, ".png"), width = tw, height = th)
    save_grob(panel, paste0(base, ".pdf"), width = tw, height = th)
  }
  invisible(TRUE)
}

run_twas_overlap_analysis <- function() {
  twas_file <- resolve_existing_file(twas_file_candidates, "3'aTWAS file")
  input_files_used[["3aTWAS"]] <<- twas_file
  message("Running final 3'aTWAS ortholog overlap: ", twas_file)

  twas <- read_twas_study(twas_file)
  mapping <- build_twas_ortholog_map(twas)
  rat_meta <- build_twas_rat_metadata(twas, mapping)
  all_results <- collect_twas_analysis_results()

  pas_table <- build_twas_overlap_pas_table(all_results, rat_meta)
  gene_table <- build_twas_overlap_gene_table(pas_table)
  summary_table <- build_twas_overlap_summary(gene_table)

  twas_dir <- file.path(output_dir, "TWAS")
  twas_fig_dir <- file.path(twas_dir, "figures")
  twas_tab_dir <- file.path(twas_dir, "tables")
  dir.create(twas_fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(twas_tab_dir, recursive = TRUE, showWarnings = FALSE)

  save_csv(pas_table, file.path(twas_tab_dir, "Table_TWAS_Overlap_PAS.csv"))
  save_csv(gene_table, file.path(twas_tab_dir, "Table_TWAS_Overlap_Genes.csv"))
  save_csv(summary_table, file.path(twas_tab_dir, "Table_TWAS_Method_Counts.csv"))

  plot_twas_gene_support(gene_table, twas_fig_dir)
  export_twas_by_view(pas_table, gene_table, summary_table)
  save_twas_comparison_panels(summary_table)

  invisible(list(mapping = mapping, pas = pas_table, genes = gene_table, summary = summary_table))
}

# =============================================================================
# ADDITIONAL ANALYSES: VALIDATION, APA, 3'aTWAS ENRICHMENT, TIME COURSE
# =============================================================================
# These stages run after the main analysis and the 3'aTWAS overlap. None of
# them changes any call, count, table or figure produced above. Every stage
# uses the pipeline's own rules (the ranking matrix, the selected k method and shape,
# power dispersion trend, Standard = BH < 0.10 and |shrunken LFC| >= 1).
#   Validation 1  Simulation: counts drawn from one comparison's fitted values
#                 with known true changes; empirical FDR and power of the
#                 Standard call, Original vs EVS.             Figure V1
#   Validation 2  Real-data null: GSE151173 mouse liver, wild type, 3 vs 3
#                 splits within one time point (every call is false). Table V2
#   Validation 3  Leave one animal out per group: k, Leading Edge overlap and
#                 Standard calls reproduced.                      Table V3
#   APA           Relative PAS usage (edgeR diffSpliceDGE, gene-level Simes)
#                 and the proximal/distal pair shift (RED).       Figure A1
#   Enrichment    3'aTWAS genes among genes with differential APA or with a
#                 Standard abundance call (Firth logistic).        Figure T1
#   Time course   One model of all 40 animals:
#                 ~ time + condition + time:condition.             Figure C1
# Settings (environment variables):
#   SEQUENCE_EXTRA=0              skip this whole section
#   SEQUENCE_VALIDATION=0         skip the three validation stages only
#   SEQUENCE_SIM_REPS=10          simulated data sets per scenario
#   SEQUENCE_SIM_BASE=RT4_ZT10    comparison whose fitted values seed the simulation
#   SEQUENCE_NULL_SPLITS=60       GSE151173 null splits (60 = all: 10 per time point)
#   SEQUENCE_STABILITY_SUBSETS=25 leave-one-out subsets per comparison (25 = all)
#   SEQUENCE_EXTERNAL_LIVER       path of GSE151173_PAS_RAW_Table.txt.gz (default: data/)
# =============================================================================

extra_int <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(v) || v < 0L) default else v
}
EXTRA_ON <- !identical(Sys.getenv("SEQUENCE_EXTRA", "1"), "0")
VALIDATION_ON <- identical(Sys.getenv("SEQUENCE_VALIDATION", "0"), "1")   # off unless SEQUENCE_VALIDATION=1
SIM_REPS <- extra_int("SEQUENCE_SIM_REPS", 10L)
SIM_BASE <- Sys.getenv("SEQUENCE_SIM_BASE", "RT4_ZT10")
NULL_SPLITS <- extra_int("SEQUENCE_NULL_SPLITS", 60L)
STAB_N <- extra_int("SEQUENCE_STABILITY_SUBSETS", 25L)
EXTRA_SEED <- 20261204L
APA_MIN_MEAN <- 5
APA_FDR <- 0.10
extra_status <- character()
extra_note <- function(...) {
  m <- paste0(...)
  extra_status <<- c(extra_status, m)
  message("[extra] ", m)
}
extra_dir <- file.path(paper_fig_dir, "Additional")
extra_results <- list()

# ---- shared figure look ------------------------------------------------------
EF_INK <- "#1F2933"; EF_MUTED <- "#6B7785"; EF_GRID <- "#E6EAEE"; EF_AX <- "#9AA5B1"
EF_ORIG <- "#8A939C"; EF_EVS <- "#2E6BBF"; EF_DIST <- "#C2571A"; EF_PROX <- "#2E6BBF"; EF_NS <- "#C9CED3"
EF_METHOD_COL <- c("Original (no EVS)" = EF_ORIG, "EVS" = EF_EVS)
EF_COND_COL <- c(Control = "#8A939C", Recovery = "#C2571A")
EF_TIME <- c(RT0_ZT6 = "0 h", RT2_ZT8 = "2 h", RT4_ZT10 = "4 h", RT8_ZT14 = "8 h")

theme_evs_extra <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = EF_INK),
      plot.title = ggplot2::element_text(face = "bold", size = base + 2, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(colour = EF_MUTED, size = base - 0.5, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = EF_MUTED, size = base - 2.5, hjust = 0),
      plot.title.position = "plot", plot.caption.position = "plot",
      panel.grid.major = ggplot2::element_line(colour = EF_GRID, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = EF_AX, linewidth = 0.4),
      axis.ticks = ggplot2::element_line(colour = EF_AX, linewidth = 0.4),
      axis.text = ggplot2::element_text(colour = EF_MUTED), axis.title = ggplot2::element_text(colour = EF_INK),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = base),
      legend.position = "top", legend.justification = "left", legend.title = ggplot2::element_blank(),
      legend.key.height = grid::unit(10, "pt"),
      plot.margin = ggplot2::margin(10, 14, 8, 10))
}
ef_tag <- function(p, tag) p + ggplot2::labs(tag = tag) + ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 15))
ef_combine <- function(plots, ncol, widths = NULL, title) {
  top <- grid::textGrob(title, x = grid::unit(10, "pt"), y = grid::unit(1, "npc") - grid::unit(6, "pt"), hjust = 0, vjust = 1,
                        gp = grid::gpar(fontsize = 15, fontface = "bold", col = EF_INK))
  body <- do.call(gridExtra::arrangeGrob, c(lapply(plots, ggplot2::ggplotGrob), list(ncol = ncol, widths = widths)))
  gridExtra::arrangeGrob(top, body, ncol = 1, heights = grid::unit.c(grid::unit(30, "pt"), grid::unit(1, "null")))
}
ef_save <- function(g, name, w, h) {
  dir.create(extra_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(extra_dir, paste0(name, ".png")), g, width = w, height = h, dpi = figure_dpi, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(file.path(extra_dir, paste0(name, ".pdf")), g, width = w, height = h, bg = "white", limitsize = FALSE)
  message("Wrote ", name)
}
ensure_cran_package <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) return(TRUE)
  suppressWarnings(try(utils::install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE), silent = TRUE))
  requireNamespace(pkg, quietly = TRUE)
}

# =============================================================================
# VALIDATION
# =============================================================================
# One complete re-analysis of a count matrix with the pipeline's own rules: the
# ranking, k by the selected method (fresh for this matrix; nothing is reused
# from the observed data), EVS split by the selected shape, then the Original,
# Leading Edge and Remainder DESeq2 analyses (power trend, shrinkage, BH).
validation_reanalysis <- function(y, coldata, label, annot_df) {
  y <- coerce_raw_count_matrix_for_deseq2(y, context = label)
  y <- y[rowSums(y) > 0, , drop = FALSE]
  evs <- build_eigenvector_split(y, coldata, "vst_evs", record = FALSE)
  keep <- c("feature_id", "baseMean", "log2FoldChange", "lfc_shrunk", "pvalue", "padj", "standard_flag", "empirical_p", "HBFSS",
            "hbfss_threshold_dataset", "hbfss_flag", "strong_cnh_flag", "weak_significant_flag", "hbfss_unresolved_flag",
            "hbfss_borderline_lfc_flag", "hbfss_borderline_sig_flag", "apeglm_mode_unstable", "standard_flag_mode_only",
            "hbfss_flag_mode_only")
  o <- run_core_analysis(evs$raw_dataset, coldata, paste(label, "Original"), annot_df, write_full = FALSE)
  # Priors as in the primary analysis: each part its own unless SEQUENCE_SHARED_PRIOR = 1.
  sc <- if (SHARED_PRIOR && is.finite(o$ape_prior_scale)) o$ape_prior_scale else NULL
  keep_in <- function(d) d[, intersect(keep, names(d)), drop = FALSE]
  fit <- function(m, nm) keep_in(run_core_analysis(m, coldata, paste(label, nm), annot_df, write_full = FALSE, ape_prior_scale = sc,
                                           ash_g = if (SHARED_PRIOR) o$ash_g else NULL, filter_keep = o$filter_keep)$results)
  list(k = evs$fit_trt$top_n_used, le_ids = evs$leading_edge_ids, n_pas = nrow(y), dds0 = o$dds,
       Original = keep_in(o$results),
       EVS = rbind(fit(evs$leading_edge_dataset, "Lead"), fit(evs$remainder_dataset, "Rem")))
}

# Empirical-Bernstein 95% interval for the mean of a [0, 1] variable
# (Maurer & Pontil 2009); non-zero width even when every value is zero.
eb_interval <- function(x, level = 0.95) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 2L) return(c(NA_real_, NA_real_))
  l <- log(4 / (1 - level)); m <- mean(x); v <- stats::var(x)
  h <- sqrt(2 * v * l / n) + 7 * l / (3 * (n - 1))
  c(max(0, m - h), min(1, m + h))
}

# ---- Validation 1: simulation ------------------------------------------------
SIM_SCENARIOS <- c(null_homogeneous = "No true changes", effects_homogeneous = "One dispersion population",
                   effects_two_populations = "Two dispersion populations", effects_continuous = "Continuous heterogeneity",
                   effects_pc1_unrelated = "PC1 unrelated to dispersion")
SIM_EFFECTS <- c(weak = 0.5, moderate = 1, strong = 2)
SIM_EFFECT_FRACTION <- 0.02    # of PASs per effect size (6% of PASs change in the effect scenarios)
SIM_GENE_SD <- 0.10            # animal-level effect shared by the PASs of one gene
SIM_CONT_SD <- 0.8             # continuous heterogeneity: SD of a PAS-level shift of log dispersion
SIM_FACTOR_SD <- 0.60          # latent factor that dominates PC1 (pc1_unrelated)
SIM_FACTOR_FRACTION <- 0.10

simulation_base <- function() {
  reg <- paper_registry[[registry_key(SIM_BASE, "vst_evs")]]
  if (is.null(reg) || is.null(reg$analysis_results)) stop("simulation base comparison not found: ", SIM_BASE)
  ar <- reg$analysis_results
  d0 <- ar$raw_dataset$dds
  mc <- S4Vectors::mcols(d0)
  ids <- rownames(d0)[is.finite(mc$baseMean) & mc$baseMean > 0]
  tr <- function(d) {
    f <- DESeq2::dispersionFunction(d); v <- S4Vectors::metadata(d)$evs_prior_var; if (is.null(v)) v <- attr(f, "dispPriorVar")
    list(f = f, tau2 = if (is.null(v) || !is.finite(v) || v <= 0) 0.25 else v)
  }
  sym <- OrigID_Symbol$gene_symbol[match(ids, OrigID_Symbol$feature_id)]
  list(ids = ids, mean = stats::setNames(mc$baseMean[match(ids, rownames(d0))], ids),
       unit = stats::setNames(ifelse(valid_gene_symbol(sym), sym, ids), ids),
       in_le = stats::setNames(ids %in% reg$evs$leading_edge_ids, ids),
       sf = DESeq2::sizeFactors(d0), coldata = reg$coldata,
       one = tr(d0), le = tr(ar$leading_edge_dataset$dds), rem = tr(ar$remainder_dataset$dds))
}

simulate_counts <- function(base, scenario, seed) {
  set.seed(seed)
  ids <- base$ids; n <- length(ids); mu <- base$mean[ids]; unit <- base$unit[ids]
  sf <- base$sf; smp <- names(sf); coldata <- base$coldata[smp, , drop = FALSE]
  draw <- function(tr, m) log(pmax(tr$f(m), 1e-8)) + stats::rnorm(length(m), 0, sqrt(tr$tau2))
  la <- if (scenario %in% c("effects_two_populations", "effects_pc1_unrelated")) {
    le <- if (scenario == "effects_two_populations") base$in_le[ids] else sample(base$in_le[ids])
    ifelse(le, draw(base$le, mu), draw(base$rem, mu))
  } else if (scenario == "effects_continuous") {
    draw(base$one, mu) + SIM_CONT_SD * stats::rnorm(n)
  } else draw(base$one, mu)
  alpha <- pmin(pmax(exp(la), 1e-8), 1e3)
  beta <- rep(0, n); cls <- rep("null", n)
  if (grepl("^effects", scenario)) {
    m <- round(n * SIM_EFFECT_FRACTION); idx <- sample.int(n, 3L * m)
    for (j in seq_along(SIM_EFFECTS)) {
      w <- idx[((j - 1L) * m + 1L):(j * m)]
      beta[w] <- SIM_EFFECTS[[j]] * sample(c(-1, 1), m, replace = TRUE); cls[w] <- names(SIM_EFFECTS)[j]
    }
  }
  gu <- unique(unit)
  G <- matrix(stats::rnorm(length(gu) * length(smp), 0, SIM_GENE_SD), length(gu))[match(unit, gu), , drop = FALSE]
  if (scenario == "effects_pc1_unrelated") {
    load <- ifelse(stats::runif(n) < SIM_FACTOR_FRACTION, stats::rnorm(n, 0, SIM_FACTOR_SD), 0)
    G <- G + outer(load, stats::rnorm(length(smp)))
  }
  trt <- as.character(coldata[smp, "condition"]) == "trt"
  M <- outer(mu, sf[smp]) * exp(G) * 2^outer(beta, as.numeric(trt))
  y <- matrix(stats::rnbinom(length(M), mu = as.vector(M), size = rep(1 / alpha, times = ncol(M))),
              nrow = n, dimnames = list(ids, smp))
  list(y = y, coldata = coldata, beta = stats::setNames(beta, ids), class = stats::setNames(cls, ids))
}

simulation_metrics <- function(f, sim) {
  b <- sim$beta[f$feature_id]; cl <- sim$class[f$feature_id]; nz <- b != 0
  one <- function(call) {
    call <- call %in% TRUE
    c(Discoveries = sum(call), FDP = if (sum(call)) sum(call & !nz) / sum(call) else 0,
      Any_false = as.numeric(sum(call & !nz) > 0), TPR = if (sum(nz)) sum(call & nz) / sum(nz) else NA_real_,
      TPR_weak = if (any(cl == "weak")) mean(call[cl == "weak"]) else NA_real_,
      TPR_moderate = if (any(cl == "moderate")) mean(call[cl == "moderate"]) else NA_real_,
      TPR_strong = if (any(cl == "strong")) mean(call[cl == "strong"]) else NA_real_)
  }
  s <- one(f$standard_flag); bh <- one(!is.na(f$padj) & f$padj < BH_FDR_STANDARD)
  names(bh) <- paste0(names(bh), "_BH")
  # HBFSS, and Standard / HBFSS with the mode kept at unstable-mode PASs, to
  # measure the effect of the posterior-mean rule on error and power.
  extra <- function(col, sfx) if (col %in% names(f)) { v <- one(f[[col]]); names(v) <- paste0(names(v), sfx); v } else NULL
  as.data.frame(as.list(c(PAS = nrow(f), True_changes = sum(nz), s, bh,
                          extra("hbfss_flag", "_HBFSS"), extra("standard_flag_mode_only", "_Std_mode_only"),
                          extra("hbfss_flag_mode_only", "_HBFSS_mode_only"))))
}

run_simulation_validation <- function() {
  base <- simulation_base(); rows <- list()
  for (si in seq_along(SIM_SCENARIOS)) for (r in seq_len(SIM_REPS)) {
    scn <- names(SIM_SCENARIOS)[si]
    sim <- simulate_counts(base, scn, EXTRA_SEED + 1000L * si + r)
    res <- tryCatch(validation_reanalysis(sim$y, sim$coldata, sprintf("Simulation %s %d", scn, r),
                                          data.frame(feature_id = rownames(sim$y), gene_symbol = NA_character_)),
                    error = function(e) { extra_note("Simulation ", scn, " ", r, " failed: ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    for (m in c("Original", "EVS")) rows[[length(rows) + 1L]] <- cbind(
      data.frame(Scenario = unname(SIM_SCENARIOS[scn]), Replicate = r,
                 Method = if (m == "Original") "Original (no EVS)" else "EVS", k = res$k),
      simulation_metrics(res[[m]], sim))
    message(sprintf("[validation] simulation %s %d/%d done", scn, r, SIM_REPS))
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no simulated data set could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_Validation_Simulation_Replicates.csv"))
  mn <- function(z, col) if (col %in% names(z)) mean(z[[col]], na.rm = TRUE) else NA_real_
  s <- do.call(rbind, lapply(split(d, list(d$Scenario, d$Method), drop = TRUE), function(z) {
    ci <- eb_interval(z$FDP); se <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_ }
    tpr <- mean(z$TPR, na.rm = TRUE)
    data.frame(Scenario = z$Scenario[1], Method = z$Method[1], Replicates = nrow(z), k_median = stats::median(z$k),
               Discoveries_mean = mean(z$Discoveries), FDR = mean(z$FDP), FDR_lo95 = ci[1], FDR_hi95 = ci[2],
               Prob_any_false = mean(z$Any_false),
               Power = if (is.finite(tpr)) tpr else NA_real_,
               Power_lo95 = if (is.finite(tpr)) tpr - 1.96 * se(z$TPR) else NA_real_,
               Power_hi95 = if (is.finite(tpr)) tpr + 1.96 * se(z$TPR) else NA_real_,
               Power_weak = mean(z$TPR_weak, na.rm = TRUE), Power_moderate = mean(z$TPR_moderate, na.rm = TRUE),
               Power_strong = mean(z$TPR_strong, na.rm = TRUE),
               FDR_BH_only = mean(z$FDP_BH), Power_BH_only = mean(z$TPR_BH, na.rm = TRUE),
               FDR_Standard_mode_only = mn(z, "FDP_Std_mode_only"), Power_Standard_mode_only = mn(z, "TPR_Std_mode_only"),
               FDR_HBFSS = mn(z, "FDP_HBFSS"), Power_HBFSS = mn(z, "TPR_HBFSS"),
               FDR_HBFSS_mode_only = mn(z, "FDP_HBFSS_mode_only"), Power_HBFSS_mode_only = mn(z, "TPR_HBFSS_mode_only"))
  }))
  s$Scenario <- factor(s$Scenario, levels = unname(SIM_SCENARIOS)); s <- s[order(s$Scenario, s$Method), ]
  s$Scenario <- as.character(s$Scenario)
  save_csv(s, file.path(summary_table_dir, "Table_Validation_Simulation_Summary.csv"))
  extra_results$simulation <<- s
  invisible(s)
}

plot_simulation_figure <- function(s) {
  long <- rbind(data.frame(Scenario = s$Scenario, Method = s$Method, Metric = "Share of calls that were false", Value = s$FDR),
                data.frame(Scenario = s$Scenario, Method = s$Method, Metric = "Share of true changes found", Value = s$Power))
  long <- long[is.finite(long$Value), , drop = FALSE]
  long$Metric <- factor(long$Metric, levels = c("Share of calls that were false", "Share of true changes found"))
  long$Scenario <- factor(long$Scenario, levels = rev(unname(SIM_SCENARIOS)))
  long$Method <- factor(long$Method, levels = names(EF_METHOD_COL))
  hi <- stats::ave(long$Value, long$Scenario, long$Metric, FUN = max)
  long$hj <- ifelse(long$Value >= hi & stats::ave(long$Value, long$Scenario, long$Metric, FUN = length) > 1, -0.45, 1.45)
  ref <- data.frame(Metric = factor("Share of calls that were false", levels = levels(long$Metric)), x = BH_FDR_STANDARD)
  p <- ggplot2::ggplot(long, ggplot2::aes(Value, Scenario)) +
    ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = x), linetype = "dashed", colour = EF_INK, linewidth = 0.5) +
    ggplot2::geom_line(ggplot2::aes(group = Scenario), colour = EF_NS, linewidth = 1.6) +
    ggplot2::geom_point(ggplot2::aes(colour = Method), size = 3.6) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(Value, 1), colour = Method, hjust = hj), size = 3.1, show.legend = FALSE) +
    ggplot2::facet_wrap(~ Metric, scales = "free_x") +
    ggplot2::scale_colour_manual(values = EF_METHOD_COL) +
    ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1), expand = ggplot2::expansion(mult = 0.25)) +
    ggplot2::labs(title = "False calls and true changes found by the Standard call",
                  subtitle = sprintf("Counts simulated from the %s fitted means, size factors and dispersion trends; %d data sets per scenario; k: %s, %s. Dashed line: BH %d%% target.",
                                     EF_TIME[SIM_BASE], max(s$Replicates), EVS_K_METHOD, EVS_SHAPE, round(100 * BH_FDR_STANDARD)),
                  x = NULL, y = NULL) +
    theme_evs_extra() + ggplot2::theme(panel.spacing = grid::unit(18, "pt"))
  ef_save(ef_combine(list(p), 1, title = "Figure V1 | Simulation: does EVS control false calls?"), "Figure_V1_Simulation", 12, 5)
}

# ---- Validation 2: real-data null splits (GSE151173) ---------------------------
external_path <- function(env, name) {
  cand <- c(Sys.getenv(env, ""), file.path(repo_root, "data", name), file.path(repo_root, name))
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (length(cand)) { input_files_used[[name]] <<- cand[1]; cand[1] } else NA_character_
}
external_liver_path <- function() external_path("SEQUENCE_EXTERNAL_LIVER", "GSE151173_PAS_RAW_Table.txt.gz")

read_external_counts <- function(path, sample_pattern) {
  con <- gzfile(path); hdr <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]; close(con)
  if (!nzchar(hdr[1])) hdr[1] <- "ID"                     # unnamed identifier column
  d <- utils::read.delim(path, header = FALSE, skip = 1L, quote = "", comment.char = "",
                         check.names = FALSE, stringsAsFactors = FALSE)
  d <- d[, !vapply(d, function(v) all(is.na(v) | v == ""), logical(1)), drop = FALSE]   # trailing tabs
  if (ncol(d) != length(hdr)) stop("header and body widths differ in ", basename(path))
  names(d) <- hdr
  id <- as.character(d[[1]]); smp <- grep(sample_pattern, names(d), value = TRUE)
  x <- as.matrix(d[, smp, drop = FALSE]); storage.mode(x) <- "numeric"
  keep <- !is.na(id) & nzchar(id); x <- x[keep, , drop = FALSE]; id <- id[keep]
  if (anyDuplicated(id)) stop("duplicate PAS identifiers in ", basename(path))
  if (anyNA(x) || any(x < 0) || any(x != round(x))) stop("external counts are not non-negative integers")
  rownames(x) <- id
  x
}

run_null_split_validation <- function() {
  p <- external_liver_path()
  if (is.na(p)) stop("GSE151173_PAS_RAW_Table.txt.gz not found (put it in data/ or set SEQUENCE_EXTERNAL_LIVER)")
  x <- read_external_counts(p, "^WT[0-9]+ZT[0-9]+$")
  zt <- sub("^WT[0-9]+", "", colnames(x))
  if (length(unique(zt)) != 6L || any(table(zt) != 6L)) stop("expected six wild-type animals at each of six time points")
  splits <- do.call(c, lapply(sort(unique(zt)), function(t) {
    s <- colnames(x)[zt == t]
    lapply(Filter(function(g) s[1] %in% g, utils::combn(s, 3L, simplify = FALSE)), function(g) list(t = t, s = s, g = g))
  }))
  set.seed(EXTRA_SEED + 2L)
  use <- if (NULL_SPLITS >= length(splits)) seq_along(splits) else sort(sample.int(length(splits), NULL_SPLITS))
  rows <- list()
  cnt <- function(f, col) if (col %in% names(f)) sum(f[[col]] %in% TRUE) else NA_integer_
  for (j in use) {
    sp <- splits[[j]]
    cd <- data.frame(condition = factor(ifelse(sp$s %in% sp$g, "trt", "untrt"), levels = c("untrt", "trt")), row.names = sp$s)
    r <- tryCatch(validation_reanalysis(x[, sp$s], cd, sprintf("GSE151173 null %s %d", sp$t, j),
                                        data.frame(feature_id = rownames(x), gene_symbol = NA_character_)),
                  error = function(e) { extra_note("Null split ", j, " failed: ", conditionMessage(e)); NULL })
    if (is.null(r)) next
    cf <- tryCatch(comparator_fits(x[, sp$s], cd), error = function(e) { extra_note("Null split ", j, " comparators failed: ", conditionMessage(e)); list() })
    fl <- c(list("Original (no EVS)" = r$Original, "EVS" = r$EVS), cf)
    for (m in names(fl)) {
      f <- fl[[m]]; pv <- f$pvalue[is.finite(f$pvalue)]
      rows[[length(rows) + 1L]] <- data.frame(Time = sp$t, Split = j, Group1 = paste(sp$g, collapse = ","),
        Method = m, k = if (m %in% c("Original (no EVS)", "EVS")) r$k else NA_integer_, PAS_tested = nrow(f),
        Standard_calls = sum(f$standard_flag %in% TRUE), BH_calls = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD),
        HBFSS_calls = cnt(f, "hbfss_flag"), Standard_calls_mode_only = cnt(f, "standard_flag_mode_only"),
        HBFSS_calls_mode_only = cnt(f, "hbfss_flag_mode_only"),
        Share_p_below_0.05 = mean(pv < 0.05))
    }
    message(sprintf("[validation] null split %d done", j))
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no null split could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_V2_RealData_Null_Splits_All.csv"))
  s <- do.call(rbind, lapply(split(d, list(d$Time, d$Method), drop = TRUE), function(z)
    data.frame(Time = z$Time[1], Method = z$Method[1], Splits = nrow(z), Median_Standard_calls = stats::median(z$Standard_calls),
               Max_Standard_calls = max(z$Standard_calls), Splits_with_zero_Standard = mean(z$Standard_calls == 0),
               Median_BH_calls = stats::median(z$BH_calls),
               Median_HBFSS_calls = stats::median(z$HBFSS_calls), Max_HBFSS_calls = suppressWarnings(max(z$HBFSS_calls)),
               Median_Standard_calls_mode_only = stats::median(z$Standard_calls_mode_only),
               Median_HBFSS_calls_mode_only = stats::median(z$HBFSS_calls_mode_only),
               Max_HBFSS_calls_mode_only = suppressWarnings(max(z$HBFSS_calls_mode_only)),
               Mean_share_p_below_0.05 = mean(z$Share_p_below_0.05))))
  tot <- do.call(rbind, lapply(split(d, d$Method), function(z)
    data.frame(Time = "All", Method = z$Method[1], Splits = nrow(z), Median_Standard_calls = stats::median(z$Standard_calls),
               Max_Standard_calls = max(z$Standard_calls), Splits_with_zero_Standard = mean(z$Standard_calls == 0),
               Median_BH_calls = stats::median(z$BH_calls),
               Median_HBFSS_calls = stats::median(z$HBFSS_calls), Max_HBFSS_calls = suppressWarnings(max(z$HBFSS_calls)),
               Median_Standard_calls_mode_only = stats::median(z$Standard_calls_mode_only),
               Median_HBFSS_calls_mode_only = stats::median(z$HBFSS_calls_mode_only),
               Max_HBFSS_calls_mode_only = suppressWarnings(max(z$HBFSS_calls_mode_only)),
               Mean_share_p_below_0.05 = mean(z$Share_p_below_0.05))))
  s <- rbind(s[order(s$Time, s$Method), ], tot)
  save_csv(s, file.path(summary_table_dir, "Table_V2_RealData_Null_Splits.csv"))
  invisible(s)
}

# ---- Validation 3: leave one animal out per group -----------------------------
run_stability_validation <- function() {
  rows <- list()
  for (i in seq_len(nrow(comparison_table))) {
    cmp <- comparison_table$comparison_name[i]
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    raw <- comparison_inputs[[cmp]]$count_matrix; cd <- reg$coldata[colnames(raw), , drop = FALSE]
    trt <- colnames(raw)[cd$condition == "trt"]; ctl <- colnames(raw)[cd$condition == "untrt"]
    pairs <- expand.grid(a = trt, b = ctl, stringsAsFactors = FALSE)
    set.seed(EXTRA_SEED + 3L + i)
    use <- if (STAB_N >= nrow(pairs)) seq_len(nrow(pairs)) else sort(sample.int(nrow(pairs), STAB_N))
    ar <- reg$analysis_results
    full_le <- reg$evs$leading_edge_ids
    full_std <- c(ar$leading_edge_dataset$results$feature_id[ar$leading_edge_dataset$results$standard_flag %in% TRUE],
                  ar$remainder_dataset$results$feature_id[ar$remainder_dataset$results$standard_flag %in% TRUE])
    for (j in use) {
      s <- setdiff(colnames(raw), c(pairs$a[j], pairs$b[j]))
      r <- tryCatch(validation_reanalysis(raw[, s], cd[s, , drop = FALSE], sprintf("%s leave-out %d", cmp, j), OrigID_Symbol),
                    error = function(e) { extra_note(cmp, " leave-out ", j, " failed: ", conditionMessage(e)); NULL })
      if (is.null(r)) next
      std <- r$EVS$feature_id[r$EVS$standard_flag %in% TRUE]
      rows[[length(rows) + 1L]] <- data.frame(Comparison = cmp, Left_out = paste(pairs$a[j], pairs$b[j], sep = ","),
        k = r$k, k_full = reg$evs$fit_trt$top_n_used, Leading_Edge = length(r$le_ids), Leading_Edge_full = length(full_le),
        LE_Jaccard = length(intersect(r$le_ids, full_le)) / length(union(r$le_ids, full_le)),
        Standard = length(std), Standard_full = length(full_std),
        Standard_reproduced = if (length(full_std)) length(intersect(std, full_std)) / length(full_std) else NA_real_)
      message(sprintf("[validation] %s leave-out %d done", cmp, j))
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no leave-one-out subset could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_V3_k_Stability_All.csv"))
  q <- function(x, p) as.numeric(stats::quantile(x, p, na.rm = TRUE))
  s <- do.call(rbind, lapply(split(d, d$Comparison), function(z)
    data.frame(Comparison = z$Comparison[1], Subsets = nrow(z), k_full = z$k_full[1], k_median = stats::median(z$k),
               k_min = min(z$k), k_max = max(z$k), LE_Jaccard_median = stats::median(z$LE_Jaccard),
               LE_Jaccard_q025 = q(z$LE_Jaccard, 0.025), LE_Jaccard_q975 = q(z$LE_Jaccard, 0.975),
               Standard_full = z$Standard_full[1], Standard_reproduced_median = stats::median(z$Standard_reproduced, na.rm = TRUE),
               Standard_reproduced_q025 = q(z$Standard_reproduced, 0.025), Standard_reproduced_q975 = q(z$Standard_reproduced, 0.975))))
  save_csv(s, file.path(summary_table_dir, "Table_V3_k_Stability.csv"))
  invisible(s)
}

# =============================================================================
# ALTERNATIVE POLYADENYLATION
# =============================================================================
# Gene unit = gene symbol + chromosome + strand; PASs are ordered along the
# direction of transcription by peak position (proximal = most 5').
#  (i) usage change: edgeR quasi-likelihood GLM (robust) with offsets from the
#      Original DESeq2 size factors of the comparison; diffSpliceDGE tests each
#      PAS against the gene's other PASs; gene-level Simes p-values, BH.
# (ii) direction: the two most used PASs (mean normalized count >= 5 each)
#      form a proximal/distal pair; RED = treatment log2FC of the distal minus
#      that of the proximal PAS, tested by the gene-level diffSpliceDGE test of
#      the pair, BH across genes. RED > 0: distal shift (longer 3' end);
#      RED < 0: proximal shift (shorter 3' end).
pas_annotation <- function() {
  need <- c("Chromosome", "Strand", "Peak")
  if (!all(need %in% names(WTTS_Seq))) stop("the count file lacks PAS coordinates (Chromosome, Strand, Peak)")
  d <- data.frame(feature_id = WTTS_Seq$feature_id, gene = trimws(as.character(WTTS_Seq$Symbol)),
                  chr = as.character(WTTS_Seq$Chromosome), strand = as.character(WTTS_Seq$Strand),
                  pos = suppressWarnings(as.numeric(gsub(",", "", as.character(WTTS_Seq$Peak)))), stringsAsFactors = FALSE)
  d <- d[valid_gene_symbol(d$gene) & d$strand %in% c("+", "-") & is.finite(d$pos), , drop = FALSE]
  d$gene_unit <- paste(d$gene, d$chr, d$strand, sep = "|")
  d$tx_pos <- ifelse(d$strand == "+", d$pos, -d$pos)     # increases 5' -> 3'
  d
}

apa_fit <- function(counts, genes, sf, coldata) {
  X <- stats::model.matrix(make_design_formula(coldata), coldata[colnames(counts), , drop = FALSE])
  yy <- edgeR::DGEList(counts = counts, genes = genes)
  yy$offset <- matrix(log(sf[colnames(counts)]), nrow = nrow(yy), ncol = ncol(yy), byrow = TRUE)
  yy <- edgeR::estimateDisp(yy, X, robust = TRUE)
  fit <- edgeR::glmQLFit(yy, X, robust = TRUE)
  list(fit = fit, coef = ncol(X), ds = edgeR::diffSpliceDGE(fit, coef = ncol(X), geneid = "gene_unit", exonid = "PAS", verbose = FALSE))
}

run_apa_analysis <- function() {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("the Bioconductor package edgeR is not installed")
  ann <- pas_annotation()
  gene_out <- list(); red_out <- list(); ctx <- list()
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    d0 <- reg$analysis_results$raw_dataset$dds
    y <- DESeq2::counts(d0); sf <- DESeq2::sizeFactors(d0); cd <- reg$coldata
    a <- ann[match(rownames(y), as.character(ann$feature_id)), , drop = FALSE]
    ok <- !is.na(a$gene_unit)
    n_per <- table(a$gene_unit[ok]); multi <- ok & a$gene_unit %in% names(n_per[n_per >= 2])
    ctx[[cmp]] <- list(y = y, sf = sf, cd = cd, a = a)
    if (sum(multi) >= 2L) {
      f <- apa_fit(y[multi, , drop = FALSE], data.frame(gene_unit = a$gene_unit[multi], Gene = a$gene[multi], PAS = rownames(y)[multi]), sf, cd)
      gt <- edgeR::topSpliceDGE(f$ds, test = "Simes", number = Inf, FDR = 1)
      npas <- if ("NExons" %in% names(gt)) gt$NExons else as.integer(n_per[as.character(gt$gene_unit)])
      gene_out[[cmp]] <- data.frame(Comparison = cmp, Gene = sub("\\|.*$", "", gt$gene_unit), Gene_unit = gt$gene_unit,
                                    PAS_in_gene = npas, P = gt$P.Value, FDR = stats::p.adjust(gt$P.Value, "BH"))
    }
    nm <- rowMeans(sweep(y, 2, sf[colnames(y)], "/"))
    cand <- data.frame(feature_id = rownames(y)[ok], unit = a$gene_unit[ok], gene = a$gene[ok], tx = a$tx_pos[ok],
                       pos = a$pos[ok], mean = nm[ok], stringsAsFactors = FALSE)
    cand <- cand[cand$mean >= APA_MIN_MEAN, , drop = FALSE]
    cand <- cand[order(cand$unit, -cand$mean, cand$tx), , drop = FALSE]
    top2 <- do.call(rbind, lapply(split(cand, cand$unit), function(z) if (nrow(z) >= 2L) z[1:2, , drop = FALSE] else NULL))
    if (is.null(top2) || nrow(top2) < 4L) next
    top2 <- top2[order(top2$unit, top2$tx), , drop = FALSE]
    top2$role <- rep(c("proximal", "distal"), nrow(top2) / 2)
    f2 <- apa_fit(y[top2$feature_id, , drop = FALSE], data.frame(gene_unit = top2$unit, Gene = top2$gene, PAS = top2$feature_id), sf, cd)
    lfc <- f2$fit$coefficients[, f2$coef] / log(2)
    g2 <- edgeR::topSpliceDGE(f2$ds, test = "gene", number = Inf, FDR = 1)
    prox <- top2[top2$role == "proximal", , drop = FALSE]; dist <- top2[top2$role == "distal", , drop = FALSE]
    red <- data.frame(Comparison = cmp, Gene = prox$gene, Gene_unit = prox$unit, Proximal_PAS = prox$feature_id,
                      Distal_PAS = dist$feature_id, Distance_bp = abs(dist$pos - prox$pos),
                      Mean_proximal = prox$mean, Mean_distal = dist$mean,
                      RED_log2 = unname(lfc[match(dist$feature_id, top2$feature_id)] - lfc[match(prox$feature_id, top2$feature_id)]),
                      stringsAsFactors = FALSE)
    red$P <- g2$P.Value[match(red$Gene_unit, g2$gene_unit)]
    red$FDR <- stats::p.adjust(red$P, "BH")
    red$Significant <- is.finite(red$FDR) & red$FDR < APA_FDR
    red$Direction <- ifelse(red$RED_log2 > 0, "Distal shift", "Proximal shift")
    le <- reg$evs$leading_edge_ids
    red$Proximal_in_LE <- red$Proximal_PAS %in% le; red$Distal_in_LE <- red$Distal_PAS %in% le
    red_out[[cmp]] <- red
  }
  gene_tab <- dplyr::bind_rows(gene_out); red_tab <- dplyr::bind_rows(red_out)
  if (!nrow(red_tab)) stop("no gene had two PASs with enough reads for the proximal/distal test")
  save_csv(gene_tab, file.path(summary_table_dir, "Table_APA_Gene_Usage_Simes.csv"))
  save_csv(red_tab, file.path(summary_table_dir, "Table_APA_Proximal_Distal.csv"))
  summ <- do.call(rbind, lapply(as.character(comparison_table$comparison_name), function(cmp) {
    r <- red_tab[red_tab$Comparison == cmp, , drop = FALSE]; g <- gene_tab[gene_tab$Comparison == cmp, , drop = FALSE]
    data.frame(Comparison = cmp, Genes_usage_tested = nrow(g), Genes_usage_changed = sum(g$FDR < APA_FDR, na.rm = TRUE),
               Genes_pair_tested = nrow(r), Distal_shift = sum(r$Significant & r$Direction == "Distal shift"),
               Proximal_shift = sum(r$Significant & r$Direction == "Proximal shift"),
               Significant_with_PAS_in_LE = sum(r$Significant & (r$Proximal_in_LE | r$Distal_in_LE)))
  }))
  save_csv(summ, file.path(summary_table_dir, "Table_APA_Summary.csv"))
  extra_results$apa <<- list(gene = gene_tab, red = red_tab, summary = summ, ann = ann, ctx = ctx)
  invisible(extra_results$apa)
}

plot_apa_figure <- function(apa, twas_keys) {
  red <- apa$red; summ <- apa$summary
  nsig <- tapply(red$Significant, red$Comparison, sum)
  cmp <- names(nsig)[which.max(nsig)]                    # time point with the most shifts
  v <- red[red$Comparison == cmp & is.finite(red$RED_log2) & is.finite(red$P), , drop = FALSE]
  v$Shift <- factor(ifelse(v$Significant, v$Direction, "Not significant"), levels = c("Distal shift", "Proximal shift", "Not significant"))
  v$TWAS <- gene_key(v$Gene) %in% twas_keys
  sig <- v[v$Significant, , drop = FALSE]
  lab <- unique(rbind(utils::head(sig[order(sig$P), ], 8), sig[sig$TWAS, , drop = FALSE]))
  lab <- utils::head(lab[order(lab$P), , drop = FALSE], 10)
  lab$Label <- ifelse(lab$TWAS, paste0(lab$Gene, " †"), lab$Gene)
  shift_col <- c("Distal shift" = EF_DIST, "Proximal shift" = EF_PROX, "Not significant" = EF_NS)
  xr <- max(abs(v$RED_log2)) * 1.05
  pV <- ggplot2::ggplot(v, ggplot2::aes(RED_log2, -log10(P), colour = Shift)) +
    ggplot2::geom_point(data = v[v$Shift == "Not significant", ], size = 0.9, alpha = 0.6) +
    ggplot2::geom_point(data = v[v$Shift != "Not significant", ], size = 1.6, alpha = 0.9) +
    ggplot2::geom_vline(xintercept = 0, colour = EF_AX, linewidth = 0.4) +
    ggplot2::scale_colour_manual(values = shift_col, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-1.55 * xr, 1.55 * xr), breaks = pretty(c(-xr, xr)), expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(title = "Recovery shifts which poly(A) site is used",
                  subtitle = sprintf("%s. Each dot is a gene (its two most used PASs). Coloured: FDR < %.2f. † = 3'aTWAS gene.", EF_TIME[cmp], APA_FDR),
                  x = "<-  Shift toward proximal site (shorter 3' end)          Shift toward distal site (longer 3' end)  ->",
                  y = expression(-log[10]~italic(p))) +
    theme_evs_extra()
  if (nrow(lab)) {
    pV <- pV + ggplot2::geom_point(data = lab, shape = 21, size = 3.2, colour = EF_INK, fill = NA, stroke = 0.6)
    for (sd in c(-1, 1)) {
      ls <- lab[sign(lab$RED_log2) == sd, , drop = FALSE]
      if (nrow(ls)) pV <- pV + ggrepel::geom_text_repel(
        data = ls, ggplot2::aes(label = Label), colour = EF_INK, fontface = "italic", size = 3.2,
        xlim = if (sd < 0) c(-Inf, -1.05 * xr) else c(1.05 * xr, Inf), direction = "y", hjust = if (sd < 0) 1 else 0,
        min.segment.length = 0, segment.colour = EF_AX, segment.size = 0.3, box.padding = 0.3, max.overlaps = Inf, seed = 3)
    }
  }
  cnt <- data.frame(Comparison = factor(rep(EF_TIME[summ$Comparison], 2), levels = unname(EF_TIME)),
                    Shift = rep(c("Distal shift", "Proximal shift"), each = nrow(summ)), n = c(summ$Distal_shift, summ$Proximal_shift))
  ymax <- max(c(cnt$n, 1))
  pC <- ggplot2::ggplot(cnt, ggplot2::aes(Comparison, ifelse(Shift == "Distal shift", n, -n), fill = Shift)) +
    ggplot2::geom_col(width = 0.62) + ggplot2::geom_hline(yintercept = 0, colour = EF_INK, linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = n, vjust = ifelse(Shift == "Distal shift", -0.4, 1.4)), size = 3.3, colour = EF_INK) +
    ggplot2::annotate("text", x = 0.45, y = c(1.3, -1.3) * ymax, label = c("Longer 3' end", "Shorter 3' end"),
                      hjust = 0, size = 3.1, colour = c(EF_DIST, EF_PROX)) +
    ggplot2::scale_fill_manual(values = shift_col[1:2], guide = "none") +
    ggplot2::scale_y_continuous(labels = function(x) scales::comma(abs(x)), limits = c(-1.4, 1.4) * ymax) +
    ggplot2::labs(title = "Shifts at each recovery time", subtitle = sprintf("Genes with FDR < %.2f", APA_FDR), x = NULL, y = "Genes") +
    theme_evs_extra()
  top_row <- ef_combine(list(ef_tag(pV, "A"), ef_tag(pC, "B")), 2, widths = c(1.6, 1),
                        title = "Figure A1 | Alternative polyadenylation during recovery")
  ex <- c(utils::head(sig$Gene_unit[sig$RED_log2 > 0][order(sig$P[sig$RED_log2 > 0])], 2),
          utils::head(sig$Gene_unit[sig$RED_log2 < 0][order(sig$P[sig$RED_log2 < 0])], 2))
  if (!length(ex)) { ef_save(top_row, "Figure_A1_APA", 13.5, 5.6); return(invisible(TRUE)) }
  cx <- apa$ctx[[cmp]]
  nc <- sweep(cx$y, 2, cx$sf[colnames(cx$y)], "/")
  rows <- lapply(ex, function(u) {
    w <- which(cx$a$gene_unit %in% u); w <- w[order(cx$a$tx_pos[w])]
    sh <- sweep(nc[w, , drop = FALSE], 2, pmax(colSums(nc[w, , drop = FALSE]), 1e-12), "/")
    g <- sub("\\|.*$", "", u); dir <- v$Direction[match(u, v$Gene_unit)]
    data.frame(Gene = sprintf("%s (%s)", g, if (identical(dir, "Distal shift")) "distal" else "proximal"),
               PAS = rep(seq_along(w), times = ncol(sh)), Sample = rep(colnames(sh), each = length(w)),
               Usage = as.vector(sh), stringsAsFactors = FALSE)
  })
  ex_df <- dplyr::bind_rows(rows)
  ex_df$Condition <- ifelse(as.character(cx$cd[ex_df$Sample, "condition"]) == "trt", "Recovery", "Control")
  ex_df$Gene <- factor(ex_df$Gene, levels = unique(ex_df$Gene))
  exm <- stats::aggregate(Usage ~ Gene + PAS + Condition, ex_df, mean)
  pE <- ggplot2::ggplot(ex_df, ggplot2::aes(PAS, Usage, colour = Condition)) +
    ggplot2::geom_line(data = exm, ggplot2::aes(group = Condition), linewidth = 1) +
    ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = 0.08, jitter.height = 0, dodge.width = 0.35, seed = 4),
                        size = 1.6, alpha = 0.75) +
    ggplot2::facet_wrap(~ Gene, nrow = 1, scales = "free") +
    ggplot2::scale_colour_manual(values = EF_COND_COL) +
    ggplot2::scale_x_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2])),
                                labels = function(x) ifelse(x == 1, "Proximal", ifelse(x == max(x), "Distal", as.character(x))),
                                expand = ggplot2::expansion(add = 0.4)) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    ggplot2::labs(title = "Strongest shifts: share of the gene's reads at each poly(A) site",
                  subtitle = sprintf("Strongest distal and proximal shifts at %s; all PASs of the gene, 5' to 3'. Dots: animals. Lines: group means.", EF_TIME[cmp]),
                  x = NULL, y = "Share of gene's reads") +
    theme_evs_extra() + ggplot2::theme(strip.text = ggplot2::element_text(face = "bold.italic"))
  ef_save(gridExtra::arrangeGrob(top_row, ggplot2::ggplotGrob(ef_tag(pE, "C")), ncol = 1, heights = c(1.15, 1)),
          "Figure_A1_APA", 13.5, 10.5)
}

# =============================================================================
# 3'aTWAS ENRICHMENT
# =============================================================================
# Per comparison, gene-level outcome Y and the 3'aTWAS indicator (rat ortholog
# of a 3'aTWAS gene), Firth logistic regression Y ~ TWAS + log1p(PASs in gene)
# + log1p(mean count), profile-likelihood 95% intervals (logistf; ordinary
# logistic regression with Wald intervals if logistf cannot be installed).
# Outcomes: differential APA (gene Simes FDR < 0.10); Standard abundance call
# at any PAS of the gene, Original and EVS (Leading Edge or Remainder), on
# the same gene background. Background: genes with a human ortholog
# (babelgene), else every annotated gene. BH across all tests.
twas_logistic <- function(g) {
  na <- data.frame(OR = NA_real_, Lower95 = NA_real_, Upper95 = NA_real_, P = NA_real_, Fit = NA_character_)
  if (nrow(g) < 10L || !any(g$TWAS) || all(g$TWAS) || !any(g$Y) || all(g$Y)) { na$Fit <- "not estimable"; return(na) }
  g$TWAS01 <- as.numeric(g$TWAS); g$Y01 <- as.numeric(g$Y)
  form <- Y01 ~ TWAS01 + log1p(nPAS) + log1p(mean_count)
  if (ensure_cran_package("logistf")) {
    f <- tryCatch(logistf::logistf(form, data = g, plconf = 2L), error = function(e) NULL)
    if (!is.null(f)) return(data.frame(OR = exp(unname(f$coefficients["TWAS01"])), Lower95 = exp(unname(f$ci.lower["TWAS01"])),
                                       Upper95 = exp(unname(f$ci.upper["TWAS01"])), P = unname(f$prob["TWAS01"]),
                                       Fit = "Firth logistic (profile CI)"))
  }
  f <- tryCatch(stats::glm(form, data = g, family = stats::binomial()), error = function(e) NULL)
  if (is.null(f)) { na$Fit <- "fit failed"; return(na) }
  cf <- summary(f)$coefficients["TWAS01", ]
  data.frame(OR = exp(cf[1]), Lower95 = exp(cf[1] - 1.96 * cf[2]), Upper95 = exp(cf[1] + 1.96 * cf[2]), P = cf[4],
             Fit = "logistic (Wald CI; logistf unavailable)")
}

run_twas_enrichment <- function(mapping) {
  hit <- unique(mapping$gene_key[!is.na(mapping$gene_key)])
  rat <- unique(OrigID_Symbol$gene_symbol[valid_gene_symbol(OrigID_Symbol$gene_symbol)])
  bgkey <- NULL
  if (requireNamespace("babelgene", quietly = TRUE)) {
    bg <- tryCatch(as.data.frame(babelgene::orthologs(genes = rat, species = TWAS_TARGET_SPECIES, human = FALSE,
                                                      min_support = TWAS_ORTHOLOG_MIN_SUPPORT, top = FALSE)), error = function(e) NULL)
    if (!is.null(bg) && "symbol" %in% names(bg)) bgkey <- unique(gene_key(bg$symbol))
  }
  if (is.null(bgkey)) extra_note("3'aTWAS enrichment: ortholog background unavailable; every annotated gene used as background")
  rows <- list()
  add <- function(g, cmp, endpoint) {
    if (!is.null(bgkey)) g <- g[g$gene_key %in% bgkey, , drop = FALSE]
    g$TWAS <- g$gene_key %in% hit
    rows[[length(rows) + 1L]] <<- cbind(data.frame(Comparison = cmp, Endpoint = endpoint, Genes = nrow(g), TWAS_genes = sum(g$TWAS),
      Positive_genes = sum(g$Y), Overlap = sum(g$Y & g$TWAS),
      Overlap_genes = paste(sort(unique(g$gene[g$Y & g$TWAS])), collapse = ";")), twas_logistic(g))
  }
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    ar <- reg$analysis_results
    o <- ar$raw_dataset$results
    e_std <- c(ar$leading_edge_dataset$results$feature_id[ar$leading_edge_dataset$results$standard_flag %in% TRUE],
               ar$remainder_dataset$results$feature_id[ar$remainder_dataset$results$standard_flag %in% TRUE])
    d <- data.frame(feature_id = o$feature_id, gene = o$gene_symbol, bm = o$baseMean,
                    s_o = o$standard_flag %in% TRUE, s_e = o$feature_id %in% e_std, stringsAsFactors = FALSE)
    d <- d[valid_gene_symbol(d$gene), , drop = FALSE]; d$gene_key <- gene_key(d$gene)
    for (m in c("Original", "EVS")) {
      col <- if (m == "Original") "s_o" else "s_e"
      g <- d |> dplyr::group_by(gene_key) |>
        dplyr::summarise(gene = dplyr::first(gene), Y = any(.data[[col]]), nPAS = dplyr::n(),
                         mean_count = mean(bm, na.rm = TRUE), .groups = "drop")
      add(as.data.frame(g), cmp, paste("Abundance:", m))
    }
    if (!is.null(extra_results$apa)) {
      z <- extra_results$apa$gene[extra_results$apa$gene$Comparison == cmp, , drop = FALSE]
      if (nrow(z)) {
        z <- z[valid_gene_symbol(z$Gene), , drop = FALSE]; z$gene_key <- gene_key(z$Gene)
        um <- tapply(d$bm, d$gene_key, mean)
        g <- z |> dplyr::group_by(gene_key) |>
          dplyr::summarise(gene = dplyr::first(Gene), Y = any(FDR < APA_FDR, na.rm = TRUE), nPAS = sum(PAS_in_gene), .groups = "drop")
        g <- as.data.frame(g); g$mean_count <- as.numeric(um[g$gene_key]); g$mean_count[!is.finite(g$mean_count)] <- 0
        add(g, cmp, "Differential APA")
      }
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no enrichment test could be set up")
  d$BH <- NA_real_; w <- is.finite(d$P); d$BH[w] <- stats::p.adjust(d$P[w], "BH")
  save_csv(d, file.path(summary_table_dir, "Table_TWAS_Enrichment.csv"))
  extra_results$enrichment <<- d
  invisible(d)
}

plot_twas_enrichment_figure <- function(d) {
  ep <- c("Differential APA", "Abundance: Original", "Abundance: EVS")
  d <- d[d$Endpoint %in% ep, , drop = FALSE]
  d$Endpoint <- factor(d$Endpoint, levels = rev(ep)); d$Time <- factor(EF_TIME[d$Comparison], levels = unname(EF_TIME))
  d$l2 <- ifelse(is.finite(d$OR), pmax(-2, pmin(2, log2(d$OR))), NA_real_)
  d$lab <- ifelse(is.finite(d$OR), sprintf("%.1f%s\n%d %s", d$OR, ifelse(is.finite(d$BH) & d$BH < 0.05, "*", ""), d$Overlap,
                                           ifelse(d$Overlap == 1, "gene", "genes")),
                  sprintf("n/a\n%d %s", d$Overlap, ifelse(d$Overlap == 1, "gene", "genes")))
  p <- ggplot2::ggplot(d, ggplot2::aes(Time, Endpoint, fill = l2)) +
    ggplot2::geom_tile(colour = "white", linewidth = 2) +
    ggplot2::geom_text(ggplot2::aes(label = lab, colour = !is.na(l2) & abs(l2) > 1), size = 3.6, lineheight = 0.95, fontface = "bold") +
    ggplot2::scale_fill_gradient2(low = EF_PROX, mid = "#F4F5F7", high = EF_DIST, midpoint = 0, limits = c(-2, 2), na.value = "#E6EAEE",
                                  breaks = log2(c(0.25, 0.5, 1, 2, 4)), labels = c("0.25", "0.5", "1", "2", "4"), name = "Odds ratio") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = EF_INK), guide = "none") +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(title = "Are 3'aTWAS genes over-represented among genes that respond to recovery?",
                  subtitle = "Odds ratio from logistic regression (adjusted for PASs per gene and expression). * BH q < 0.05. Genes = 3'aTWAS genes called.",
                  x = NULL, y = NULL) +
    theme_evs_extra() + ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                                       axis.ticks = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = EF_INK, size = 11),
                                       legend.position = "right", legend.title = ggplot2::element_text(colour = EF_INK, size = 9),
                                       legend.key.height = grid::unit(26, "pt"))
  ef_save(ef_combine(list(p), 1, title = "Figure T1 | 3'aTWAS enrichment"), "Figure_T1_3aTWAS_Enrichment", 10.5, 4.6)
}

# =============================================================================
# 40-SAMPLE TIME-COURSE MODEL
# =============================================================================
# All 40 animals in one DESeq2 model, ~ time + condition + time:condition (time
# = recovery time point, each with its own control group), power dispersion
# trend as in the pairwise analyses. Per-time recovery effect: Wald test of the
# condition effect at that time (main + interaction). Time-varying effect: LRT
# of the full model against ~ time + condition. BH < 0.10 throughout.
run_time_course <- function() {
  arm <- sub("_[0-9]+$", "", meta_all$id)
  tmap <- c(R0 = "T0", ZT6 = "T0", R2 = "T2", ZT8 = "T2", R4 = "T4", ZT10 = "T4", R8 = "T8", ZT14 = "T8")
  cd <- data.frame(time = factor(unname(tmap[arm]), levels = c("T0", "T2", "T4", "T8")),
                   condition = meta_all$condition, row.names = meta_all$id)
  raw <- coerce_raw_count_matrix_for_deseq2(WTTS_Seq[, meta_all$id, drop = FALSE], context = "time-course matrix")
  raw <- raw[rowSums(raw) > 0, , drop = FALSE]
  dds <- DESeq2::DESeqDataSetFromMatrix(raw, colData = cd, design = ~ time + condition + time:condition)
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  dds <- fit_view_trend(dds, "TimeCourse_40_samples")
  dds <- map_dispersions(dds)
  lrt <- DESeq2::nbinomLRT(dds, reduced = ~ time + condition)
  int <- as.data.frame(DESeq2::results(lrt, alpha = BH_FDR_STANDARD))
  w <- DESeq2::nbinomWaldTest(dds)
  rn <- DESeq2::resultsNames(w); main <- grep("^condition_", rn, value = TRUE)
  out <- data.frame(feature_id = rownames(raw), gene_symbol = OrigID_Symbol$gene_symbol[match(rownames(raw), OrigID_Symbol$feature_id)],
                    baseMean = S4Vectors::mcols(w)$baseMean, LRT_time_varying_p = int$pvalue, LRT_time_varying_padj = int$padj,
                    stringsAsFactors = FALSE)
  for (tl in c("T0", "T2", "T4", "T8")) {
    inter <- grep(paste0("^time", tl, "\\.condition"), rn, value = TRUE)
    r <- DESeq2::results(w, contrast = list(c(main, inter)), alpha = BH_FDR_STANDARD)
    out[[paste0("LFC_", tl)]] <- r$log2FoldChange; out[[paste0("padj_", tl)]] <- r$padj
  }
  sig <- function(q) sum(!is.na(q) & q < BH_FDR_STANDARD)
  pair <- function(cmp, m) {
    ar <- paper_registry[[registry_key(cmp, "vst_evs")]]$analysis_results
    if (is.null(ar)) return(NA_integer_)
    if (m == "Original") sig(ar$raw_dataset$results$padj) else sig(ar$leading_edge_dataset$results$padj) + sig(ar$remainder_dataset$results$padj)
  }
  cmps <- as.character(comparison_table$comparison_name)
  summ <- data.frame(Comparison = cmps, Time = unname(EF_TIME[cmps]),
                     Joint_model_40 = vapply(c("T0", "T2", "T4", "T8"), function(tl) sig(out[[paste0("padj_", tl)]]), integer(1)),
                     Original_10 = vapply(cmps, pair, integer(1), m = "Original"),
                     EVS_10 = vapply(cmps, pair, integer(1), m = "EVS"),
                     Time_varying_LRT = sig(out$LRT_time_varying_padj), PAS_tested = nrow(out), row.names = NULL)
  save_csv(out, file.path(summary_table_dir, "Table_TimeCourse_PAS.csv"))
  save_csv(summ, file.path(summary_table_dir, "Table_TimeCourse_Summary.csv"))
  extra_results$time_course <<- list(pas = out, summary = summ)
  invisible(extra_results$time_course)
}

plot_time_course_figure <- function(tc, twas_keys) {
  s <- tc$summary
  lv <- c("Original (no EVS), 10 animals", "EVS, 10 animals", "Joint model, 40 animals")
  bars <- data.frame(Time = factor(rep(s$Time, 3), levels = unname(EF_TIME)), Model = factor(rep(lv, each = nrow(s)), levels = lv),
                     n = c(s$Original_10, s$EVS_10, s$Joint_model_40))
  pT <- ggplot2::ggplot(bars, ggplot2::aes(Time, n, fill = Model)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.74) +
    ggplot2::geom_text(ggplot2::aes(label = scales::comma(n)), position = ggplot2::position_dodge(width = 0.8), vjust = -0.4, size = 3, colour = EF_INK) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#C9CED3", "#9DBBE3", "#1F4E89"), lv)) +
    ggplot2::scale_y_sqrt(labels = scales::comma, expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(title = "PASs with a recovery effect at each time",
                  subtitle = sprintf("BH < %.2f; square-root axis. Pairwise analyses use the 10 animals of that time point.", BH_FDR_STANDARD),
                  x = "Hours of recovery", y = "PASs") +
    theme_evs_extra() + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1))
  pas <- tc$pas
  sig <- pas[!is.na(pas$LRT_time_varying_padj) & pas$LRT_time_varying_padj < BH_FDR_STANDARD, , drop = FALSE]
  lfc_cols <- paste0("LFC_", c("T0", "T2", "T4", "T8"))
  sig <- sig[stats::complete.cases(sig[, lfc_cols]), , drop = FALSE]
  if (nrow(sig) < 3L) {
    ef_save(ef_combine(list(ef_tag(pT + ggplot2::labs(caption = sprintf("Time-varying effect (LRT): %d PASs at BH < %.2f; no heatmap.", nrow(sig), BH_FDR_STANDARD)), "A")), 1,
                       title = "Figure C1 | Joint time-course model across all 40 animals (~ time + recovery + time:recovery)"),
            "Figure_C1_Time_Course", 9, 6.5)
    return(invisible(TRUE))
  }
  sig <- utils::head(sig[order(sig$LRT_time_varying_p), , drop = FALSE], 60)
  hm <- as.matrix(sig[, lfc_cols]); colnames(hm) <- unname(EF_TIME); rownames(hm) <- sig$feature_id
  ord <- stats::hclust(stats::dist(hm))$order
  hd <- data.frame(PAS = factor(rep(rownames(hm), 4), levels = rownames(hm)[ord]),
                   Time = factor(rep(colnames(hm), each = nrow(hm)), levels = colnames(hm)), LFC = as.vector(hm))
  tw <- sig[gene_key(sig$gene_symbol) %in% twas_keys, , drop = FALSE]
  tw <- utils::head(tw[order(tw$LRT_time_varying_p), , drop = FALSE], 12)
  pH <- ggplot2::ggplot(hd, ggplot2::aes(Time, PAS, fill = pmax(-2.5, pmin(2.5, LFC)))) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = EF_PROX, mid = "white", high = EF_DIST, midpoint = 0, limits = c(-2.5, 2.5),
                                  name = "log2 fold change\n(recovery vs control)") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) + ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "Recovery effects that change over time",
                  subtitle = sprintf("%d PASs with the strongest time-by-recovery interaction (of %d at BH < %.2f), clustered. † = 3'aTWAS gene.",
                                     nrow(sig), tc$summary$Time_varying_LRT[1], BH_FDR_STANDARD),
                  x = "Hours of recovery", y = NULL) +
    theme_evs_extra() + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                                       panel.grid = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                                       legend.position = "right", legend.title = ggplot2::element_text(size = 9),
                                       plot.margin = ggplot2::margin(10, 90, 8, 10))
  if (nrow(tw)) pH <- pH + ggrepel::geom_text_repel(
    data = data.frame(PAS = factor(tw$feature_id, levels = rownames(hm)[ord]), lab = paste0(tw$gene_symbol, " †")),
    ggplot2::aes(x = 4.5, y = PAS, label = lab), inherit.aes = FALSE, hjust = 0, nudge_x = 0.25, direction = "y",
    xlim = c(4.6, NA), size = 2.9, fontface = "italic", colour = EF_INK, segment.colour = EF_AX, segment.size = 0.3,
    min.segment.length = 0, max.overlaps = Inf, seed = 5)
  ef_save(ef_combine(list(ef_tag(pT, "A"), ef_tag(pH, "B")), 2, widths = c(1, 1.25),
                     title = "Figure C1 | Joint time-course model across all 40 animals (~ time + recovery + time:recovery)"),
          "Figure_C1_Time_Course", 13.5, 7)
}

# =============================================================================
# COMPARATOR METHODS, POOLED-VERSUS-SPLIT BOOTSTRAP, EXTERNAL VALIDATION
# =============================================================================
# None of these stages changes any call, count, table or figure above.
#
# Comparators (always run): DESeq2 with its default settings (DESeq(); own size
#   factors, parametric trend, MAP dispersions, Wald test, independent filtering
#   and Cook's flagging; the primary shrinkage with its own prior) and edgeR robust
#   quasi-likelihood (TMM, robust empirical Bayes dispersions, QL F-test). Each
#   gets the same Standard rule: BH < 0.10 and |LFC| >= 1 (shrunken LFC for DESeq2,
#   edgeR's logFC, which has no shrinkage). Table_Comparator_Methods.csv.
#
# Pooled-versus-split bootstrap (with validation): does the data support two
#   dispersion populations at all? Statistic: the largest fit gain
#   D_all - D_LE - D_REM on the coarse k grid (step 250), the same quantity that
#   chooses k. Null: one population. B data sets are simulated from the
#   comparison's fitted Original model (DESeq2 fitted means, so true condition
#   effects are kept; log dispersion = log trend(mean) + N(0, prior variance)),
#   and each is re-ranked (ranking matrix, per-condition PC1) and re-scanned in full.
#   p = (1 + #{T* >= T_obs}) / (B_ok + 1); at least 80% of replicates must
#   succeed. EVS is reported either way. Table_Split_Bootstrap.csv.
#
# External validation (with validation): GSE100349 (rat WTTS-seq, Control vs
#   OB, 4 vs 4; full analysis, all methods, k and the bootstrap test) and
#   GSE151173 WT ZT14 vs ZT02 (6 vs 6 full analysis, and replication across
#   disjoint halves of the animals: each method on half A; half B defines a
#   reference independent of EVS, the PASs at BH < 0.10 in both DESeq2 default
#   and edgeR). Tables Table_External_*.csv.
# Settings: SEQUENCE_SPLIT_BOOT [19] bootstrap data sets per analysis (0 = skip),
#   SEQUENCE_EXTERNAL [1], SEQUENCE_EXTERNAL_WTTS (GSE100349 table, default
#   data/), SEQUENCE_REPLICATION_SPLITS [10].
# =============================================================================
SPLIT_BOOT <- extra_int("SEQUENCE_SPLIT_BOOT", 19L)
EXTERNAL_ON <- !identical(Sys.getenv("SEQUENCE_EXTERNAL", "1"), "0")
REPL_N <- extra_int("SEQUENCE_REPLICATION_SPLITS", 10L)
split_boot_rows <- list()

# ---- comparators ----------------------------------------------------------------
comparator_fits <- function(y, coldata) {
  y <- coerce_raw_count_matrix_for_deseq2(y, context = "comparator input")
  y <- y[rowSums(y) > 0, , drop = FALSE]
  cd <- coldata[colnames(y), , drop = FALSE]
  std <- function(z) { z$standard_flag <- !is.na(z$padj) & z$padj < BH_FDR_STANDARD & is.finite(z$lfc_gate) &
                         abs(z$lfc_gate) >= lfc_boundary; z }
  dds <- DESeq2::DESeqDataSetFromMatrix(y, colData = cd, design = make_design_formula(cd))
  dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
  r <- DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), alpha = BH_FDR_STANDARD)
  sh <- tryCatch(DESeq2::lfcShrink(dds, coef = get_condition_coef(dds), type = SHRINK_METHOD, quiet = TRUE)$log2FoldChange,
                 error = function(e) rep(NA_real_, nrow(r)))
  X <- stats::model.matrix(make_design_formula(cd), cd)
  d <- edgeR::calcNormFactors(edgeR::DGEList(counts = y), method = "TMM")
  d <- edgeR::estimateDisp(d, X, robust = TRUE)
  tt <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(d, X, robust = TRUE), coef = ncol(X)), n = Inf, sort.by = "none")$table
  list("DESeq2 default" = std(data.frame(feature_id = rownames(r), pvalue = r$pvalue, padj = r$padj,
                                         log2FoldChange = r$log2FoldChange, lfc_gate = sh, stringsAsFactors = FALSE)),
       "edgeR robust QL" = std(data.frame(feature_id = rownames(tt), pvalue = tt$PValue, padj = tt$FDR,
                                          log2FoldChange = tt$logFC, lfc_gate = tt$logFC, stringsAsFactors = FALSE)))
}

run_comparators <- function() {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("the Bioconductor package edgeR is not installed")
  rows <- list()
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    ar <- reg$analysis_results
    o <- ar$raw_dataset$results
    e <- rbind(ar$leading_edge_dataset$results[, c("feature_id", "padj", "standard_flag")],
               ar$remainder_dataset$results[, c("feature_id", "padj", "standard_flag")])
    o_std <- o$feature_id[o$standard_flag %in% TRUE]; e_std <- e$feature_id[e$standard_flag %in% TRUE]
    fits <- comparator_fits(comparison_inputs[[cmp]]$count_matrix, reg$coldata)
    add <- function(method, n, bh, sd) rows[[length(rows) + 1L]] <<- data.frame(
      Comparison = cmp, Method = method, PAS_tested = n, BH_calls = length(bh), Standard = length(sd),
      Standard_shared_with_Original = length(intersect(sd, o_std)), Standard_shared_with_EVS = length(intersect(sd, e_std)))
    add("Original (no EVS)", nrow(o), o$feature_id[!is.na(o$padj) & o$padj < BH_FDR_STANDARD], o_std)
    add("EVS", nrow(e), e$feature_id[!is.na(e$padj) & e$padj < BH_FDR_STANDARD], e_std)
    for (m in names(fits)) {
      f <- fits[[m]]
      add(m, nrow(f), f$feature_id[!is.na(f$padj) & f$padj < BH_FDR_STANDARD], f$feature_id[f$standard_flag])
      con <- gzfile(file.path(output_dir, "Full_Results", paste0("Table_All_PAS_", cmp, "_", gsub("[^A-Za-z0-9]+", "_", m), ".csv.gz")), "w")
      utils::write.csv(f, con, row.names = FALSE); close(con)
    }
    message("[comparators] ", cmp, " done")
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no comparison was available for the comparator methods")
  save_csv(d, file.path(summary_table_dir, "Table_Comparator_Methods.csv"))
  invisible(d)
}

# ---- published analysis reproduction ---------------------------------------------
# The published analysis (Flores et al. 2024, npj Biol Timing Sleep 1:11),
# reproduced as published so its sites can be compared with the current
# analysis PAS by PAS, in two versions that differ only in the matrix ranked:
#   raw   : PCA on the raw counts (as published; no normalization before EVS)
#   norm  : PCA on DESeq2 median-of-ratios normalized counts
# For each condition, PCA (centred, unscaled) of its five samples; the 5,000 PASs
# with the largest |PC1 loading| are taken, and the union of the two conditions'
# sets is the Leading Edge (square cut); all other PASs are the Remainder. Each
# part is analysed with standard DESeq2 (DESeq(): own size factors, parametric
# trend, Wald test, BH within the part, independent filtering) and apeglm with
# its own adaptive prior; Standard = BH < 0.10 and |apeglm LFC| >= 1.
# Output: Table_Published_Reproduction.csv (counts and overlap with the current
# Original and EVS Standard calls), Table_Published_Table3_Sites.csv (the 11
# sleep-pressure PASs of the paper's Table 3 in every analysis), and per-PAS
# results in Full_Results.
PUBLISHED_TOP_N <- 5000L
PUBLISHED_TABLE3 <- data.frame(
  PAS = c("467701", "467700", "191750", "218787", "549537", "35839", "205547", "205543", "261774", "519450", "78129"),
  Gene = c("Mark3", "Mark3", "Ndfip2", "Wac", "Sf3b1", "Mtrf1l", "Gatad2a", "Gatad2a", "Spg7", "Snx19", "Plekhm1"),
  Published_LFC = c(3.18, 3.00, -1.15, -1.51, -1.30, -1.60, 1.03, 1.42, 2.17, -1.18, 1.96),
  Published_padj = c(6.94e-06, 4.95e-05, 2.19e-05, 1.30e-02, 3.15e-02, 4.08e-02, 9.16e-03, 7.24e-02, 1.89e-02, 2.20e-02, 7.74e-02),
  stringsAsFactors = FALSE)

published_split <- function(y, cd, rank_on) {
  m <- if (identical(rank_on, "raw")) y else {
    d <- DESeq2::estimateSizeFactors(DESeq2::DESeqDataSetFromMatrix(y, colData = cd, design = make_design_formula(cd)))
    DESeq2::counts(d, normalized = TRUE)
  }
  top <- function(ids) {
    pc <- stats::prcomp(t(m[, ids, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 1)
    ld <- abs(pc$rotation[, 1]); names(ld) <- rownames(m)
    names(ld)[order(ld, decreasing = TRUE)][seq_len(min(PUBLISHED_TOP_N, length(ld)))]
  }
  le <- union(top(rownames(cd)[cd$condition == "trt"]), top(rownames(cd)[cd$condition == "untrt"]))
  list(le = le, rem = setdiff(rownames(y), le))
}

# DESeq() at its defaults, as published: fitType = "parametric", which DESeq2
# itself replaces by the local fit when the parametric fit fails; the fit
# actually used is recorded.
published_fit_part <- function(y, cd) {
  dds <- DESeq2::DESeqDataSetFromMatrix(y, colData = cd, design = make_design_formula(cd))
  dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
  fit_used <- attr(DESeq2::dispersionFunction(dds), "fitType"); if (is.null(fit_used)) fit_used <- NA_character_
  r <- DESeq2::results(dds, contrast = c("condition", "trt", "untrt"), alpha = BH_FDR_STANDARD)
  sh <- DESeq2::lfcShrink(dds, coef = get_condition_coef(dds), type = "apeglm", quiet = TRUE)$log2FoldChange
  data.frame(feature_id = rownames(r), baseMean = r$baseMean, log2FoldChange = r$log2FoldChange, lfc_apeglm = sh,
             pvalue = r$pvalue, padj = r$padj,
             standard_flag = !is.na(r$padj) & r$padj < BH_FDR_STANDARD & is.finite(sh) & abs(sh) >= lfc_boundary,
             Fit_type = fit_used, stringsAsFactors = FALSE)
}

run_published_reproduction <- function() {
  rows <- list(); t3 <- list()
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    y <- comparison_inputs[[cmp]]$count_matrix; cd <- reg$coldata[colnames(y), , drop = FALSE]
    ar <- reg$analysis_results
    o <- ar$raw_dataset$results
    e <- rbind(cbind(ar$leading_edge_dataset$results[, c("feature_id", "lfc_shrunk", "padj", "standard_flag")], View = "Leading Edge"),
               cbind(ar$remainder_dataset$results[, c("feature_id", "lfc_shrunk", "padj", "standard_flag")], View = "Remainder"))
    o_std <- o$feature_id[o$standard_flag %in% TRUE]; e_std <- e$feature_id[e$standard_flag %in% TRUE]
    cur <- list("Original (no EVS)" = list(std = o_std, bh = o$feature_id[!is.na(o$padj) & o$padj < BH_FDR_STANDARD]),
                "EVS" = list(std = e_std, bh = e$feature_id[!is.na(e$padj) & e$padj < BH_FDR_STANDARD]))
    pubs <- list()
    for (rank_on in "raw") {   # the published analysis ranked raw counts
      sp <- published_split(y, cd, rank_on)
      f <- rbind(cbind(published_fit_part(y[sp$le, , drop = FALSE], cd), View = "Leading Edge"),
                 cbind(published_fit_part(y[sp$rem, , drop = FALSE], cd), View = "Remainder"))
      nm <- if (rank_on == "raw") "Published EVS, raw counts (k = 5,000)" else "Published EVS, normalized counts (k = 5,000)"
      pubs[[nm]] <- f
      con <- gzfile(file.path(output_dir, "Full_Results", paste0("Table_All_PAS_", cmp, "_Published_EVS_", rank_on, ".csv.gz")), "w")
      utils::write.csv(f, con, row.names = FALSE); close(con)
      p_std <- f$feature_id[f$standard_flag]
      row <- data.frame(Comparison = cmp, Analysis = nm, PAS_tested = nrow(f), Leading_Edge = length(sp$le),
                        Standard = length(p_std), Standard_Leading_Edge = sum(f$standard_flag & f$View == "Leading Edge"),
                        Standard_Remainder = sum(f$standard_flag & f$View == "Remainder"),
                        Published_result = "Remainder",
                        Fit_type_Leading_Edge = f$Fit_type[f$View == "Leading Edge"][1],
                        Fit_type_Remainder = f$Fit_type[f$View == "Remainder"][1],
                        BH_calls = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD))
      for (cn in names(cur)) {
        tag <- if (cn == "EVS") "current_EVS" else "current_Original"
        row[[paste0("Shared_with_", tag)]] <- length(intersect(p_std, cur[[cn]]$std))
        row[[paste0("Published_only_vs_", tag)]] <- length(setdiff(p_std, cur[[cn]]$std))
        row[[paste0(tag, "_only")]] <- length(setdiff(cur[[cn]]$std, p_std))
      }
      rows[[length(rows) + 1L]] <- row
      message(sprintf("[published reproduction] %s %s: Leading Edge %d, Standard %d", cmp, rank_on, length(sp$le), length(p_std)))
    }
    if (identical(cmp, "RT4_ZT10")) {
      look <- function(f, id, lfc_col) { i <- match(id, f$feature_id)
        if (is.na(i)) c(NA, NA, NA, NA) else c(f$View[i], round(f[[lfc_col]][i], 2), signif(f$padj[i], 3), isTRUE(f$standard_flag[i])) }
      for (j in seq_len(nrow(PUBLISHED_TABLE3))) {
        id <- PUBLISHED_TABLE3$PAS[j]; z <- PUBLISHED_TABLE3[j, ]
        oi <- match(id, o$feature_id); ei <- match(id, e$feature_id)
        z$Original_LFC <- if (is.na(oi)) NA else round(o$lfc_shrunk[oi], 2)
        z$Original_padj <- if (is.na(oi)) NA else signif(o$padj[oi], 3)
        z$Original_Standard <- if (is.na(oi)) NA else isTRUE(o$standard_flag[oi])
        z$EVS_view <- if (is.na(ei)) NA else e$View[ei]
        z$EVS_LFC <- if (is.na(ei)) NA else round(e$lfc_shrunk[ei], 2)
        z$EVS_padj <- if (is.na(ei)) NA else signif(e$padj[ei], 3)
        z$EVS_Standard <- if (is.na(ei)) NA else isTRUE(e$standard_flag[ei])
        for (nm in names(pubs)) {
          tag <- if (grepl("raw", nm)) "PubRaw" else "PubNorm"
          v <- look(pubs[[nm]], id, "lfc_apeglm")
          z[[paste0(tag, "_view")]] <- v[1]; z[[paste0(tag, "_LFC")]] <- as.numeric(v[2])
          z[[paste0(tag, "_padj")]] <- as.numeric(v[3]); z[[paste0(tag, "_Standard")]] <- as.logical(v[4])
        }
        t3[[j]] <- z
      }
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no comparison was available for the published reproduction")
  save_csv(d, file.path(summary_table_dir, "Table_Published_Reproduction.csv"))
  if (length(t3)) save_csv(dplyr::bind_rows(t3), file.path(summary_table_dir, "Table_Published_Table3_Sites.csv"))
  invisible(d)
}

# ---- pooled-versus-split bootstrap ------------------------------------------------
BOOT_P_GRID <- c(-Inf, 0, 1, 2, 3, 4, 8, Inf)
# Largest fit gain over a coarse (k, p) grid, with the primary analysis's trend fit and power-mean boundary.
evs_coarse_fit_gain <- function(count_matrix, coldata) {
  y <- coerce_raw_count_matrix_for_deseq2(count_matrix, context = "fit-gain input")
  y <- y[rowSums(y) > 0, , drop = FALSE]
  cd <- coldata[colnames(y), , drop = FALSE]
  dds <- DESeq2::DESeqDataSetFromMatrix(y, colData = cd, design = make_design_formula(cd))
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds))
  bm <- S4Vectors::mcols(dds)$baseMean; ge <- S4Vectors::mcols(dds)$dispGeneEst
  norm <- as.matrix(make_rank_matrix_for_track(y, cd, "vst_evs")$rank_matrix)[rownames(dds), colnames(dds), drop = FALSE]
  cond_rank <- function(ids) {
    pc <- stats::prcomp(t(norm[, ids, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2)
    r <- integer(nrow(norm)); r[order(abs(pc$rotation[, 1]), decreasing = TRUE)] <- seq_len(nrow(norm)); r
  }
  r_trt <- cond_rank(colnames(norm)[cd$condition == "trt"]); r_untrt <- cond_rank(colnames(norm)[cd$condition == "untrt"])
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  d_all <- trend_deviance(bm[use], ge[use])
  if (!is.finite(d_all)) return(c(gain = NA_real_, k = NA_real_))
  # The same k-p power-mean geometry as the primary analysis, on a coarser grid
  # (k step 500; p in BOOT_P_GRID), searched identically for the observed and
  # every bootstrap data set, so the maxima are comparable.
  n <- nrow(norm); z_t <- evs_rank_z(r_trt, n); z_u <- evs_rank_z(r_untrt, n)
  ks <- seq(500L, min(15000L, floor(n / 2)), by = 500L)
  grid <- expand.grid(k = ks, p = BOOT_P_GRID)
  sc <- vapply(seq_len(nrow(grid)), function(i) {
    le <- (evs_power_mean(z_t, z_u, grid$p[i]) >= evs_rank_z(grid$k[i], n))[use]
    if (sum(le) < 500L || sum(!le) < 500L) return(NA_real_)
    d_all - trend_deviance(bm[use][le], ge[use][le]) - trend_deviance(bm[use][!le], ge[use][!le])
  }, numeric(1))
  if (!any(is.finite(sc))) return(c(gain = NA_real_, k = NA_real_, p = NA_real_))
  j <- which.max(sc)
  c(gain = sc[j], k = grid$k[j], p = grid$p[j])
}

split_bootstrap <- function(label, y_obs, coldata, d0, seed) {
  obs <- evs_coarse_fit_gain(y_obs, coldata)
  mu <- as.matrix(SummarizedExperiment::assays(d0)[["mu"]]); dimnames(mu) <- dimnames(d0)
  bm <- S4Vectors::mcols(d0)$baseMean
  ok <- rowSums(is.finite(mu) & mu > 0) == ncol(mu) & is.finite(bm) & bm > 0
  mu <- mu[ok, , drop = FALSE]; bm <- bm[ok]
  f <- DESeq2::dispersionFunction(d0)
  tau2 <- S4Vectors::metadata(d0)$evs_prior_var; if (is.null(tau2)) tau2 <- attr(f, "dispPriorVar")   # the prior variance the analysis used
  if (is.null(tau2) || !is.finite(tau2) || tau2 <= 0) tau2 <- 0.25
  set.seed(seed)
  boot <- vapply(seq_len(SPLIT_BOOT), function(b) {
    alpha <- pmin(pmax(exp(log(pmax(f(bm), 1e-8)) + stats::rnorm(length(bm), 0, sqrt(tau2))), 1e-8), 1e3)
    y <- matrix(stats::rnbinom(length(mu), mu = as.vector(mu), size = rep(1 / alpha, times = ncol(mu))),
                nrow(mu), dimnames = dimnames(mu))
    g <- tryCatch(evs_coarse_fit_gain(y, coldata)[["gain"]], error = function(e) NA_real_)
    message(sprintf("[bootstrap] %s %d/%d", label, b, SPLIT_BOOT)); g
  }, numeric(1))
  okb <- boot[is.finite(boot)]
  p <- if (length(okb) >= ceiling(0.8 * SPLIT_BOOT) && is.finite(obs[["gain"]])) (1 + sum(okb >= obs[["gain"]])) / (length(okb) + 1) else NA_real_
  row <- data.frame(Analysis = label, Fit_gain_observed = obs[["gain"]], k_coarse = obs[["k"]], p_coarse = obs[["p"]], Prior_variance = tau2,
                    Bootstrap_replicates = SPLIT_BOOT, Bootstrap_successful = length(okb),
                    Bootstrap_median = if (length(okb)) stats::median(okb) else NA_real_,
                    Bootstrap_max = if (length(okb)) max(okb) else NA_real_, p = p,
                    Two_populations_supported = if (is.na(p)) NA else p <= 0.05)
  split_boot_rows[[label]] <<- row
  save_csv(dplyr::bind_rows(split_boot_rows), file.path(summary_table_dir, "Table_Split_Bootstrap.csv"))
  row
}

run_split_bootstrap <- function() {
  if (SPLIT_BOOT < 1L) { extra_note("Pooled-versus-split bootstrap skipped (SEQUENCE_SPLIT_BOOT=0)."); return(invisible(NULL)) }
  for (i in seq_len(nrow(comparison_table))) {
    cmp <- comparison_table$comparison_name[i]
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    split_bootstrap(cmp, comparison_inputs[[cmp]]$count_matrix, reg$coldata, reg$analysis_results$raw_dataset$dds,
                    EXTRA_SEED + 5000L + i)
  }
  invisible(dplyr::bind_rows(split_boot_rows))
}

# ---- external validation ------------------------------------------------------------
ext_coldata <- function(samples, trt) data.frame(condition = factor(ifelse(trt, "trt", "untrt"), levels = c("untrt", "trt")),
                                                 row.names = samples)

# Every method on one external matrix: the full EVS procedure (Original and
# EVS) and the two comparators.
ext_analyse <- function(y, cd, label) {
  r <- validation_reanalysis(y, cd, label, data.frame(feature_id = rownames(y), gene_symbol = NA_character_))
  list(r = r, calls = c(list("Original (no EVS)" = r$Original, "EVS" = r$EVS), comparator_fits(y, cd)))
}

ext_summary_rows <- function(dataset, contrast, a) {
  dplyr::bind_rows(lapply(names(a$calls), function(m) {
    f <- a$calls[[m]]
    data.frame(Dataset = dataset, Contrast = contrast, Method = m, PAS_tested = nrow(f),
               k = if (m == "EVS") a$r$k else NA_integer_,
               Leading_Edge = if (m == "EVS") length(a$r$le_ids) else NA_integer_,
               BH_calls = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD), Standard = sum(f$standard_flag %in% TRUE))
  }))
}

run_external_validation <- function() {
  if (!EXTERNAL_ON) { extra_note("External validation skipped (SEQUENCE_EXTERNAL=0)."); return(invisible(NULL)) }
  summ <- list(); repl <- list()
  save_summ <- function() if (length(summ)) save_csv(dplyr::bind_rows(summ), file.path(summary_table_dir, "Table_External_Discoveries.csv"))
  # GSE100349: rat WTTS-seq, Control vs OB.
  p1 <- external_path("SEQUENCE_EXTERNAL_WTTS", "GSE100349_Expression_table_WTTS-seq_rat.txt.gz")
  if (is.na(p1)) extra_note("External GSE100349: file not found (data/GSE100349_Expression_table_WTTS-seq_rat.txt.gz)") else tryCatch({
    x <- read_external_counts(p1, "mapped reads$")
    expected <- c(sprintf("Rat-Control%d-WTTS mapped reads", 1:4), sprintf("Rat-OB%d-WTTS mapped reads", 1:4))
    if (!setequal(colnames(x), expected)) stop("unexpected sample columns: ", paste(colnames(x), collapse = ", "))
    cd <- ext_coldata(colnames(x), grepl("-OB[0-9]", colnames(x)))
    a <- ext_analyse(x, cd, "GSE100349 OB vs Control")
    summ[["GSE100349"]] <- ext_summary_rows("GSE100349 (rat WTTS-seq)", "OB vs Control (4 vs 4)", a); save_summ()
    if (SPLIT_BOOT >= 1L) split_bootstrap("GSE100349 OB vs Control", x[rowSums(x) > 0, , drop = FALSE], cd, a$r$dds0, EXTRA_SEED + 7000L)
    message("[external] GSE100349 done")
  }, error = function(e) extra_note("External GSE100349 failed: ", conditionMessage(e)))
  # GSE151173: mouse liver, wild type, ZT14 vs ZT02 (antiphase).
  p2 <- external_liver_path()
  if (is.na(p2)) extra_note("External GSE151173: file not found (data/GSE151173_PAS_RAW_Table.txt.gz)") else tryCatch({
    x <- read_external_counts(p2, "^WT[0-9]+ZT[0-9]+$")
    zt <- sub("^WT[0-9]+", "", colnames(x))
    a0 <- colnames(x)[zt == "ZT02"]; b0 <- colnames(x)[zt == "ZT14"]
    if (length(a0) != 6L || length(b0) != 6L) stop("expected six WT animals at ZT02 and at ZT14")
    full <- ext_analyse(x[, c(b0, a0)], ext_coldata(c(b0, a0), c(b0, a0) %in% b0), "GSE151173 ZT14 vs ZT02")
    summ[["GSE151173"]] <- ext_summary_rows("GSE151173 (mouse liver 3' mRNA-seq)", "WT ZT14 vs ZT02 (6 vs 6)", full); save_summ()
    rm(full)
    halves <- do.call(c, lapply(Filter(function(g) a0[1] %in% g, utils::combn(a0, 3L, simplify = FALSE)), function(ga)
      lapply(utils::combn(b0, 3L, simplify = FALSE), function(gb) list(a = ga, b = gb))))
    set.seed(EXTRA_SEED + 8000L)
    use <- if (REPL_N >= length(halves)) seq_along(halves) else sort(sample.int(length(halves), REPL_N))
    for (j in use) {
      hA <- c(halves[[j]]$b, halves[[j]]$a); hB <- c(setdiff(b0, halves[[j]]$b), setdiff(a0, halves[[j]]$a))
      A <- tryCatch(ext_analyse(x[, hA], ext_coldata(hA, hA %in% b0), sprintf("GSE151173 half A %d", j)),
                    error = function(e) { extra_note("Replication split ", j, " half A failed: ", conditionMessage(e)); NULL })
      B <- tryCatch(comparator_fits(x[, hB], ext_coldata(hB, hB %in% b0)),
                    error = function(e) { extra_note("Replication split ", j, " half B failed: ", conditionMessage(e)); NULL })
      if (is.null(A) || is.null(B)) next
      d1 <- B[["DESeq2 default"]]; e1 <- B[["edgeR robust QL"]]
      ref <- intersect(d1$feature_id[!is.na(d1$padj) & d1$padj < BH_FDR_STANDARD], e1$feature_id[!is.na(e1$padj) & e1$padj < BH_FDR_STANDARD])
      for (m in names(A$calls)) {
        f <- A$calls[[m]]
        one <- function(disc) {
          sgn <- sign(f$log2FoldChange[match(disc, f$feature_id)])
          ok <- function(g) { i <- match(disc, g$feature_id)
            !is.na(i) & is.finite(g$pvalue[i]) & g$pvalue[i] < 0.05 & sign(g$log2FoldChange[i]) == sgn }
          rp <- ok(d1) & ok(e1)
          c(n = length(disc), rec = length(intersect(disc, ref)), recovery = if (length(ref)) length(intersect(disc, ref)) / length(ref) else NA_real_,
            replicated = sum(rp), replication = if (length(disc)) mean(rp) else NA_real_)
        }
        s1 <- one(f$feature_id[f$standard_flag %in% TRUE]); s2 <- one(f$feature_id[!is.na(f$padj) & f$padj < BH_FDR_STANDARD])
        repl[[length(repl) + 1L]] <- data.frame(Split = j, Method = m, Reference_B = length(ref),
          Standard_A = s1[["n"]], Standard_recovered = s1[["rec"]], Standard_recovery = s1[["recovery"]],
          Standard_replicated = s1[["replicated"]], Standard_replication_rate = s1[["replication"]],
          BH_A = s2[["n"]], BH_recovered = s2[["rec"]], BH_recovery = s2[["recovery"]],
          BH_replicated = s2[["replicated"]], BH_replication_rate = s2[["replication"]])
      }
      save_csv(dplyr::bind_rows(repl), file.path(summary_table_dir, "Table_External_Replication_All.csv"))
      message(sprintf("[external] GSE151173 replication split %d done", j))
    }
    if (length(repl)) {
      d <- dplyr::bind_rows(repl)
      s <- do.call(rbind, lapply(split(d, d$Method), function(z) data.frame(Method = z$Method[1], Splits = nrow(z),
        Reference_B_median = stats::median(z$Reference_B), Standard_A_median = stats::median(z$Standard_A),
        Standard_recovery_mean = mean(z$Standard_recovery, na.rm = TRUE), Standard_replication_mean = mean(z$Standard_replication_rate, na.rm = TRUE),
        BH_A_median = stats::median(z$BH_A), BH_recovery_mean = mean(z$BH_recovery, na.rm = TRUE),
        BH_replication_mean = mean(z$BH_replication_rate, na.rm = TRUE))))
      save_csv(s, file.path(summary_table_dir, "Table_External_Replication.csv"))
    }
  }, error = function(e) extra_note("External GSE151173 failed: ", conditionMessage(e)))
  invisible(TRUE)
}

# ---- yeast 48-replicate benchmark -------------------------------------------------
# Saccharomyces cerevisiae wild type vs snf2 knockout, 48 biological replicates
# per condition (ENA PRJEB5348; Gierlinski et al. 2015; Schurch et al. 2016):
# gene-level counts, data/WT_raw.tsv and data/Snf2_raw.tsv (no header; gene ID
# then replicates 1-48 in order). The replicates rejected by the original
# authors are removed (WT 21, 22, 25, 28, 34, 36; snf2 6, 13, 25, 35), leaving
# 42 WT and 44 snf2 clean replicates.
#   Benchmark (SEQUENCE_YEAST_SUBSAMPLES [30]): each repetition draws 5 WT and
#     5 snf2 replicates and runs every method on them (the full EVS procedure,
#     the Original, DESeq2 default, edgeR robust QL). The truth comes from the
#     remaining, held-out replicates (37 WT, 39 snf2), so it is independent of
#     the data tested: genes at BH < 0.05 in both DESeq2 default and edgeR
#     robust QL; "large" truth additionally requires |DESeq2 log2FC| >= 1. A call
#     is false if the gene is not in the truth or its sign disagrees.
#   Null (SEQUENCE_YEAST_NULL_SPLITS [30]): 10 clean WT replicates drawn at
#     random and split 5 vs 5; every call is false.
# Tables: Table_Yeast_Benchmark_All.csv, Table_Yeast_Benchmark.csv,
#   Table_Yeast_Null_All.csv, Table_Yeast_Null.csv.
YEAST_SUBSAMPLES <- extra_int("SEQUENCE_YEAST_SUBSAMPLES", 30L)
YEAST_NULL_SPLITS <- extra_int("SEQUENCE_YEAST_NULL_SPLITS", 30L)
YEAST_BAD <- list(WT = c(21L, 22L, 25L, 28L, 34L, 36L), Snf2 = c(6L, 13L, 25L, 35L))

read_yeast <- function(name) {
  p <- external_path(paste0("SEQUENCE_YEAST_", toupper(name)), paste0(name, "_raw.tsv"))
  if (is.na(p)) stop("data/", name, "_raw.tsv not found")
  d <- utils::read.delim(p, header = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
  if (ncol(d) != 49L) stop(name, "_raw.tsv: expected a gene ID column and 48 replicate columns")
  x <- as.matrix(d[, -1]); storage.mode(x) <- "numeric"
  if (anyNA(x) || any(x < 0) || any(x != round(x))) stop(name, "_raw.tsv: counts are not non-negative integers")
  rownames(x) <- make.unique(as.character(d[[1]])); colnames(x) <- sprintf("%s_%02d", name, 1:48)
  x[, -YEAST_BAD[[name]], drop = FALSE]
}

# ROC of a score against a 0/1 truth: TPR on a fixed FPR grid (step 0.0025) and
# the area under the curve (Mann-Whitney form; ties count one half). Missing or
# non-finite scores rank last.
roc_curve <- function(score, lab, grid = seq(0, 1, by = 0.0025)) {
  score[!is.finite(score)] <- -Inf
  P <- sum(lab); N <- sum(!lab)
  if (P == 0 || N == 0) return(list(fpr = grid, tpr = rep(NA_real_, length(grid)), auc = NA_real_))
  o <- order(score, decreasing = TRUE); tp <- cumsum(lab[o]); fp <- cumsum(!lab[o])
  last <- !duplicated(score[o], fromLast = TRUE)          # one point per distinct score
  fpr <- c(0, fp[last] / N); tpr <- c(0, tp[last] / P)
  rk <- rank(score)
  auc <- (sum(rk[lab]) - P * (P + 1) / 2) / (P * N)
  list(fpr = grid, tpr = stats::approx(fpr, tpr, xout = grid, method = "constant", f = 0, ties = max, rule = 2)$y, auc = auc)
}

# Figure V4: ROC of the HBFSS score against significance alone and fold change
# alone (yeast 5-vs-5 subsamples scored against the held-out replicates), with
# the Standard, BH and HBFSS calls as operating points; and the share of calls
# that are false for each HBFSS group.
plot_yeast_roc_figure <- function() {
  f1 <- file.path(summary_table_dir, "Table_Yeast_ROC.csv"); f2 <- file.path(summary_table_dir, "Table_Yeast_HBFSS_Groups.csv")
  f3 <- file.path(summary_table_dir, "Table_Yeast_AUC.csv")
  if (!file.exists(f1) || !file.exists(f2)) return(invisible(NULL))
  r <- utils::read.csv(f1, check.names = FALSE); g <- utils::read.csv(f2, check.names = FALSE)
  au <- if (file.exists(f3)) utils::read.csv(f3, check.names = FALSE) else NULL
  if (!is.null(au)) r$Score <- paste0(r$Score, "  AUC ", sprintf("%.3f", au$AUC[match(paste(r$Method, r$Score), paste(au$Method, au$Score))]))
  op <- g[g$Call %in% c("Standard", "BH", "HBFSS"), , drop = FALSE]; op$FPR <- 1 - op$Specificity
  roc_panel <- function(xmax, ttl) {
    ggplot2::ggplot(r, ggplot2::aes(FPR, TPR, colour = Score)) + ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_point(data = op, ggplot2::aes(FPR, Sensitivity, shape = Call), inherit.aes = FALSE, size = 3) +
      ggplot2::facet_wrap(~ Method) + ggplot2::coord_cartesian(xlim = c(0, xmax)) +
      ggplot2::labs(title = ttl, x = "1 - specificity (share of unchanged genes called)", y = "Sensitivity (share of true changes found)",
                    colour = NULL, shape = "Calls") +
      ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                                                               plot.title = ggplot2::element_text(face = "bold"))
  }
  gg <- g[!g$Call %in% c("BH"), , drop = FALSE]
  gg$Call <- factor(gg$Call, levels = c("Standard", "HBFSS", "HBFSS_only", "Borderline_fold_change", "Borderline_significance", "Weak"))
  pC <- ggplot2::ggplot(gg, ggplot2::aes(Call, Share_false, fill = Method)) + ggplot2::geom_col(position = "dodge", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = Calls_median), position = ggplot2::position_dodge(0.7), vjust = -0.3, size = 3) +
    ggplot2::scale_fill_manual(values = EF_METHOD_COL) + ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::labs(title = "C  Share of calls that are false, by call (labels: median calls per subsample)", x = NULL, y = "Share false", fill = NULL) +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
                                                             legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
  ef_save(ef_combine(list(roc_panel(1, "A  ROC, full range"), roc_panel(0.05, "B  ROC, low false-positive range"), pC), 1,
                     title = "Figure V4 | Yeast 5 vs 5 against held-out truth: HBFSS score vs significance or fold change alone"),
          "Figure_V4_Yeast_ROC", 13, 17)
  invisible(TRUE)
}

run_yeast_benchmark <- function() {
  wt <- read_yeast("WT"); sn <- read_yeast("Snf2")
  if (!identical(rownames(wt), rownames(sn))) stop("WT and Snf2 gene lists differ")
  if (ncol(wt) != 42L || ncol(sn) != 44L) stop("expected 42 clean WT and 44 clean snf2 replicates")
  x <- cbind(wt, sn)
  cdf <- function(ids) ext_coldata(ids, ids %in% colnames(sn))
  set.seed(EXTRA_SEED + 9000L)
  rows <- list(); grp_rows <- list(); roc_rows <- list(); auc_rows <- list()
  for (j in seq_len(YEAST_SUBSAMPLES)) {
    s <- c(sample(colnames(wt), 5L), sample(colnames(sn), 5L)); h <- setdiff(colnames(x), s)
    ok <- tryCatch({
      tr <- comparator_fits(x[, h], cdf(h))
      d1 <- tr[["DESeq2 default"]]; e1 <- tr[["edgeR robust QL"]]
      truth <- intersect(d1$feature_id[!is.na(d1$padj) & d1$padj < 0.05], e1$feature_id[!is.na(e1$padj) & e1$padj < 0.05])
      tsign <- sign(d1$log2FoldChange[match(truth, d1$feature_id)]); names(tsign) <- truth
      big <- truth[abs(d1$log2FoldChange[match(truth, d1$feature_id)]) >= 1]
      a <- ext_analyse(x[, s], cdf(s), sprintf("Yeast subsample %d", j))
      for (m in names(a$calls)) {
        f <- a$calls[[m]]
        lf <- if ("lfc_shrunk" %in% names(f)) f$lfc_shrunk else f$log2FoldChange
        one <- function(sel) {
          ids <- f$feature_id[sel]; sg <- sign(lf[sel])
          true_call <- (ids %in% truth) & !is.na(sg) & (sg == tsign[ids]) %in% TRUE
          c(n = length(ids), fdp = if (length(ids)) mean(!true_call) else 0,
            pow = sum(true_call) / max(1, length(truth)), pow_big = sum(ids[true_call] %in% big) / max(1, length(big)))
        }
        st <- one(f$standard_flag %in% TRUE); bh <- one(!is.na(f$padj) & f$padj < BH_FDR_STANDARD)
        # HBFSS and its groups, with sensitivity (share of true changes found) and
        # specificity (share of unchanged genes not called); HBFSS views only.
        neg <- sum(!(f$feature_id %in% truth))
        spec <- function(sel) 1 - sum(sel & !(f$feature_id %in% truth)) / max(1, neg)
        if ("hbfss_flag" %in% names(f)) {
          hb <- f$hbfss_flag %in% TRUE; sd <- f$standard_flag %in% TRUE
          grp <- list(HBFSS = hb, HBFSS_only = hb & !sd, Borderline_fold_change = f$hbfss_borderline_lfc_flag %in% TRUE,
                      Borderline_significance = f$hbfss_borderline_sig_flag %in% TRUE, Weak = f$weak_significant_flag %in% TRUE,
                      Standard = sd, BH = !is.na(f$padj) & f$padj < BH_FDR_STANDARD)
          # Effect of the posterior-mean rule at unstable-mode genes: the calls
          # with the mode kept, and the calls the rule adds.
          if ("hbfss_flag_mode_only" %in% names(f)) {
            hm <- f$hbfss_flag_mode_only %in% TRUE; sm <- f$standard_flag_mode_only %in% TRUE
            grp <- c(grp, list(HBFSS_mode_only = hm, Standard_mode_only = sm,
                               HBFSS_added_by_unstable_rule = hb & !hm, Standard_added_by_unstable_rule = sd & !sm))
          }
          for (g in names(grp)) {
            o1 <- one(grp[[g]])
            grp_rows[[length(grp_rows) + 1L]] <- data.frame(Subsample = j, Method = m, Call = g, Calls = o1[["n"]],
              Share_false = o1[["fdp"]], Sensitivity = o1[["pow"]], Specificity = spec(grp[[g]]))
          }
          lab <- f$feature_id %in% truth
          scores <- list("HBFSS score (relative to its threshold)" = f$HBFSS / f$hbfss_threshold_dataset,
                         "Significance only (-log10 p)" = -log10(f$pvalue),
                         "Fold change only (|shrunken log2FC|)" = abs(f$lfc_shrunk))
          for (sc_nm in names(scores)) {
            r1 <- roc_curve(scores[[sc_nm]], lab)
            roc_rows[[length(roc_rows) + 1L]] <- data.frame(Subsample = j, Method = m, Score = sc_nm, FPR = r1$fpr, TPR = r1$tpr)
            auc_rows[[length(auc_rows) + 1L]] <- data.frame(Subsample = j, Method = m, Score = sc_nm, AUC = r1$auc)
          }
        }
        rows[[length(rows) + 1L]] <- data.frame(Subsample = j, Method = m,
          k = if (m == "EVS") a$r$k else NA_integer_, Leading_Edge = if (m == "EVS") length(a$r$le_ids) else NA_integer_,
          Truth = length(truth), Truth_large = length(big),
          Standard = st[["n"]], Standard_FDP = st[["fdp"]], Standard_power = st[["pow"]], Standard_power_large = st[["pow_big"]],
          BH = bh[["n"]], BH_FDP = bh[["fdp"]], BH_power = bh[["pow"]], BH_power_large = bh[["pow_big"]])
      }
      TRUE
    }, error = function(e) { extra_note("Yeast subsample ", j, " failed: ", conditionMessage(e)); FALSE })
    if (length(rows)) save_csv(dplyr::bind_rows(rows), file.path(summary_table_dir, "Table_Yeast_Benchmark_All.csv"))
    if (length(grp_rows)) save_csv(dplyr::bind_rows(grp_rows), file.path(summary_table_dir, "Table_Yeast_HBFSS_Groups_All.csv"))
    if (length(auc_rows)) save_csv(dplyr::bind_rows(auc_rows), file.path(summary_table_dir, "Table_Yeast_AUC_All.csv"))
    message(sprintf("[yeast] benchmark subsample %d/%d %s", j, YEAST_SUBSAMPLES, if (ok) "done" else "failed"))
  }
  if (length(rows)) {
    d <- dplyr::bind_rows(rows)
    s <- do.call(rbind, lapply(split(d, d$Method), function(z) {
      ci <- eb_interval(z$Standard_FDP)
      data.frame(Method = z$Method[1], Subsamples = nrow(z), Truth_median = stats::median(z$Truth),
                 k_median = stats::median(z$k), Standard_median = stats::median(z$Standard),
                 Standard_FDR = mean(z$Standard_FDP), Standard_FDR_lower95 = ci[1], Standard_FDR_upper95 = ci[2],
                 Standard_power = mean(z$Standard_power), Standard_power_large = mean(z$Standard_power_large),
                 BH_median = stats::median(z$BH), BH_FDR = mean(z$BH_FDP), BH_power = mean(z$BH_power),
                 BH_power_large = mean(z$BH_power_large))
    }))
    save_csv(s, file.path(summary_table_dir, "Table_Yeast_Benchmark.csv"))
  }
  if (length(grp_rows)) {
    g <- dplyr::bind_rows(grp_rows)
    save_csv(dplyr::summarise(dplyr::group_by(g, Method, Call), Subsamples = dplyr::n(), Calls_median = stats::median(Calls),
                              Share_false = mean(Share_false), Sensitivity = mean(Sensitivity), Specificity = mean(Specificity),
                              .groups = "drop"),
             file.path(summary_table_dir, "Table_Yeast_HBFSS_Groups.csv"))
  }
  if (length(roc_rows)) {
    r <- dplyr::bind_rows(roc_rows)
    save_csv(dplyr::summarise(dplyr::group_by(r, Method, Score, FPR), TPR = mean(TPR), .groups = "drop"),
             file.path(summary_table_dir, "Table_Yeast_ROC.csv"))
    a1 <- dplyr::bind_rows(auc_rows)
    save_csv(dplyr::summarise(dplyr::group_by(a1, Method, Score), Subsamples = dplyr::n(), AUC = mean(AUC), AUC_sd = stats::sd(AUC),
                              .groups = "drop"), file.path(summary_table_dir, "Table_Yeast_AUC.csv"))
  }
  # WT-only null splits.
  nr <- list()
  for (j in seq_len(YEAST_NULL_SPLITS)) {
    s <- sample(colnames(wt), 10L); cd <- ext_coldata(s, s %in% s[1:5])
    tryCatch({
      a <- ext_analyse(x[, s], cd, sprintf("Yeast null %d", j))
      for (m in names(a$calls)) {
        f <- a$calls[[m]]; pv <- f$pvalue[is.finite(f$pvalue)]
        nr[[length(nr) + 1L]] <- data.frame(Split = j, Method = m, k = if (m == "EVS") a$r$k else NA_integer_,
          Standard_calls = sum(f$standard_flag %in% TRUE), BH_calls = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD),
          Share_p_below_0.05 = mean(pv < 0.05))
      }
    }, error = function(e) extra_note("Yeast null split ", j, " failed: ", conditionMessage(e)))
    if (length(nr)) save_csv(dplyr::bind_rows(nr), file.path(summary_table_dir, "Table_Yeast_Null_All.csv"))
    message(sprintf("[yeast] null split %d/%d", j, YEAST_NULL_SPLITS))
  }
  if (length(nr)) {
    d <- dplyr::bind_rows(nr)
    save_csv(do.call(rbind, lapply(split(d, d$Method), function(z) data.frame(Method = z$Method[1], Splits = nrow(z),
      Standard_median = stats::median(z$Standard_calls), Standard_max = max(z$Standard_calls),
      Share_splits_with_no_Standard_call = mean(z$Standard_calls == 0),
      BH_median = stats::median(z$BH_calls), BH_max = max(z$BH_calls), Share_p_below_0.05_mean = mean(z$Share_p_below_0.05)))),
      file.path(summary_table_dir, "Table_Yeast_Null.csv"))
  }
  invisible(TRUE)
}

# =============================================================================
# DESIGN CHECKS AND RUN RECORDS
# =============================================================================
# Before any analysis: five distinct animals per arm, arms assigned to the right
# condition, counts non-negative integers, full-rank design (a failure stops the
# run); duplicate and near-identical sequencing libraries are screened (between-
# sample correlation of log counts >= 0.9999 is flagged, not stopped:
# independence rests on the design, one animal per sample). Per-sample reads,
# detected PASs and size factors are tabulated.
run_design_checks <- function() {
  rows <- list(); q <- list()
  add <- function(cmp, check, ok, detail = "") rows[[length(rows) + 1L]] <<- data.frame(
    Comparison = cmp, Check = check, Status = if (isTRUE(ok)) "PASS" else "FAIL", Detail = detail)
  for (i in seq_len(nrow(comparison_table))) {
    cmp <- comparison_table$comparison_name[i]; g1 <- comparison_table$group1_prefix[i]; g2 <- comparison_table$group2_prefix[i]
    cd <- meta_all[grepl(paste0("^(", g1, "|", g2, ")_"), meta_all$id), , drop = FALSE]
    tab <- table(cd$condition)
    add(cmp, "Five distinct animals per arm, arms matched to conditions",
        length(tab) == 2L && all(tab == 5L) && !anyDuplicated(cd$id) &&
          all(grepl(paste0("^", g1, "_"), cd$id[cd$condition == "trt"])) && all(grepl(paste0("^", g2, "_"), cd$id[cd$condition == "untrt"])),
        paste(names(tab), tab, collapse = "; "))
    x <- as.matrix(WTTS_Seq[, cd$id, drop = FALSE])
    add(cmp, "Counts are finite non-negative integers", all(is.finite(x)) && all(x >= 0) && all(x == round(x)))
    X <- stats::model.matrix(~ condition, data = droplevels(cd))
    add(cmp, "Design matrix has full rank", qr(X)$rank == ncol(X), sprintf("rank %d of %d", qr(X)$rank, ncol(X)))
    r <- suppressWarnings(stats::cor(log1p(x))); diag(r) <- NA
    add(cmp, "Duplicate or near-identical libraries (screen)", !anyDuplicated(t(x)) && max(r, na.rm = TRUE) < 0.9999,
        sprintf("max between-sample correlation of log counts %.4f", max(r, na.rm = TRUE)))
    y <- x[rowSums(x) > 0, , drop = FALSE]
    sf <- tryCatch(DESeq2::sizeFactors(DESeq2::estimateSizeFactors(DESeq2::DESeqDataSetFromMatrix(
      coerce_raw_count_matrix_for_deseq2(y, "design check"), colData = cd, design = ~ condition))), error = function(e) rep(NA_real_, ncol(y)))
    q[[cmp]] <- data.frame(Comparison = cmp, Sample = colnames(y), Condition = as.character(cd[colnames(y), "condition"]),
                           Total_reads = colSums(y), PAS_detected = colSums(y > 0), PAS_in_comparison = nrow(y), Size_factor = unname(sf))
  }
  d <- dplyr::bind_rows(rows)
  save_csv(d, file.path(summary_table_dir, "Table_Design_Checks.csv"))
  save_csv(dplyr::bind_rows(q), file.path(summary_table_dir, "Table_Design_Sequencing_Quality.csv"))
  hard <- d[d$Status == "FAIL" & d$Check != "Duplicate or near-identical libraries (screen)", , drop = FALSE]
  if (nrow(hard)) stop("Design check failed: ", paste(hard$Comparison, hard$Check, collapse = "; "))
  if (any(d$Status == "FAIL")) warning("Near-identical libraries flagged; see Table_Design_Checks.csv", call. = FALSE)
  invisible(d)
}

# sessionInfo, package versions, input-file checksums, settings and run time,
# and an renv lockfile (renv::restore(lockfile = "renv.lock") rebuilds the
# library; written only if renv is installed).
write_run_records <- function() {
  info_dir <- file.path(output_dir, "Run_Info"); dir.create(info_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(info_dir, "sessionInfo.txt"))
  pk <- sort(unique(c(names(utils::sessionInfo()$otherPkgs), names(utils::sessionInfo()$loadedOnly))))
  save_csv(data.frame(Package = pk, Version = vapply(pk, function(p) as.character(utils::packageVersion(p)), character(1)),
                      Source = vapply(pk, function(p) { d <- utils::packageDescription(p)
                        if (!is.null(d$biocViews)) "Bioconductor" else if (!is.null(d$Repository)) d$Repository else if (!is.null(d$RemoteType)) d$RemoteType else "other" }, character(1))),
           file.path(info_dir, "Table_Package_Versions.csv"))
  f <- unlist(input_files_used)
  save_csv(data.frame(Input = names(f), Path = unname(f), Bytes = file.size(f), MD5 = unname(tools::md5sum(f))),
           file.path(info_dir, "Table_Input_Files.csv"))
  env <- c("SEQUENCE_EVS_K_METHOD", "SEQUENCE_EVS_SHAPE", "SEQUENCE_KP_FIT_BAND", "SEQUENCE_COMPARISONS", "SEQUENCE_RANK_ON", "SEQUENCE_SHARED_PRIOR", "SEQUENCE_TREND_CENTRE", "SEQUENCE_TREND_BENCH", "SEQUENCE_EXTRA", "SEQUENCE_VALIDATION", "SEQUENCE_SIM_REPS",
           "SEQUENCE_SIM_BASE", "SEQUENCE_NULL_SPLITS", "SEQUENCE_STABILITY_SUBSETS", "SEQUENCE_SPLIT_BOOT", "SEQUENCE_EXTERNAL",
           "SEQUENCE_REPLICATION_SPLITS", "SEQUENCE_EXTERNAL_LIVER", "SEQUENCE_EXTERNAL_WTTS", "SEQUENCE_SHRINK", "SEQUENCE_YEAST", "SEQUENCE_YEAST_SUBSAMPLES", "SEQUENCE_YEAST_NULL_SPLITS")
  save_csv(data.frame(Setting = c("Build", "Started", "Finished", "Minutes", "Seed", "k method", "Shape", env),
                      Value = c(PIPELINE_BUILD, format(RUN_STARTED), format(Sys.time()),
                                sprintf("%.1f", as.numeric(difftime(Sys.time(), RUN_STARTED, units = "mins"))),
                                EXTRA_SEED, EVS_K_METHOD, EVS_SHAPE, Sys.getenv(env, "(default)"))),
           file.path(info_dir, "Table_Run_Settings.csv"))
  lock <- file.path(info_dir, "renv.lock")
  msg <- if (!requireNamespace("renv", quietly = TRUE)) "renv is not installed; no lockfile written (package versions are in Table_Package_Versions.csv)." else
    tryCatch({
      proj <- file.path(tempdir(), "sequence_renv"); dir.create(proj, showWarnings = FALSE)
      if (requireNamespace("BiocManager", quietly = TRUE)) options(repos = BiocManager::repositories())
      renv::snapshot(project = proj, library = .libPaths(), lockfile = lock, type = "all", prompt = FALSE, force = TRUE)
      if (file.exists(lock)) "renv.lock written (restore with renv::restore(lockfile = 'renv.lock'))." else "renv::snapshot did not write renv.lock."
    }, error = function(e) paste("renv::snapshot failed:", conditionMessage(e)))
  writeLines(msg, file.path(info_dir, "renv_status.txt"))
  invisible(TRUE)
}

# ---- driver ------------------------------------------------------------------

# ---- Trend-centre benchmark (SEQUENCE_TREND_BENCH=1) ---------------------------
# Original (no EVS) analysis only, run with both trend centres on the same data:
#   yeast subsamples (5 WT vs 5 snf2; truth = genes with BH < 0.05 in both DESeq2
#   default and edgeR on the held-out replicates), yeast WT-only null splits and
#   GSE151173 same-time-point null splits (every call false).
TB_SUBS <- extra_int("SEQUENCE_TB_SUBSAMPLES", 20L)
TB_NULL <- extra_int("SEQUENCE_TB_NULL", 20L)
run_trend_centre_benchmark <- function() {
  old <- TREND_CENTRE; on.exit(TREND_CENTRE <<- old, add = TRUE)
  fit_orig <- function(y, cd, label) {
    y <- coerce_raw_count_matrix_for_deseq2(y, context = label); y <- y[rowSums(y) > 0, , drop = FALSE]
    run_core_analysis(y, cd, label, data.frame(feature_id = rownames(y), gene_symbol = NA_character_), write_full = FALSE)$results
  }
  rows <- list(); out <- file.path(summary_table_dir, "Table_Trend_Centre_Benchmark_All.csv")
  add <- function(...) { rows[[length(rows) + 1L]] <<- data.frame(...); save_csv(dplyr::bind_rows(rows), out) }
  wt <- read_yeast("WT"); sn <- read_yeast("Snf2"); x <- cbind(wt, sn)
  cdf <- function(ids) ext_coldata(ids, ids %in% colnames(sn))
  set.seed(EXTRA_SEED + 9100L)
  for (j in seq_len(TB_SUBS)) tryCatch({
    s <- c(sample(colnames(wt), 5L), sample(colnames(sn), 5L)); h <- setdiff(colnames(x), s)
    tr <- comparator_fits(x[, h], cdf(h)); d1 <- tr[["DESeq2 default"]]; e1 <- tr[["edgeR robust QL"]]
    truth <- intersect(d1$feature_id[!is.na(d1$padj) & d1$padj < 0.05], e1$feature_id[!is.na(e1$padj) & e1$padj < 0.05])
    tsign <- sign(d1$log2FoldChange[match(truth, d1$feature_id)]); names(tsign) <- truth
    for (cen in c("mean", "median")) {
      TREND_CENTRE <<- cen
      f <- fit_orig(x[, s], cdf(s), sprintf("TB yeast %d %s", j, cen))
      one <- function(sel) {
        ids <- f$feature_id[sel]; ok <- (ids %in% truth) & (sign(f$lfc_shrunk[sel]) == tsign[ids]) %in% TRUE
        c(n = length(ids), fdp = if (length(ids)) mean(!ok) else 0, pow = sum(ok) / max(1, length(truth)))
      }
      st <- one(f$standard_flag %in% TRUE); bh <- one(!is.na(f$padj) & f$padj < BH_FDR_STANDARD)
      add(Benchmark = "Yeast 5 vs 5 (truth known)", Rep = j, Centre = cen, Truth = length(truth),
          Standard = st[["n"]], Standard_FDP = st[["fdp"]], Standard_power = st[["pow"]],
          BH = bh[["n"]], BH_FDP = bh[["fdp"]], BH_power = bh[["pow"]])
    }
    message(sprintf("[trend bench] yeast subsample %d/%d", j, TB_SUBS))
  }, error = function(e) extra_note("Trend bench yeast ", j, " failed: ", conditionMessage(e)))
  for (j in seq_len(TB_NULL)) tryCatch({
    s <- sample(colnames(wt), 10L); cd <- ext_coldata(s, s %in% s[1:5])
    for (cen in c("mean", "median")) {
      TREND_CENTRE <<- cen; f <- fit_orig(x[, s], cd, sprintf("TB yeast null %d %s", j, cen))
      add(Benchmark = "Yeast WT null", Rep = j, Centre = cen, Truth = 0, Standard = sum(f$standard_flag %in% TRUE),
          Standard_FDP = NA, Standard_power = NA, BH = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD), BH_FDP = NA, BH_power = NA)
    }
  }, error = function(e) extra_note("Trend bench yeast null ", j, " failed: ", conditionMessage(e)))
  p <- external_liver_path()
  if (!is.na(p)) {
    lx <- read_external_counts(p, "^WT[0-9]+ZT[0-9]+$"); zt <- sub("^WT[0-9]+", "", colnames(lx))
    for (j in seq_len(TB_NULL)) tryCatch({
      t0 <- sample(unique(zt), 1L); sm <- colnames(lx)[zt == t0]; g <- sample(sm, 3L)
      cd <- data.frame(condition = factor(ifelse(sm %in% g, "trt", "untrt"), levels = c("untrt", "trt")), row.names = sm)
      for (cen in c("mean", "median")) {
        TREND_CENTRE <<- cen; f <- fit_orig(lx[, sm], cd, sprintf("TB liver null %d %s", j, cen))
        add(Benchmark = "GSE151173 null (3 vs 3)", Rep = j, Centre = cen, Truth = 0, Standard = sum(f$standard_flag %in% TRUE),
            Standard_FDP = NA, Standard_power = NA, BH = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD), BH_FDP = NA, BH_power = NA)
      }
      message(sprintf("[trend bench] liver null %d/%d", j, TB_NULL))
    }, error = function(e) extra_note("Trend bench liver null ", j, " failed: ", conditionMessage(e)))
  } else extra_note("Trend bench: GSE151173 file not found; liver null splits skipped")
  if (length(rows)) {
    d <- dplyr::bind_rows(rows)
    summ <- do.call(rbind, lapply(split(d, list(d$Benchmark, d$Centre), drop = TRUE), function(z) data.frame(
      Benchmark = z$Benchmark[1], Centre = z$Centre[1], Reps = nrow(z),
      Standard_mean = mean(z$Standard), BH_mean = mean(z$BH),
      Standard_FDR = mean(z$Standard_FDP), BH_FDR = mean(z$BH_FDP),
      Standard_power = mean(z$Standard_power), BH_power = mean(z$BH_power),
      Reps_with_any_Standard_call = sum(z$Standard > 0))))
    save_csv(summ[order(summ$Benchmark, summ$Centre), ], file.path(summary_table_dir, "Table_Trend_Centre_Benchmark.csv"))
  }
  invisible(TRUE)
}

run_additional_analyses <- function(twas_results) {
  if (!EXTRA_ON && !TREND_BENCH) { extra_note("Additional analyses skipped (SEQUENCE_EXTRA=0)."); return(invisible(NULL)) }
  mapping <- if (is.null(twas_results)) NULL else twas_results$mapping
  twas_keys <- if (is.null(mapping)) character() else unique(mapping$gene_key[!is.na(mapping$gene_key)])
  stage <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    ok <- tryCatch({ force(expr); TRUE }, error = function(e) { extra_note(name, " FAILED: ", conditionMessage(e)); FALSE })
    if (ok) extra_note(sprintf("%s done (%.1f min)", name, (proc.time()[["elapsed"]] - t0) / 60))
    checkpoint_zips(name)
    ok
  }
  fig <- function(name, expr) tryCatch(force(expr), error = function(e) record_figure_failure(name, e))
  if (TREND_BENCH) stage("Trend-centre benchmark", run_trend_centre_benchmark())
  if (!EXTRA_ON) {
    extra_note("Additional analyses skipped (SEQUENCE_EXTRA=0).")
    writeLines(extra_status, file.path(output_dir, "Additional_Analyses_Status.txt")); return(invisible(extra_results))
  }
  stage("Comparator methods", run_comparators())
  stage("Published analysis reproduction", run_published_reproduction())
  if (stage("APA", run_apa_analysis())) fig("Figure A1 APA", plot_apa_figure(extra_results$apa, twas_keys))
  if (stage("Time course", run_time_course())) fig("Figure C1 time course", plot_time_course_figure(extra_results$time_course, twas_keys))
  if (is.null(mapping)) extra_note("3'aTWAS enrichment skipped: no ortholog mapping") else
    if (stage("3'aTWAS enrichment", run_twas_enrichment(mapping))) fig("Figure T1 3'aTWAS enrichment", plot_twas_enrichment_figure(extra_results$enrichment))
  if (VALIDATION_ON) {
    if (stage("Validation 1 simulation", run_simulation_validation())) fig("Figure V1 simulation", plot_simulation_figure(extra_results$simulation))
    stage("Validation 2 real-data null splits", run_null_split_validation())
    stage("Validation 3 leave one animal out", run_stability_validation())
    stage("Pooled-versus-split bootstrap", run_split_bootstrap())
    stage("External validation", run_external_validation())
    if (!identical(Sys.getenv("SEQUENCE_YEAST", "1"), "0") && stage("Yeast 48-replicate benchmark", run_yeast_benchmark()))
      fig("Figure V4 yeast ROC", plot_yeast_roc_figure())
  } else extra_note("Validation stages skipped (SEQUENCE_VALIDATION=0).")
  writeLines(extra_status, file.path(output_dir, "Additional_Analyses_Status.txt"))
  invisible(extra_results)
}

run_design_checks()

comparison_inputs <- lapply(seq_len(nrow(comparison_table)), function(i) {
  prepare_comparison_data(
    comparison_name = comparison_table$comparison_name[i],
    group1_prefix = comparison_table$group1_prefix[i],
    group2_prefix = comparison_table$group2_prefix[i],
    WTTS_Seq = WTTS_Seq,
    meta_all = meta_all
  )
})
names(comparison_inputs) <- comparison_table$comparison_name

failed_comparisons <- list()

for (cmp in names(comparison_inputs)) {
  message("\n=====================================================")
  message("Running comparison: ", cmp)
  message("=====================================================")

  input_obj <- comparison_inputs[[cmp]]
  out <- tryCatch(
    run_full_comparison_pipeline(
      comparison_name = input_obj$comparison_name,
      count_matrix = input_obj$count_matrix,
      coldata = input_obj$coldata,
      annot_df = OrigID_Symbol
    ),
    error = function(e) {
      failed_comparisons[[cmp]] <<- data.frame(
        comparison_name = cmp,
        error_message = conditionMessage(e),
        stringsAsFactors = FALSE
      )
      NULL
    }
  )

  if (is.null(out) && is.null(failed_comparisons[[cmp]])) {
    failed_comparisons[[cmp]] <- data.frame(
      comparison_name = cmp,
      error_message = "Comparison did not complete.",
      stringsAsFactors = FALSE
    )
  }
}

if (length(failed_comparisons) > 0L) {
  failed_df <- dplyr::bind_rows(failed_comparisons)
  writeLines(
    apply(failed_df, 1, function(x) paste(x, collapse = " | ")),
    file.path(output_dir, "Failed_Comparisons.txt")
  )
  stop("One or more comparisons failed. See Failed_Comparisons.txt.")
}

overall_summary <- build_overall_manuscript_summary()
if (nrow(overall_summary) > 0L) {
  save_csv(overall_summary, file.path(summary_table_dir, "Table_DE_Method_Counts.csv"))
}

write_methods_note()
# Split maps redrawn with the Leading Edge Standard calls as labels.
for (inp in kp_split_inputs) tryCatch({
  sig <- character(0)
  for (reg in paper_registry) {
    le_res <- reg$analysis_results$leading_edge_dataset$results
    if (is.null(le_res) || !nrow(le_res)) next
    ids_r <- as.character(le_res$feature_id)
    # the registry entry whose Leading Edge is this split (zero-count rows aside)
    if (all(ids_r %in% inp$le_ids) && length(ids_r) >= 0.95 * length(inp$le_ids))
      sig <- ids_r[le_res$standard_flag %in% TRUE]
  }
  evs_kp_split_figure(inp$z_t, inp$z_u, inp$k, inp$p, inp$n, inp$label, inp$trt_lab, inp$ctl_lab, inp$l_t, inp$l_u, inp$ids,
                      sig_ids = sig)
}, error = function(e) record_figure_failure(paste("k-p split map (Standard labels)", inp$label), e))
save_paper_volcano_panels()
save_paper_support_figures(overall_summary)

# Final analytical stage: 3'aTWAS ortholog overlap with every reported WTTS method.
twas_results <- run_twas_overlap_analysis()
checkpoint_zips("Main analysis and 3'aTWAS overlap")

# Additional analyses (validation, APA, 3'aTWAS enrichment, time course); see the section above.
extra_out <- run_additional_analyses(twas_results)

if (length(figure_failures)) save_csv(do.call(rbind, figure_failures), file.path(output_dir, "Figure_Failures.csv"))
write_run_records()

figure_zip <- create_all_figures_zip()
table_zip <- create_all_tables_zip()

# Replace the previous final output only now that the run is complete. The
# previous output is moved aside first and removed only after the new output is
# in place, so a failed rename never leaves the run without results.
previous_dir <- paste0(final_output_dir, "_previous")
if (dir.exists(previous_dir)) unlink(previous_dir, recursive = TRUE, force = TRUE)
if (dir.exists(final_output_dir) && !file.rename(final_output_dir, previous_dir))
  stop("Could not move the previous output aside; the completed run remains in ", output_dir)
if (!file.rename(output_dir, final_output_dir)) {
  if (dir.exists(previous_dir)) file.rename(previous_dir, final_output_dir)
  stop("Could not move ", output_dir, " to ", final_output_dir, "; the completed run remains there")
}
if (dir.exists(previous_dir)) unlink(previous_dir, recursive = TRUE, force = TRUE)
if (dir.exists(progress_dir)) unlink(progress_dir, recursive = TRUE, force = TRUE)
figure_zip <- file.path(final_output_dir, basename(figure_zip))
table_zip <- file.path(final_output_dir, basename(table_zip))
output_dir <- final_output_dir

cat("\n=====================================================\n")
cat("Pipeline complete.\n")
cat("Build: ", PIPELINE_BUILD, "\n", sep = "")
cat("Repository root:\n", repo_root, "\n", sep = "")
cat("Output directory:\n", output_dir, "\n", sep = "")
cat("Figure ZIP:\n", figure_zip, "\n", sep = "")
cat("Table ZIP:\n", table_zip, "\n", sep = "")
if (length(extra_status)) cat("Additional analyses:\n", paste0("  ", extra_status, collapse = "\n"), "\n", sep = "")
cat("=====================================================\n\n")

if (nrow(overall_summary) > 0L) print(overall_summary)

if (length(figure_failures)) {
  fail_df <- do.call(rbind, figure_failures)
  cat("\n*** ", nrow(fail_df), " FIGURE STEP(S) FAILED - analysis tables are complete, these figures are missing: ***\n", sep = "")
  for (i in seq_len(nrow(fail_df))) cat("  ", fail_df$Step[i], ": ", fail_df$Error[i], "\n", sep = "")
  cat("See Figure_Failures.csv\n")
} else cat("All figures generated.\n")
