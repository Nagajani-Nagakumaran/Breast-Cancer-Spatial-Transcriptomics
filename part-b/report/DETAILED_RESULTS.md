# BRCA1-associated breast fibroblast states across cohorts
## Part B — Completed research results (12 December 2026)

**Status:** All applicable core analyses, signature-exclusion and SHAP extensions, and post-audit calibration completed. Independent follow-up review found no outstanding scientific release blocker. This report does not modify the frozen protocol or results.

### Research questions and design

Aim 1 tested whether a donor-level BRCA1-associated fibroblast expression signature could be discovered in Reed (2024) and replicated in Nee (2023), with a prespecified reverse evaluation of the published Nee pre-CAF programme. After the inconclusive discovery, Aim 2 became a methodological rather than biological replication question: its target is an externally reconstructed Nee expression score, not a Reed-discovered BRCA1 signature. Aim 2 compared PCA, scVI and the FinVAE implementation of inVAE for expression-score preservation, genotype discrimination and detectable study information.

Primary eligibility: Reed 11 BRCA1 carriers and 21 average-risk, genotype-unknown reduction mammoplasty comparators (101,885 fibroblasts); Nee 9 BRCA1 carriers and 10 sequencing-confirmed noncarriers (55,153 fibroblasts). The biological unit of inference is the donor. For representation learning, a fixed sample of at most 500 cells per donor yielded 15,553 Reed and 9,375 Nee cells. Raw counts, donor metadata, embeddings and predictions remain local.

### Aim 1: biological findings

Age-adjusted donor pseudobulk negative-binomial quasi-likelihood testing with edgeR 4.10.7 retained 14,953 of 23,296 shared genes. No gene reached FDR < 0.10 (minimum FDR 0.2817); no qualifying signature was identified. Freeze 2 records inconclusive discovery, so the planned de novo Reed-to-Nee replication and its signature-specific sensitivities were not applicable. No threshold was relaxed.

The reconstructed external pre-CAF top-50 (main secondary) and top-100 (sensitivity) lists were ranked by positive log2 fold change from Nee Supplementary Table 6. Exact author ranking was not established. Both had complete gene coverage in Reed. One-sided Welch tests gave p = 0.424 and 0.383, respectively; Hedges' g = 0.082 and 0.126. Both approximate confidence intervals crossed zero. These unadjusted comparisons were inconclusive, not proof of absence. An approximate equal-variance one-sided t-test power calculation (11 vs 21, alpha 0.05, 80% power) gives minimum detectable standardized difference d ≈ 0.95; this is a design approximation, not achieved power. Whole-fibroblast pseudobulk may dilute a shift confined to a subpopulation. The result does not establish absence of pre-CAFs.

Five alternative Reed models (stroma-only, fraction adjustment, no age, parity, additional contralateral carriers) also yielded zero genes at FDR < 0.10. Gene-wide fold-change correlations of 0.916–0.989 are exploratory and do not constitute independent validation. BRCA1 versus BRCA2 (11 vs 10 donors) yielded no qualifying signature. None of four Reed subtype-composition comparisons was significant after BH adjustment. Nee composition was descriptive only (3 vs 6 sufficiently annotated donors).

### Aim 2: computational findings

Internal validation: 3 repeats of stratified five-fold donor-held-out evaluation in Reed. External: models fitted to Reed alone (FinVAE missing-fraction transfer probe) or joint unlabelled Reed/Nee representation fitting, with downstream estimators trained in Reed. Separate study-predictability experiment: five paired held-out donor folds in both cohorts, training representations on the remaining donors. Feature selection used training Reed only, 2,000 features; full latent spaces contain 20 dimensions, FinVAE invariant 15 and spurious 5. The target is the fixed reconstructed top-50 pre-CAF cell expression score, scaled using training Reed statistics. kNN regression estimates predictability of the fixed expression score; donor-mean latent logistic regression estimates exploratory genotype AUROC (mean over three repeats, each pooling held-out predictions across its five folds). Study balanced accuracy uses donor-balanced test weights.

| Representation | Internal R² | Transfer R² | Joint R² | Internal AUROC | Transfer AUROC | Joint AUROC |
| --- | --- | --- | --- | --- | --- | --- |
| PCA | 0.699 | 0.337 | 0.127 | 0.618 | 0.700 | 0.389 |
| scVI | 0.654 | 0.219 | -0.416 | 0.545 | 0.378 | 0.322 |
| inVAE_full | 0.665 | 0.439 | -0.401 | 0.502 | 0.422 | 0.322 |
| inVAE_invariant | 0.603 | 0.343 | -0.074 | 0.446 | 0.689 | 0.711 |
| inVAE_spurious | 0.274 | -0.391 | -1.105 | 0.570 | 0.256 | 0.133 |

![Signature preservation](figures/signature_preservation.png)

Internal R² differed across representations, with overlapping fold ranges; PCA exceeded the alternatives in all matched internal folds, a descriptive comparison rather than a superiority test. Joint fitting lowered score R² for every representation. External genotype point estimates are exploratory: with 9 carriers and 10 noncarriers, the no-ties random-ranking null SD of a single AUROC is sqrt(20/(12×9×10)) ≈ 0.136. The ten estimates are correlated, so this is not a multiplicity-adjusted test or an estimated distribution of their maximum. The largest point estimates have conditional intervals including 0.5. Below-chance internal AUROC (e.g. 0.446 for invariant inVAE) is compatible with sampling variability under the null in a small donor cohort; it is not evidence of systematic reverse discrimination. The joint spurious estimate was 0.133 (conditional interval 0–0.333); its mechanism is unknown. Do not reverse predictions or select a model on the basis of Nee results.

The prespecified Reed covariate-only donor classifier (age band and sampled epithelial-fraction proportion) achieved mean AUROC 0.494 (conditional 95% interval 0.290–0.696). In Nee, the reconciled age band alone, with 5/9 carriers and 4/10 noncarriers aged at least 40, gives descriptive AUROC 0.578 when older age is scored higher. This is a metadata-only diagnostic, not a trained external model. See [covariate diagnostics](tables/covariate_diagnostics.tsv).

![Exploratory genotype discrimination](figures/genotype_discrimination.png)

| Representation | Study balanced accuracy | Pooled R² | Reed R² | Nee R² |
| --- | --- | --- | --- | --- |
| PCA | 0.988 | 0.555 | 0.685 | 0.168 |
| scVI | 0.989 | 0.414 | 0.648 | -0.167 |
| inVAE_full | 0.990 | 0.514 | 0.660 | 0.071 |
| inVAE_invariant | 0.944 | 0.196 | 0.537 | -0.572 |
| inVAE_spurious | 0.852 | 0.281 | 0.466 | -0.394 |

![Study predictability and signature preservation](figures/study_tradeoff.png)

Study information remained highly detectable (invariant inVAE 94.4% balanced accuracy). FinVAE encodes held-out cells with their true study label, whereas PCA and scVI do not receive it; these are not like-for-like measures of study information recoverable from expression alone. Neither lower predictability nor the study plot defines a universally desirable representation, since study also carries biology. Lower predictability came with lower signature retention; spurious inVAE had the lowest study predictability but also fewer dimensions. Invariant inVAE had negative Nee R² in all five study-predictability folds. This study does not establish successful disentanglement or causal invariance.

### Exploratory extension 1: direct signature-feature exclusion

All 100 reconstructed pre-CAF genes were excluded from input feature selection in the same 15 Reed folds, retaining 2,000 input genes, the original top-50 target, normalization denominator and model settings. Nee was not re-evaluated. The extension was specified after core results, before extension training.

| Representation | Original R² | Excluded R² | ΔR² | Excluded AUROC |
| --- | ---: | ---: | ---: | ---: |
| PCA | 0.699 | 0.667 | -0.031 | 0.587 |
| scVI | 0.654 | 0.632 | -0.023 | 0.535 |
| inVAE_full | 0.665 | 0.630 | -0.036 | 0.482 |
| inVAE_invariant | 0.603 | 0.577 | -0.026 | 0.483 |
| inVAE_spurious | 0.274 | 0.253 | -0.021 | 0.483 |

![Signature exclusion](figures/signature_exclusion.png)

All five representations retained most of the original mean R². The reduction ranged from 0.021 to 0.036. This supports indirect predictability of the score from the remaining expression features under the tested conditions, not independence from the target (shared normalization and correlated expression remain), nor independent biological validation. All excluded-feature genotype AUROC intervals include 0.5.

### Exploratory extension 2: SHAP and attribution stability

SHAP was added through a prospective extension after the earlier exclusion specification stated it was not planned. Exact interventional SHAP for linear log-odds was calculated analytically using training donor means as background; no SHAP package was needed. Original held-out genotype classifier probabilities were reproduced (maximum discrepancy 1.11e-16). No deep representation refitting or external genotype re-evaluation was performed. PCA gene-space SHAP is a distinct feature game based on the affine composition of the PCA, scaler and classifier; it is not a redistribution of latent SHAP. Nonlinear gene-level attributions were not performed.

| Representation | Genotype top-three SHAP share | Sorted profile TV | Study linear probe BA |
| --- | ---: | ---: | ---: |
| PCA | 0.390 | 0.114 | 1.000 |
| scVI | 0.381 | 0.099 | 1.000 |
| inVAE_full | 0.360 | 0.098 | 1.000 |
| inVAE_invariant | 0.438 | 0.131 | 1.000 |
| inVAE_spurious | 0.849 | 0.171 | 0.874 |

![Study linear probe and SHAP concentration](figures/shap_summary.png)

Sorted profile TV is the mean pairwise total variation distance (half the L1 distance) between descending, unit-sum absolute attribution profiles across folds. Sorted attribution profiles describe concentration, not latent-coordinate correspondence or rotation-invariant factor identity. Three of five spurious dimensions are 60% of that space, whereas three of twenty full dimensions are 15%; concentration is not directly comparable without acknowledging dimension count. Full inVAE invariant/spurious blocks contributed 79.1%/20.9% of mean absolute SHAP for genotype, and 72.2%/27.8% for study (15/5 dimensions). Neither split establishes biological–technical disentanglement.

PCA gene attribution across 15 folds: 2,106 unique selected genes, 51 ever in a top-20 set, mean pairwise Jaccard 0.465, shared top-20 coefficient-sign agreement 0.992 across 1,320 pairwise shared-gene comparisons. Three genes appeared in all 15 top-20 sets. Their symbols were mapped from the original primary DE table, with original DE FDR included for context.

| Gene | Ensembl | Top-20 folds | Mean absolute logit SHAP | Primary DE FDR |
| --- | --- | ---: | ---: | ---: |
| HSPA1A | ENSG00000204389 | 15/15 | 0.264 | 0.906 |
| HSPA1B | ENSG00000204388 | 15/15 | 0.248 | 0.876 |
| JUN | ENSG00000177606 | 15/15 | 0.157 | 0.580 |

All three had positive classifier coefficients in all folds. These are descriptive model attributions; no gene meets primary FDR < 0.10, the genotype classifier is weak, and overlapping training sets preclude independent stability claims. No biomarker shortlist is proposed. Gene correlations and the interventional background choice affect interpretation. The direction agreement is conditional on genes shared between top-20 lists and overlapping training donors.

The original DE annotation confirms a wider immediate-early/heat-shock pattern among positively weighted genes: HSPA1A/B, JUN, FOS, FOSB, DNAJB1, DUSP1 and IER2, among others (see [annotated aggregate SHAP table](tables/shap_gene_annotation.tsv)). Dissociation can induce Fos/Jun and heat-shock expression (van den Brink et al., 2017; Denisenko et al., 2020). Carrier status coincides with surgery type in the primary Reed contrast, so tissue handling and processing stress are plausible alternative explanations. No processing times or independent stress intervention were measured here; this pattern neither proves a handling effect nor excludes real biological stress. No gene is a validated BRCA1 marker.

The separate donor-mean linear study probe achieved mean held-out balanced accuracy of 1.0 in PCA, scVI, full and invariant inVAE, and 0.874 in spurious inVAE. This is not the original cell-level kNN study probe and is not external validation. It reinforces that study-associated information is readily recoverable, not that all such information is technical or causal. inVAE was study-conditioned in this experiment.

Numerical amendment: the first run stopped at a 2.75e-5 gene-logit discrepancy against a 2e-5 tolerance. Gene donor means were recomputed in float64, with a separate affine additivity gate of 1e-9 and original-logit comparison gate of 1e-4. Final maximum errors: original logit 2.68e-5, affine additivity 9.77e-15, latent additivity 2.66e-15 (from full-precision TSV; original local JSON rounded some errors to zero; the report JSON restores full precision from the TSV). The classifier probability gate remained 1e-6. No original model predictions were changed. See the amendment in `../AIM2_SHAP_SPEC.md`.

### Post-audit calibration: global expression summaries

After the independent audit, a separately specified calibration (commit `529ea93`) used the same 15 Reed folds and training-only score scaling. A kNN regressor using only log1p shared-gene UMI totals and log1p detected shared genes achieved mean donor-balanced R² = 0.217 (range −0.378 to 0.332); the constant training-mean predictor achieved −0.029. PCA, scVI, full and invariant inVAE exceeded the QC baseline in every matched fold; the spurious block exceeded it in 10/15. Mean differences were 0.481, 0.437, 0.448, 0.386 and 0.056 respectively. This is a descriptive post-audit calibration, not a test of significance or specificity. Global summaries are not purely technical, and the target shares the same counts and normalization. No Nee expression access or model retraining was needed. See [calibration summary](tables/calibration_summary.json) and [fold results](tables/calibration_folds.tsv).

### Limitations and interpretation

- Reed ages span 27–52 in carriers and 19–65 in controls; the age-adjusted linear model assumes a common linear age relationship with limited overlap at the extremes. Surgical procedure is confounded with carrier group; study also differs in chemistry, enrichment, clinical history and recruitment. Reed controls are not confirmed genetic noncarriers. These designs cannot isolate genotype causality.
- A small number of independent donors limits statistical precision despite many cells. Resampled folds overlap; conditional AUROC bootstrap intervals do not include representation refitting uncertainty. The external cohorts have distinct score distributions; internal/external R² differences are descriptive, not controlled robustness estimates.
- The reconstructed signature comes from Nee, not an independent biological target in Nee. Many signature genes were model inputs (36–40/50 in internal PCA, 39/50 in external evaluation, 38–40/50 in the study experiment). Score retention is not proof of independent biological discovery. The subsequent feature-exclusion sensitivity retained the original library-size normalization, so direct feature exclusion does not imply statistical independence.
- Model covariates and dimensionality differ: FinVAE’s encoder concatenates expression and available age/fraction or study covariates at training and inference, even with inject_covar_in_latent=False. Latents may therefore directly reflect covariates. Binary auxiliary variables with limited support cannot establish identifiability of the 15/5-dimensional partition; genotype was deliberately excluded and the blocks are covariate-informed, not certified biological/technical factors. PCA and scVI do not receive these covariates. PCA also operates in the same log-normalised space as the target, while the VAEs model counts; scaling latent dimensions changes geometry. The original experiments lacked a simple global-expression calibration; the post-audit calibration above provides a reference but does not establish score specificity. Reed-only inVAE uses missing fraction at Nee inference; joint inVAE changes the nominated spurious covariate as well as the data. This is not a benchmark against batch-conditioned scVI or evidence of optimal architectures. Forty epochs do not establish convergence. The original scVI fold-level training ELBO decreased by a mean of 21.4% (range 20.1–22.9%; [endpoints](tables/scvi_training_endpoints.tsv)); full internal inVAE loss curves were not exported. Loss trends are not evidence of generalisation.
- Lower study predictability does not prove removal of purely technical information, because study also represents biological differences. Exploratory SHAP describes fitted prediction behavior, not biomarkers or causal effects.
- A model cannot be recommended for clinical prediction from these results. External AUROC estimates are exploratory, small-sample and conditional.

### Conclusion

Under the fixed configurations, a fixed expression score remained predictable from latent neighbourhoods, but genotype discrimination remained uncertain and cross-study variation strongly persisted. No method was consistently superior across all tasks. This illustrates the need to assess biological retention, domain shift and prediction separately, and not infer successful invariance from a single favourable metric.

### Reproducibility

- Freeze 1: `449b1e147dc816db96d91a8aaf53a4adde945a86`
- Freeze 2: `e5d7ad96f83227e1daf25f168c025f55148b2edb`
- Study experiment: `332cc012cd2e6fc44e7808a9810695404fabff43`
- Signature-exclusion experiment: `9521c31663a3ef41cc26acbe40bd147d72464c82`
- SHAP numerical amendment and run: `fb75335a7a3bb3e950ebb89c08bbe2f42627163e`
- inVAE source revision: `6264e24701f9921bdb9830358aff801770f82ea1`
- Source result hashes are in [source_checksums.tsv](source_checksums.tsv). Numeric tables in [tables/](tables/) are aggregate outputs only. The full local run artifacts are not included.
- The analysis specifications, environment definitions and scripts 00–14 document the original workflow; scripts 15–19 document calibration and release checks. [Aim 1](../notebooks/01_biological_results.ipynb) and [Aim 2](../notebooks/02_representation_learning.ipynb) notebooks independently summarize the committed aggregate tables, without refitting models. Eligibility regeneration has passed semantic comparison on actual metadata; source hashes and sanitized environment records are in [DATA.md](../DATA.md). See [REPRODUCE.md](../REPRODUCE.md) for release execution and limits, and [AUDIT_RESPONSE.md](../AUDIT_RESPONSE.md) for the independent audit response. A full fresh rerun remains unverified. The original Part A release is unchanged.
- Report verification: aggregate results and fold averages were checked against supplied result archives; no independent refitting or access to individual donor predictions was performed for this report. SHAP probability reproduction is reported from the local script checks. Gene top-set pairwise overlaps cannot be independently reconstructed from the aggregate gene export.

### Source references

- Reed et al. (2024), Human Breast Cell Atlas dataset `ihbca-v1-reed-2024-r1.h5ad`.
- Nee et al. (2023), *Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis*, Nature Genetics. [Article](https://www.nature.com/articles/s41588-023-01298-x); supplementary Table 6 reconstruction documented in `../reference/nee_precaf_SOURCE.md`.
- van den Brink et al. (2017), [Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations](https://doi.org/10.1038/nmeth.4437).
- Denisenko et al. (2020), [Systematic assessment of tissue dissociation and storage biases](https://pmc.ncbi.nlm.nih.gov/articles/PMC7265231/).
- Original inVAE implementation: [theislab/inVAE](https://github.com/theislab/inVAE), pinned revision above.
