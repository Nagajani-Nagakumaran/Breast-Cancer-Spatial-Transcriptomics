# BRCA1-associated breast fibroblast states across cohorts
## Part B — Core research results (12 December 2026)

**Status:** All applicable core analyses completed. Exploratory signature-exclusion and SHAP experiments were not performed. This report does not modify the frozen protocol or results.

### Research questions and design

Aim 1 tested whether a donor-level BRCA1-associated fibroblast expression signature could be discovered in Reed (2024) and replicated in Nee (2023), with a prespecified reverse evaluation of the published Nee pre-CAF programme. Aim 2 compared PCA, scVI and the FinVAE implementation of inVAE for expression-score preservation, genotype discrimination and detectable study information.

Primary eligibility: Reed 11 BRCA1 carriers and 21 average-risk, genotype-unknown reduction mammoplasty comparators (101,885 fibroblasts); Nee 9 BRCA1 carriers and 10 sequencing-confirmed noncarriers (55,153 fibroblasts). The biological unit of inference is the donor. For representation learning, a fixed sample of at most 500 cells per donor yielded 15,553 Reed and 9,375 Nee cells. Raw counts, donor metadata, embeddings and predictions remain local.

### Aim 1: biological findings

Age-adjusted donor pseudobulk negative-binomial quasi-likelihood testing with edgeR 4.10.7 retained 14,953 of 23,296 shared genes. No gene reached FDR < 0.10 (minimum FDR 0.2817); no qualifying signature was identified. Freeze 2 records inconclusive discovery, so the planned de novo Reed-to-Nee replication and its signature-specific sensitivities were not applicable. No threshold was relaxed.

The reconstructed external pre-CAF top-50 (main secondary) and top-100 (sensitivity) lists were ranked by positive log2 fold change from Nee Supplementary Table 6. Exact author ranking was not established. Both had complete gene coverage in Reed. One-sided Welch tests gave p = 0.424 and 0.383, respectively; Hedges' g = 0.082 and 0.126. Both approximate confidence intervals crossed zero. These unadjusted comparisons were inconclusive, not proof of absence.

Five alternative Reed models (stroma-only, fraction adjustment, no age, parity, additional contralateral carriers) also yielded zero genes at FDR < 0.10. Gene-wide fold-change correlations of 0.916–0.989 are exploratory and do not constitute independent validation. BRCA1 versus BRCA2 (11 vs 10 donors) yielded no qualifying signature. None of four Reed subtype-composition comparisons was significant after BH adjustment. Nee composition was descriptive only (3 vs 6 sufficiently annotated donors).

### Aim 2: computational findings

Internal validation: 3 repeats of stratified five-fold donor-held-out evaluation in Reed. External: models fitted to Reed alone (FinVAE missing-fraction transfer probe) or joint unlabelled Reed/Nee representation fitting, with downstream estimators trained in Reed. Separate study-predictability experiment: five paired held-out donor folds in both cohorts, training representations on the remaining donors. Feature selection used training Reed only, 2,000 features; full latent spaces contain 20 dimensions, FinVAE invariant 15 and spurious 5. The target is the fixed reconstructed top-50 pre-CAF cell expression score, scaled using training Reed statistics. kNN regression estimates score retention; donor-mean latent logistic regression estimates exploratory genotype AUROC. Study balanced accuracy uses donor-balanced test weights.

| Representation | Internal R² | Transfer R² | Joint R² | Internal AUROC | Transfer AUROC | Joint AUROC |
| --- | --- | --- | --- | --- | --- | --- |
| PCA | 0.699 | 0.337 | 0.127 | 0.618 | 0.700 | 0.389 |
| scVI | 0.654 | 0.219 | -0.416 | 0.545 | 0.378 | 0.322 |
| inVAE_full | 0.665 | 0.439 | -0.401 | 0.502 | 0.422 | 0.322 |
| inVAE_invariant | 0.603 | 0.343 | -0.074 | 0.446 | 0.689 | 0.711 |
| inVAE_spurious | 0.274 | -0.391 | -1.105 | 0.570 | 0.256 | 0.133 |

![Signature preservation](figures/signature_preservation.png)

PCA retained the most signature information internally; full inVAE achieved the highest Reed-only external R² under the tested policies. Joint fitting lowered signature R² for every representation. PCA had the highest point estimate of Reed-only external genotype AUROC (0.700), and invariant inVAE had the highest joint estimate (0.711). Neither established reliable above-chance discrimination: both conditional intervals include 0.5. Do not reverse predictions or select a model on the basis of Nee results. The joint spurious AUROC was strongly reversed (0.133; conditional interval 0–0.333), a directional transfer failure, not evidence for a successful classifier.

![Exploratory genotype discrimination](figures/genotype_discrimination.png)

| Representation | Study balanced accuracy | Pooled R² | Reed R² | Nee R² |
| --- | --- | --- | --- | --- |
| PCA | 0.988 | 0.555 | 0.685 | 0.168 |
| scVI | 0.989 | 0.414 | 0.648 | -0.167 |
| inVAE_full | 0.990 | 0.514 | 0.660 | 0.071 |
| inVAE_invariant | 0.944 | 0.196 | 0.537 | -0.572 |
| inVAE_spurious | 0.852 | 0.281 | 0.466 | -0.394 |

![Study predictability and signature preservation](figures/study_tradeoff.png)

Study information remained highly detectable (invariant inVAE 94.4% balanced accuracy). Lower predictability came with lower signature retention; spurious inVAE had the lowest study predictability but also fewer dimensions. Invariant inVAE had negative Nee R² in all five study-predictability folds. This study does not establish successful disentanglement or causal invariance.

### Limitations and interpretation

- Surgical procedure is confounded with carrier group; study also differs in chemistry, enrichment, clinical history and recruitment. Reed controls are not confirmed genetic noncarriers. These designs cannot isolate genotype causality.
- A small number of independent donors limits statistical precision despite many cells. Resampled folds overlap; conditional AUROC bootstrap intervals do not include representation refitting uncertainty. The external cohorts have distinct score distributions; internal/external R² differences are descriptive, not controlled robustness estimates.
- The reconstructed signature comes from Nee, not an independent biological target in Nee. Many signature genes were model inputs (36–40/50 in internal PCA, 39/50 in external evaluation, 38–40/50 in the study experiment). Score retention is not proof of independent biological discovery. No signature-exclusion sensitivity was performed.
- Model covariates and dimensionality differ: inVAE receives age and fraction or study, whereas scVI is unconditioned. Reed-only inVAE uses missing fraction at Nee inference; joint inVAE changes the nominated spurious covariate as well as the data. This is not a benchmark against batch-conditioned scVI or evidence of optimal architectures. Forty epochs do not establish convergence.
- Lower study predictability does not prove removal of purely technical information, because study also represents biological differences. SHAP was not performed and no gene-attribution claim is made.
- A model cannot be recommended for clinical prediction from these results. External AUROC estimates are exploratory, small-sample and conditional.

### Conclusion

Under the fixed configurations, representation learning preserved aspects of a defined fibroblast expression programme, but genotype discrimination remained uncertain and cross-study variation strongly persisted. No method was consistently superior across all tasks. This demonstrates the need to assess biological retention, domain shift and prediction separately, and not infer successful invariance from a single favourable metric.

### Reproducibility

- Freeze 1: `449b1e147dc816db96d91a8aaf53a4adde945a86`
- Freeze 2: `e5d7ad96f83227e1daf25f168c025f55148b2edb`
- Study experiment: `332cc012cd2e6fc44e7808a9810695404fabff43`
- inVAE source revision: `6264e24701f9921bdb9830358aff801770f82ea1`
- Source result hashes are in [source_checksums.tsv](source_checksums.tsv). Numeric tables in [tables/](tables/) are aggregate outputs only. The full local run artifacts are not included.
- The analysis specifications, environment definitions and scripts 00–12 in the repository document the workflow. The original Part A release is unchanged.
- Report verification: aggregate results and fold averages were checked against supplied result archives; no refitting of models or donor-level prediction verification was performed for this report.

### Source references

- Reed et al. (2024), Human Breast Cell Atlas dataset `ihbca-v1-reed-2024-r1.h5ad`.
- Nee et al. (2023), *Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis*, Nature Genetics. [Article](https://www.nature.com/articles/s41588-023-01298-x); supplementary Table 6 reconstruction documented in `../reference/nee_precaf_SOURCE.md`.
- Original inVAE implementation: [theislab/inVAE](https://github.com/theislab/inVAE), pinned revision above.
