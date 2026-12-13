# BRCA1-associated breast fibroblast states: research results

## Study design

Donor-level analysis of 157,038 fibroblasts from 51 eligible donors in Reed (2024) and Nee (2023), with representation learning on 24,928 sampled cells. Biological discovery criteria were fixed before differential expression.

## 1. Donor-level transcriptomics

Age-adjusted pseudobulk edgeR (negative-binomial quasi-likelihood, TMM normalisation and BH correction) tested 14,953 genes. The primary Reed contrast did not meet the FDR < 0.10 discovery threshold (minimum FDR 0.282); five alternative Reed analyses and a BRCA1–BRCA2 comparison supported the same discovery decision. An externally reconstructed Nee pre-CAF score provided a fixed target for representation learning. Its Reed donor-level comparisons yielded small estimated effects (top 50: Hedges' g = 0.082, p = 0.424; top 100: g = 0.126, p = 0.383). Subtype composition was also evaluated at donor level.

## 2. Representation learning and cross-cohort transfer

PCA, scVI and inVAE (FinVAE; 15 invariant and 5 spurious dimensions) were evaluated using 2,000 training-selected genes, three repeats of five-fold donor-held-out validation and an external Nee cohort. kNN regression assessed expression-score predictability; donor-mean latent logistic regression assessed genotype discrimination.

| Representation | Internal R² | Reed-to-Nee R² | Joint R² | Internal AUROC |
|---|---:|---:|---:|---:|
| PCA | 0.699 | 0.337 | 0.127 | 0.618 |
| scVI | 0.654 | 0.219 | −0.416 | 0.545 |
| inVAE full | 0.665 | 0.439 | −0.401 | 0.502 |
| inVAE invariant | 0.603 | 0.343 | −0.074 | 0.446 |
| inVAE spurious | 0.274 | −0.391 | −1.105 | 0.570 |

![Expression-score predictability](figures/signature_preservation.png)

PCA, scVI and full/invariant inVAE exceeded the QC-only baseline (R² = 0.217; UMI totals and detected genes) in all 15 matched folds. To assess direct dependence on signature genes, all 100 reference genes were excluded from model inputs: mean R² decreased by only 0.021–0.036 across representations (PCA: 0.667; full inVAE: 0.630). Shared normalisation was retained; this evaluates score predictability rather than biological specificity.

Full inVAE achieved transfer R² of 0.439 in a missing-fraction inference probe, while PCA led the internal comparison. Joint unlabelled fitting reduced R² across representations, distinguishing within-cohort performance from transfer behaviour. Genotype prediction was assessed separately; all internal conditional AUROC intervals included 0.5, consistent with limited donor-level precision.

![Study-associated information](figures/study_tradeoff.png)

Separate study-prediction experiments quantified domain information: invariant inVAE achieved study balanced accuracy of 0.944. FinVAE receives study identity during encoding in this experiment, unlike PCA and scVI. The comparison characterises the fitted representations rather than establishing causal invariance.

## 3. Model interpretation

Exact interventional SHAP was calculated on logistic-regression logits, with an affine PCA transformation enabling gene-space attribution. HSPA1A, HSPA1B and JUN appeared among the top 20 features in all 15 folds (mean pairwise top-20 Jaccard similarity: 0.465). The heat-shock and immediate-early gene pattern motivated a plausible tissue-handling explanation, given the association between genotype group and surgical procedure in Reed. These are model attributions, not validated BRCA1 biomarkers.

![Attribution analysis](figures/shap_summary.png)

## Scientific contribution

The analysis separates expression-score predictability, genotype discrimination and study-associated variation. Donor-held-out evaluation, feature exclusion, simple reference baselines and gene-space attribution were used to examine these distinct outcomes. Donor numbers, surgical confounding and limited inVAE covariate variation constrain biological inference; the study identifies specific directions for further validation rather than establishing a diagnostic classifier.

[Biological notebook](../notebooks/01_biological_results.ipynb) · [Computational notebook](../notebooks/02_representation_learning.ipynb) · [Full technical results](DETAILED_RESULTS.md) · [Aggregate tables](tables/)
