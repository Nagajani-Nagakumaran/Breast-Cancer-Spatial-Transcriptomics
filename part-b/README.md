# BRCA1-associated breast fibroblast states

Independent computational biology project investigating fibroblast transcriptional variation and cross-cohort representation learning in the integrated Human Breast Cell Atlas (iHBCA).

## Research design

| Cohort | BRCA1 carriers | Comparators | Fibroblasts |
|---|---:|---:|---:|
| Reed (2024) | 11 | 21 | 101,885 |
| Nee (2023) | 9 | 10 | 55,153 |

**Aim 1 — Transcriptomics:** donor-level pseudobulk differential expression, external pre-CAF score evaluation and fibroblast subtype composition.

**Aim 2 — Representation learning:** PCA, scVI and inVAE/FinVAE; donor-held-out validation, cross-cohort transfer, feature exclusion and analytical SHAP on 24,928 sampled cells.

## Principal findings

- **Donor-level analysis:** tested 14,953 genes using age-adjusted edgeR. The primary contrast did not meet the prespecified discovery criterion; an external pre-CAF score provided a fixed target for subsequent computational analysis.
- **Expression-score predictability:** PCA achieved mean R² of 0.699 versus 0.217 for a two-feature QC baseline. PCA, scVI and full/invariant inVAE exceeded that baseline in all 15 matched folds.
- **Feature exclusion:** after removing all 100 reference signature genes from model inputs, PCA retained R² of 0.667 and full inVAE retained 0.630, indicating score-related information beyond direct inclusion of signature genes.
- **Cross-cohort evaluation:** full inVAE achieved R² of 0.439 in the Reed-to-Nee transfer probe. Separate study-prediction experiments quantified residual study information in the learned representations.
- **Gene-level interpretability:** exact logit SHAP identified HSPA1A, HSPA1B and JUN among the top 20 PCA classifier features in all 15 folds, motivating a tissue-processing confounding hypothesis rather than a biomarker claim.

## Results and implementation

[Biological notebook](notebooks/01_biological_results.ipynb) · [Computational notebook](notebooks/02_representation_learning.ipynb) · [Research results](report/README.md) · [Analysis code](scripts/)

**Technical stack:** Python, R, AnnData/HDF5, NumPy, pandas, SciPy, scikit-learn, edgeR, scVI, PyTorch, inVAE, analytical SHAP and Git.

[Research protocol](PROTOCOL.md) · [Data sources](DATA.md) · [Technical results](report/DETAILED_RESULTS.md)
