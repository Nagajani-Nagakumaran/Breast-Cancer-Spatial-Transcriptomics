# BRCA1-associated fibroblast states and cross-cohort representation learning

[Research portfolio](../README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-b) · [Part B release](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases/tag/part-b-v1.0)

[Biological notebook](notebooks/01_biological_results.ipynb) ([HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/part-b/01_biological_results.html)) · [Computational notebook](notebooks/02_representation_learning.ipynb) ([HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/part-b/02_representation_learning.html))

## Research objective

Investigate BRCA1-associated fibroblast transcriptional variation and compare how linear and deep generative representations capture expression scores, transfer across cohorts and retain study-associated information.

## Dataset

Two studies from the [integrated Human Breast Cell Atlas (iHBCA)](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets), comprising 157,038 fibroblasts from 51 eligible donors. Representation learning used 24,928 sampled cells, with a maximum of 500 per donor.

| Cohort | BRCA1 carriers | Comparators | Fibroblasts |
|---|---:|---:|---:|
| Reed et al. (2024) | 11 | 21 | 101,885 |
| Nee et al. (2023) | 9 | 10 | 55,153 |

## Computational workflow

| Analysis | Methods and implementation |
|---|---|
| [Donor-level transcriptomics](scripts/02_reed_edger.R) | Age-adjusted edgeR pseudobulk analysis, TMM normalisation and quasi-likelihood testing |
| [Expression scoring](scripts/03_reevaluate_precaf.R) | External pre-CAF reference score and donor-level comparison |
| [Representation learning](notebooks/02_representation_learning.ipynb) | PCA, scVI and inVAE/FinVAE; 20-dimensional full latent spaces |
| [Cross-cohort evaluation](scripts/11_aim2_external.py) | Repeated donor-held-out validation, Reed-to-Nee transfer and joint unlabelled fitting |
| [Sensitivity and calibration](scripts/13_aim2_signature_exclusion.py) | Exclusion of 100 reference genes and comparison with a two-feature QC baseline |
| [Model interpretation](scripts/14_aim2_shap.py) | Exact interventional logit SHAP and affine PCA gene-space attribution |

## Principal findings

- **Donor-level expression:** evaluated 14,953 genes and alternative cohort definitions. As no gene met the prespecified discovery threshold (FDR < 0.10), a reconstructed external pre-CAF score provided a fixed target for the subsequent computational investigation.
- **Expression-score predictability:** PCA achieved mean donor-balanced R² of 0.699 versus 0.217 for the QC-only baseline. PCA, scVI and full/invariant inVAE exceeded this baseline in all 15 matched folds.
- **Feature exclusion and transfer:** excluding all 100 reference genes retained R² of 0.667 for PCA and 0.630 for full inVAE. Full inVAE achieved R² of 0.439 in the Reed-to-Nee missing-fraction transfer probe, while joint fitting reduced predictability across representations.
- **Domain information and interpretation:** study identity remained detectable in the covariate-conditioned invariant inVAE block (balanced accuracy 0.944). HSPA1A, HSPA1B and JUN ranked among the top 20 PCA SHAP features in all 15 folds, identifying a recurring stress-associated pattern for further investigation.

| Expression-score predictability | Signature-gene exclusion |
|---|---|
| ![Representation learning results](report/figures/signature_preservation.png) | ![Signature exclusion comparison](report/figures/signature_exclusion.png) |
| Genotype discrimination | Study identity and expression-score predictability |
| ![Genotype classification](report/figures/genotype_discrimination.png) | ![Study predictability comparison](report/figures/study_tradeoff.png) |

**Analytical SHAP**

![SHAP attribution summary](report/figures/shap_summary.png)

[All Part B figures](report/figures/) · [Result tables](report/tables/)

Donor-held-out evaluation, external transfer, calibration and attribution were used to distinguish expression-score predictability from genotype discrimination and study variation. Genotype prediction remained exploratory; surgical confounding and limited covariate variation constrain biological interpretation.

**Technical stack:** Python, R, AnnData/HDF5, NumPy, pandas, SciPy, scikit-learn, edgeR, scVI, PyTorch, inVAE and Git.

[Results and figures](report/README.md) · [Analysis code](scripts/) · [Technical documentation](report/DETAILED_RESULTS.md)

Research records: [Protocol](PROTOCOL.md) · [Data sources](DATA.md) · [Technical documentation](REPRODUCE.md) · [Audit response](AUDIT_RESPONSE.md).
