# Spatial and Single-Cell Transcriptomics in Breast Cancer

**Nagajani Nagakumaran** | Independent computational biology research

This project investigates transcriptional heterogeneity in breast cancer and BRCA1-associated cancer predisposition, combining spatial transcriptomics, statistical genomics, deep generative models and interpretable machine learning.

[Rendered research reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/)

## Part A — Spatial Organisation of the Breast Tumour Microenvironment

**4,898 tissue spots · 36,601 gene features · 13 spatial clusters**

Analysed a human invasive ductal carcinoma section using [10x Genomics Visium](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard) to characterise regional transcriptional heterogeneity and assess how analytical choices influence spatial interpretation.

**Methods:** Spot-level quality control, SCTransform, PCA, Louvain clustering, marker analysis, molecular programme scoring, Moran's I and sensitivity analyses.

### Key findings

- Identified 13 transcriptional clusters and five descriptively enriched molecular programmes, including myeloid-associated, fibroblast/ECM, matrix remodelling, hypoxia-associated and secretory-associated expression.
- Detected positive spatial autocorrelation in all 1,000 screened genes under two spatial weightings (BH-adjusted p < 0.05; rank correlation ρ = 0.982).
- Investigated depth-dependent differences between raw and SCT-corrected gene detection and assessed clustering sensitivity to QC filtering (adjusted Rand index 0.932–0.939), normalisation and estimator choice.

| Spatial clustering | Molecular programmes |
|---|---|
| ![Spatial clusters and UMAP](part-a/figures/main/figure_02_spatial_clusters.png) | ![Molecular programme scores](part-a/figures/main/figure_04_spatial_programmes.png) |

Findings describe mixed-spot expression patterns within a single tumour section, not individual cell identities or population-level effects.

**Tools:** R, Seurat, sctransform, glmGamPoi, ape, Quarto.

[Full analysis](part-a/README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Notebooks](part-a/notebooks/) · [Figures](part-a/figures/) · [Results](part-a/results/) · [R code](part-a/R/)

## Part B — BRCA1-Associated Fibroblast States and Cross-Cohort Representation Learning

**157,038 fibroblasts · 51 donors · 2 independent cohorts**

Investigated BRCA1-associated transcriptional variation in non-malignant breast fibroblasts from the [integrated Human Breast Cell Atlas](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets), comparing linear and deep generative representations using donor-held-out validation and cross-cohort transfer.

**Methods:** Age-adjusted donor-level pseudobulk edgeR, external pre-CAF expression scoring, PCA, scVI, inVAE, signature-gene exclusion, QC calibration and exact analytical SHAP.

### Key findings

- Tested 14,953 genes in the Reed cohort; none met the prespecified FDR < 0.10 threshold. A reconstructed external pre-CAF signature provided a fixed expression target for the representation-learning analysis.
- Compared models on 15,553 sampled Reed cells: PCA achieved donor-balanced mean R² = 0.699, scVI 0.654 and full inVAE 0.665, against 0.217 for a QC-only baseline. PCA retained R² = 0.667 after excluding all 100 reference genes from the model inputs.
- In Reed-to-Nee transfer, full inVAE achieved R² = 0.439 with missing fraction metadata; study identity remained predictable in the study-conditioned invariant representation (balanced accuracy 0.944 in the separate study-prediction analysis). HSPA1A, HSPA1B and JUN ranked among the top 20 PCA classifier SHAP features in all 15 internal folds, motivating investigation of stress-related confounding.

| Expression-score predictability | Signature-gene exclusion |
|---|---|
| ![Representation learning comparison](part-b/report/figures/signature_preservation.png) | ![Reference-gene exclusion](part-b/report/figures/signature_exclusion.png) |

Expression-score predictability did not establish reliable genotype discrimination, validated biomarkers or causal invariance.

**Tools:** Python, R, AnnData, scikit-learn, edgeR, PyTorch, scVI, inVAE.

[Full analysis](part-b/README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-b) · [Notebooks](part-b/notebooks/) · [Figures](part-b/report/figures/) · [Results](part-b/report/tables/) · [Python and R code](part-b/scripts/)

---

[Part A reproducibility](REPRODUCIBILITY.md) · [Part B protocol](part-b/PROTOCOL.md) · [Part B detailed results](part-b/report/DETAILED_RESULTS.md) · [Research releases](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases)
