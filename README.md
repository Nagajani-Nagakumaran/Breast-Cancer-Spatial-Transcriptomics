# Spatial and Single-Cell Transcriptomics in Breast Cancer

**Nagajani Nagakumaran** | Independent computational biology research

Investigating transcriptional heterogeneity in breast cancer and BRCA1-associated cancer predisposition through spatial statistics, donor-level genomics, deep generative representation learning and explainable machine learning.

[**Rendered research reports**](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/)

## Part A — Spatial Organisation of the Breast Tumour Microenvironment

**4,898 tissue spots · 36,601 gene features · 13 transcriptional clusters**

Analysed a human invasive ductal carcinoma section profiled with [10x Genomics Visium](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard) to characterise regional gene-expression programmes and distinguish spatial biological patterns from technical variation.

**Computational methods:** Regularised negative-binomial normalisation (SCTransform v2), PCA, graph-based Louvain clustering, marker analysis, molecular programme scoring, spatial autocorrelation and multi-workflow sensitivity analysis.

### Results

- **Spatial organisation:** Identified 13 transcriptional clusters and five descriptively enriched programmes, including myeloid-associated, fibroblast/ECM, matrix remodelling, hypoxia-associated and secretory-associated expression.
- **Marker specificity:** Compared raw UMI detection with SCT-corrected expression to identify depth-dependent discrepancies and select representative cluster markers.
- **Spatial statistics:** All 1,000 screened genes exhibited positive Moran's I under neighbourhood and inverse-distance-squared weighting (BH-adjusted p < 0.05; rank correlation ρ = 0.982). Spatial QC metrics were also strongly autocorrelated, informing interpretation of the gene-expression maps.
- **Analytical sensitivity:** Alternative QC filters produced adjusted Rand indices of 0.932–0.939 relative to the primary clustering, compared with 0.529 for log-normalisation. Cluster-level Jaccard matching identified regions sensitive to workflow choice.

| Transcriptional clustering and tissue architecture | Spatial molecular programmes |
|---|---|
| ![UMAP and spatial cluster maps](part-a/figures/main/figure_02_spatial_clusters.png) | ![Spatial molecular programme maps](part-a/figures/main/figure_04_spatial_programmes.png) |
| **Cluster-specific marker expression** | **Spatial gene expression and Moran's I** |
| ![Representative cluster markers](part-a/figures/main/figure_03_cluster_markers.png) | ![Spatial autocorrelation and leading gene maps](part-a/figures/main/figure_05_spatial_genes.png) |

**Clustering sensitivity across analytical workflows**

![Clustering sensitivity, cluster-level agreement and retention](part-a/figures/main/figure_06_clustering_robustness.png)

The findings characterise mixed-spot expression patterns within one tumour section; spatial structure alone cannot establish cell identity or distinguish biological from technical variation.

**Tools:** R, Seurat, sctransform, glmGamPoi, ape, Quarto.

[Full analysis](part-a/README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Notebooks](part-a/notebooks/) · [R code](part-a/R/) · [All figures](part-a/figures/) · [Results](part-a/results/)

## Part B — BRCA1-Associated Fibroblast States and Cross-Cohort Representation Learning

**157,038 fibroblasts · 51 donors · 2 independent cohorts**

Investigated BRCA1-associated transcriptional variation in non-malignant breast fibroblasts from Reed (2024) and Nee (2023) in the [integrated Human Breast Cell Atlas](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets). Representation learning used 24,928 sampled cells across both cohorts.

**Computational methods:** Age-adjusted pseudobulk negative-binomial quasi-likelihood testing (edgeR), PCA, scVI and inVAE/FinVAE, repeated donor-held-out validation, cross-cohort transfer, feature exclusion, QC calibration and exact analytical SHAP.

### Results

- **Donor-level genomics:** Tested 14,953 genes with no associations meeting the prespecified FDR < 0.10 threshold. A reconstructed external pre-CAF expression score provided a fixed target for subsequent representation learning.
- **Deep representation learning:** Internal donor-balanced mean R² reached 0.699 for PCA, 0.654 for scVI and 0.665 for full inVAE, versus 0.217 for the QC-only baseline. Excluding all 100 reference genes from input features retained R² = 0.667 for PCA and 0.630 for full inVAE.
- **Cross-cohort generalisation:** Full inVAE reached transfer R² = 0.439 in the Reed-to-Nee missing-fraction probe. Joint fitting reduced score predictability across models; study identity remained detectable in the study-conditioned invariant block (balanced accuracy 0.944 in the separate study-prediction experiment).
- **Explainable ML:** Implemented exact interventional logit SHAP and affine PCA gene-space attribution. HSPA1A, HSPA1B and JUN ranked among the top 20 PCA classifier features in all 15 internal folds, highlighting recurring stress-associated expression for further investigation.

| Internal and cross-cohort score prediction | Reference-gene exclusion |
|---|---|
| ![Expression score prediction across PCA, scVI and inVAE](part-b/report/figures/signature_preservation.png) | ![Expression score prediction after reference gene exclusion](part-b/report/figures/signature_exclusion.png) |
| **Donor-level genotype discrimination** | **Study prediction and expression-score predictability** |
| ![Genotype classification across representations](part-b/report/figures/genotype_discrimination.png) | ![Study-associated information across representations](part-b/report/figures/study_tradeoff.png) |

**Analytical SHAP — latent and PCA gene-space attribution**

![SHAP attribution summary and recurring gene features](part-b/report/figures/shap_summary.png)

Expression-score predictability persisted beyond direct inclusion of the reference genes, but did not establish reliable genotype discrimination or causal invariance. Cohort differences, surgical indication and limited covariate variation constrain biological interpretation.

**Tools:** Python, R, AnnData, NumPy, pandas, scikit-learn, edgeR, PyTorch, scVI, inVAE.

[Full analysis](part-b/README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-b) · [Notebooks](part-b/notebooks/) · [Python and R code](part-b/scripts/) · [All figures](part-b/report/figures/) · [Results](part-b/report/tables/)

---

[Part A reproducibility](REPRODUCIBILITY.md) · [Part B protocol](part-b/PROTOCOL.md) · [Detailed Part B results](part-b/report/DETAILED_RESULTS.md) · [Research releases](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases)
