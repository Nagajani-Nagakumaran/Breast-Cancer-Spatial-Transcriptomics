
# Spatial and Single-Cell Transcriptomics of the Human Breast

**Nagajani Nagakumaran** | Independent Computational Biology Research

Investigating transcriptional heterogeneity in human breast tissue through spatial transcriptomics, donor-level statistical analysis and deep generative representation learning.

This project comprises two complementary studies examining spatial organisation within the breast tumour microenvironment and BRCA1-associated transcriptional variation across independent single-cell cohorts.

---

## Part A — Spatial Transcriptomics of the Breast Tumour Microenvironment

### Research objective

Characterise spatial transcriptional heterogeneity within an invasive ductal carcinoma section, identify molecular programmes associated with distinct tissue regions and evaluate the robustness of their spatial organisation.

### Dataset

The [10x Genomics Visium breast cancer dataset](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard) comprises 4,898 tissue spots and 36,601 gene features from a fresh-frozen invasive ductal carcinoma (ER-positive, PR-negative, HercepTest 2+, grade III).

### Methodology

- Spatial quality control using median absolute deviation-based thresholds.
- SCTransform normalisation, principal component analysis and Louvain clustering.
- Differential expression and cluster-specific marker analysis.
- Molecular programme scoring to investigate tumour microenvironment-associated expression.
- Spatial autocorrelation using Moran's I under alternative spatial weighting schemes.
- Sensitivity analysis across quality-control thresholds, normalisation methods and clustering configurations.

### Key findings

- **Transcriptional heterogeneity:** Identified 13 transcriptional clusters and five enriched molecular programmes associated with myeloid expression, fibroblasts and extracellular matrix, matrix remodelling, hypoxia and secretory activity.
- **Spatial organisation:** All 1,000 screened genes exhibited significant positive spatial autocorrelation under both weighting schemes, with strong agreement in gene rankings (Spearman ρ = 0.982).
- **Clustering robustness:** Alternative quality-control filters produced closely aligned cluster partitions, with adjusted Rand indices of 0.932–0.939.
- **Technical sensitivity:** Identified sequencing-depth-dependent differences between raw and SCT-corrected gene detection, informing marker selection and interpretation.

### Representative results

| Spatial transcriptional clusters | Molecular programme scores |
|---|---|
| ![Spatial clusters and UMAP](figures/spatial/main/figure_02_spatial_clusters.png) | ![Spatial molecular programme scores](figures/spatial/main/figure_04_spatial_programmes.png) |
| **Spatial gene-expression patterns** | **Clustering robustness** |
| ![Spatial gene expression and autocorrelation](figures/spatial/main/figure_05_spatial_genes.png) | ![Clustering sensitivity](figures/spatial/main/figure_06_clustering_robustness.png) |

### Scientific interpretation

The analysis identifies spatially organised transcriptional programmes within a single tumour section. As Visium spots contain mixtures of cells, the findings characterise regional gene-expression patterns rather than directly assigning individual cell identities.

**Technical stack:** R, Seurat, sctransform, glmGamPoi, ape, Quarto, renv and Git.

[Analysis notebooks](visium_spatial/notebooks/) · [Reproducibility documentation](REPRODUCIBILITY.md)

---

## Part B — Single-Cell Transcriptomics and Representation Learning of BRCA1-Associated Breast Fibroblasts

### Research objective

Investigate BRCA1-associated fibroblast transcriptional variation and evaluate how linear and deep generative representations preserve expression-related information, generalise across cohorts and retain study-associated variation.

### Dataset

Single-cell RNA sequencing data from two independent studies within the integrated Human Breast Cell Atlas (iHBCA), comprising 157,038 fibroblasts from 51 eligible donors.

| Cohort | BRCA1 carriers | Comparators | Fibroblasts |
|---|---:|---:|---:|
| Reed et al. (2024) | 11 | 21 | 101,885 |
| Nee et al. (2023) | 9 | 10 | 55,153 |
| **Total** | **20** | **31** | **157,038** |

Representation learning was performed on 24,928 sampled cells, with a maximum of 500 cells per donor.

### Methodology

**Aim 1 — Donor-level transcriptomic analysis**

- Age-adjusted pseudobulk differential expression using edgeR.
- TMM normalisation and negative binomial quasi-likelihood testing.
- Evaluation of an externally reconstructed pre-cancer-associated fibroblast (pre-CAF) expression signature.
- Donor-level fibroblast subtype and sensitivity analyses.

**Aim 2 — Representation learning and cross-cohort generalisation**

- Benchmarking PCA, scVI and inVAE (FinVAE).
- Repeated donor-held-out cross-validation and external cohort evaluation.
- Expression-score prediction and exploratory genotype classification.
- Signature-gene exclusion and comparison against a quality-control baseline.
- Assessment of residual study-associated information in latent representations.
- Analytical SHAP attribution and gene-space interpretation.

### Key findings

- **Donor-level differential expression:** Evaluated 14,953 genes using age-adjusted pseudobulk analysis. No gene met the prespecified discovery threshold (FDR < 0.10), motivating the use of an external pre-CAF expression score for subsequent computational analysis.
- **Representation learning:** PCA achieved the highest internal expression-score predictability, with a mean donor-balanced R² of 0.699 compared with 0.217 for the quality-control baseline.
- **Signature-gene exclusion:** Following exclusion of all 100 reference genes, PCA and full inVAE retained R² values of 0.667 and 0.630, respectively.
- **Cross-cohort transfer:** Full inVAE achieved R² = 0.439 in the Reed-to-Nee missing-fraction inference experiment. Joint unlabelled fitting reduced expression-score predictability across representations.
- **Latent invariance:** Study identity remained detectable in the covariate-conditioned invariant inVAE representation (balanced accuracy = 0.944), highlighting limitations in separating biological and study-associated variation.
- **Model interpretation:** HSPA1A, HSPA1B and JUN ranked among the top 20 PCA classifier features across all 15 validation folds, identifying a recurring stress-associated transcriptional pattern for further investigation.

### Representative results

| Expression-score predictability | Signature-gene exclusion |
|---|---|
| ![Representation learning results](part-b/report/figures/signature_preservation.png) | ![Signature-gene exclusion](part-b/report/figures/signature_exclusion.png) |
| **Genotype discrimination** | **Study-associated information** |
| ![Genotype classification](part-b/report/figures/genotype_discrimination.png) | ![Study predictability](part-b/report/figures/study_tradeoff.png) |

**Gene-space SHAP attribution**

![Analytical SHAP summary](part-b/report/figures/shap_summary.png)

### Scientific interpretation

Expression-score predictability, genotype discrimination and study-associated variation were evaluated as distinct computational outcomes.

Although the representations retained expression-related information beyond direct inclusion of the reference signature genes, this does not establish BRCA1-specific biological signals. Limited donor numbers, surgical confounding and residual study information constrain biological interpretation.

The findings highlight the importance of donor-aware validation, external cohort evaluation and confounding assessment when developing machine learning methods for single-cell genomics.

**Technical stack:** Python, R, AnnData, NumPy, pandas, SciPy, scikit-learn, edgeR, scVI, PyTorch, inVAE and Git.

[Research results](part-b/report/README.md) · [Analysis notebooks](part-b/notebooks/) · [Project documentation](part-b/README.md)

---

## Selected References

- Ståhl PL, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* (2016). [DOI](https://doi.org/10.1126/science.aaf2403)
- Hafemeister C, Satija R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biology* (2019). [DOI](https://doi.org/10.1186/s13059-019-1874-1)
- Reed AD, et al. A single-cell atlas enables mapping of homeostatic cellular shifts in the adult human breast. *Nature Genetics* (2024). [DOI](https://doi.org/10.1038/s41588-024-01688-9)
- Nee K, et al. Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis. *Nature Genetics* (2023). [DOI](https://doi.org/10.1038/s41588-023-01298-x)

## Data Availability

This project uses publicly available transcriptomic datasets. Raw datasets and donor-level outputs are not tracked in the repository.

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, © Broad Institute, Inc., Massachusetts Institute of Technology and Regents of the University of California, CC BY 4.0.
