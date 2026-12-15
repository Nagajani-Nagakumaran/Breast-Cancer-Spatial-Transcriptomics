
# Spatial and Single-Cell Transcriptomics of the Human Breast

**Nagajani Nagakumaran** | Independent Computational Biology Research

Investigating transcriptional heterogeneity in human breast tissue through spatial transcriptomics, statistical genomics and deep generative representation learning.

This research examines the spatial organisation of the breast tumour microenvironment and BRCA1-associated fibroblast transcriptional variation, with an emphasis on biological interpretation, model generalisability and the influence of technical variation.

---

## Part A | Spatial Transcriptomics of the Breast Tumour Microenvironment

Characterising spatial gene-expression patterns and molecular programmes within an invasive ductal carcinoma section using 10x Visium spatial transcriptomics.

| Tissue spots | Gene features | Transcriptional clusters |
| :---: | :---: | :---: |
| **4,898** | **36,601** | **13** |

![Spatial transcriptional clusters and UMAP](figures/spatial/main/figure_02_spatial_clusters.png)

*Spatial organisation of transcriptional clusters within the tumour section and their corresponding low-dimensional representation.*

### Spatial transcriptional heterogeneity

Spatial quality control, SCTransform normalisation, principal component analysis and Louvain clustering were applied to characterise transcriptionally distinct tissue regions. Cluster-specific marker analysis and molecular programme scoring were subsequently used to investigate biological heterogeneity within the tumour microenvironment.

![Spatial molecular programme scores](figures/spatial/main/figure_04_spatial_programmes.png)

Five enriched molecular programmes were identified, encompassing myeloid-associated expression, fibroblast and extracellular matrix activity, matrix remodelling, hypoxia and secretory-associated expression.

### Spatial organisation and analytical robustness

Spatial autocorrelation was quantified using Moran's I under neighbourhood-based and inverse-distance-squared weighting schemes. Sensitivity analyses examined the influence of quality-control thresholds, normalisation, marker detection and clustering configurations.

| Spatial gene-expression patterns | Clustering robustness |
| :---: | :---: |
| ![Spatial autocorrelation](figures/spatial/main/figure_05_spatial_genes.png) | ![Clustering robustness](figures/spatial/main/figure_06_clustering_robustness.png) |

**Key findings**

- All 1,000 screened genes exhibited significant positive spatial autocorrelation under both weighting schemes (BH-adjusted p < 0.05).
- Spatial gene rankings demonstrated strong agreement between weighting schemes (Spearman ρ = 0.982).
- Alternative quality-control filters produced closely aligned cluster partitions, with adjusted Rand indices of 0.932–0.939.
- Sequencing-depth-dependent differences between raw and SCT-corrected gene detection informed cluster-specific marker interpretation.

The findings characterise spatially organised transcriptional programmes rather than individual cell identities, reflecting the multicellular composition of Visium spots and the limitations of analysing a single tumour section.

**Methods and technologies:** R · Seurat · SCTransform · PCA · Louvain clustering · Differential expression · Molecular programme scoring · Moran's I · Quarto

**Dataset:** [10x Genomics — Human Breast Cancer Visium](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard)

---

## Part B | BRCA1-Associated Fibroblast States and Deep Generative Representation Learning

Investigating fibroblast transcriptional variation associated with BRCA1-mediated cancer predisposition and evaluating how linear and deep generative models preserve expression-related information across independent single-cell cohorts.

| Fibroblasts | Donors | Independent cohorts | Cells for representation learning |
| :---: | :---: | :---: | :---: |
| **157,038** | **51** | **2** | **24,928** |

### Aim 1 — Donor-Level Statistical Genomics

Age-adjusted pseudobulk differential expression was performed using edgeR, TMM normalisation and negative binomial quasi-likelihood testing to investigate BRCA1-associated transcriptional variation.

| Cohort | BRCA1 carriers | Comparators | Fibroblasts |
|---|---:|---:|---:|
| Reed et al. (2024) | 11 | 21 | 101,885 |
| Nee et al. (2023) | 9 | 10 | 55,153 |

Across 14,953 evaluated genes, none met the prespecified discovery threshold (FDR < 0.10). Rather than deriving a signature from statistically unsupported associations, an externally reconstructed pre-cancer-associated fibroblast (pre-CAF) expression score was used as a fixed target for the computational investigation.

### Aim 2 — Representation Learning and Cross-Cohort Generalisation

Principal component analysis (PCA), single-cell variational inference (scVI) and invariant variational autoencoders (inVAE/FinVAE) were benchmarked to investigate expression-score predictability, cross-cohort transfer and the retention of study-associated information.

Evaluation incorporated repeated donor-held-out validation, external cohort transfer, signature-gene exclusion and comparison against a quality-control baseline.

![Expression-score predictability across representations](part-b/report/figures/signature_preservation.png)

*Comparison of linear and deep generative representations for expression-score prediction under donor-held-out validation.*

**Expression-score preservation**

- PCA achieved a mean donor-balanced R² of 0.699, compared with 0.217 for the quality-control baseline.
- PCA, scVI and the full and invariant inVAE representations exceeded the baseline across all 15 matched validation folds.
- Following exclusion of all 100 reference signature genes, PCA and full inVAE retained R² values of 0.667 and 0.630, respectively.

| Signature-gene exclusion | Study information and expression-score predictability |
| :---: | :---: |
| ![Signature-gene exclusion](part-b/report/figures/signature_exclusion.png) | ![Study-associated information](part-b/report/figures/study_tradeoff.png) |

**Cross-cohort generalisation and latent invariance**

Full inVAE achieved an R² of 0.439 in the Reed-to-Nee missing-fraction transfer experiment. Joint unlabelled fitting reduced expression-score predictability across representations.

Study identity remained detectable within the covariate-conditioned invariant inVAE representation, with a balanced accuracy of 0.944. This demonstrates that a latent space intended to be invariant does not necessarily eliminate study-associated information.

### Genotype Discrimination and Model Interpretation

Exploratory genotype classification was evaluated separately from expression-score prediction. Analytical SHAP attribution was used to examine model behaviour and identify recurring gene-level contributions across donor-held-out validation folds.

![Genotype discrimination](part-b/report/figures/genotype_discrimination.png)

![Gene-space SHAP attribution](part-b/report/figures/shap_summary.png)

HSPA1A, HSPA1B and JUN consistently ranked among the top 20 PCA SHAP features across all 15 validation folds, identifying a recurring stress-associated transcriptional pattern for further investigation.

The results distinguish expression-related information from genotype discrimination and study-associated variation. Limited donor numbers, surgical confounding and residual domain information constrain the attribution of these patterns specifically to BRCA1 status.

**Methods and technologies:** Python · R · AnnData · edgeR · PyTorch · scikit-learn · PCA · scVI · inVAE · Pseudobulk differential expression · Donor-held-out validation · Analytical SHAP

**Dataset:** [Integrated Human Breast Cell Atlas](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets)

**[Full research findings](part-b/report/README.md)**

---

## Selected References

- Ståhl PL, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* (2016). [DOI](https://doi.org/10.1126/science.aaf2403)
- Hafemeister C, Satija R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biology* (2019). [DOI](https://doi.org/10.1186/s13059-019-1874-1)
- Reed AD, et al. A single-cell atlas enables mapping of homeostatic cellular shifts in the adult human breast. *Nature Genetics* (2024). [DOI](https://doi.org/10.1038/s41588-024-01688-9)
- Nee K, et al. Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis. *Nature Genetics* (2023). [DOI](https://doi.org/10.1038/s41588-023-01298-x)

---

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, © Broad Institute, Inc., Massachusetts Institute of Technology and Regents of the University of California, CC BY 4.0.
