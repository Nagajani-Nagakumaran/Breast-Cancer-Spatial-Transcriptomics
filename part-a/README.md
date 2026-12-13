# Spatial organisation of the breast tumour microenvironment

[Research portfolio](../README.md) · [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Part A release](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases/tag/part-a-v1.0)

## Research objective

Characterise transcriptional regions and molecular programmes within an invasive ductal carcinoma section, quantify their spatial organisation, and examine the influence of spot quality, normalisation and clustering on their interpretation.

## Dataset

[10x Genomics Visium breast cancer dataset](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard): 4,898 tissue spots and 36,601 gene features from a fresh-frozen invasive ductal carcinoma (ER-positive, PR-negative, HercepTest 2+, grade III). Median depth was 9,720.5 UMIs and 3,654 detected genes per spot.

## Computational workflow

| Analysis | Methods and implementation | Rendered report |
|---|---|---|
| [Quality control](notebooks/01_data_loading_and_qc.qmd) | Median absolute deviation-based spot QC and spatial mapping | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/01_data_loading_and_qc.html) |
| [Normalisation and clustering](notebooks/02_normalisation_and_clustering.qmd) | SCTransform (explicit `nb_offset`), 3,000 variable genes, PCA and Louvain clustering | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/02_normalisation_and_clustering.html) |
| [Marker analysis](notebooks/03_cluster_markers.qmd) | Wilcoxon tests; raw versus SCT-corrected detection | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/03_cluster_markers.html) |
| [Molecular programmes](notebooks/04_tme_characterisation.qmd) | Twelve AddModuleScore programmes and component-level analysis | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/04_tme_characterisation.html) |
| [Spatial statistics](notebooks/05_spatial_gene_programmes.qmd) | Moran's I under neighbour and inverse-distance-squared weighting | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/05_spatial_gene_programmes.html) |
| [Sensitivity analysis](notebooks/06_robustness_and_sensitivity.qmd) | Alternative QC filters, normalisation, estimators and clustering settings | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/06_robustness_and_sensitivity.html) |

## Principal findings

- **Spatial heterogeneity:** identified 13 transcriptional clusters and five descriptively enriched molecular programmes, including myeloid-associated, fibroblast/ECM, matrix remodelling, hypoxia-associated and secretory-associated expression.
- **Spatial organisation:** all 1,000 screened genes exhibited positive spatial autocorrelation at BH-adjusted p < 0.05 under both weightings; gene rankings showed close agreement (Spearman ρ = 0.982).
- **QC and marker interpretation:** mapped 578 flagged spots across the tissue and identified depth-dependent differences between raw and SCT-corrected gene detection. Comparing both measures informed marker selection.
- **Analytical sensitivity:** cluster partitions agreed closely following alternative QC filters (adjusted Rand index 0.932–0.939). Comparisons across normalisation and estimator choices identified cluster-specific sensitivity.

| Spatial clusters | Molecular programmes |
|---|---|
| ![Spatial clusters and UMAP](figures/main/figure_02_spatial_clusters.png) | ![Spatial molecular programme scores](figures/main/figure_04_spatial_programmes.png) |
| Spatial gene expression and autocorrelation | Clustering sensitivity and QC retention |
| ![Spatially autocorrelated genes](figures/main/figure_05_spatial_genes.png) | ![Clustering sensitivity](figures/main/figure_06_clustering_robustness.png) |

The analysis characterises spot-level expression mixtures within one tumour section. Spatial QC, alternative workflows and complementary scoring methods were used to examine technical influences without assigning mixed spots to individual cell types.

**Technical stack:** R, Seurat, sctransform, glmGamPoi, ape, Quarto, renv and Git.

[Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Figures](figures/) · [Results](results/) · [Analysis code](R/) · [Technical documentation](../REPRODUCIBILITY.md)

[Additional figures](figures/) · [Numerical results](results/) · [Historical comparison](archive/visium_v1/) · [Release methods and references](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/blob/part-a-v1.0/README.md)

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, CC BY 4.0.
