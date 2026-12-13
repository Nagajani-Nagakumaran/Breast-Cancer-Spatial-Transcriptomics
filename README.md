# Spatial and single-cell transcriptomics of the human breast

**Nagajani Nagakumaran** | Independent computational biology project

Analysis of transcriptional heterogeneity in human breast tissue, from spatial organisation in a breast tumour to fibroblast expression and cross-cohort representation learning in single-cell RNA sequencing data.

**[Rendered research website — Parts A and B](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/)** · [Part A](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Part B](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-b)

**[Part B — Research project](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/tree/main/part-b)** · [Scientific findings](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/blob/main/part-b/report/README.md) · [Biological notebook](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/blob/main/part-b/notebooks/01_biological_results.ipynb) · [Computational notebook](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/blob/main/part-b/notebooks/02_representation_learning.ipynb)

| | Part A — Spatial transcriptomics | Part B — Single-cell transcriptomics |
|---|---|---|
| Research focus | Tumour microenvironment and spatial gene expression | BRCA1-associated fibroblast states and representation learning |
| Data | 4,898 Visium spots | 157,038 fibroblasts, 51 donors, 2 cohorts |
| Methods | SCTransform, clustering, molecular programme scoring, Moran's I | edgeR, PCA, scVI, inVAE, analytical SHAP |
| Outputs | [Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/) | [Project overview](part-b/README.md) · [Research results](part-b/report/README.md) · [Notebooks](part-b/notebooks/) |

## Part A — Spatial transcriptomics of the breast tumour microenvironment

### Research objective

Characterise transcriptional regions and molecular programmes within an invasive ductal carcinoma section, quantify their spatial organisation, and examine the influence of spot quality, normalisation and clustering on their interpretation.

### Dataset

[10x Genomics Visium breast cancer dataset](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard): 4,898 tissue spots and 36,601 gene features from a fresh-frozen invasive ductal carcinoma (ER-positive, PR-negative, HercepTest 2+, grade III). Median depth was 9,720.5 UMIs and 3,654 detected genes per spot.

### Computational workflow

| Analysis | Methods and implementation | Rendered report |
|---|---|---|
| [Quality control](visium_spatial/notebooks/01_data_loading_and_qc.qmd) | Median absolute deviation-based spot QC and spatial mapping | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/01_data_loading_and_qc.html) |
| [Normalisation and clustering](visium_spatial/notebooks/02_normalisation_and_clustering.qmd) | SCTransform v2, 3,000 variable genes, PCA and Louvain clustering | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/02_normalisation_and_clustering.html) |
| [Marker analysis](visium_spatial/notebooks/03_cluster_markers.qmd) | Wilcoxon tests; raw versus SCT-corrected detection | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/03_cluster_markers.html) |
| [Molecular programmes](visium_spatial/notebooks/04_tme_characterisation.qmd) | Twelve AddModuleScore programmes and component-level analysis | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/04_tme_characterisation.html) |
| [Spatial statistics](visium_spatial/notebooks/05_spatial_gene_programmes.qmd) | Moran's I under neighbour and inverse-distance-squared weighting | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/05_spatial_gene_programmes.html) |
| [Sensitivity analysis](visium_spatial/notebooks/06_robustness_and_sensitivity.qmd) | Alternative QC filters, normalisation, estimators and clustering settings | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/06_robustness_and_sensitivity.html) |

### Principal findings

- **Spatial heterogeneity:** identified 13 transcriptional clusters and five enriched molecular programmes, including myeloid-associated, fibroblast/ECM, matrix remodelling, hypoxia-associated and secretory-associated expression.
- **Spatial organisation:** all 1,000 screened genes exhibited positive spatial autocorrelation at BH-adjusted p < 0.05 under both weightings; gene rankings showed close agreement (Spearman ρ = 0.982).
- **QC and marker interpretation:** mapped 578 flagged spots across the tissue and identified depth-dependent differences between raw and SCT-corrected gene detection. Comparing both measures informed marker selection.
- **Analytical sensitivity:** cluster partitions agreed closely following alternative QC filters (adjusted Rand index 0.932–0.939). Comparisons across normalisation and estimator choices identified cluster-specific sensitivity.

| Spatial clusters | Molecular programmes |
|---|---|
| ![Spatial clusters and UMAP](figures/spatial/main/figure_02_spatial_clusters.png) | ![Spatial molecular programme scores](figures/spatial/main/figure_04_spatial_programmes.png) |
| Spatial gene expression and autocorrelation | Clustering sensitivity and QC retention |
| ![Spatially autocorrelated genes](figures/spatial/main/figure_05_spatial_genes.png) | ![Clustering sensitivity](figures/spatial/main/figure_06_clustering_robustness.png) |

The analysis characterises spot-level expression mixtures within one tumour section. Spatial QC, alternative workflows and complementary scoring methods were used to examine technical influences without assigning mixed spots to individual cell types.

**Technical stack:** R, Seurat, sctransform, glmGamPoi, ape, Quarto, renv and Git.

[Rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/) · [Figures](figures/spatial/) · [Results](results/spatial/) · [Analysis code](visium_spatial/) · [Technical documentation](REPRODUCIBILITY.md)

## Part B — BRCA1-associated breast fibroblast states

[Part B project overview](part-b/README.md) · [Biological notebook](part-b/notebooks/01_biological_results.ipynb) · [Computational notebook](part-b/notebooks/02_representation_learning.ipynb)

### Research objective

Investigate BRCA1-associated fibroblast transcriptional variation and compare how linear and deep generative representations capture expression scores, transfer across cohorts and retain study-associated information.

### Dataset

Two studies from the [integrated Human Breast Cell Atlas (iHBCA)](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets), comprising 157,038 fibroblasts from 51 eligible donors. Representation learning used 24,928 sampled cells, with a maximum of 500 per donor.

| Cohort | BRCA1 carriers | Comparators | Fibroblasts |
|---|---:|---:|---:|
| Reed et al. (2024) | 11 | 21 | 101,885 |
| Nee et al. (2023) | 9 | 10 | 55,153 |

### Computational workflow

| Analysis | Methods and implementation |
|---|---|
| [Donor-level transcriptomics](part-b/scripts/02_reed_edger.R) | Age-adjusted edgeR pseudobulk analysis, TMM normalisation and quasi-likelihood testing |
| [Expression scoring](part-b/scripts/03_reevaluate_precaf.R) | External pre-CAF reference score and donor-level comparison |
| [Representation learning](part-b/notebooks/02_representation_learning.ipynb) | PCA, scVI and inVAE/FinVAE; 20-dimensional full latent spaces |
| [Cross-cohort evaluation](part-b/scripts/11_aim2_external.py) | Repeated donor-held-out validation, Reed-to-Nee transfer and joint unlabelled fitting |
| [Sensitivity and calibration](part-b/scripts/13_aim2_signature_exclusion.py) | Exclusion of 100 reference genes and comparison with a two-feature QC baseline |
| [Model interpretation](part-b/scripts/14_aim2_shap.py) | Exact interventional logit SHAP and affine PCA gene-space attribution |

### Principal findings

- **Donor-level expression:** evaluated 14,953 genes and alternative cohort definitions. As no gene met the prespecified discovery threshold (FDR < 0.10), a reconstructed external pre-CAF score provided a fixed target for the subsequent computational investigation.
- **Expression-score predictability:** PCA achieved mean donor-balanced R² of 0.699 versus 0.217 for the QC-only baseline. PCA, scVI and full/invariant inVAE exceeded this baseline in all 15 matched folds.
- **Feature exclusion and transfer:** excluding all 100 reference genes retained R² of 0.667 for PCA and 0.630 for full inVAE. Full inVAE achieved R² of 0.439 in the Reed-to-Nee missing-fraction transfer probe, while joint fitting reduced predictability across representations.
- **Domain information and interpretation:** study identity remained detectable in the covariate-conditioned invariant inVAE block (balanced accuracy 0.944). HSPA1A, HSPA1B and JUN ranked among the top 20 PCA SHAP features in all 15 folds, identifying a recurring stress-associated pattern for further investigation.

| Expression-score predictability | Signature-gene exclusion |
|---|---|
| ![Representation learning results](part-b/report/figures/signature_preservation.png) | ![Signature exclusion comparison](part-b/report/figures/signature_exclusion.png) |
| Genotype discrimination | Study identity and expression-score predictability |
| ![Genotype classification](part-b/report/figures/genotype_discrimination.png) | ![Study predictability comparison](part-b/report/figures/study_tradeoff.png) |

**Analytical SHAP**

![SHAP attribution summary](part-b/report/figures/shap_summary.png)

[All Part B figures](part-b/report/figures/) · [Result tables](part-b/report/tables/)

Donor-held-out evaluation, external transfer, calibration and attribution were used to distinguish expression-score predictability from genotype discrimination and study variation. Genotype prediction remained exploratory; surgical confounding and limited covariate variation constrain biological interpretation.

**Technical stack:** Python, R, AnnData/HDF5, NumPy, pandas, SciPy, scikit-learn, edgeR, scVI, PyTorch, inVAE and Git.

[Biological notebook](part-b/notebooks/01_biological_results.ipynb) · [Computational notebook](part-b/notebooks/02_representation_learning.ipynb) · [Results and figures](part-b/report/README.md) · [Analysis code](part-b/scripts/) · [Technical documentation](part-b/report/DETAILED_RESULTS.md)

## Repository structure

```text
visium_spatial/       Spatial transcriptomics notebooks and R analysis code
figures/spatial/      Spatial figures
results/spatial/      Spatial result tables
part-b/
  notebooks/         Single-cell biological and computational results
  scripts/           Statistical analysis, ML and interpretation
  report/            Figures, aggregate tables and research findings
  envs/              Analysis environments
  provenance/        Data and software provenance
```

Research records: [Part A technical documentation](REPRODUCIBILITY.md) · [Part B protocol](part-b/PROTOCOL.md) · [Data sources](part-b/DATA.md) · [Part B technical documentation](part-b/REPRODUCE.md). Raw datasets and donor-level outputs are not tracked.

## Selected references

- Ståhl PL, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* (2016). [DOI](https://doi.org/10.1126/science.aaf2403)
- Hafemeister C, Satija R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biol* (2019). [DOI](https://doi.org/10.1186/s13059-019-1874-1)
- Reed AD, et al. A single-cell atlas enables mapping of homeostatic cellular shifts in the adult human breast. *Nat Genet* (2024). [DOI](https://doi.org/10.1038/s41588-024-01688-9)
- Nee K, et al. Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis. *Nat Genet* (2023). [DOI](https://doi.org/10.1038/s41588-023-01298-x)

Additional references and historical analysis details are retained in the [Part A release documentation](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/blob/part-a-v1.0/README.md) and [Part B research records](part-b/).

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, © Broad Institute, Inc., Massachusetts Institute of Technology and Regents of the University of California, CC BY 4.0.
