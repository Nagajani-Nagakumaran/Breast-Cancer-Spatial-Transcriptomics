# Spatial and single-cell transcriptomics in breast cancer

**Nagajani Nagakumaran** · Independent computational biology research

Investigation of transcriptional heterogeneity in breast cancer and BRCA1-associated cancer predisposition, combining spatial transcriptomics, statistical genomics and machine learning. Part A examines a tumour section; Part B examines non-malignant breast tissue from independent single-cell cohorts.

**[Rendered research portfolio](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/)** · [Part A reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Part B reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-b)

| | Part A — Spatial transcriptomics | Part B — Single-cell transcriptomics |
|---|---|---|
| Research focus | Breast tumour microenvironment | BRCA1-associated fibroblast expression and cross-cohort representation learning |
| Dataset | 4,898 Visium spots; one tumour section | 157,038 eligible fibroblasts; 51 donors; two cohorts |
| Analysis | SCTransform, clustering, programme scoring, Moran's I | Pseudobulk edgeR, PCA, scVI, inVAE, analytical SHAP |
| Project | [Overview](part-a/README.md) · [Notebooks](part-a/notebooks/) | [Overview](part-b/README.md) · [Notebooks](part-b/notebooks/) |

## Part A — Spatial organisation of the breast tumour microenvironment

### Research objective and data

Characterise regional transcriptional organisation in an invasive ductal carcinoma section profiled with [10x Genomics Visium](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard). The analysis spans 4,898 spots and 36,601 gene features.

### Methods

Spatial quality control, explicit SCTransform estimation (`nb_offset`), PCA, Louvain clustering, cluster-associated markers, molecular programme scoring and Moran's I under two spatial weightings. Alternative QC, normalisation, estimator and clustering settings were evaluated.

### Selected findings

- Identified 13 transcriptional clusters and five descriptively enriched molecular programmes, including myeloid, fibroblast/ECM and hypoxia-associated expression.
- All 1,000 screened genes showed positive spatial autocorrelation (BH-adjusted p < 0.05) under both weightings; gene rankings agreed closely (Spearman ρ = 0.982).
- Mapped 578 QC-flagged spots and examined depth-dependent raw versus model-corrected gene detection. Alternative QC filters yielded partition agreement of ARI 0.932–0.939, while complementary analyses identified cluster-specific sensitivity. Clusters describe mixed spots, not cell types.

| Spatial clustering | Molecular programme scores |
|---|---|
| ![Spatial clusters and UMAP](part-a/figures/main/figure_02_spatial_clusters.png) | ![Spatial programmes](part-a/figures/main/figure_04_spatial_programmes.png) |

**Research outputs:** [Project overview](part-a/README.md) · [Six rendered reports](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/#part-a) · [Quarto notebooks](part-a/notebooks/) · [All 20 figures](part-a/figures/) · [Numerical results](part-a/results/) · [Release](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases/tag/part-a-v1.0)

**Technical stack:** R, Seurat, sctransform, glmGamPoi, ape, Quarto and renv.

## Part B — BRCA1-associated fibroblast states and cross-cohort representation learning

### Research objective and data

Investigate fibroblast expression in the context of BRCA1-associated predisposition and evaluate latent representations across Reed (2024) and Nee (2023) from the [integrated Human Breast Cell Atlas](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets). The study includes 157,038 eligible fibroblasts from 51 donors; representation learning used 24,928 sampled cells.

### Methods

Age-adjusted pseudobulk edgeR, reconstructed external pre-CAF expression scoring, PCA, scVI and inVAE, repeated donor-held-out validation, external transfer, gene exclusion, QC calibration and exact analytical SHAP.

### Selected findings

- Tested 14,953 genes at donor level; no gene met the fixed discovery threshold (FDR < 0.10). An external pre-CAF expression score provided a defined target for the computational analysis without relaxing the discovery criterion.
- PCA achieved mean donor-balanced R² = 0.699 versus 0.217 for the QC baseline, retaining 0.667 after exclusion of all 100 reference genes. Four representations exceeded the QC baseline in all 15 matched folds.
- Full inVAE achieved R² = 0.439 in the Reed-to-Nee missing-fraction transfer probe. Study prediction and gene-level SHAP examined cohort-associated variation; HSPA1A, HSPA1B and JUN appeared among the top 20 PCA classifier features in all 15 folds, motivating assessment of potential processing confounding rather than a biomarker claim.

| Expression-score predictability | Reference-gene exclusion |
|---|---|
| ![Representation-learning results](part-b/report/figures/signature_preservation.png) | ![Signature exclusion](part-b/report/figures/signature_exclusion.png) |

**Research outputs:** [Project overview](part-b/README.md) · [Biological report](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/part-b/01_biological_results.html) · [Computational report](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/part-b/02_representation_learning.html) · [Jupyter notebooks](part-b/notebooks/) · [All five figures](part-b/report/figures/) · [Numerical results](part-b/report/tables/) · [Release](https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics/releases/tag/part-b-v1.0)

**Technical stack:** Python, R, AnnData, edgeR, scikit-learn, PyTorch, scVI, inVAE and analytical SHAP.

## Repository structure

```text
part-a/          Spatial analysis, notebooks, figures and results
part-b/          Single-cell analysis, notebooks, figures and results
publication/     Research website and publication validation
renv/            R environment activation
styles/          Quarto report stylesheet
```

Research records: [Part A release methods](REPRODUCIBILITY.md) · [Part B protocol](part-b/PROTOCOL.md) · [Part B technical results](part-b/report/DETAILED_RESULTS.md). Original datasets and local model outputs are not tracked.

## Selected references

- Ståhl et al. *Science* (2016). [Spatial transcriptomics](https://doi.org/10.1126/science.aaf2403).
- Hafemeister and Satija. *Genome Biology* (2019). [SCTransform](https://doi.org/10.1186/s13059-019-1874-1).
- Reed et al. *Nature Genetics* (2024). [Adult human breast atlas](https://doi.org/10.1038/s41588-024-01688-9).
- Nee et al. *Nature Genetics* (2023). [Preneoplastic stromal cells](https://doi.org/10.1038/s41588-023-01298-x).

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, CC BY 4.0.
