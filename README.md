# Spatial and single-cell transcriptomics of the human breast

Nagajani Nagakumaran

This repository contains an independent computational study of transcriptional heterogeneity in human breast tissue. It has two parts:

- **Part A (complete):** spatial transcriptomic analysis of one invasive ductal carcinoma section profiled with 10x Genomics Visium.
- **Part B (planned):** cross-cohort analysis of BRCA1-associated fibroblast states in human breast single-cell RNA-sequencing data.

Rendered reports: **https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/**

## Part A: spatial transcriptomics

### Motivation and objectives

Breast tumours are spatially organised mixtures of epithelial, immune, stromal and adipose compartments. Spatial transcriptomics measures gene expression in place, but each Visium spot (55 µm) captures several cells, and spot quality varies across the tissue. Part A asks which transcriptional regions and molecular programmes can be identified in one tumour section, and how far those conclusions depend on analytical choices.

The objectives were to:

1. characterise spot quality and its spatial distribution without discarding tissue regions by default;
2. identify transcriptional clusters and their marker genes, distinguishing raw from model-corrected detection;
3. describe regional molecular programmes while recording where panels were informed by the same data;
4. quantify spatial autocorrelation of genes and programmes under two spatial weightings;
5. test the robustness of each conclusion to clustering parameters, QC filtering, normalisation, the SCTransform estimator, programme scoring and spatial weighting.

### Data

The [Human Breast Cancer: Visium Fresh Frozen, Whole Transcriptome](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard) dataset was produced by 10x Genomics, processed with Space Ranger 1.3.0 and is distributed under the Creative Commons Attribution 4.0 licence. The section is from a fresh-frozen invasive ductal carcinoma; 10x Genomics reports it as ER positive, PR negative, HercepTest 2+, grade III, stage T2N0M0. Part A uses the filtered feature–barcode matrix and spatial imaging files; no sequence data are used. Raw and processed data are not stored in this repository; see [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

### Workflow

| Notebook | Content | Report |
|---|---|---|
| [01](visium_spatial/notebooks/01_data_loading_and_qc.qmd) | Import, spot-level QC, MAD-based outlier flags | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/01_data_loading_and_qc.html) |
| [02](visium_spatial/notebooks/02_normalisation_and_clustering.qmd) | SCTransform, PCA, graph-based clustering, cluster QC | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/02_normalisation_and_clustering.html) |
| [03](visium_spatial/notebooks/03_cluster_markers.qmd) | Cluster markers, raw versus SCT-corrected detection | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/03_cluster_markers.html) |
| [04](visium_spatial/notebooks/04_tme_characterisation.qmd) | Molecular programme scores, panel provenance, score components | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/04_tme_characterisation.html) |
| [05](visium_spatial/notebooks/05_spatial_gene_programmes.qmd) | Moran's I for genes, programmes and QC metrics | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/05_spatial_gene_programmes.html) |
| [06](visium_spatial/notebooks/06_robustness_and_sensitivity.qmd) | Clustering, QC, normalisation, estimator, scoring and spatial sensitivity | [HTML](https://nagajani-nagakumaran.github.io/Breast-Cancer-Spatial-Transcriptomics/visium_spatial/notebooks/06_robustness_and_sensitivity.html) |

The analysis uses R and Seurat 5. The main settings are:

- **QC:** spots were flagged at three median absolute deviations on log UMI counts, log detected genes and mitochondrial transcript fraction, but all spots were retained in the primary analysis.
- **Normalisation and clustering:** SCTransform v2 with an explicit `nb_offset` estimator; 3,000 variable genes; 30 principal components; Louvain clustering at resolution 0.5.
- **Markers:** Wilcoxon tests, each cluster against all other spots.
- **Programmes:** twelve AddModuleScore programmes.
- **Spatial statistics:** Moran's I with immediate-neighbour (primary) and inverse-distance-squared weights.

### Key findings

**Data, QC and clustering**
- The imported matrix contained 4,898 tissue spots and 36,601 gene features. Median depth was 9,720.5 UMIs and 3,654 detected genes per spot.
- 578 spots (11.8%) met at least one QC criterion and 214 (4.4%) met two or more. Flagged spots formed contiguous regions, compatible with tissue composition as well as technical variation.
- The primary analysis identified 13 transcriptional clusters, which are groups of mixed spots rather than cell types.

**Markers**
- SCT-corrected detection differed systematically from raw detection with sequencing depth. In the lowest-depth decile, corrected counts were nonzero for a median of about 1,050 more genes per spot than had a raw UMI; in the highest-depth decile there were about 1,100 fewer.
- For cluster 11, median in-cluster detection across its markers was 88.1% from corrected counts but 11.1% from raw counts. No representative marker was selected for it.

**Molecular programmes**
- Regional heterogeneity involved epithelial, immune, stromal and secretory-associated programmes. Five of twelve programmes met the descriptive enrichment criterion (median standardised score above 1 in their peak cluster): myeloid-associated in cluster 0; fibroblast/ECM, matrix remodelling and hypoxia-associated in cluster 2; and secretory-associated in cluster 4.
- The MSigDB Hallmark hypoxia set and the seven-gene hypoxia panel both peaked in cluster 2, although their spot-level correlation was modest (Spearman ρ = 0.382). The two definitions share 4 genes.

**Spatial statistics**
- All 1,000 screened genes showed significant positive spatial autocorrelation under both weightings (BH-adjusted p < 0.05; randomisation null of exchangeable expression values across fixed spot locations). Gene rankings agreed between immediate-neighbour and inverse-distance weighting (Spearman ρ = 0.9823; 36 of the top 50 genes shared).
- QC metrics were themselves strongly autocorrelated (neighbour Moran's I 0.77–0.83), exceeding 98.8–99.6% of screened genes. Spatial structure alone therefore does not separate biological organisation from regional variation in depth or quality.

**Robustness**
- Clustering agreed closely with the primary partition after union and selective QC filtering (ARI 0.932 and 0.939) and with the glmGamPoi estimator (ARI 0.852; spatial gene ranking ρ = 0.999995). Log normalisation agreed least (ARI 0.529).
- Correspondence was cluster-specific. Clusters 8 and 12 met the descriptive stability criterion across the four alternative workflows (the parameter grid was assessed separately). Clusters 7, 10 and 11 were among the most sensitive:
  - Cluster 7 had best-match Jaccard ≤ 0.49 in every workflow.
  - Cluster 10 had Jaccard 0.17 among spots retained by the union filter.
  - Only 12.6% of cluster 11 spots passed the union filter.
- Basal- and adipocyte-associated scores agreed less with background-free panel means (ρ = 0.64 and 0.68) than other programmes did. The component correlations suggest that the AddModuleScore control background may contribute to their depth associations.

| | |
|---|---|
| ![Spatial clusters](figures/spatial/main/figure_02_spatial_clusters.png) | ![Spatial programmes](figures/spatial/main/figure_04_spatial_programmes.png) |
| Figure 2. Transcriptional clusters in UMAP space and on the tissue. | Figure 4. Programmes from the original analysis across the tissue. |
| ![Spatial genes](figures/spatial/main/figure_05_spatial_genes.png) | ![Clustering robustness](figures/spatial/main/figure_06_clustering_robustness.png) |
| Figure 5. Leading spatially autocorrelated genes. | Figure 6. Clustering robustness and QC retention. |

All figures are in [figures/spatial](figures/spatial/) and all numerical results are in [results/spatial](results/spatial/).

### Limitations

- All results come from a single tissue section from one patient. Robustness analyses address analytical choices within this section, not generalisation to other tumours or patients.
- Visium spots contain several cells. Clusters and programme scores describe spot-level mixtures and are not cell-type assignments. Ten of the thirteen clusters were left without a provisional programme-based description.
- Several extension programme panels contain genes that are also markers of the clusters in which they are enriched, so their enrichment is not independent evidence of the cluster interpretation.
- Marker p-values are descriptive in this setting because clusters were derived from the same data and neighbouring spots are not independent. Moran's I p-values use a randomisation null of exchangeable expression values across fixed spot locations; effect sizes are emphasised because even weak spatial structure can reject this null.
- QC filtering and spline adjustment for QC metrics cannot separate technical effects from tissue composition.
- No result has been validated in independent samples or by orthogonal assays.

### Reproducibility

The R environment is locked with renv (R 4.6.2, Seurat 5.5.1, sctransform 0.4.3), and reports are rendered with Quarto. The complete workflow was rerun from raw data in fresh sessions on macOS (Apple Silicon). All 148 notebook regression checks passed, and the tracked result tables and figures were unchanged. Instructions, expected outputs and validation procedures are in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Part B: BRCA1-associated fibroblast states (planned)

The formal Part B analysis is planned. It will test whether fibroblast transcriptional states associated with BRCA1 germline variants replicate across independent single-cell cohorts:

- **Discovery:** Reed et al. (2024). The fibroblast signature, scoring rule and replication criterion will be fixed before examining replication-cohort expression outcomes.
- **Replication:** Nee et al. (2023).
- **Representation learning:** PCA and inVAE representations are planned for cross-cohort generalisation, with scVI as an additional comparator where a suitable evaluation design is feasible.
- **Classification:** a classifier with SHAP explanations will be treated as exploratory.

Design constraints include donor-level analysis, the small number of carriers, and surgical procedure differing between carriers and controls in the discovery cohort.

## Repository structure

```
├── visium_spatial/
│   ├── notebooks/        Quarto notebooks 01–06 and shared rendering options
│   ├── R/                shared analysis (setup.R) and report-formatting (report.R) helpers
│   ├── validation/       regression and configuration checks
│   └── resources/        MSigDB Hallmark gene sets (release 2025.1.Hs)
├── results/spatial/      exported tables; validation/ holds check outputs
├── figures/spatial/      main/ and supplementary/ figures
├── styles/report.css     shared report stylesheet
├── legacy/visium_v1/     archived original analysis
├── publication/          report navigation and site checker
├── _quarto.yml           Quarto project configuration
├── renv.lock             locked R environment
└── REPRODUCIBILITY.md
```

Raw data (`data/raw/`), processed objects (`data/processed/`) and rendered reports (`reports/`) are generated locally and not tracked.

## References

- Ståhl PL, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* 353, 78–82 (2016). https://doi.org/10.1126/science.aaf2403
- Hao Y, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol* 42, 293–304 (2024). https://doi.org/10.1038/s41587-023-01767-y
- Hafemeister C, Satija R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biol* 20, 296 (2019). https://doi.org/10.1186/s13059-019-1874-1
- Choudhary S, Satija R. Comparison and evaluation of statistical error models for scRNA-seq. *Genome Biol* 23, 27 (2022). https://doi.org/10.1186/s13059-021-02584-9
- Ahlmann-Eltze C, Huber W. glmGamPoi: fitting Gamma-Poisson generalized linear models on single cell count data. *Bioinformatics* 36, 5701–5702 (2021). https://doi.org/10.1093/bioinformatics/btaa1009
- Blondel VD, et al. Fast unfolding of communities in large networks. *J Stat Mech* P10008 (2008). https://doi.org/10.1088/1742-5468/2008/10/P10008
- Hubert L, Arabie P. Comparing partitions. *J Classif* 2, 193–218 (1985). https://doi.org/10.1007/BF01908075
- Moran PAP. Notes on continuous stochastic phenomena. *Biometrika* 37, 17–23 (1950). https://doi.org/10.2307/2332142
- Paradis E, Schliep K. ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35, 526–528 (2019). https://doi.org/10.1093/bioinformatics/bty633
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B* 57, 289–300 (1995). https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 1, 417–425 (2015). https://doi.org/10.1016/j.cels.2015.12.004
- Wu SZ, et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet* 53, 1334–1347 (2021). https://doi.org/10.1038/s41588-021-00911-1
- Kumar T, et al. A spatially resolved single-cell genomic atlas of the adult human breast. *Nature* 620, 181–191 (2023). https://doi.org/10.1038/s41586-023-06252-9
- Reed AD, et al. A single-cell atlas enables mapping of homeostatic cellular shifts in the adult human breast. *Nat Genet* 56, 652–662 (2024). https://doi.org/10.1038/s41588-024-01688-9
- Nee K, et al. Preneoplastic stromal cells promote BRCA1-mediated breast tumorigenesis. *Nat Genet* 55, 595–606 (2023). https://doi.org/10.1038/s41588-023-01298-x

Gene sets: MSigDB Hallmark collection, release 2025.1.Hs, © Broad Institute, Inc., Massachusetts Institute of Technology and Regents of the University of California, CC BY 4.0.

## Part B — BRCA1-associated breast fibroblast states

Independent computational biology project spanning 157,038 fibroblasts from 51 donors. Donor-level transcriptomics, cross-cohort PCA/scVI/inVAE evaluation, feature-exclusion experiments and gene-level analytical SHAP.

[Project overview](part-b/README.md) · [Results](part-b/report/README.md) · [Biological notebook](part-b/notebooks/01_biological_results.ipynb) · [Computational notebook](part-b/notebooks/02_representation_learning.ipynb)
