# Breast Cancer Transcriptomics

An independent computational research project investigating spatial
transcriptional heterogeneity and molecular programmes in breast tissue.

## Part A — Spatial transcriptomics

Analysis of a human breast cancer Visium tissue section using R,
Seurat and Quarto.

The workflow covers:

1. Data loading and quality control
2. Normalisation and clustering
3. Cluster marker analysis
4. Tumour microenvironment characterisation
5. Spatial gene and programme analysis
6. Robustness and sensitivity analysis

The completed workflow is currently undergoing methodological
refinement following a structured scientific review.

### Research outputs

- [Analysis notebooks](visium_spatial/notebooks/)
- [Main figures](figures/spatial/main/)
- [Supplementary figures](figures/spatial/supplementary/)
- [Numerical results](results/spatial/)
- [Computational validation](results/spatial/validation/)
- [Archived original analysis](legacy/visium_v1/)

## Part B — Single-cell transcriptomics

Planned investigation of BRCA1-associated fibroblast transcriptional
programmes using independent human breast single-cell RNA-sequencing
cohorts.

## Reproducibility

The R environment is managed using renv. Historical analysis versions
are preserved through Git tags.

The full project documentation will be updated after completion
of the revised spatial analysis.
