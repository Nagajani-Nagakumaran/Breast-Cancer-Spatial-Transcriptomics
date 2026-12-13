# Reproducing Part A

> Historical release guide: these commands use the original directory layout at `part-a-v1.0`, not the reorganised `main` branch. The current research overview is in [Part A](part-a/README.md).

This document describes how to reproduce the Part A spatial transcriptomic analysis from raw data and how the results were validated. It covers two separate activities:

1. **Reproducing the analysis.** Anyone can download the public data, restore the locked R environment, render the six notebooks and compare the regenerated tables and figures with those tracked in this repository.
2. **Historical checkpoint regression testing.** This was used during development to show that the revised notebooks preserve the results of an earlier reviewed version. Three of the six regression scripts compare against processed R objects from that version, which are stored by the author outside the repository and are not distributed. A new user can run the other three scripts, and can use the ordinary reproduction checks below.

## Tested environment

The complete workflow was rerun from raw data, notebook by notebook in fresh R sessions, after the existing processed objects had been moved out of the repository. All 148 regression checks passed and every tracked result table and figure was unchanged; the only differences were regenerated input checksums.

| Component | Version |
|---|---|
| Operating system | macOS Tahoe 26.4.1, Apple Silicon (aarch64-apple-darwin23) |
| R | 4.6.2 |
| Quarto | 1.11.9 |
| renv | 1.3.1 |

This is one successful reproduction on one computer and operating system. Reproduction on other operating systems, processor architectures or computers has not been tested. The original analysis (tag `visium-original-v1`) was run on Windows; its archived scripts and outputs are in `legacy/visium_v1/` and are used only for historical comparison.

## Requirements

- R 4.6.2. Other R versions may restore different package builds.
- Quarto 1.11.9 or a compatible 1.x release.
- About 16 GB of RAM. Notebook 06 holds the raw counts alongside one SCTransform fit at a time and builds dense 4,898 × 4,898 distance matrices.
- An internet connection for the first `renv::restore()`. If a package has to be built from source, a compiler toolchain is needed; on macOS, install the Xcode Command Line Tools.

## 1. Obtain the code

```bash
git clone https://github.com/Nagajani-Nagakumaran/Breast-Cancer-Spatial-Transcriptomics.git
cd Breast-Cancer-Spatial-Transcriptomics
git fetch --tags
git switch --detach part-a-v1.0
```

All commands below are run from the repository root.

## 2. Download the raw data

The dataset is [Human Breast Cancer: Visium Fresh Frozen, Whole Transcriptome](https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard) (10x Genomics; Space Ranger 1.3.0; CC BY 4.0). Two files are needed: the filtered feature–barcode matrix (HDF5) and the spatial imaging archive.

```bash
mkdir -p data/raw/Visium_Human_Breast_Cancer
cd data/raw/Visium_Human_Breast_Cancer
curl -fLO https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_Human_Breast_Cancer/Visium_Human_Breast_Cancer_filtered_feature_bc_matrix.h5
curl -fLO https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_Human_Breast_Cancer/Visium_Human_Breast_Cancer_spatial.tar.gz
tar -xzf Visium_Human_Breast_Cancer_spatial.tar.gz
rm Visium_Human_Breast_Cancer_spatial.tar.gz
cd ../../..
```

If these direct links change, download the same two files ("Feature / barcode matrix HDF5 (filtered)" and "Spatial imaging data") from the dataset page.

The expected layout and checksums are below. Notebook 01 records the same values in `results/spatial/input_manifest.csv`.

```
data/raw/Visium_Human_Breast_Cancer/
├── Visium_Human_Breast_Cancer_filtered_feature_bc_matrix.h5
└── spatial/
    ├── aligned_fiducials.jpg
    ├── detected_tissue_image.jpg
    ├── scalefactors_json.json
    ├── tissue_hires_image.png
    ├── tissue_lowres_image.png
    └── tissue_positions_list.csv
```

| File | Size (bytes) | MD5 |
|---|---:|---|
| `Visium_Human_Breast_Cancer_filtered_feature_bc_matrix.h5` | 23,942,611 | `cba8d9f6e27bf79cf033a0f7b37b0f7d` |
| `spatial/aligned_fiducials.jpg` | 845,025 | `ae60a87d41c8b168247e46989cd72a17` |
| `spatial/detected_tissue_image.jpg` | 964,420 | `af6e5ff0ad785c4cf31a426771bbb072` |
| `spatial/scalefactors_json.json` | 166 | `d638e8f552073e12ca8258e32ab041d8` |
| `spatial/tissue_hires_image.png` | 3,097,902 | `45c9bf42e688c81bc3c7b38bccd22328` |
| `spatial/tissue_lowres_image.png` | 282,830 | `46e278f8debfe5e4af1af495f420fc20` |
| `spatial/tissue_positions_list.csv` | 193,278 | `4f492df52d11c70b4b1e1c308a3fb40f` |

Check the downloads against the recorded checksums:

```bash
Rscript --vanilla -e 'm <- read.csv("results/spatial/input_manifest.csv"); d <- "data/raw/Visium_Human_Breast_Cancer"; ok <- unname(tools::md5sum(file.path(d, m$file))) == m$md5; print(data.frame(file = m$file, ok)); stopifnot(all(ok))'
```

These are the local checksums of the files used for the validated analysis.

## 3. Restore the R environment

```bash
R -e 'install.packages("renv", repos = "https://cloud.r-project.org")'   # only if renv is not installed
R -e 'renv::restore(prompt = FALSE)'
R -e 'renv::status()'
```

The project `.Rprofile` activates renv automatically. Packages central to the analysis, as locked in `renv.lock`:

| Package | Version | Source |
|---|---|---|
| Seurat | 5.5.1 | CRAN |
| SeuratObject | 5.4.0 | CRAN |
| sctransform | 0.4.3 | CRAN |
| glmGamPoi | 1.26.0 | Bioconductor |
| Matrix | 1.7-6 | CRAN |
| MASS | 7.3-66 | CRAN |
| irlba | 2.4.1 | CRAN |
| RcppAnnoy | 0.0.23 | CRAN |
| uwot | 0.2.5 | CRAN |
| hdf5r | 1.3.16 | CRAN |
| ape | 5.8-1 | CRAN |
| matrixStats | 1.5.0 | CRAN |
| dplyr | 1.2.1 | CRAN |
| ggplot2 | 4.0.3 | CRAN |
| patchwork | 1.3.2 | CRAN |
| knitr | 1.52 | CRAN |
| rmarkdown | 2.32 | CRAN |

`renv.lock` is the authoritative record. Each notebook also writes its session information to `results/spatial/0N_sessionInfo.txt`.

## 4. SCTransform configuration

The primary analysis uses an explicit SCTransform configuration, defined once in `visium_spatial/R/setup.R`:

```r
sct_primary_args <- list(vst.flavor = "v1", method = "nb_offset",
                         exclude_poisson = TRUE, min_variance = "umi_median")
```

This is the native SCTransform v2 model as fitted when `glmGamPoi` is not installed. The setting has to be explicit: with `vst.flavor = "v2"`, sctransform 0.4.3 chooses `glmGamPoi_offset` whenever `glmGamPoi` is installed and `nb_offset` otherwise, so the estimator would depend on which packages happen to be present. `glmGamPoi` is part of the locked environment because Notebook 06 uses it.

`visium_spatial/validation/sct_configuration_check.R` showed that the explicit configuration reproduces the original primary fit exactly, both before and after installing `glmGamPoi`: residuals, corrected counts, log-corrected expression, gene parameters and variable genes, with a maximum difference of 0. The explicit configuration records `vst.flavor` as `NULL` rather than `v2` and omits the original `glmGamPoi_check` entry. Both expected argument differences are checked by the Notebook 02 regression script. Seeds and other parameters are in `params` in `setup.R`.

Notebook 06 fits the native v2 model with `glmGamPoi_offset` (`sct_glmgampoi_args`) as a sensitivity analysis. The primary configuration was fixed before that comparison and is not chosen on the basis of it.

## 5. Render the notebooks

The notebooks have dependencies on earlier processed objects and exported tables, so render them in order:

```bash
(
for nb in 01_data_loading_and_qc 02_normalisation_and_clustering 03_cluster_markers \
          04_tme_characterisation 05_spatial_gene_programmes 06_robustness_and_sensitivity; do
  quarto render "visium_spatial/notebooks/${nb}.qmd" --execute --no-cache || exit 1
done
)
```

Each `quarto render` call starts a new R session. Notebooks 02 and 06 are the slowest because they fit SCTransform: Notebook 06 refits it three times and also runs a log-normalised workflow. Notebook 05 builds dense inverse-distance weight matrices.

### Outputs

```
data/processed/visium_v2/         01_visium_qc.rds, 02_visium_clustered.rds,
                                  04_visium_programmes.rds, 05_visium_spatial.rds   (untracked)
results/spatial/                  input_manifest.csv, qc_*.csv, 0N_*.csv, 0N_sessionInfo.txt
figures/spatial/main/             figure_01 … figure_06
figures/spatial/supplementary/    figure_S01 … figure_S14
reports/visium_spatial/notebooks/ 0N_*.html with 0N_*_files/ (untracked)
reports/styles/report.css
```

Rendered HTML reports are not tracked; the published copies are on GitHub Pages.

## 6. Validation

### Ordinary reproduction

After rendering, compare the regenerated outputs with the tracked versions:

```bash
git status --short results figures
git diff --stat results figures
```

In the tested environment, the only differences were input checksums recorded in parameter tables, such as `input_md5` and `06_input_hashes.csv`. In the tested rerun the serialised `.rds` files had different binary checksums despite numerical agreement on the validated quantities; the analytical tables and figures did not change. On a different platform or library build, small floating-point differences may appear in numerical tables, and PNG files can differ in bytes without any analytical difference.

Two development checks were also run when the shared infrastructure was introduced:

- `setup_helper_check.R`: 15 checks that the shared helpers reproduce the earlier notebook calculations.
- `sct_configuration_check.R`: the estimator validation described in section 4. Its "pre" stage requires an environment without `glmGamPoi`.

Their outputs are in `results/spatial/validation/`. They are records of development validation, not part of routine reproduction.

### Historical checkpoint regression

Each notebook has a regression script, `visium_spatial/validation/notebook0N_regression.R`, which writes `results/spatial/validation/notebook0N_regression.csv`.

| Notebook | Checks | Reference |
|---|---:|---|
| 01 | 17 | tag `part-a-review-checkpoint` and the checkpoint object `01_visium_qc.rds` |
| 02 | 36 | tag `part-a-review-checkpoint` and the checkpoint object `02_visium_clustered.rds` |
| 03 | 20 | tag `part-a-review-checkpoint`; recomputation from current outputs |
| 04 | 25 | tag `part-a-review-checkpoint` and the checkpoint object `04_visium_programmes.rds` |
| 05 | 20 | tag `part-a-review-checkpoint`; recomputation from current outputs |
| 06 | 30 | tag `part-a-review-checkpoint`; recomputation from current outputs |
| **Total** | **148** | |

The scripts check that:

- results unchanged by the revision are reproduced, using a tolerance of 1e-10 (relative for large values) and identical cluster labels;
- intentional additions follow their stated definitions, recomputed independently where possible, for example ARI from spot assignments, Moran's I from a dense weight matrix, and detection fractions from raw counts.

Reference tables are read from the Git tag `part-a-review-checkpoint`, which is public.

The scripts for Notebooks 01, 02 and 04 also compare against original processed objects from the historical checkpoint run. They expect `/tmp/01_visium_qc_checkpoint.rds`, `/tmp/02_visium_clustered_checkpoint.rds` and `/tmp/04_visium_programmes_checkpoint.rds`. Notebooks 02 and 04 additionally require `/tmp/02_visium_clustered_checkpoint.md5` and `/tmp/04_visium_programmes_checkpoint.md5`, respectively. Verify the original objects against the author’s archived SHA-256 manifest before creating the MD5 sidecars. Never substitute newly rendered objects for these historical references. The objects are kept by the author outside the repository and are not distributed, so a new user cannot run these three scripts as supplied. The scripts for Notebooks 03, 05 and 06 need only the tag and the newly rendered outputs:

```bash
Rscript visium_spatial/validation/notebook03_regression.R
Rscript visium_spatial/validation/notebook05_regression.R
Rscript visium_spatial/validation/notebook06_regression.R
```

These scripts run from the repository root and require Git. Run them only after a complete render of Notebooks 01–06, because they read the current processed objects.

## 7. Known estimation warnings

SCTransform's per-gene negative binomial fits raise warnings from the MASS estimation routines. These are captured, counted and exported instead of being suppressed.

| Fit | Spots | Iteration limit reached | Alternation limit reached | NaNs produced |
|---|---:|---:|---:|---:|
| Primary (`nb_offset`) | 4,898 | 466 | 14 | 2 |
| Union-filtered refit (`nb_offset`) | 4,320 | 284 | 8 | 0 |
| Selective-filtered refit (`nb_offset`) | 4,684 | 298 | 6 | 2 |
| All spots (`glmGamPoi_offset`) | 4,898 | 0 | 0 | 0 |

The counts are warning events, not genes, and the logs do not record which genes were affected (`results/spatial/02_sct_warning_log.txt`, `06_sct_warning_log.txt`). Gene parameters are regularised across genes of similar mean before residuals are computed, and all stored residuals are finite. The `glmGamPoi` fit raised no warnings, shared 2,927 of 3,000 variable genes with the primary fit, and gave a clustering ARI of 0.852 and a spatial gene ranking correlation of 0.999995 (Notebook 06). The warnings are therefore documented rather than treated as evidence that the fit failed. Seurat and ggplot2 may also print informational messages, for example about replacing a fill scale; these are not analytical warnings.

## 8. External gene set

Notebook 06 compares the seven-gene hypoxia panel with `HALLMARK_HYPOXIA` from the MSigDB Human Hallmark collection, release 2025.1.Hs. The unmodified release file is tracked at `visium_spatial/resources/h.all.v2025.1.Hs.symbols.gmt`, and its source, copyright and licence are recorded in `visium_spatial/resources/README.md`. The notebook records the release, source URL, file MD5 and gene coverage in `results/spatial/06_hallmark_hypoxia_comparison.csv`: 191 of 200 genes were present in the SCT assay, and 4 are shared with the panel.

MSigDB Hallmark gene sets: © Broad Institute, Inc., Massachusetts Institute of Technology and Regents of the University of California; licensed under CC BY 4.0. Cite Liberzon A, et al. *Cell Syst* 1, 417–425 (2015), https://doi.org/10.1016/j.cels.2015.12.004.

## 9. Historical versions

| Tag | Content |
|---|---|
| `visium-original-v1` | Original Windows analysis, archived in `legacy/visium_v1/` |
| `visium-macos-baseline-v1` | Reproduction of the original analysis on macOS |
| `part-a-review-checkpoint` | Reviewed version used as the regression reference |
| `part-a-v1.0` | Final Part A release |
