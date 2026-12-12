# Shared setup for the Visium notebooks.
#
# In each notebook:
#   project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
#   source(file.path(project_root, "visium_spatial", "R", "setup.R"))

if (!exists("project_root")) stop("Define project_root before sourcing setup.R.")
if (!requireNamespace("renv", quietly = TRUE)) source(file.path(project_root, "renv", "activate.R"))
renv::load(project = project_root)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
future::plan(future::sequential)

# ---- Paths, expectations and primary parameters --------------------------------

paths <- list(
  input = file.path(project_root, "data/raw/Visium_Human_Breast_Cancer"),
  processed = file.path(project_root, "data/processed/visium_v2"),
  results = file.path(project_root, "results/spatial"),
  validation = file.path(project_root, "results/spatial/validation"),
  main = file.path(project_root, "figures/spatial/main"),
  supplementary = file.path(project_root, "figures/spatial/supplementary"),
  legacy = file.path(project_root, "legacy/visium_v1")
)
for (p in paths[c("processed", "results", "validation", "main", "supplementary")]) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

expected <- list(spots = 4898L, genes = 36601L, flagged = 578L, clusters = 13L)

params <- list(
  hvg = 3000L, pcs = 50L, graph_pcs = 30L, k = 20L, resolution = 0.5,
  sct_seed = 1448145L, pca_seed = 42L, graph_seed = 1234L, umap_seed = 1234L,
  radius_multiplier = 1.25, moran_block = 64L
)

# Primary SCTransform estimator. Validated against the stored primary fit before and
# after installing glmGamPoi (results/spatial/validation/sct_check_*): identical variable
# genes, residuals, corrected counts and gene parameters. The glmGamPoi estimator is
# used only for the sensitivity comparison in Notebook 06.
sct_primary_args <- list(vst.flavor = "v1", method = "nb_offset",
                         exclude_poisson = TRUE, min_variance = "umi_median")
sct_glmgampoi_args <- list(vst.flavor = "v2")

# ---- Plot style -----------------------------------------------------------------

ink <- "#397A91"
accent <- "#B65A25"
research_theme <- theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.title = element_text(size = 10), legend.title = element_text(size = 9))

# Fixed colour per cluster identity (Okabe-Ito and Tol colours).
cluster_colours <- setNames(
  c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442",
    "#000000", "#882255", "#117733", "#999933", "#332288", "#8C564B"),
  as.character(0:12))

cluster_palette <- function(clusters) {
  clusters <- as.character(clusters)
  stopifnot(all(clusters %in% names(cluster_colours)))
  cluster_colours[clusters]
}

# Spatial settings from Notebook 04, which are readable at print size.
spatial_map <- function(object, feature, fill_scale, title = feature, subtitle = NULL,
                        image = "breast_cancer") {
  SpatialFeaturePlot(object, features = feature, images = image, combine = FALSE,
                     keep.scale = NULL, image.alpha = .35, pt.size.factor = 2.2,
                     alpha = c(1, 1))[[1]] +
    fill_scale + labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 9), legend.position = "bottom",
          legend.title = element_text(size = 9), legend.text = element_text(size = 8))
}

spatial_clusters <- function(object, group = "seurat_clusters", image = "breast_cancer") {
  SpatialDimPlot(object, group.by = group, images = image,
                 cols = cluster_palette(levels(factor(object[[group, drop = TRUE]]))),
                 label = FALSE, image.alpha = .35, pt.size.factor = 2.2, combine = FALSE)[[1]] +
    labs(fill = "Cluster", x = NULL, y = NULL) +
    theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
}

save_figure <- function(plot, name, width, height, dir = paths$supplementary) {
  ggsave(file.path(dir, name), plot, width = width, height = height, units = "in",
         dpi = 300, bg = "white")
}

# ---- Validation -----------------------------------------------------------------

check_object <- function(object, flags = TRUE) {
  meta <- object[[]]
  stopifnot(ncol(object) == expected$spots, !anyDuplicated(colnames(object)),
            identical(rownames(meta), colnames(object)))
  if (flags) stopifnot(is.logical(meta$flag_any), !anyNA(meta$flag_any),
                       sum(meta$flag_any) == expected$flagged)
  invisible(TRUE)
}

# Requires identical dimnames (same genes and barcodes, same order); works on sparse input.
max_abs_diff <- function(a, b) {
  stopifnot(identical(dimnames(a), dimnames(b)), !anyDuplicated(rownames(a)),
            !anyDuplicated(colnames(a)))
  max(abs(a - b))
}

# ---- Partition agreement (definition as in Notebook 02) --------------------------

adjusted_rand <- function(a, b) {
  stopifnot(length(a) == length(b), !anyNA(a), !anyNA(b))
  tab <- table(a, b)
  pair_sum <- function(x) sum(x * (x - 1) / 2)
  index <- pair_sum(tab)
  row_pairs <- pair_sum(rowSums(tab))
  col_pairs <- pair_sum(colSums(tab))
  expected_index <- row_pairs * col_pairs / choose(sum(tab), 2)
  upper <- (row_pairs + col_pairs) / 2
  if (upper == expected_index) return(if (index == upper) 1 else NA_real_)
  (index - expected_index) / (upper - expected_index)
}

# ARI establishes the same partition; label identity is checked separately because
# annotation tables refer to cluster numbers. Inputs are named by barcode.
label_agreement <- function(reference, current) {
  stopifnot(!anyDuplicated(names(reference)), !anyDuplicated(names(current)),
            setequal(names(reference), names(current)))
  current <- current[names(reference)]
  data.frame(spots = length(reference), ari = adjusted_rand(reference, current),
             identical_labels = identical(as.character(reference), as.character(current)))
}

# ---- Spatial weights and Moran's I (definitions as in Notebooks 05-06) -----------

spot_coordinates <- function(object, image = "breast_cancer") {
  coords <- GetTissueCoordinates(object[[image]])
  stopifnot(all(c("x", "y", "cell") %in% names(coords)), !anyDuplicated(coords$cell),
            setequal(coords$cell, colnames(object)))
  rownames(coords) <- coords$cell
  xy <- as.matrix(coords[colnames(object), c("x", "y"), drop = FALSE])
  stopifnot(is.numeric(xy), all(is.finite(xy)), !anyDuplicated(as.data.frame(xy)))
  xy
}

row_standardise <- function(a) {
  degree <- Matrix::rowSums(a)
  w <- Matrix::Diagonal(x = 1 / pmax(degree, 1)) %*% a
  dimnames(w) <- dimnames(a)
  w
}

# Immediate-neighbour graph: radius = multiplier x median nearest-neighbour distance.
# Pass `radius` from the full graph when building a filtered graph, so the physical
# neighbourhood is unchanged; row weights are recomputed for the retained spots.
spatial_weights <- function(xy, radius = NULL, idw = FALSE) {
  stopifnot(!is.null(rownames(xy)), !anyDuplicated(rownames(xy)))
  D <- as.matrix(dist(xy))
  diag(D) <- Inf
  if (is.null(radius)) radius <- params$radius_multiplier * median(apply(D, 1, min))
  e <- which(D <= radius, arr.ind = TRUE)
  A <- Matrix::sparseMatrix(i = e[, 1], j = e[, 2], x = 1, dims = rep(nrow(xy), 2),
                            dimnames = list(rownames(xy), rownames(xy)))
  degree <- Matrix::rowSums(A)
  out <- list(adjacency = A, neighbour = row_standardise(A), radius = radius,
              summary = data.frame(spots = nrow(xy), radius = radius, undirected_edges = sum(degree) / 2,
                                   isolated_spots = sum(degree == 0), min_degree = min(degree),
                                   median_degree = median(degree), max_degree = max(degree)))
  if (idw) {
    W <- 1 / D^2
    out$idw <- W / rowSums(W)
  }
  out
}

# Global Moran's I per column of `values` (rows named by barcode); spots with no
# neighbours have zero weight rows. Zero-variance features return NA.
moran_i <- function(values, weights, block_size = params$moran_block) {
  stopifnot(nrow(values) == nrow(weights), nrow(weights) == ncol(weights), all(is.finite(values)),
            identical(rownames(values), rownames(weights)))
  s0 <- sum(weights)
  stopifnot(is.finite(s0), s0 > 0)
  Z <- sweep(values, 2, colMeans(values), "-")
  ss <- colSums(Z^2)
  out <- rep(NA_real_, ncol(Z))
  valid <- which(is.finite(ss) & ss > 0)
  starts <- if (length(valid)) seq.int(1L, length(valid), by = block_size) else integer()
  for (start in starts) {
    ix <- valid[start:min(start + block_size - 1L, length(valid))]
    b <- Z[, ix, drop = FALSE]
    out[ix] <- nrow(Z) / s0 * colSums(b * as.matrix(weights %*% b)) / ss[ix]
  }
  setNames(out, colnames(values))
}

# ---- Expression summaries -------------------------------------------------------

# Cluster means on the linear scale of SCT-corrected counts (as in Notebook 03).
# Detection is reported from raw Spatial counts and, separately, from SCT-corrected
# counts. `labels` is named by barcode.
cluster_profile <- function(object, genes, labels, clusters = sort(unique(labels))) {
  genes <- unique(intersect(genes, rownames(object[["SCT"]])))
  stopifnot(identical(names(labels), colnames(object)), !anyDuplicated(colnames(object)))
  linear <- LayerData(object, assay = "SCT", layer = "data")[genes, colnames(object), drop = FALSE]
  linear@x <- expm1(linear@x)
  raw <- LayerData(object, assay = "Spatial", layer = "counts")[genes, colnames(object), drop = FALSE]
  bind_rows(lapply(clusters, function(cl) {
    ix <- which(labels == cl)
    data.frame(cluster = cl, gene = genes,
               log_mean_expression = log1p(Matrix::rowMeans(linear[, ix, drop = FALSE])),
               detected_pct_raw = 100 * Matrix::rowMeans(raw[, ix, drop = FALSE] > 0),
               detected_pct_sct = 100 * Matrix::rowMeans(linear[, ix, drop = FALSE] > 0))
  }))
}

# ---- Export ---------------------------------------------------------------------

write_tables <- function(tables, prefix, dir = paths$results) {
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(dir, paste0(prefix, name, ".csv")), row.names = FALSE)
  }
}

write_session <- function(prefix, dir = paths$results) {
  writeLines(trimws(capture.output(sessionInfo()), which = "right"),
             file.path(dir, paste0(prefix, "sessionInfo.txt")))
}
