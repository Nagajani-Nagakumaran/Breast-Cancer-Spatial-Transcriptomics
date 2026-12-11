# Regression check for the revised Notebook 02 against the stored primary object and the
# part-a-review-checkpoint result tables.
#
# Before rendering, keep a copy of the stored primary object and its checksum:
#   md5 -q data/processed/visium_v2/02_visium_clustered.rds > /tmp/02_visium_clustered_checkpoint.md5
#   cp data/processed/visium_v2/02_visium_clustered.rds /tmp/02_visium_clustered_checkpoint.rds
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook02_regression.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10
tag <- "part-a-review-checkpoint"
old_rds <- "/tmp/02_visium_clustered_checkpoint.rds"
old_md5 <- "/tmp/02_visium_clustered_checkpoint.md5"
stopifnot(file.exists(old_rds), file.exists(old_md5))

git_lines <- function(name) {
  out <- suppressWarnings(system2("git", c("show", paste0(tag, ":results/spatial/", name)),
                                  stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) stop("Not found at ", tag, ": ", name)
  out
}
read_old <- function(name, ...) read.csv(text = git_lines(name), check.names = FALSE, ...)
read_new <- function(name, ...) read.csv(file.path(paths$results, name), check.names = FALSE, ...)

checks <- list()
record <- function(check, pass, value = pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12),
                                               pass = isTRUE(pass))
}

# Columns present in the reference must be unchanged; numeric columns within tolerance.
same_table <- function(old, new, rows = seq_len(nrow(old))) {
  if (!all(names(old) %in% names(new)) || nrow(new) < max(rows)) return(FALSE)
  new <- new[rows, names(old), drop = FALSE]
  all(vapply(names(old), function(col) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) {
      identical(is.na(a), is.na(b)) && isTRUE(all(abs(a - b) <= tol, na.rm = TRUE))
    } else identical(as.character(a), as.character(b))
  }, logical(1)))
}

# All numeric gene attributes; non-finite values must occur in the same places.
parameter_diff <- function(x, y) {
  cols <- names(y)[vapply(y, is.numeric, logical(1))]
  if (!identical(rownames(x), rownames(y)) || !all(cols %in% names(x))) return(Inf)
  a <- as.matrix(x[, cols, drop = FALSE]); b <- as.matrix(y[, cols, drop = FALSE])
  same_nonfinite <- identical(is.na(a), is.na(b)) && identical(is.infinite(a), is.infinite(b)) &&
    all(a[is.infinite(a)] == b[is.infinite(b)])
  if (!same_nonfinite) return(Inf)
  finite <- is.finite(a)
  if (any(finite)) max(abs(a[finite] - b[finite])) else 0
}

# ---- Stored primary object ----------------------------------------------------------

checksum <- unname(tools::md5sum(old_rds))
record("checkpoint object checksum", identical(checksum, trimws(readLines(old_md5, n = 1L))), checksum)

old <- readRDS(old_rds)
new <- readRDS(file.path(paths$processed, "02_visium_clustered.rds"))
record("barcodes identical", identical(colnames(old), colnames(new)))

d <- max_abs_diff(LayerData(old, assay = "Spatial", layer = "counts"),
                  LayerData(new, assay = "Spatial", layer = "counts"))
record("raw Spatial counts identical", d == 0, d)
for (layer in c("scale.data", "counts", "data")) {
  label <- c(scale.data = "SCT Pearson residuals", counts = "SCT corrected counts",
             data = "SCT log-corrected expression")[[layer]]
  d <- max_abs_diff(LayerData(old, assay = "SCT", layer = layer), LayerData(new, assay = "SCT", layer = layer))
  record(paste(label, "(max abs diff)"), d <= tol, d)
}
record("variable features identical (order included)",
       identical(VariableFeatures(old, assay = "SCT"), VariableFeatures(new, assay = "SCT")))
d <- parameter_diff(SCTResults(new[["SCT"]], slot = "feature.attributes"),
                    SCTResults(old[["SCT"]], slot = "feature.attributes"))
record("SCT gene parameters (max abs diff)", d <= tol, d)

args_old <- SCTResults(old[["SCT"]], slot = "arguments")
args_new <- SCTResults(new[["SCT"]], slot = "arguments")
keys <- union(names(args_old), names(args_new))
differs <- keys[!vapply(keys, function(k) identical(args_old[[k]], args_new[[k]]), logical(1))]
record("SCT model arguments differ only in flavour and availability check",
       setequal(differs, c("vst.flavor", "glmGamPoi_check")) &&
         identical(args_old$vst.flavor, "v2") &&
         is.null(args_new$vst.flavor) &&
         identical(args_old$glmGamPoi_check, FALSE) &&
         is.null(args_new$glmGamPoi_check),
       if (length(differs)) paste(differs, collapse = ";") else "none")

old_labels <- setNames(as.character(old$seurat_clusters), colnames(old))
new_labels <- setNames(as.character(new$seurat_clusters), colnames(new))
record("cluster labels and levels identical",
       identical(old_labels, new_labels) && identical(levels(old$seurat_clusters), levels(new$seurat_clusters)))
agreement <- label_agreement(old_labels, new_labels)
record("cluster ARI", isTRUE(agreement$ari == 1), agreement$ari)

d <- max_abs_diff(old[["SCT_snn"]], new[["SCT_snn"]])
record("shared nearest-neighbour graph (max abs diff)", d <= tol, d)
d <- max_abs_diff(Embeddings(old, "pca"), Embeddings(new, "pca"))
record("PCA scores (max abs diff)", d <= tol, d)
d <- max_abs_diff(Loadings(old, "pca"), Loadings(new, "pca"))
record("PCA loadings (max abs diff)", d <= tol, d)
d <- max(abs(Stdev(old, "pca") - Stdev(new, "pca")))
record("PCA standard deviations (max abs diff)", d <= tol, d)
d <- max_abs_diff(Embeddings(old, "umap"), Embeddings(new, "umap"))
record("UMAP coordinates (max abs diff)", d <= tol, d)

old_meta <- old[[]]; new_meta <- new[[]]
record("original metadata columns unchanged",
       identical(rownames(old_meta), rownames(new_meta)) && same_table(old_meta, new_meta))
added <- setdiff(names(new_meta), names(old_meta))
record("added metadata columns are those from Notebook 01", setequal(added, c("flag_min2", "qc_flag_level")),
       paste(added, collapse = ";"))

pca_new <- Embeddings(new, "pca")[, 1:10]
umap_new <- Embeddings(new, "umap")
rm(old, new)
invisible(gc())

# ---- Result tables at the checkpoint ------------------------------------------------

for (name in c("02_variable_genes.csv", "02_pca_variance.csv", "02_pca_loadings.csv",
               "02_pca_qc_correlations.csv", "02_sct_warnings.csv")) {
  record(paste(name, "unchanged"), same_table(read_old(name), read_new(name)))
}
record("02_sct_warning_log.txt unchanged",
       identical(git_lines("02_sct_warning_log.txt"), readLines(file.path(paths$results, "02_sct_warning_log.txt"))))
record("02_cluster_summary: original columns unchanged",
       same_table(read_old("02_cluster_summary.csv"), read_new("02_cluster_summary.csv")))
record("02_spot_clusters: original columns unchanged",
       same_table(read_old("02_spot_clusters.csv"), read_new("02_spot_clusters.csv")))

norm_old <- read_old("02_normalisation.csv"); norm_new <- read_new("02_normalisation.csv")
quantitative <- c("Spots", "SCT gene features", "Variable genes", "Non-finite residuals", "Warning events")
record("02_normalisation: quantitative rows unchanged",
       identical(norm_old$value[match(quantitative, norm_old$metric)],
                 norm_new$value[match(quantitative, norm_new$metric)]))
par_old <- read_old("02_parameters.csv"); par_new <- read_new("02_parameters.csv")
primary <- c("hvg", "pcs", "graph_pcs", "k", "resolution", "sct_seed", "pca_seed", "graph_seed", "umap_seed")
record("02_parameters: primary parameters unchanged",
       identical(par_old$value[match(primary, par_old$parameter)], par_new$value[match(primary, par_new$parameter)]))

record("02_baseline_comparison: original columns unchanged",
       same_table(read_old("02_baseline_comparison.csv"), read_new("02_baseline_comparison.csv")))
cont_old <- as.matrix(read_old("02_baseline_cluster_contingency.csv", row.names = 1))
cont_new <- as.matrix(read_new("02_baseline_cluster_contingency.csv", row.names = 1))
record("02_baseline_cluster_contingency unchanged", identical(cont_old, cont_new))

# ---- New and intentionally changed outputs ------------------------------------------

emb <- read_new("02_spot_embeddings.csv", colClasses = c(spot = "character", cluster = "character"))
record("spot embeddings: barcodes and clusters aligned with object",
       identical(emb$spot, rownames(pca_new)) && identical(emb$cluster, unname(new_labels[emb$spot])))
d <- max(abs(as.matrix(emb[paste0("PC", 1:10)]) - unname(pca_new)),
         abs(as.matrix(emb[c("UMAP1", "UMAP2")]) - unname(umap_new)))
record("spot embeddings: PC1-PC10 and UMAP match object (max abs diff)", d <= tol, d)

spots <- read_new("02_spot_clusters.csv", colClasses = c(cluster = "character"))
summary_new <- read_new("02_cluster_summary.csv", colClasses = c(cluster = "character"))
by_cluster <- function(x) as.vector(tapply(x, factor(spots$cluster, levels = summary_new$cluster), sum))
record("cluster flag counts match spot-level flags",
       identical(as.integer(summary_new$low_counts), as.integer(by_cluster(spots$flag_low_counts))) &&
         identical(as.integer(summary_new$low_features), as.integer(by_cluster(spots$flag_low_features))) &&
         identical(as.integer(summary_new$high_mt), as.integer(by_cluster(spots$flag_high_mt))) &&
         identical(as.integer(summary_new$flagged_min2), as.integer(by_cluster(spots$flag_min2))) &&
         isTRUE(all(abs(summary_new$flagged_min2_pct - 100 * summary_new$flagged_min2 / summary_new$spots) <= tol)))
totals <- colSums(summary_new[c("low_counts", "low_features", "high_mt", "flagged", "flagged_min2")])
record("flag totals (low counts, low genes, high mito, any, two or more)",
       identical(unname(totals), c(194, 267, 349, 578, 214)), paste(totals, collapse = ";"))

colours <- read_new("02_cluster_colours.csv", colClasses = "character")
record("cluster colours are the fixed palette",
       identical(setNames(colours$colour, colours$cluster), cluster_colours[colours$cluster]) &&
         nrow(colours) == expected$clusters)
model <- read_new("02_sct_model_arguments.csv", colClasses = "character")
record("stored SCT model: nb_offset fitted on all spots",
       identical(model$value[match(c("method", "fitted_spots"), model$argument)], c("nb_offset", "4898")))

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook02_regression.csv"), row.names = FALSE)
print(result, right = FALSE)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 02 reproduces the stored primary fit and checkpoint tables; only the agreed changes differ.")
