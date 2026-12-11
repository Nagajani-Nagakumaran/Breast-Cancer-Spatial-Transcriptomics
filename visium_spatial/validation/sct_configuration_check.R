# SCTransform estimator configuration check
#
# sctransform 0.4.3: vst.flavor = "v2" overwrites `method` with "glmGamPoi_offset"
# when glmGamPoi is installed and "nb_offset" otherwise, and sets exclude_poisson = TRUE
# and min_variance = "umi_median". Seurat 5.5.1 passes n_cells = min(5000, spots), so all
# 4,898 spots are fitted. Seurat maps vst.flavor = "v1" to NULL, so the native v2 model
# can be requested explicitly. This script checks that the explicit configuration
# reproduces the stored primary fit before glmGamPoi is installed ("pre"), and that it
# still does afterwards ("post").
#
# Run from the project root:  Rscript sct_configuration_check.R pre|post

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
if (!requireNamespace("renv", quietly = TRUE)) source(file.path(project_root, "renv", "activate.R"))
renv::load(project = project_root)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
future::plan(future::sequential)

stage <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(stage)) stage <- "pre"
stopifnot(stage %in% c("pre", "post"))
glm_available <- requireNamespace("glmGamPoi", quietly = TRUE)
if (stage == "pre" && glm_available) stop("glmGamPoi is installed: run the 'pre' check without it.")
if (stage == "post" && !glm_available) stop("glmGamPoi is not installed: the 'post' check requires it.")

tol <- 1e-10
n_spots <- 4898L
processed <- file.path(project_root, "data/processed/visium_v2")
out_dir <- file.path(project_root, "results/spatial/validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- function(name) file.path(out_dir, paste0("sct_check_", stage, "_", name, ".csv"))

shared_args <- list(assay = "Spatial", new.assay.name = "SCT", variable.features.n = 3000L,
                    return.only.var.genes = TRUE, seed.use = 1448145L, verbose = FALSE)
configs <- list(
  native_v2 = list(args = list(vst.flavor = "v2"), method = "nb_offset", gated = TRUE),
  explicit_nb_offset = list(args = list(vst.flavor = "v1", method = "nb_offset",
                                        exclude_poisson = TRUE, min_variance = "umi_median"),
                            method = "nb_offset", gated = TRUE),
  glmgampoi_v2 = list(args = list(vst.flavor = "v2"), method = "glmGamPoi_offset", gated = FALSE)
)
configs <- configs[if (stage == "pre") c("native_v2", "explicit_nb_offset")
                   else c("explicit_nb_offset", "glmgampoi_v2")]

extract_sct <- function(object) {
  sct <- object[["SCT"]]
  list(args = SCTResults(sct, slot = "arguments"),
       fitted_spots = nrow(SCTResults(sct, slot = "cell.attributes")),
       parameters = SCTResults(sct, slot = "feature.attributes"),
       hvg = VariableFeatures(object, assay = "SCT"),
       residuals = LayerData(object, assay = "SCT", layer = "scale.data"),
       counts = LayerData(object, assay = "SCT", layer = "counts"),
       data = LayerData(object, assay = "SCT", layer = "data"),
       barcodes = colnames(object))
}

same_members <- function(a, b) {
  length(a) == length(b) && !anyDuplicated(a) && !anyDuplicated(b) && setequal(a, b)
}

result_row <- function(members, max_abs_diff = NA_real_, nonfinite_match = NA, detail = "", pass) {
  data.frame(members = members, nonfinite_match = nonfinite_match,
             max_abs_diff = max_abs_diff, detail = detail, pass = pass)
}

compare_matrix <- function(x, y) {
  members <- same_members(rownames(x), rownames(y)) && same_members(colnames(x), colnames(y))
  if (!members) return(result_row(FALSE, detail = "gene or barcode membership differs", pass = FALSE))
  d <- max(abs(x[rownames(y), colnames(y), drop = FALSE] - y))
  result_row(TRUE, d, detail = paste(nrow(y), "x", ncol(y)), pass = d <= tol)
}

compare_hvg <- function(x, y) {
  result_row(same_members(x, y), detail = paste0("overlap ", length(intersect(x, y)), "/", length(y)),
             pass = identical(x, y))
}

# All numeric gene attributes, including theta, intercept and fixed slope. Non-finite
# values (for example infinite theta for Poisson genes) must occur in the same places.
compare_parameters <- function(x, y) {
  numeric_cols <- function(d) names(d)[vapply(d, is.numeric, logical(1))]
  cols <- numeric_cols(y)
  members <- same_members(rownames(x), rownames(y)) && setequal(numeric_cols(x), cols)
  if (!members) return(result_row(FALSE, detail = "gene or column membership differs", pass = FALSE))
  a <- as.matrix(x[rownames(y), cols, drop = FALSE])
  b <- as.matrix(y[, cols, drop = FALSE])
  nonfinite <- identical(as.vector(is.na(a)), as.vector(is.na(b))) &&
    identical(as.vector(is.infinite(a)), as.vector(is.infinite(b))) &&
    all(a[is.infinite(a)] == b[is.infinite(b)])
  finite <- is.finite(a) & is.finite(b)
  d <- if (any(finite)) max(abs(a[finite] - b[finite])) else 0
  result_row(TRUE, d, nonfinite, paste(cols, collapse = ";"), nonfinite && d <= tol)
}

argument_rows <- function(name, fit, method) {
  a <- fit$args
  fields <- c("method", "vst.flavor", "n_cells", "n_genes", "exclude_poisson", "min_variance",
              "theta_regularization", "use_geometric_mean", "bin_size", "min_cells")
  value <- vapply(fields, function(f) if (is.null(a[[f]])) "NULL" else paste(format(a[[f]]), collapse = ","),
                  character(1))
  value <- c(value, fitted_spots = as.character(fit$fitted_spots),
             barcodes_match = as.character(identical(fit$barcodes, reference_barcodes)))
  expected <- setNames(rep(NA_character_, length(value)), names(value))
  expected[c("method", "n_cells", "exclude_poisson", "min_variance", "fitted_spots", "barcodes_match")] <-
    c(method, n_spots, "TRUE", "umi_median", n_spots, "TRUE")
  data.frame(stage = stage, configuration = name, argument = names(value), value = unname(value),
             expected = unname(expected), pass = is.na(expected) | value == expected)
}

qc_object <- readRDS(file.path(processed, "01_visium_qc.rds"))
reference_barcodes <- colnames(qc_object)
stopifnot(length(reference_barcodes) == n_spots, !anyDuplicated(reference_barcodes),
          !anyDuplicated(rownames(qc_object)))
reference <- extract_sct(readRDS(file.path(processed, "02_visium_clustered.rds")))
invisible(gc())

arguments <- list(stored_primary = argument_rows("stored_primary", reference, "nb_offset"))
comparisons <- list()
warning_counts <- list()
write.csv(data.frame(stage = stage,
                     package = c("Seurat", "SeuratObject", "sctransform", "MASS", "Matrix", "glmGamPoi"),
                     version = vapply(c("Seurat", "SeuratObject", "sctransform", "MASS", "Matrix", "glmGamPoi"),
                                      function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "absent",
                                      character(1))),
          out_file("versions"), row.names = FALSE)

write_outputs <- function() {
  write.csv(do.call(rbind, comparisons), out_file("comparison"), row.names = FALSE)
  write.csv(do.call(rbind, arguments), out_file("arguments"), row.names = FALSE)
  write.csv(do.call(rbind, warning_counts), out_file("warnings"), row.names = FALSE)
}

# One fit at a time; only the extracted layers are kept, and they are released after comparison.
for (name in names(configs)) {
  cfg <- configs[[name]]
  messages <- character()
  fit <- tryCatch(
    withCallingHandlers(
      extract_sct(do.call(SCTransform, c(list(object = qc_object), shared_args, cfg$args))),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)

  tab <- table(messages)
  warning_counts[[name]] <- data.frame(stage = stage, configuration = name,
                                       message = if (length(tab)) names(tab) else "none",
                                       events = if (length(tab)) as.integer(tab) else 0L)
  if (inherits(fit, "error")) {
    comparisons[[name]] <- cbind(stage = stage, configuration = name, quantity = "fit",
                                 result_row(FALSE, detail = conditionMessage(fit), pass = FALSE),
                                 gated = cfg$gated)
  } else {
    arguments[[name]] <- argument_rows(name, fit, cfg$method)
    comparisons[[name]] <- cbind(
      stage = stage, configuration = name,
      rbind(cbind(quantity = "variable_features", compare_hvg(fit$hvg, reference$hvg)),
            cbind(quantity = "pearson_residuals", compare_matrix(fit$residuals, reference$residuals)),
            cbind(quantity = "corrected_counts", compare_matrix(fit$counts, reference$counts)),
            cbind(quantity = "log_corrected_expression", compare_matrix(fit$data, reference$data)),
            cbind(quantity = "gene_parameters", compare_parameters(fit$parameters, reference$parameters))),
      gated = cfg$gated)
  }
  rm(fit)
  invisible(gc())
  write_outputs()
}

comparison <- do.call(rbind, comparisons)
argument_table <- do.call(rbind, arguments)
print(comparison)
print(argument_table[!argument_table$pass | !is.na(argument_table$expected), ])

failed <- c(with(comparison, paste(configuration, quantity)[(gated & !(pass %in% TRUE)) | quantity == "fit"]),
            with(argument_table, paste(configuration, argument)[!pass]))
if (length(failed)) stop("Validation failed: ", paste(failed, collapse = "; "))
message("All gated configurations reproduce the stored primary fit within ", tol, ".")
