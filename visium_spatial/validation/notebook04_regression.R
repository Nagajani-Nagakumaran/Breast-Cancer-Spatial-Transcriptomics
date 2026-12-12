# Regression check for the revised Notebook 04 against the stored primary object and the
# part-a-review-checkpoint result tables, with independent recomputation of new fields.
#
# Before rendering, keep a copy of the stored object and its checksum:
#   md5 -q data/processed/visium_v2/04_visium_programmes.rds > /tmp/04_visium_programmes_checkpoint.md5
#   cp data/processed/visium_v2/04_visium_programmes.rds /tmp/04_visium_programmes_checkpoint.rds
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook04_regression.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10
tag <- "part-a-review-checkpoint"
old_rds <- "/tmp/04_visium_programmes_checkpoint.rds"
old_md5 <- "/tmp/04_visium_programmes_checkpoint.md5"
stopifnot(file.exists(old_rds), file.exists(old_md5))

git_lines <- function(name) {
  out <- suppressWarnings(system2("git", c("show", paste0(tag, ":results/spatial/", name)),
                                  stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) stop("Not found at ", tag, ": ", name)
  out
}
as_cluster <- function(d) { if ("cluster" %in% names(d)) d$cluster <- as.character(d$cluster); d }
read_old <- function(name) as_cluster(read.csv(text = git_lines(name), check.names = FALSE))
read_new <- function(name) as_cluster(read.csv(file.path(paths$results, name), check.names = FALSE))

checks <- list()
record <- function(check, pass, value = pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12),
                                               pass = isTRUE(pass))
}
same_table <- function(old, new) {
  if (!all(names(old) %in% names(new)) || nrow(new) != nrow(old)) return(FALSE)
  new <- new[, names(old), drop = FALSE]
  all(vapply(names(old), function(col) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) {
      identical(is.na(a), is.na(b)) && isTRUE(all(abs(a - b) <= tol, na.rm = TRUE))
    } else identical(as.character(a), as.character(b))
  }, logical(1)))
}
same_keyed <- function(old, new, keys) {
  k_old <- do.call(paste, old[keys]); k_new <- do.call(paste, new[keys])
  if (anyDuplicated(k_new) || !all(k_old %in% k_new)) return(FALSE)
  same_table(old, new[match(k_old, k_new), , drop = FALSE])
}

# ---- Stored object ------------------------------------------------------------------

checksum <- unname(tools::md5sum(old_rds))
record("checkpoint object checksum", identical(checksum, trimws(readLines(old_md5, n = 1L))), checksum)
old <- readRDS(old_rds)
new <- readRDS(file.path(paths$processed, "04_visium_programmes.rds"))
record("barcodes identical", identical(colnames(old), colnames(new)))
old_meta <- old[[]]; new_meta <- new[[]]
module_cols <- grep("^module_.*_1$", names(old_meta), value = TRUE)
z_cols <- grep("^z_", names(old_meta), value = TRUE)
d <- max(abs(as.matrix(old_meta[module_cols]) - as.matrix(new_meta[module_cols])))
record(paste0("AddModuleScore scores, ", length(module_cols), " programmes (max abs diff)"),
       length(module_cols) == 12L && d <= tol, d)
d <- max(abs(as.matrix(old_meta[z_cols]) - as.matrix(new_meta[z_cols])))
record("standardised scores (max abs diff)", length(z_cols) == 12L && d <= tol, d)
record("original metadata columns unchanged",
       identical(rownames(old_meta), rownames(new_meta)) && same_table(old_meta, new_meta))
added <- setdiff(names(new_meta), names(old_meta))
record("added metadata columns are those from Notebook 01", setequal(added, c("flag_min2", "qc_flag_level")),
       paste(added, collapse = ";"))
d <- max_abs_diff(LayerData(old, assay = "SCT", layer = "data"), LayerData(new, assay = "SCT", layer = "data"))
record("SCT log-corrected expression (max abs diff)", d <= tol, d)
rm(old); invisible(gc())

# ---- Result tables at the checkpoint ------------------------------------------------

for (name in c("04_panels.csv", "04_panel_coverage.csv", "04_spot_scores.csv", "04_cluster_scores.csv",
               "04_peak_clusters.csv", "04_marker_evidence.csv", "04_qc_correlations.csv",
               "04_programme_correlations.csv", "04_flag_summary.csv")) {
  record(paste(name, "original columns unchanged"), same_table(read_old(name), read_new(name)))
}
record("04_marker_expression.csv original rows unchanged",
       same_keyed(read_old("04_marker_expression.csv"), read_new("04_marker_expression.csv"), c("cluster", "gene")))
par_old <- read_old("04_parameters.csv"); par_new <- read_new("04_parameters.csv")
kept <- setdiff(par_old$parameter, c("input_md5", "marker_md5"))
record("04_parameters: original settings unchanged",
       identical(par_old$value[match(kept, par_old$parameter)], par_new$value[match(kept, par_new$parameter)]))

# ---- New fields, recomputed independently -------------------------------------------

panels <- read_new("04_panels.csv")
spots <- read_new("04_spot_scores.csv")
expr <- LayerData(new, assay = "SCT", layer = "data")
diffs <- vapply(unique(spots$id), function(id) {
  genes <- panels$gene[panels$id == id & panels$available]
  s <- spots[spots$id == id, ]
  pm <- Matrix::colMeans(expr[genes, s$barcode, drop = FALSE])
  max(abs(pm - s$panel_mean), abs(pm - new_meta[s$barcode, paste0("module_", id, "_1")] - s$background))
}, numeric(1))
record("panel mean and control background match recomputation (max abs diff)", max(diffs) <= tol, max(diffs))

labels <- as.character(new$seurat_clusters)
genes <- unique(read_new("04_marker_expression.csv")$gene)
raw <- LayerData(new, assay = "Spatial", layer = "counts")[genes, , drop = FALSE] > 0
profile <- read_new("04_marker_expression.csv")
expected_raw <- vapply(seq_len(nrow(profile)), function(i)
  100 * mean(raw[profile$gene[i], labels == profile$cluster[i]]), numeric(1))
d <- max(abs(expected_raw - profile$detected_pct_raw))
record("marker expression raw detection matches recomputation (max abs diff)", d <= tol, d)
rm(new, expr, raw); invisible(gc())

summary_new <- read_new("04_cluster_scores.csv")
recomputed <- aggregate(z_score ~ id + cluster, data = spots, FUN = function(z) 100 * mean(z > 1))
m <- match(paste(summary_new$id, summary_new$cluster), paste(recomputed$id, recomputed$cluster))
d <- max(abs(summary_new$pct_z_above_1 - recomputed$z_score[m]))
record("percentage of spots with z > 1 matches spot scores (max abs diff)", !anyNA(m) && d <= tol, d)

peak <- read_new("04_peak_clusters.csv")
rule <- ifelse(peak$median_z > 1, "Enriched", ifelse(peak$median_z > 0, "Weak", "Not enriched"))
focal_ok <- all(vapply(seq_len(nrow(peak)), function(i) {
  s <- summary_new[summary_new$id == peak$id[i], ]
  peak$focal_pct_z_above_1[i] == max(s$pct_z_above_1) &&
    peak$median_z[i] == max(s$median_z) && peak$second_median_z[i] == sort(s$median_z, decreasing = TRUE)[2]
}, logical(1)))
record("peak classification, runner-up and focal cluster follow their rules",
       identical(peak$enrichment, rule) && focal_ok, paste(table(peak$enrichment), names(table(peak$enrichment)), collapse = "; "))

top10_genes <- unique(read_new("03_top10_markers.csv")$gene)
original <- c("epithelial", "tcell", "myeloid", "fibroblast", "endothelial", "proliferation")
expected_source <- ifelse(panels$id %in% original, "Original analysis",
                          ifelse(panels$gene %in% top10_genes, "Extension: top-10 overlap", "Extension: no top-10 overlap"))
record("panel provenance and top-10 overlap follow their rules",
       identical(panels$notebook03_top10, panels$gene %in% top10_genes) && identical(panels$source, expected_source),
       paste(table(panels$source), names(table(panels$source)), collapse = "; "))

components <- read_new("04_component_qc_correlations.csv")
qc_old <- read_new("04_qc_correlations.csv")
score_rows <- components[components$component == "score", ]
m <- match(paste(score_rows$id, score_rows$metric), paste(qc_old$id, qc_old$metric))
d <- max(abs(score_rows$rho - qc_old$rho[m]))
record("component correlations for scores equal the QC correlations (max abs diff)",
       !anyNA(m) && nrow(components) == 3L * nrow(qc_old) && d <= tol, d)

interp <- read_new("04_cluster_interpretation.csv")
interp$enriched_programmes[is.na(interp$enriched_programmes)] <- ""
interp$representative_markers[is.na(interp$representative_markers)] <- ""
qc02 <- read_new("02_cluster_summary.csv")
overall <- 100 * sum(qc02$flagged) / sum(qc02$spots)
enriched_expected <- vapply(interp$cluster, function(cl) {
  any(summary_new$median_z[summary_new$cluster == cl] > 1)
}, logical(1))

qc_ok <- identical(interp$qc_associated,
                   interp$flagged_pct >= 2 * overall)

enrichment_ok <- identical(interp$enriched_programmes != "",
                           unname(enriched_expected))

unresolved_ok <- all(grepl("^Unresolved", interp$provisional) ==
                     (interp$enriched_programmes == "" |
                      interp$representative_markers == ""))

membership_ok <- nrow(interp) == expected$clusters &&
  !anyDuplicated(interp$cluster) &&
  setequal(interp$cluster, summary_new$cluster)

print(c(membership = membership_ok,
        qc = qc_ok,
        enrichment = enrichment_ok,
        unresolved = unresolved_ok))

ok <- membership_ok && qc_ok && enrichment_ok && unresolved_ok
record("interpretation table follows its evidence rules", ok,
       paste0("unresolved: ", paste(interp$cluster[grepl("^Unresolved", interp$provisional)], collapse = ",")))

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook04_regression.csv"), row.names = FALSE)
print(result, right = FALSE)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 04 preserves the original programme scores; new fields are reproduced independently.")
