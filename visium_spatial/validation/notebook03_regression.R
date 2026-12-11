# Regression check for the revised Notebook 03 against the part-a-review-checkpoint result
# tables, with an independent recomputation of the raw and SCT detection fields.
#
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook03_regression.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10
tag <- "part-a-review-checkpoint"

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

# Columns present in the reference must be unchanged; numeric columns within tolerance.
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
# Same comparison after matching rows on cluster and gene.
same_keyed <- function(old, new) {
  key_old <- paste(old$cluster, old$gene); key_new <- paste(new$cluster, new$gene)
  if (anyDuplicated(key_new) || !all(key_old %in% key_new)) return(FALSE)
  same_table(old, new[match(key_old, key_new), , drop = FALSE])
}

# ---- Original outputs ---------------------------------------------------------------

for (name in c("03_all_markers.csv", "03_top10_markers.csv", "03_marker_summary.csv",
               "03_leading_markers.csv", "03_qc_marker_summary.csv", "03_baseline_comparison.csv")) {
  record(paste(name, "original columns unchanged"), same_table(read_old(name), read_new(name)))
}
record("03_marker_panel.csv unchanged", same_table(read_old("03_marker_panel.csv"), read_new("03_marker_panel.csv")))
for (name in c("03_cluster_expression.csv", "03_heatmap_values.csv")) {
  record(paste(name, "original rows unchanged"), same_keyed(read_old(name), read_new(name)))
}
par_old <- read_old("03_parameters.csv"); par_new <- read_new("03_parameters.csv")
kept <- setdiff(par_old$parameter, "input_md5")
record("03_parameters: original settings unchanged",
       identical(par_old$value[match(kept, par_old$parameter)], par_new$value[match(kept, par_new$parameter)]))

# ---- Independent recomputation of detection fields ----------------------------------

markers <- read_new("03_all_markers.csv")
object <- readRDS(file.path(paths$processed, "02_visium_clustered.rds"))
labels <- as.character(object$seurat_clusters)
genes <- unique(markers$gene)
raw <- LayerData(object, assay = "Spatial", layer = "counts")[genes, , drop = FALSE] > 0
sct <- LayerData(object, assay = "SCT", layer = "data")[genes, , drop = FALSE] > 0
recompute <- function(m) {
  pct1 <- pct2 <- numeric(nrow(markers))
  for (cl in unique(markers$cluster)) {
    rows <- which(markers$cluster == cl); inside <- labels == cl
    g <- markers$gene[rows]
    pct1[rows] <- round(Matrix::rowMeans(m[g, inside, drop = FALSE]), 3)
    pct2[rows] <- round(Matrix::rowMeans(m[g, !inside, drop = FALSE]), 3)
  }
  list(pct1 = pct1, pct2 = pct2)
}
r <- recompute(raw); s <- recompute(sct)
d <- max(abs(c(r$pct1 - markers$raw_pct.1, r$pct2 - markers$raw_pct.2)))
record("raw detection fractions match recomputation (max abs diff)", d <= 1e-9, d)
d <- max(abs(c(s$pct1 - markers$pct.1, s$pct2 - markers$pct.2)))
record("Seurat SCT detection fractions match recomputation (max abs diff)", d <= 1e-9, d)
record("raw min.pct flag and delta consistent",
       identical(markers$passes_min_pct_raw, pmax(markers$raw_pct.1, markers$raw_pct.2) >= 0.25) &&
         isTRUE(all(abs(markers$raw_detection_delta - (markers$raw_pct.1 - markers$raw_pct.2)) <= tol)))

profile <- read_new("03_cluster_expression.csv")
raw_profile <- LayerData(object, assay = "Spatial", layer = "counts")[unique(profile$gene), , drop = FALSE] > 0
expected_raw <- vapply(seq_len(nrow(profile)), function(i)
  100 * mean(raw_profile[profile$gene[i], labels == profile$cluster[i]]), numeric(1))
d <- max(abs(expected_raw - profile$detected_pct_raw))
record("cluster_expression raw detection matches recomputation (max abs diff)", d <= tol, d)

spots <- read.csv(file.path(paths$results, "03_spot_detection.csv"), colClasses = c(spot = "character", cluster = "character"))
sct_counts <- LayerData(object, assay = "SCT", layer = "counts")
ok <- identical(spots$spot, colnames(object)) && identical(spots$cluster, labels) &&
  all(spots$raw_detected == Matrix::colSums(LayerData(object, assay = "Spatial", layer = "counts")[rownames(sct_counts), ] > 0)) &&
  all(spots$sct_detected == Matrix::colSums(sct_counts > 0)) &&
  all(spots$difference == spots$sct_detected - spots$raw_detected)
record("spot detection counts match recomputation", ok)
rm(object, raw, sct, raw_profile, sct_counts)
invisible(gc())

# ---- New summaries and selections ---------------------------------------------------

summary_new <- read_new("03_marker_summary.csv")
fails <- tapply(!markers$passes_min_pct_raw, factor(markers$cluster, levels = summary_new$cluster), sum)
record("marker_summary raw min.pct counts match marker rows",
       identical(as.integer(summary_new$failing_raw_min_pct), as.integer(fails)),
       paste(summary_new$failing_raw_min_pct, collapse = ";"))
top <- read_new("03_top10_markers.csv")
key <- function(d) paste(d$cluster, d$gene)
record("top10 raw fields equal all_markers rows",
       same_table(markers[match(key(top), key(markers)), c("raw_pct.1", "raw_pct.2", "passes_min_pct_raw")],
                  top[c("raw_pct.1", "raw_pct.2", "passes_min_pct_raw")]))

rep <- read_new("03_representative_markers.csv")
eligible <- markers[markers$passes_adjusted_p & markers$raw_detection_delta > 0, ]
best_cluster <- vapply(rep$gene, function(g) {
  e <- eligible[eligible$gene == g, ]
  e$cluster[order(-e$raw_detection_delta, -e$avg_log2FC)][1]
}, character(1))
ranks_ok <- all(vapply(split(rep, rep$cluster), function(d)
  identical(d$rank, seq_len(nrow(d))) && !is.unsorted(rev(d$raw_detection_delta)), logical(1)))
record("representative markers: eligible, unique, assigned to best cluster, ranked",
       all(key(rep) %in% key(eligible)) && !anyDuplicated(rep$gene) && identical(unname(best_cluster), rep$cluster) &&
         all(table(rep$cluster) <= 3L) && ranks_ok, nrow(rep))

fig <- read_new("03_figure_markers.csv")
z_ok <- all(vapply(split(fig$z, fig$gene), function(z) abs(mean(z)) < 1e-9 && (abs(sd(z) - 1) < 1e-9 || all(z == 0)), logical(1)))
record("figure markers: representative genes, z-scored within gene",
       setequal(fig$gene, rep$gene) && nrow(fig) == 13L * nrow(rep) && z_ok)

qcm <- read_new("03_qc_marker_summary.csv")
top_fail <- tapply(!top$passes_min_pct_raw, factor(top$cluster, levels = qcm$cluster), sum)
record("qc_marker_summary top-10 raw counts consistent",
       identical(as.integer(qcm$top_failing_raw_min_pct), as.integer(top_fail)))

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook03_regression.csv"), row.names = FALSE)
print(result, right = FALSE)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 03 preserves the original marker results; new detection fields are reproduced independently.")
