# Regression check for the revised Notebook 06 against the part-a-review-checkpoint result
# tables, with independent recomputation of the new comparisons.
#
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook06_regression.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10   # relative to max(1, |value|)
tag <- "part-a-review-checkpoint"

git_lines <- function(name) {
  out <- suppressWarnings(system2("git", c("show", paste0(tag, ":results/spatial/", name)),
                                  stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) stop("Not found at ", tag, ": ", name)
  out
}
as_chr <- function(d) { for (col in intersect(c("cluster", "reference_cluster", "best_cluster", "peak_cluster"), names(d))) d[[col]] <- as.character(d[[col]]); d }
read_old <- function(name) as_chr(read.csv(text = git_lines(name), check.names = FALSE))
read_new <- function(name) as_chr(read.csv(file.path(paths$results, name), check.names = FALSE))

checks <- list()
record <- function(check, pass, value = pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12),
                                               pass = isTRUE(pass))
}
close_enough <- function(a, b) identical(is.na(a), is.na(b)) &&
  isTRUE(all(abs(a - b) <= tol * pmax(1, abs(a)), na.rm = TRUE))
# Columns and leading rows of the reference must be unchanged.
same_table <- function(old, new) {
  if (!all(names(old) %in% names(new)) || nrow(new) < nrow(old)) return(FALSE)
  new <- new[seq_len(nrow(old)), names(old), drop = FALSE]
  all(vapply(names(old), function(col) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) close_enough(a, b) else identical(as.character(a), as.character(b))
  }, logical(1)))
}
own_ari <- function(a, b) {
  tab <- table(a, b); pairs <- function(x) sum(choose(x, 2))
  idx <- pairs(tab); r <- pairs(rowSums(tab)); c <- pairs(colSums(tab))
  expected_idx <- r * c / choose(sum(tab), 2)
  (idx - expected_idx) / ((r + c) / 2 - expected_idx)
}

# ---- Original outputs ---------------------------------------------------------------

for (name in c("06_clustering_grid.csv", "06_normalisation_comparison.csv", "06_cluster_matches.csv",
               "06_spot_assignments.csv", "06_cluster_retention.csv", "06_sct_warnings.csv",
               "06_programme_coverage.csv", "06_programme_stability.csv", "06_programme_profiles.csv",
               "06_graph_summary.csv", "06_spatial_sensitivity.csv", "06_gene_rank_summary.csv",
               "06_gene_rank_comparison.csv", "06_summary.csv")) {
  record(paste(name, "original rows and columns unchanged"), same_table(read_old(name), read_new(name)))
}
record("06_sct_warning_log.txt unchanged",
       identical(git_lines("06_sct_warning_log.txt"), readLines(file.path(paths$results, "06_sct_warning_log.txt"))))
peaks_old <- read_old("06_programme_peaks.csv"); peaks_new <- read_new("06_programme_peaks.csv")
key <- function(d) paste(d$method, d$id, d$statistic)
m <- match(key(peaks_old), key(peaks_new))
record("06_programme_peaks original rows unchanged", !anyNA(m) && same_table(peaks_old, peaks_new[m, ]))
par_old <- read_old("06_parameters.csv"); par_new <- read_new("06_parameters.csv")
kept <- setdiff(par_old$parameter, "glmGamPoi_available")
record("06_parameters: original settings unchanged; glmGamPoi now installed",
       identical(par_old$value[match(kept, par_old$parameter)], par_new$value[match(kept, par_new$parameter)]) &&
         par_new$value[par_new$parameter == "glmGamPoi_available"] == "TRUE")

# ---- Selective filter and retention -------------------------------------------------

qc <- read.csv(file.path(paths$results, "qc_spot_metrics.csv"))
labels <- read_new("02_spot_clusters.csv")
stopifnot(identical(qc$spot, labels$spot))
retention <- read_new("06_cluster_retention.csv")
sel_expected <- tapply(!qc$flag_min2, labels$cluster, sum)
record("selective filter excludes 214 spots; per-cluster retention recomputed",
       sum(qc$flag_min2) == 214L && identical(qc$flag_min2, qc$flag_n >= 2) &&
         identical(as.integer(retention$selective_retained), as.integer(sel_expected[retention$cluster])) &&
         close_enough(retention$selective_retained_pct, 100 * retention$selective_retained / retention$total))

# ---- Partitions recomputed from spot assignments ------------------------------------

assign <- read_new("06_spot_assignments.csv")
norm <- read_new("06_normalisation_comparison.csv")
matches <- read_new("06_cluster_matches.csv")
scenarios <- c("QC-filtered SCT", "Log-normalised", "Selective-filtered SCT", "glmGamPoi SCT")
expected_spots <- c(4320L, 4898L, 4684L, 4898L)
ari_ok <- jac_ok <- logical()
for (i in seq_along(scenarios)) {
  a <- assign[assign$scenario == scenarios[i], ]
  expected_members <- switch(scenarios[i], "QC-filtered SCT" = qc$spot[!qc$flag_any],
                             "Selective-filtered SCT" = qc$spot[!qc$flag_min2], qc$spot)
  ari_ok[i] <- nrow(a) == expected_spots[i] && !anyDuplicated(a$barcode) &&
    setequal(a$barcode, expected_members) &&
    identical(a$reference_cluster, labels$cluster[match(a$barcode, labels$spot)]) && close_enough(own_ari(a$reference_cluster, a$cluster), norm$ari[norm$scenario == scenarios[i]])
  tab <- table(a$reference_cluster, a$cluster)
  j <- tab / (outer(rowSums(tab), colSums(tab), "+") - tab)
  best <- apply(j, 1, max)
  m <- matches[matches$scenario == scenarios[i], ]
  jac_ok[i] <- close_enough(unname(best[m$reference_cluster]), m$jaccard)
}
record("ARI for the four workflows recomputed from assignments", all(ari_ok),
       paste(signif(norm$ari, 4), collapse = ";"))
record("best-match Jaccard for the four workflows recomputed", all(jac_ok))
sel_assign <- assign[assign$scenario == "Selective-filtered SCT", ]
record("selective workflow contains exactly the spots meeting fewer than two criteria",
       setequal(sel_assign$barcode, qc$spot[!qc$flag_min2]))

robust <- read_new("06_cluster_robustness.csv")
jcols <- c("union_jaccard", "selective_jaccard", "lognorm_jaccard", "glm_jaccard")
min_j <- apply(as.matrix(robust[jcols]), 1, min, na.rm = TRUE)
rule <- ifelse(min_j >= .75, "Stable", ifelse(min_j < .5, "Sensitive", "Partly stable"))
lookup <- function(s) { m <- matches[matches$scenario == s, ]; m$jaccard[match(robust$cluster, m$reference_cluster)] }
record("cluster robustness table follows matches and its rule",
       identical(robust$correspondence, rule) && close_enough(robust$min_workflow_jaccard, min_j) &&
          !anyDuplicated(robust$cluster) && setequal(robust$cluster, retention$cluster) &&
          close_enough(robust$union_retained, retention$retained[match(robust$cluster, retention$cluster)]) &&
          close_enough(robust$selective_retained, retention$selective_retained[match(robust$cluster, retention$cluster)]) &&
          close_enough(robust$union_jaccard, lookup("QC-filtered SCT")) &&
          close_enough(robust$selective_jaccard, lookup("Selective-filtered SCT")) &&
          close_enough(robust$lognorm_jaccard, lookup("Log-normalised")) &&
          close_enough(robust$glm_jaccard, lookup("glmGamPoi SCT")),
       paste(robust$cluster, robust$correspondence, sep = ":", collapse = "; "))

# ---- Estimator comparison -----------------------------------------------------------

estimator <- read_new("06_estimator_comparison.csv")
resid_cor <- read_new("06_residual_correlations.csv")
screen <- read_new("05_global_moran.csv")
glm_hvg <- read_new("06_estimator_variable_genes.csv")
primary_hvg <- read_new("02_variable_genes.csv")
rank_summary <- read_new("06_gene_rank_summary.csv")
glm_row <- rank_summary[grepl("glmGamPoi", rank_summary$method), ]
record("estimator comparison: methods, warnings and shared-gene membership",
       estimator$primary_method == "nb_offset" && estimator$alternative_method == "glmGamPoi_offset" &&
         estimator$primary_warnings == length(readLines(file.path(paths$results, "02_sct_warning_log.txt"))) &&
          setequal(resid_cor$gene, intersect(screen$gene, glm_hvg$gene)) && !anyDuplicated(resid_cor$gene) &&
          nrow(glm_hvg) == 3000L && !anyDuplicated(glm_hvg$gene) &&
          estimator$shared_variable_genes == length(intersect(primary_hvg$gene, glm_hvg$gene)) &&
         estimator$screen_genes_shared == nrow(resid_cor) && glm_row$compared_genes == nrow(resid_cor) &&
         close_enough(estimator$median_residual_correlation, median(resid_cor$pearson_r)),
       paste0(estimator$screen_genes_shared, " shared genes; ", estimator$alternative_warnings, " warnings"))
comparison <- read_new("06_gene_rank_comparison.csv")
nb <- read_new("05_neighbour_moran.csv")
ok <- is.finite(comparison$glm_neighbour_i)
record("glmGamPoi ranking agreement recomputed on shared genes",
       close_enough(comparison$primary_neighbour_i, nb$moran_i[match(comparison$gene, nb$gene)]) &&
          setequal(comparison$gene[ok], resid_cor$gene) &&
         close_enough(glm_row$rank_rho, cor(comparison$primary_neighbour_i[ok], comparison$glm_neighbour_i[ok], method = "spearman")),
       glm_row$rank_rho)
sel_rows <- rank_summary[grepl("selective", rank_summary$method), ]
record("selective-filter ranking agreement recomputed",
       close_enough(sel_rows$rank_rho, c(cor(comparison$primary_i, comparison$selective_i, method = "spearman"),
                                          cor(comparison$primary_i[is.finite(comparison$selective_refit_i)],
                                              comparison$selective_refit_i[is.finite(comparison$selective_refit_i)], method = "spearman"))))

# ---- Filtered graphs ----------------------------------------------------------------

coords <- read_new("05_coordinates.csv")
graph <- read_new("06_graph_summary.csv")
isolates <- function(keep) {
  xy <- as.matrix(coords[keep, c("x", "y")])
  D <- as.matrix(dist(xy)); diag(D) <- Inf
  sum(rowSums(D <= graph$radius[1]) == 0)
}
iso_union <- isolates(coords$barcode %in% qc$spot[!qc$flag_any])
iso_sel <- isolates(coords$barcode %in% qc$spot[!qc$flag_min2])
record("isolated spots at the full-tissue radius recomputed (union; selective)",
       iso_union == graph$isolates[graph$spot_set == "Retained spots"] &&
         iso_sel == graph$isolates[graph$spot_set == "Selective retained spots"] &&
         all(graph$radius == graph$radius[1]), paste(iso_union, iso_sel, sep = "; "))

# ---- Hallmark hypoxia ---------------------------------------------------------------

hall <- read_new("06_hallmark_hypoxia_comparison.csv")
genes <- read_new("06_hallmark_hypoxia_genes.csv")
gmt_file <- file.path(project_root, "visium_spatial", "resources", paste0("h.all.v", hall$msigdb_version, ".symbols.gmt"))
line <- strsplit(grep("^HALLMARK_HYPOXIA\t", readLines(gmt_file), value = TRUE), "\t")[[1]]
panel <- read_new("04_panels.csv")
record("Hallmark gene list, provenance and coverage consistent with the release file",
       identical(unname(tools::md5sum(gmt_file)), hall$file_md5) && identical(genes$gene, unique(line[-(1:2)])) &&
         hall$source_url == line[2] && hall$genes_scored == sum(genes$in_sct) &&
          hall$genes_in_set == nrow(genes) && hall$shared_with_panel == sum(genes$in_hypoxia_panel) &&
          identical(genes$in_hypoxia_panel, genes$gene %in% panel$gene[panel$id == "hypoxia" & panel$available]) &&
          hall$release_url == paste0("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/", hall$msigdb_version,
                                    "/h.all.v", hall$msigdb_version, ".symbols.gmt"),
       paste0(hall$genes_in_set, " genes; ", hall$genes_scored, " scored; ", hall$shared_with_panel, " shared"))

# Independently reconstruct selective-filter spatial values from the primary object.
obj <- readRDS(file.path(paths$processed, "04_visium_programmes.rds"))
obj_meta <- obj[[]]
sct_data <- LayerData(obj, assay = "SCT", layer = "data")
record("Hallmark SCT gene coverage matches the primary assay",
       identical(genes$in_sct, genes$gene %in% rownames(sct_data)))
spatial <- read_new("06_spatial_sensitivity.csv")
keep <- coords$barcode[coords$barcode %in% qc$spot[!qc$flag_min2]]
stopifnot(!anyDuplicated(keep), all(keep %in% colnames(obj)))
cn <- spatial$feature[spatial$family == "Candidate gene"]
pn <- spatial$feature[spatial$family == "Programme"]
Y <- cbind(t(as.matrix(sct_data[cn, keep, drop = FALSE])),
           as.matrix(obj_meta[keep, paste0("module_", pn, "_1"), drop = FALSE]))
colnames(Y) <- c(cn, pn)
xy <- as.matrix(coords[match(keep, coords$barcode), c("x", "y")])
D <- as.matrix(dist(xy)); diag(D) <- Inf
A <- Matrix::Matrix(D <= graph$radius[1], sparse = TRUE)
rm(D); invisible(gc())
w <- Matrix::Diagonal(x = 1 / pmax(1, Matrix::rowSums(A))) %*% A
own_moran <- function(v) {
  z <- sweep(v, 2, colMeans(v), "-")
  nrow(z) / sum(w) * colSums(z * as.matrix(w %*% z)) / colSums(z^2)
}
design <- cbind(1, splines::ns(log1p(obj_meta[keep, "nCount_Spatial"]), df = 3L),
                splines::ns(obj_meta[keep, "percent.mt"], df = 3L))
fit <- qr(design)
stopifnot(fit$rank == ncol(design))
m <- match(colnames(Y), spatial$feature)
a <- unname(own_moran(Y)); b <- unname(own_moran(qr.resid(fit, Y)))
record("selective spatial statistics and QC adjustment independently recomputed",
       !anyNA(m) && close_enough(a, spatial$selective_i[m]) && close_enough(b, spatial$selective_qc_i[m]),
       max(abs(a - spatial$selective_i[m]), abs(b - spatial$selective_qc_i[m])))
rm(obj, sct_data, A, w, Y); invisible(gc())

summary_new <- read_new("06_summary.csv")
record("summary consistent with workflow tables",
       close_enough(summary_new$selective_ari, norm$ari[norm$scenario == "Selective-filtered SCT"]) &&
         close_enough(summary_new$glm_ari, norm$ari[norm$scenario == "glmGamPoi SCT"]) &&
         summary_new$selective_spots == 4684L && summary_new$glm_screen_genes_shared == nrow(resid_cor))

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook06_regression.csv"), row.names = FALSE)
print(result, right = FALSE)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 06 preserves the original sensitivity results; new comparisons are reproduced independently.")
