# Regression check for the revised Notebook 05 against the part-a-review-checkpoint result
# tables, with an independent recomputation of the neighbour-based statistics.
#
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook05_regression.R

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
read_old <- function(name) read.csv(text = git_lines(name), check.names = FALSE)
read_new <- function(name) read.csv(file.path(paths$results, name), check.names = FALSE)

checks <- list()
record <- function(check, pass, value = pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12),
                                               pass = isTRUE(pass))
}
close_enough <- function(a, b) {
  if (length(a) != length(b)) return(FALSE)
  a <- as.numeric(a); b <- as.numeric(b)
  if (!identical(is.na(a), is.na(b)) || !identical(is.finite(a), is.finite(b))) return(FALSE)
  finite <- is.finite(a)
  if (!identical(a[!finite], b[!finite])) return(FALSE)
  isTRUE(all(abs(a[finite] - b[finite]) <= tol * pmax(1, abs(a[finite]))))
}
# Validate log probabilities directly, including underflowed and subnormal values.
check_log_probabilities <- function(d) {
  lp <- pmin(0, log(2) + pnorm(-abs((d$moran_i - d$expected_i) / d$null_sd), log.p = TRUE))
  o <- order(lp)
  lq <- numeric(length(lp))
  lq[o] <- pmin(0, rev(cummin(rev(lp[o] + log(length(o)) - log(seq_along(o))))))
  normal <- lp >= log(.Machine$double.xmin)
  all(is.finite(d$log10_p_value), is.finite(d$log10_p_adj_bh)) &&
    all(d$p_value[normal] > 0) &&
    close_enough(log(d$p_value[normal]), lp[normal]) &&
    close_enough(d$log10_p_value, lp / log(10)) &&
    close_enough(d$log10_p_adj_bh, lq / log(10)) &&
    close_enough(d$p_adj_bh, p.adjust(d$p_value, "BH"))
}
same_table <- function(old, new) {
  if (!all(names(old) %in% names(new)) || nrow(new) < nrow(old)) return(FALSE)
  new <- new[seq_len(nrow(old)), names(old), drop = FALSE]
  all(vapply(names(old), function(col) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) close_enough(a, b) else identical(as.character(a), as.character(b))
  }, logical(1)))
}

# ---- Original outputs ---------------------------------------------------------------

for (name in c("05_graph_summary.csv", "05_global_moran.csv", "05_top50.csv", "05_baseline_comparison.csv",
               "05_baseline_gene_comparison.csv", "05_coordinates.csv")) {
  old <- read_old(name); new <- read_new(name)
  record(paste(name, "unchanged"), nrow(old) == nrow(new) && same_table(old, new))
}
for (name in c("05_selected_spatial.csv", "05_summary.csv")) {
  old <- read_old(name); new <- read_new(name)
  record(paste(name, "original columns unchanged"), nrow(old) == nrow(new) && same_table(old, new))
}
record("05_reference_validation: original inverse-distance rows unchanged",
       same_table(read_old("05_reference_validation.csv"), read_new("05_reference_validation.csv")))
par_old <- read_old("05_parameters.csv"); par_new <- read_new("05_parameters.csv")
kept <- setdiff(par_old$parameter, "input_md5")
record("05_parameters: original settings unchanged",
       identical(par_old$value[match(kept, par_old$parameter)], par_new$value[match(kept, par_new$parameter)]))

# ---- Independent neighbour-based recomputation --------------------------------------

object <- readRDS(file.path(paths$processed, "05_visium_spatial.rds"))
coords <- read_new("05_coordinates.csv")
graph <- read_new("05_graph_summary.csv")
stopifnot(identical(coords$barcode, colnames(object)))
n <- nrow(coords)
D <- as.matrix(dist(as.matrix(coords[c("x", "y")])))
diag(D) <- Inf
adjacency <- (D <= graph$local_radius) * 1
rm(D)
record("neighbour graph degrees match exported degrees",
       identical(as.numeric(rowSums(adjacency)), as.numeric(coords$local_degree)))
weights <- adjacency / pmax(rowSums(adjacency), 1)
rownames(weights) <- colnames(weights) <- coords$barcode

nb <- read_new("05_neighbour_moran.csv")
stopifnot(nrow(nb) == 1000L, !anyDuplicated(nb$gene),
          setequal(nb$gene, head(VariableFeatures(object, assay = "SCT"), 1000L)))
residuals <- t(as.matrix(LayerData(object, assay = "SCT", layer = "scale.data")[nb$gene, coords$barcode]))
z <- sweep(residuals, 2, colMeans(residuals))
I <- n / sum(weights) * colSums(z * (weights %*% z)) / colSums(z^2)
d <- max(abs(I - nb$moran_i))
record("neighbour Moran's I matches dense recomputation (max abs diff)", d <= 1e-10, d)

for (g in nb$gene[c(1, nrow(nb))]) {
  ans <- ape::Moran.I(residuals[, g], weights)
  row <- nb[nb$gene == g, ]
  d <- max(abs(c(ans$observed - row$moran_i, ans$sd - row$null_sd, ans$p.value - row$p_value)))
  record(paste("neighbour statistic and p-value match ape for", g), d <= 1e-8, d)
}
record("neighbour BH, ranks and positive flags consistent",
       check_log_probabilities(nb) && identical(nb$spatial_rank, seq_len(nrow(nb))) &&
         !is.unsorted(rev(nb$moran_i)) &&
         identical(nb$positive_bh, nb$moran_i > nb$expected_i & nb$p_adj_bh < 0.05))

global <- read_new("05_global_moran.csv")
record("inverse-distance raw and BH log probabilities consistent", check_log_probabilities(global))
m <- match(nb$gene, global$gene)
record("inverse-distance columns of the neighbour table equal the original screen",
       !anyNA(m) && close_enough(nb$moran_i_idw, global$moran_i[m]) &&
         identical(nb$spatial_rank_idw, global$spatial_rank[m]) &&
         close_enough(nb$log10_p_adj_bh_idw, global$log10_p_adj_bh[m]))

agreement <- read_new("05_ranking_agreement.csv")
record("ranking agreement recomputed",
       close_enough(agreement$spearman_moran_i, cor(nb$moran_i, nb$moran_i_idw, method = "spearman")) &&
         agreement$top50_overlap == length(intersect(head(nb$gene, 50), head(global$gene, 50))) &&
         agreement$top100_overlap == length(intersect(head(nb$gene, 100), head(global$gene, 100))) &&
         agreement$median_abs_rank_change == median(abs(nb$spatial_rank - nb$spatial_rank_idw)) &&
         agreement$neighbour_exceeds_idw == sum(nb$moran_i > nb$moran_i_idw),
       paste0("rho ", signif(agreement$spearman_moran_i, 4), "; top50 ", agreement$top50_overlap))

comparison <- read_new("05_candidate_comparison.csv")
selected <- read_new("05_selected_spatial.csv")
cand <- selected[selected$family == "Candidate gene", ]
comparison_genes <- union(global$gene, cand$feature)
stopifnot(!anyDuplicated(comparison$gene), setequal(comparison$gene, comparison_genes))
# Use the independently reconstructed adjacency, sparsified for the full ranking.
weights_sparse <- Matrix::Matrix(weights, sparse = TRUE)
log_expr <- t(as.matrix(LayerData(object, assay = "SCT", layer = "data")[comparison$gene, coords$barcode]))
zl <- sweep(log_expr, 2, colMeans(log_expr))
I_log <- n / sum(weights_sparse) * colSums(zl * as.matrix(weights_sparse %*% zl)) / colSums(zl^2)
m <- match(cand$feature, comparison$gene)
comparison_diff <- max(abs(I_log - comparison$moran_i_log_neighbour))
record("candidate log-scale neighbour I and ranks consistent",
       !anyNA(m) && comparison_diff <= 1e-10 && max(abs(I_log[m] - cand$local_i)) <= 1e-10 &&
         close_enough(comparison$moran_i_log_neighbour[m], cand$local_i) &&
         identical(as.integer(comparison$rank[m]), as.integer(cand$comparison_rank)) &&
         identical(comparison$rank, seq_len(nrow(comparison))) && !is.unsorted(rev(comparison$moran_i_log_neighbour)) &&
         identical(comparison$in_screen, comparison$gene %in% global$gene) &&
         identical(cand$in_screen, cand$feature %in% global$gene) &&
         all(cand$comparison_set_size == nrow(comparison)),
       comparison_diff)
rm(object, residuals, z, log_expr, zl, weights, weights_sparse, adjacency); invisible(gc())

qc <- read_new("05_qc_context.csv")
qc_sel <- selected[selected$family == "QC metric", ]
record("QC context consistent with selected features and the screen",
       close_enough(qc$moran_i_neighbour, qc_sel$local_i) &&
         close_enough(qc$pct_screened_genes_below, vapply(qc_sel$local_i, function(v) 100 * mean(nb$moran_i < v), numeric(1))))

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook05_regression.csv"), row.names = FALSE)
print(result, right = FALSE)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 05 reproduces the original screen; neighbour-based statistics are reproduced independently.")
