# Check that the shared helpers in visium_spatial/R/setup.R reproduce the outputs of the
# current (checkpoint) notebooks before any notebook is migrated to them.
#
# Run from the project root:  Rscript visium_spatial/validation/setup_helper_check.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10
breast <- readRDS(file.path(paths$processed, "04_visium_programmes.rds"))
check_object(breast)
spots <- colnames(breast)
read_result <- function(name) read.csv(file.path(paths$results, name), check.names = FALSE)

checks <- list()
record <- function(check, value, pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12), pass = pass)
}

# Cluster labels and palette
labels <- setNames(as.character(breast$seurat_clusters), spots)
stored <- read_result("02_spot_clusters.csv")
agreement <- label_agreement(setNames(as.character(stored$cluster), stored$spot), labels)
record("cluster labels identical to 02_spot_clusters", agreement$identical_labels, agreement$identical_labels)
record("cluster ARI", agreement$ari, isTRUE(all.equal(agreement$ari, 1)))
record("palette covers all clusters", length(cluster_palette(levels(breast$seurat_clusters))),
       length(cluster_palette(levels(breast$seurat_clusters))) == expected$clusters)

# Spatial graphs (Notebooks 05 and 06)
xy <- spot_coordinates(breast)
graphs <- spatial_weights(xy, idw = TRUE)
g05 <- read_result("05_graph_summary.csv")
record("radius vs 05", abs(graphs$radius - g05$local_radius), abs(graphs$radius - g05$local_radius) < 1e-7)
record("edges vs 05", graphs$summary$undirected_edges, graphs$summary$undirected_edges == g05$undirected_edges)
record("isolated spots vs 05", graphs$summary$isolated_spots, graphs$summary$isolated_spots == g05$isolated_spots)

retained <- spots[!breast$flag_any]
filtered <- spatial_weights(xy[retained, , drop = FALSE], radius = graphs$radius)
g06 <- read_result("06_graph_summary.csv")
g06 <- g06[g06$spot_set == "Retained spots", ]
record("filtered edges vs 06", filtered$summary$undirected_edges, filtered$summary$undirected_edges == g06$edges)
record("filtered isolated spots vs 06", filtered$summary$isolated_spots, filtered$summary$isolated_spots == g06$isolates)
record("filtered radius unchanged", abs(filtered$radius - g06$radius), abs(filtered$radius - g06$radius) < 1e-7)

# Moran's I: residual screen with inverse-distance weights, candidates with neighbour weights
global <- read_result("05_global_moran.csv")
residuals <- LayerData(breast, assay = "SCT", layer = "scale.data")
X <- t(as.matrix(residuals[global$gene, spots, drop = FALSE]))
d_global <- max(abs(moran_i(X, graphs$idw)[global$gene] - global$moran_i))
record("1,000-gene inverse-distance I vs 05 (max abs diff)", d_global, d_global <= tol)
rm(X, residuals); invisible(gc())

selected <- read_result("05_selected_spatial.csv")
candidates <- selected[selected$family == "Candidate gene", ]
expr <- LayerData(breast, assay = "SCT", layer = "data")
C <- t(as.matrix(expr[candidates$feature, spots, drop = FALSE]))
d_local <- max(abs(moran_i(C, graphs$neighbour)[candidates$feature] - candidates$local_i))
d_idw <- max(abs(moran_i(C, graphs$idw)[candidates$feature] - candidates$global_i))
record("candidate neighbour I vs 05 (max abs diff)", d_local, d_local <= tol)
record("candidate inverse-distance I vs 05 (max abs diff)", d_idw, d_idw <= tol)
graphs$idw <- NULL; invisible(gc())

# Cluster profile (Notebook 03 definitions)
stored_profile <- read_result("03_cluster_expression.csv")
profile <- cluster_profile(breast, unique(stored_profile$gene), labels)
merged <- merge(transform(stored_profile, cluster = as.character(cluster)), profile, by = c("cluster", "gene"))
record("profile rows matched", nrow(merged), nrow(merged) == nrow(stored_profile))
d_mean <- max(abs(merged$log_mean_expression.x - merged$log_mean_expression.y))
d_det <- max(abs(merged$detected_pct - merged$detected_pct_sct))
record("log mean expression vs 03 (max abs diff)", d_mean, d_mean <= tol)
record("SCT detection vs 03 (max abs diff)", d_det, d_det <= tol)

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "setup_helper_check.csv"), row.names = FALSE)
print(result)
if (!all(result$pass)) stop("Helper check failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Shared helpers reproduce the checkpoint outputs.")
