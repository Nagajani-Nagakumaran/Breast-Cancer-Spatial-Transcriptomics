# Regression check for the revised Notebook 01 against the part-a-review-checkpoint outputs.
#
# Before rendering, keep a copy of the checkpoint object:
#   cp data/processed/visium_v2/01_visium_qc.rds /tmp/01_visium_qc_checkpoint.rds
# After rendering, from the project root:
#   Rscript visium_spatial/validation/notebook01_regression.R

project_root <- normalizePath(Sys.getenv("QUARTO_PROJECT_DIR", unset = getwd()), mustWork = TRUE)
source(file.path(project_root, "visium_spatial", "R", "setup.R"))

tol <- 1e-10
tag <- "part-a-review-checkpoint"
old_rds <- "/tmp/01_visium_qc_checkpoint.rds"
stopifnot(file.exists(old_rds))

read_old <- function(name) {
  read.csv(text = system2("git", c("show", paste0(tag, ":results/spatial/", name)), stdout = TRUE),
           check.names = FALSE)
}
read_new <- function(name) read.csv(file.path(paths$results, name), check.names = FALSE)

checks <- list()
record <- function(check, pass, value = pass) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, value = format(value, digits = 12), pass = isTRUE(pass))
}

# Columns present in the checkpoint must be unchanged; numeric columns within tolerance.
same_table <- function(old, new, rows = seq_len(nrow(old))) {
  if (!all(names(old) %in% names(new)) || nrow(new) < max(rows)) return(FALSE)
  new <- new[rows, names(old), drop = FALSE]
  all(vapply(names(old), function(col) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) isTRUE(max(abs(a - b)) <= tol) else identical(as.character(a), as.character(b))
  }, logical(1)))
}

for (name in c("input_manifest.csv", "qc_spot_metrics.csv", "qc_summary.csv", "qc_thresholds.csv",
               "qc_correlations.csv")) {
  record(paste(name, "unchanged"), same_table(read_old(name), read_new(name)))
}
record("qc_flag_summary: original four rows unchanged", same_table(read_old("qc_flag_summary.csv"), read_new("qc_flag_summary.csv")))
record("qc_retention_summary: original five rows unchanged", same_table(read_old("qc_retention_summary.csv"), read_new("qc_retention_summary.csv")))

spots_new <- read_new("qc_spot_metrics.csv")
record("flag_min2 equals flag_n >= 2", identical(spots_new$flag_min2, spots_new$flag_n >= 2))
record("flag_min2 spots", sum(spots_new$flag_min2) == 214L, sum(spots_new$flag_min2))
record("flag_any spots", sum(spots_new$flag_any) == expected$flagged, sum(spots_new$flag_any))
combos <- read_new("qc_flag_combinations.csv")
record("combinations cover all spots", sum(combos$spots) == expected$spots, sum(combos$spots))

old <- readRDS(old_rds)
new <- readRDS(file.path(paths$processed, "01_visium_qc.rds"))
record("barcodes identical", identical(colnames(old), colnames(new)))
record("genes identical", identical(rownames(old), rownames(new)))
counts_diff <- max_abs_diff(LayerData(old, assay = "Spatial", layer = "counts"),
                            LayerData(new, assay = "Spatial", layer = "counts"))
record("raw counts identical", counts_diff == 0, counts_diff)
old_meta <- old[[]]; new_meta <- new[[]]
record("original metadata columns unchanged", same_table(old_meta, new_meta[rownames(old_meta), ]))
record("added metadata columns", setequal(setdiff(names(new_meta), names(old_meta)), c("flag_min2", "qc_flag_level")),
       paste(setdiff(names(new_meta), names(old_meta)), collapse = ";"))
coords_diff <- max(abs(spot_coordinates(old) - spot_coordinates(new)))
record("tissue coordinates identical", coords_diff == 0, coords_diff)

result <- do.call(rbind, checks)
write.csv(result, file.path(paths$validation, "notebook01_regression.csv"), row.names = FALSE)
print(result)
if (!all(result$pass)) stop("Regression failed: ", paste(result$check[!result$pass], collapse = "; "))
message("Notebook 01 reproduces the checkpoint outputs; only the agreed additions differ.")
