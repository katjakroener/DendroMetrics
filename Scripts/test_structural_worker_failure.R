# Dependency-free control-flow test; fake LAS processing writes only to tempdir().
source("R/X_find_neighbors.R")
plan <- function(...) invisible(NULL)
sequential <- "sequential"
future_lapply <- function(X, FUN, ...) lapply(X, FUN)
readLAS <- function(...) list()
filter_poi <- function(las, ...) las
process_focal_tree <- function(focal_id, ...) {
  if (focal_id == 2L) stop("synthetic worker error")
  list(neighbors_info = data.frame(focal_id = focal_id, neighbor_id = 2L,
                                   is_structural_neighbor = TRUE))
}
out <- tempfile("structural-worker-test-")
dir.create(out)
err <- tryCatch({
  identify_structural_neighbors_parallel(
    read_path = out, las_file = "unused.las",
    tree_data = data.frame(TreeID = 1:2, Species = c("A", "B")),
    neighbor_lists = list("1" = 2L, "2" = 1L),
    processing_type = "sequential", output_path = out
  )
  NULL
}, error = identity)
stopifnot(inherits(err, "error"), grepl("2.*synthetic worker error", conditionMessage(err)),
          file.exists(file.path(out, "focal_1.csv")),
          !file.exists(file.path(out, "structural_neighbors.csv")))
cat("Structural worker failure stops before combining partial results\n")
