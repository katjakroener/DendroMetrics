# WIP smoke check: read existing prepared SB_1 inputs, compute radial indices in
# memory, and leave the data directory untouched. This does not run 3D,
# structural-neighbor, complementarity or terrain calculations.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to a prepared SB_1 plot directory.")
plot_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
suppressPackageStartupMessages(library(dplyr))
source("R/Ez_Neighborhood_helper.R")
source("R/E2_competition_indices.R")
config <- list(plot_name = "SB_1", read_pattern = "_plot.laz",
               plot_filename = "SB_1_plot.laz")
input <- prepare_input_data(plot_dir, config, 1L)
inventory <- read.csv(file.path(plot_dir, "intermediate_results", "B_inventory_corrected.csv"))
stem <- read.csv(file.path(plot_dir, "intermediate_results", "SB_1_stem_and_crown_metrics.csv"))
stopifnot(!anyDuplicated(inventory$TreeID))
joined <- merge(stem, inventory[, c("TreeID", "distance_to_hull")],
                by.x = "TreeID_short", by.y = "TreeID", all.x = TRUE, sort = FALSE)
stopifnot(nrow(joined) == nrow(stem),
          setequal(joined$TreeID_short, stem$TreeID_short))
cat("SB_1 inventory join preserves", nrow(joined), "individual-tree rows\n")
stopifnot(nrow(input$tree_data) > 0L, nrow(input$all_tree_data) > 0L,
          all(c("TreeID", "DBH", "distance_to_hull", "X", "Y") %in% names(inventory)))
input$all_tree_data$TreeID <- as.numeric(as.character(input$all_tree_data$TreeID))
stopifnot(!anyNA(input$all_tree_data$TreeID))
all_data <- merge(inventory, input$all_tree_data, by = "TreeID", all.x = TRUE)
all_data <- dplyr::rename(all_data, DBH = DBH.x)
all_data <- dplyr::select(all_data, -DBH.y)
radial <- compute_hegyi_rad_multi(input$tree_data, all_data)
stopifnot(nrow(radial) == nrow(input$tree_data),
          setequal(radial$focal_id, input$tree_data$TreeID),
          any(is.finite(radial$CI_H_rad_10m)))
cat("SB_1 radial input smoke check passed:", nrow(radial), "focal trees\n")
samples <- read.csv(file.path(plot_dir, "SampleIDs.csv"), sep = ";")
missing <- setdiff(as.character(samples$TreeID), as.character(input$tree_data$TreeID))
if (length(missing)) cat("Existing metric table lacks sample IDs:", paste(missing, collapse = ", "), "\n")
