# Run from the DendroMetrics repository root, section by section.
# The supplied examples are prepared; preparation steps are shown below for
# other data. Work on a copy so the original example files remain unchanged.

# Information and Setup ------------------------------------------------------

## Open the DendroMetrics project in Positron and start a fresh R session.
## Install Rtools first on Windows. Installation also requires internet access.
## From the repository root, run these lines before the example:
source("Scripts/setup_example.R")
setup_example()
## If setup asks you to restart R after installing Torch, restart and run both
## lines again. Run them in later fresh sessions too, to select the library.

## Data needed and format requirements
# Draft description (review against code): The primary crown base height was defined as the lowest point of the primary live crown and used to extract crown points as points above this height for the computation of all further crown-related space exploration metrics. Similarly, the secondary crown base height was defined as the lowest point of the secondary live crown. For trees with a secondary crown of relevant size, the secondary crown base height was used to extract crown points. Stem height was defined for broadleaved trees as the height of the first stem bifurcation, or, alternatively, as the height at which the diameter of the primary branches reached approximately one third of the stem diameter or the stem diameter fell below approximately 7 cm. For conifers, the latter criterion was generally applicable, but stem height was not used in subsequent analyses because within-crown point cloud quality was insufficient in most cases. The height of the lowest dead branch was additionally recorded to delineate the dead-branch zone in conifers.
# 1. Either whole-forest plot point cloud or individual tree point clouds as .las or .laz files.
#    Plot point clouds  must have a "TreeID" scalar field identifying individual trees.
#    Individual tree files should be named after the pattern Dataset_Plot_Species_TreeID.laz/.las,
#    e.g. "SB_1_FS_1.las".
# 2. SampleIDs.csv specifying sample TreeIDs and species (required for plot splitting).
# 3. TreeID_exclude.csv (optional) specifying TreeIDs to be excluded from analysis,
#    i.e. TreeIDs identifying non-tree objects such as ground or infrastructure.
# 4. Metadata or indications of dataset format and desired analysis depth.

## Workflow steps
# 1. Copy the example data to a new working directory.
# 2. A Dataset Preparation: automated normalization and downsampling, and
#    manual inventory correction (optional) and crown-base annotation.
# 3. B Compute individual-tree metrics and, for plot data, drivers.

## Set up paths and plot selections
## Generate a fresh path for each run; the script will copy the inputs there.
## Alternatively, replace this with a path that does not already exist.
DATA_DIR <- tempfile(pattern = "Data_copy_", tmpdir = "Example")

example <- list(
  input_dir = "Example/Data", # untouched example inputs
  work_dir = DATA_DIR,
  seed = 20261124
)

## Add one list entry per plot. SB_1 has a plot cloud and SB_2 has individual trees.
plots <- list(
  list(dataset = "SB", plot = "SB_2", plot_filename = NULL),
  list(dataset = "SB", plot = "SB_1", plot_filename = "SB_1_plot.laz")
)

## Avoid opening graphics windows when running without a display.
if (!nzchar(Sys.getenv("RGL_USE_NULL", unset = ""))) {
  Sys.setenv(RGL_USE_NULL = "TRUE")
}
## Select the compatible stem package library if it is installed separately:
# Sys.setenv(TREE_SPACE_CSP_STEM_LIBRARY = "path/to/stem/R/library")
library(lidR)
library(data.table)
library(sf)
library(dplyr)
source("Scripts/A_Data_Preparation.R")
source("Scripts/B_Metrics_Computation.R")

## Copy the data once. For another run, rerun the path setup above.
if (file.exists(example$work_dir) || dir.exists(example$work_dir)) {
  stop(
    "Working directory already exists; rerun the path setup for a new one: ",
    example$work_dir
  )
}
if (!dir.create(example$work_dir, showWarnings = FALSE)) {
  stop(
    "Could not create working directory; check permissions or rerun the path setup: ",
    example$work_dir
  )
}
message("Example working directory: ", example$work_dir)
if (
  !all(file.copy(
    list.files(example$input_dir, full.names = TRUE),
    example$work_dir,
    recursive = TRUE
  ))
) {
  stop("Copy failed; partial files remain in ", example$work_dir)
}

# A: Data Preparation --------------------------------------------------------

set.seed(example$seed)

## A: Automate part 1: normalization and inventory ---------------------------
## Skip this section for the distributed examples: they are already prepared.
## For new, unprepared data, supply the required files in a separate working
## copy, select the plots above, then uncomment and run this section.
# for (plot in plots) {
#   preparation_automate_part(
#     data_root = example$work_dir,
#     dataset_name = plot$dataset,
#     plot_name = plot$plot,
#     plot_filename = plot$plot_filename,
#     overwrite = FALSE
#   )
# }

## A2: Manual part: review inventory and annotate crown base heights ---------
## These are examples, not automatic decisions. Uncomment and run one section
## at a time for the selected plot, checking the outputs between sections.
## They use the working directory above and do not overwrite by default.

# Skip these manual steps for the already-prepared examples. For new plots,
# select the relevant plot (plots[[1]] for SB_2, plots[[2]] for SB_1) and run
# sections in order, reviewing each output.
# Sample-only datasets have no plot inventory or proximity-neighbor step.
manual_plot <- plots[[1]]

# Inventory correction (plot datasets only; skip for sample-only SB_2).

# Edit A_inventory.csv values by TreeID.
# View forest plot point cloud for plausibility of HD ratio outliers
# and adjust quantiles accordingly.
# GAM values are examples to choose for the plot, not recommended
# defaults. Set use_gam = FALSE to skip the GAM.
# Optionally change individual values by TreeID or remove TreeIDs and run
# manual_inventory_correction() again to view updated plots.
# edits <- data.frame(TreeID = "1056", column = "DBH", value = 0.21)
# inventory <- manual_inventory_correction(
# data_root = example$work_dir,
# dataset = manual_plot$dataset,
# plot = manual_plot$plot,
#edits = edits,
# remove_ids = character(),
# min_height = NULL,
# use_gam = TRUE,
# gam_settings = list(
#   quantile_l = 0.02,
#   quantile_u = 0.9,
#   min_dbh = 0.1,
#   correct_na = TRUE,
#   correct_na_height = 20
# ),
# make_plots = TRUE
# )

# Proximity neighbors (plot datasets only; skip for sample-only SB_2).
# Choose the radius. By default, the function reads all IDs from this plot's
# optional TreeID_exclude.csv; no IDs are excluded if the file is absent.
# This is separate from the ground-only rule for splitting and normalization.

# neighbors <- prepare_cbh_neighbors(
#   data_root = example$work_dir,
#   dataset = manual_plot$dataset,
#   plot = manual_plot$plot,
#   plot_filename = manual_plot$plot_filename,
#   radius = 10
# )
# ids_for_cbh <- unique(c(names(neighbors), unlist(neighbors)))

## Annotate CBH. For a plot, restrict to the sample trees and neighbors:
# annotate_cbh(
#   example$work_dir,
#   manual_plot$dataset,
#   manual_plot$plot,
#   ids = ids_for_cbh
# )
# For sample-only SB_2, annotate all normalized trees instead:
# annotate_cbh(
#   example$work_dir,
#   manual_plot$dataset,
#   manual_plot$plot,
#   overwrite = FALSE
# )
#Save crown_base_heights.csv in the app, then close it before the next step.

## Create notes once, review the HTML snapshots, and edit cbh_notes.csv.
# notes <- prepare_cbh_notes(
#   example$work_dir,
#   manual_plot$dataset,
#   manual_plot$plot
# )
# review_cbh(example$work_dir, manual_plot$dataset, manual_plot$plot)
## Read reviewed species from the notes, then preview filename changes.
## Missing species use the metadata fallback in finish_preparation().
# notes_reviewed <- manual_csv(
#   file.path(manual_plot_path(example$work_dir, manual_plot$dataset, manual_plot$plot), "cbh_notes.csv"),
#   c("TreeID", "species")
# )
# notes_reviewed$TreeID <- trimws(notes_reviewed$TreeID)
# notes_reviewed$species <- trimws(notes_reviewed$species)
# species_changes <- notes_reviewed[
#   !is.na(notes_reviewed$species) & nzchar(notes_reviewed$species),
#   c("TreeID", "species"), drop = FALSE
# ]
# rename_plan <- rename_normalized_species(
#   example$work_dir, manual_plot$dataset, manual_plot$plot, species_changes, dry_run = TRUE
# )
# print(rename_plan)
## Inspect rename_plan before running this separate section:
# rename_normalized_species(
#   example$work_dir, manual_plot$dataset, manual_plot$plot, species_changes, dry_run = FALSE
# )

## After review, create tree-data tables and downsample annotated trees.
## This requires a CspStandSegmentation::fds version that supports spacing.
# finish_preparation(
#   example$work_dir,
#   manual_plot$dataset,
#   manual_plot$plot,
#   spacing = 0.5 #used for fps crown points downsampling
# )
## Existing outputs stop each stage unless overwrite = TRUE. Later errors can
## still leave partial outputs; these functions do not provide rollback.

# B: Metrics Computation -------------------------------------------------------

## Run only after the plot's manual preparation and review are complete.
## Save automatic base-graphics output in the working copy.
old_device <- getOption("device")
options(device = function(...) {
  grDevices::pdf(file.path(example$work_dir, "Rplots.pdf"), ...)
})
tryCatch(
  {
    for (plot in plots) {
      metrics_computation(
        data_root = example$work_dir,
        dataset_name = plot$dataset,
        plot_name = plot$plot,
        plot_filename = plot$plot_filename,
        overwrite = FALSE
      )
    }
  },
  finally = options(device = old_device)
)

# Get path to saved example results
normalizePath(example$work_dir)
