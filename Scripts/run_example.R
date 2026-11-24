## DRAFT: run from the DendroMetrics repository root.

# Information and Setup ------------------------------------------------------

## Data needed and format requirements
# 1. Either whole-forest plot point cloud or individual tree point clouds as .las or .laz files.
#    Plot point clouds  must have a "TreeID" scalar field identifying individual trees.
#    Individual tree files should be named after the pattern Dataset_Plot_Species_TreeID.laz/.las,
#    e.g. "SB_1_FS_1.las".
# 2. SampleIDs.csv specifying sample TreeIDs and species (required for plot splitting).
# 3. TreeID_exclude.csv (optional) specifying TreeIDs to be excluded from analysis,
#    i.e. TreeIDs identifying non-tree objects such as ground or infrastructure.
# 4. Metadata or indications of dataset format and desired analysis depth.

## Workflow steps
# 1. Copy input_dir to a new, empty work_dir; never overwrite the inputs.
# 2. A Dataset Preparation: automated normalization and downsampling of
#    individual trees and forest inventory, plus manual inventory correction
#    (optional) and annotatation of crown base heights.
# 3. B Compute individual-tree metrics and drivers.

## Set up paths and plot selections
## Manually copy Example/Data to this new directory before running. Do not use
## Example/Data itself: preparation writes files into the selected directory.
#DATA_DIR <- "example-output/data"
DATA_DIR <- "C:/Users/Kroener/Documents/Example/Data/"

example <- list(
  input_dir = "Example/Data", # untouched example inputs
  work_dir = DATA_DIR,
  seed = 20261124
)

## Add one list entry per plot. SB_1 requires its own copied plot cloud,
## SampleIDs.csv with species, and optionally TreeID_exclude.csv.
plots <- list(
  list(dataset = "SB", plot = "SB_2", plot_filename = NULL),
  list(dataset = "SB", plot = "SB_1", plot_filename = "SB_1_plot.laz")
)

#Set up paths
if (!dir.exists(example$work_dir)) {
  stop(
    "Copy ",
    example$input_dir,
    " to a new working directory at ",
    example$work_dir,
    " first."
  )
}
work_path <- normalizePath(example$work_dir, winslash = "/")
input_path <- normalizePath(example$input_dir, winslash = "/")
if (
  work_path == input_path ||
    startsWith(paste0(work_path, "/"), paste0(input_path, "/"))
) {
  stop("The working directory must not be the example input directory.")
}

## Source preparation functions (does not itself process data)

library(dplyr)
source("Scripts/A_Data_Preparation.R")
source("Scripts/B_Metrics_Computation.R")

# A: Data Preparation --------------------------------------------------------

set.seed(example$seed)

## A: Automate part 1: normalization and inventory ---------------------------

for (plot in plots) {
  preparation_automate_part(
    data_root = example$work_dir,
    dataset_name = plot$dataset,
    plot_name = plot$plot,
    plot_filename = plot$plot_filename,
    overwrite = FALSE
  )
}

## A2: Manual part: review inventory and annotate crown base heights ---------
## These are examples, not automatic decisions. Uncomment and run one section
## at a time for the selected plot, checking the outputs between sections.
## They use the working directory above and do not overwrite by default.

# Select the plot to review. The second configured plot is currently SB_1.
# SB_2 dataset_type is "Sample_only", so no inventory is available for SB_2.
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
inventory <- manual_inventory_correction(
  data_root = example$work_dir,
  dataset = manual_plot$dataset,
  plot = manual_plot$plot,
  #edits = edits,
  remove_ids = character(),
  min_height = NULL,
  use_gam = TRUE,
  gam_settings = list(
    quantile_l = 0.02,
    quantile_u = 0.9,
    min_dbh = 0.1,
    correct_na = TRUE,
    correct_na_height = 20
  ),
  make_plots = TRUE
)


# Proximity neighbors (plot datasets only; skip for sample-only SB_2).
# Choose the radius. By default, the function reads all IDs from this plot's
# optional TreeID_exclude.csv; no IDs are excluded if the file is absent.
# This is separate from the ground-only rule for splitting and normalization.

neighbors <- prepare_cbh_neighbors(
  data_root = example$work_dir,
  dataset = manual_plot$dataset,
  plot = manual_plot$plot,
  plot_filename = manual_plot$plot_filename,
  radius = 10
)
ids_for_cbh <- unique(c(names(neighbors), unlist(neighbors)))


## Annotate CBH. For a plot, restrict to the sample trees and neighbors:
# annotate_cbh(
#   example$work_dir,
#   manual_plot$dataset,
#   manual_plot$plot,
#   ids = ids_for_cbh
# )
# For sample-only SB_2, annotate all normalized trees instead:
annotate_cbh(
  example$work_dir,
  manual_plot$dataset,
  manual_plot$plot,
  overwrite = TRUE
)
#Save crown_base_heights.csv in the app, then close it before the next step.

## Create notes once, review the HTML snapshots, and edit cbh_notes.csv.
notes <- prepare_cbh_notes(
  example$work_dir,
  manual_plot$dataset,
  manual_plot$plot
)
review_cbh(example$work_dir, manual_plot$dataset, manual_plot$plot)
## Read reviewed species from the notes, then preview filename changes.
## Missing species use the metadata fallback in finish_preparation().
notes_reviewed <- manual_csv(
  file.path(
    manual_plot_path(example$work_dir, manual_plot$dataset, manual_plot$plot),
    "cbh_notes.csv"
  ),
  c("TreeID", "species")
)
notes_reviewed$TreeID <- trimws(notes_reviewed$TreeID)
notes_reviewed$species <- trimws(notes_reviewed$species)
species_changes <- notes_reviewed[
  !is.na(notes_reviewed$species) & nzchar(notes_reviewed$species),
  c("TreeID", "species"),
  drop = FALSE
]
rename_plan <- rename_normalized_species(
  example$work_dir,
  manual_plot$dataset,
  manual_plot$plot,
  species_changes,
  dry_run = TRUE
)
print(rename_plan)
## Inspect rename_plan before running this separate section:
rename_normalized_species(
  example$work_dir,
  manual_plot$dataset,
  manual_plot$plot,
  species_changes,
  dry_run = FALSE
)

## After review, create tree-data tables and downsample annotated trees.
## This requires a CspStandSegmentation::fds version that supports spacing.
finish_preparation(
  example$work_dir,
  manual_plot$dataset,
  manual_plot$plot,
  spacing = 0.5 #used for fps crown points downsampling
)
## Existing outputs stop each stage unless overwrite = TRUE. Later errors can
## still leave partial outputs; these functions do not provide rollback.

# B: Metrics Computation -------------------------------------------------------

for (plot in plots) {
  metrics_computation(
    data_root = example$work_dir,
    dataset_name = plot$dataset,
    plot_name = plot$plot,
    plot_filename = plot$plot_filename,
    overwrite = FALSE
  )
}
