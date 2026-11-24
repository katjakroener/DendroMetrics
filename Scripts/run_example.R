## DRAFT: run from the DendroMetrics repository root.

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
# 2. A Preparation automatic part: save individual trees, run inventory.
# 3. A Preparation manual part: review inventory, annotate crown base heights and prepare tree data.
# 4. B Compute individual-tree metrics and drivers.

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
  list(dataset = "SB", plot = "SB_2", plot_filename = NULL)
  # , list(dataset = "SB", plot = "SB_1", plot_filename = "SB_1_plot.laz")
)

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

## Source scripts and functions

source("Scripts/A_Preparation_automate_part.R")


## 2: A automated preparation.

set.seed(example$seed)

for (plot in plots) {
  preparation_automate_part(
    data_root = example$work_dir,
    dataset_name = plot$dataset,
    plot_name = plot$plot,
    plot_filename = plot$plot_filename,
    overwrite = TRUE
  )
}
