## DRAFT: run from the DendroMetrics repository root.

## Data needed and format requirements
# 1. Either whole-forest plot point cloud or individual tree point clouds as .las or .laz files.
#    Plot point clouds  must have a "TreeID" scalar field identifying individual trees.
# 2. SampleIDs.csv specifying the TreeIDs of sample trees.
# 3. exclude_ids.csv (optional) specifying TreeIDs to be excluded from analysis,
#    i.e. TreeIDs identifying non-tree objects such as ground or infrastructure.
# 4. Metadata or indications of dataset format and desired analysis depth.

## Workflow steps
# 1. Copy input_dir to a new, empty work_dir; never overwrite the inputs.
# 2. A Preparation automatic part: save individual trees, run inventory.
# 3. A Preparation manual part: review inventory, annotate crown base heights and prepare tree data.
# 4. B Compute individual-tree metrics and drivers.

# TODO: expose configured A and B functions before calling them here. Their
# current scripts contain hard-coded plot selections and write directly to the
# data root. LAZ tree-name handling also needs testing before use with SB_2.
stop(
  "Draft only: preparation and computation entry points are not yet configured for this example."
)


## Set up paths data information

Sys.setenv(DATA_DIR = "C:/Users/Kroener/Documents/Example/Data")
DATA_DIR <- "C:/Users/Kroener/Documents/Example/Data/"
source("R/metric_paths.R")
metric_root <- metric_data_root()

example <- list(
  input_dir = "Example/Data", # untouched example inputs
  #work_dir = "example-output/SB_2", # working copy and generated results
  dataset = "SB",
  plot = "SB_2",
  #plot_filename = "SB_1_plot.laz",
  seed = 20261124
)

## Load libraries
#install.packages("lidR")
#devtools::install_github('https://github.com/JulFrey/CspStandSegmentation')
library(dplyr)
library(lidR)
library(CspStandSegmentation)

## Source scripts and functions

source("Scripts/A_Preparation_automate_part copy.R")


## A Preparation ------------------------------------------

preparation_automate_part(
  data_root = DATA_DIR,
  dataset_name = example$dataset,
  plot_name = example$plot,
  plot_filename = example$plot_filename
)
