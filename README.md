# DendroMetrics

**WORK IN PROGRESS:** research code for co-author review, not a validated or
reproducible one-click release. The R functions calculate individual-tree
morphological metrics (such as crown asymmetry and stem lean) and environmental
drivers (such as competition and terrain) from LAS/LAZ point clouds.
Manuscript-derived comments are draft descriptions to be reviewed against the
code, not evidence of scientific equivalence.

The Metrics and neighborhood methods — working draft (METHODS_DRAFT.md),
gives descriptions for metric computation and neighbour identification alongside implementation notes.

## Current SB_1 check

The prepared local SB_1 example was run for sample trees 11 and 16. The metrics
and drivers workflow reached its completion marker and produced both
`SB_1_all_individual_tree_metrics.csv` and `All_external_drivers.csv`, each with
two rows for those IDs. This is a diagnostic, not a scientific validation: R
reported 29 warnings and exited abnormally after completion (Windows status
`-1073741819`); the warning details and shutdown issue remain unresolved.
Tree 22 is not a focal sample because it is missing from the inventory, although
it can still occur as a neighbor. Its inventory entry needs investigation.

## Running the example

See `Scripts/WORKFLOW.md` for the workflow, dependencies and caveats, and
`Scripts/run_example.R` for the preparation and computation sections. The
example is not a single script to run without review: preparation includes
manual decisions. `Example/Data/SB/SB_1` contains the plot, prepared tables,
inventory and proximity list, downsampled sample trees 11 and 16, and normalized
trees for those samples and their saved proximity-neighbor candidates. It is
intended for the existing two-tree selection, not a complete set of all plot
trees or a validated preparation-from-scratch example.
Use a **fresh copy** of the inputs: computation writes intermediate and final
files and may leave partial results. Do not run it directly on the originals.

For the prepared SB_1 metrics and drivers, copy `Example/Data` to a new working
directory, install the required dependencies, then run from the repository root:

```r
# Set this before loading rgl when running without a display, if needed.
Sys.setenv(RGL_USE_NULL = "TRUE")
source("Scripts/B_Metrics_Computation.R")
metrics_computation(
  data_root = "path/to/fresh/copy/of/Data",
  dataset_name = "SB", plot_name = "SB_1",
  plot_filename = "SB_1_plot.laz"
)
```

This writes the two final CSVs in the copied `SB/SB_1` folder. Use another fresh
copy for a rerun; existing structural-neighbor results cannot be reused safely.
The SB_1 point clouds are large (approximately 600 MB in total); review file
permissions and Git hosting limits before committing or sharing them.

The stem workflow needs a compatible `CspStandSegmentation` installation, Torch
native libraries and a pinned model checkpoint; installation and checkpoint
details are in `Scripts/WORKFLOW.md`. Dependency versions have not yet been
locked or validated on a clean installation. Before external distribution,
check the permissions for the data and model and choose a repository license.
