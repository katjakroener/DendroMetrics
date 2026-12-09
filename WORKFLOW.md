# DendroMetrics workflow

This guide summarizes the preparation and computation sequence. For the
prepared example, see [README.md](README.md) and
[`run_example.R`](Scripts/run_example.R). For metric definitions, see
[METHODS.md](METHODS.md).

## Before starting

- Work from the repository root in a fresh R session and use a **copy** of the
  data. Preparation and computation write into the working data directory.
- Install the dependencies as described in the README. The experimental setup
  uses a separate R library; a one-pass clean installation has not yet been
  verified. Restart R if requested after installing Torch or when switching
  incompatible `CspStandSegmentation` versions.
- If the stem model checkpoint is not cached or otherwise configured, the first
  stem-metric run downloads a pinned copy and verifies its checksum. This requires
  internet access and the R package `digest`.
- Use a fresh working directory for each run. The example generates and reports
  a new `Example/Data_copy_*` path automatically. Existing outputs are generally
  protected by default, but a failed run can leave partial files. Structural
  neighbour results require a fresh directory even when overwrite is enabled.

## Input data

Organize data as `data_root/<dataset>/<plot>/` and provide a
`Metadata_master.csv` in `data_root`, with one matching row per plot and the
appropriate dataset type and preparation option. Use the example metadata as a
template, and use a distinct plot name for each metadata row. Each plot needs
`SampleIDs.csv`; where a plot is split into individual trees, it must contain
unique `TreeID` values and a `species` column.

Provide either a plot-level LAS/LAZ point cloud with a `TreeID` field, or
individual-tree LAS/LAZ files named like `Dataset_Plot_Species_TreeID.las`.
Where applicable, provide `TreeID_exclude.csv` for IDs to exclude. Ground IDs
have special handling during splitting and normalization; check the comments in
[`A_Data_Preparation.R`](Scripts/A_Data_Preparation.R) and [`run_example.R`](Scripts/run_example.R)
before using exclusions.

## Sequence for new data

The preparation sections in `run_example.R` are **commented out** and must be
adapted and run deliberately, section by section. The supplied example inputs
are already prepared, so those sections are skipped for the example.

1. **Set up the working copy and plots.** Choose a new working directory and
   specify the dataset, plot and plot filename in `run_example.R`. Check the
   metadata and sample IDs before proceeding.
2. **Run automated preparation.** `preparation_automate_part()` splits or merges
   files if required by the metadata, normalizes individual trees and prepares
   an inventory for applicable plot datasets. Inspect the resulting files and
   inventory before continuing.
3. **Review the inventory and identify proximity neighbours.** For plot datasets,
   review and correct the inventory, choose a proximity search radius and save
   the neighbour list. Sample-only datasets skip these plot-level steps.
4. **Annotate and review crown bases.** Annotate sample trees and, where
   applicable, their proximity neighbours. Save the annotations, inspect the
   review snapshots and complete `cbh_notes.csv`, including any species changes.
   Preview filename changes before applying them.
5. **Finish preparation.** `finish_preparation()` creates the tree-data tables
   and downsampled tree files. It requires a `CspStandSegmentation::fds` version
   that supports `spacing`. Review the prepared files before computation.
6. **Compute metrics and drivers.** Run `metrics_computation()` for each selected
   plot using the B section of `run_example.R`. Explicit-neighbour plots require
   a prepared proximity list covering all selected sample IDs, as well as the
   relevant plot and tree files. Check the outputs and warnings after the run.

The preparation workflow remains work in progress; the manual steps and a fresh
end-to-end preparation for new data have not been fully validated.

## Outputs and example scope

Results and intermediate files are written inside each working plot directory.
The main individual-tree table is `<plot>_all_individual_tree_metrics.csv`.
Eligible plot datasets also produce `All_external_drivers.csv` and intermediate
neighbour and complementarity results. Sample-only datasets produce individual
tree metrics without plot-level drivers.

In the supplied example, SB_1 computes metrics and drivers for sample trees 11
and 16; SB_2 computes metrics for five sample trees without plot-level drivers.
The example demonstrates file production, not scientific validation.
